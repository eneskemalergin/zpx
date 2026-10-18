//! Writes `src/mods/unimod.zig` from a Unimod `unimod.xml` (schema `unimod_2`): every modification's
//! accession, name, tabulated monoisotopic mass, elemental composition, and sites (each
//! specificity's residue or terminus and position, once each), sorted by accession.
//!
//! usage: generate UNIMOD_XML SNAPSHOT_DATE OUTPUT
//!
//! Before writing, it checks every record: the composition summed with the file's own element
//! masses must equal the tabulated mass at its printed precision, and every element must be one
//! `mass.Element` names. A failed check names the record and writes nothing.

const std = @import("std");

const mass = @import("mass");

/// Decimal masses are compared as integers in units of 1e-10 Da, the finest Unimod prints.
const scale_digits = 10;

const Atom = struct { element: mass.Element, count: i32 };

/// Unimod's positions, in the order `src/mods/unimod.zig` declares them.
const positions = [_][]const u8{ "Anywhere", "Any N-term", "Any C-term", "Protein N-term", "Protein C-term" };
const position_names = [_][]const u8{ "anywhere", "any_n_term", "any_c_term", "protein_n_term", "protein_c_term" };

/// A residue letter, or 'n' and 'c' for the termini.
const Site = struct { site: u8, position: u8 };

const Record = struct {
    accession: u16,
    name: []const u8,
    tabulated: []const u8,
    atoms: []const Atom,
    sites: []const Site,

    fn lessThan(_: void, a: Record, b: Record) bool {
        return a.accession < b.accession;
    }
};

pub fn main(init: std.process.Init) !void {
    const arena = init.arena.allocator();
    const args = try init.minimal.args.toSlice(arena);
    if (args.len != 4) {
        std.debug.print("usage: generate UNIMOD_XML SNAPSHOT_DATE OUTPUT\n", .{});
        return error.Usage;
    }
    const io = init.io;
    const xml = blk: {
        const file = try std.Io.Dir.cwd().openFile(io, args[1], .{});
        defer file.close(io);
        var buffer: [65536]u8 = undefined;
        var reader = std.Io.File.readerStreaming(file, io, &buffer);
        break :blk try reader.interface.allocRemaining(arena, .limited(64 << 20));
    };
    var digest: [32]u8 = undefined;
    std.crypto.hash.sha2.Sha256.hash(xml, &digest, .{});

    // The file's own element masses, for the check.
    var unimod_masses = std.enums.EnumArray(mass.Element, ?[]const u8).initFill(null);
    var elements_tag = Tags.init(xml, "<umod:elem ");
    while (elements_tag.next()) |tag| {
        const title = try attribute(arena, tag, "title");
        const element = std.meta.stringToEnum(mass.Element, title) orelse continue;
        unimod_masses.set(element, try attribute(arena, tag, "mono_mass"));
    }

    var records: std.ArrayList(Record) = .empty;
    var mods = Tags.init(xml, "<umod:mod ");
    while (mods.next()) |tag| {
        const body_end = std.mem.indexOfPos(u8, xml, mods.at, "</umod:mod>") orelse return error.UnclosedRecord;
        const body = xml[mods.at..body_end];
        const accession = try std.fmt.parseInt(u16, try attribute(arena, tag, "record_id"), 10);
        const name = try attribute(arena, tag, "title");
        var deltas = Tags.init(body, "<umod:delta ");
        const delta_tag = deltas.next() orelse return fail(accession, "no delta");
        const delta_end = std.mem.indexOfPos(u8, body, deltas.at, "</umod:delta>") orelse return fail(accession, "unclosed delta");
        var atoms: std.ArrayList(Atom) = .empty;
        var element_tags = Tags.init(body[deltas.at..delta_end], "<umod:element ");
        var sum: i128 = 0;
        while (element_tags.next()) |element_tag| {
            const symbol = try attribute(arena, element_tag, "symbol");
            const element = std.meta.stringToEnum(mass.Element, symbol) orelse return fail(accession, symbol);
            const count = try std.fmt.parseInt(i32, try attribute(arena, element_tag, "number"), 10);
            // Substitutions list every element of both residues, some with zero atoms.
            if (count == 0) continue;
            try atoms.append(arena, .{ .element = element, .count = count });
            const element_mass = unimod_masses.get(element) orelse return fail(accession, "element without a mass");
            sum += @as(i128, count) * try scaled(element_mass);
        }
        const tabulated = try attribute(arena, delta_tag, "mono_mass");
        // The tabulated mass is the sum printed to its decimals: within half its last unit.
        const decimals = if (std.mem.indexOfScalar(u8, tabulated, '.')) |dot| tabulated.len - dot - 1 else 0;
        const half_unit = @divExact(std.math.pow(i128, 10, scale_digits - decimals), 2);
        if (@abs(sum - try scaled(tabulated)) > half_unit) return fail(accession, "composition does not give the tabulated mass");
        var sites: std.ArrayList(Site) = .empty;
        var specificities = Tags.init(body, "<umod:specificity ");
        while (specificities.next()) |specificity| {
            const site_text = try attribute(arena, specificity, "site");
            const site: u8 = if (std.mem.eql(u8, site_text, "N-term"))
                'n'
            else if (std.mem.eql(u8, site_text, "C-term"))
                'c'
            else if (site_text.len == 1 and std.ascii.isUpper(site_text[0]))
                site_text[0]
            else
                return fail(accession, site_text);
            const position_text = try attribute(arena, specificity, "position");
            const position: u8 = for (positions, 0..) |known, index| {
                if (std.mem.eql(u8, known, position_text)) break @intCast(index);
            } else return fail(accession, position_text);
            const entry = Site{ .site = site, .position = position };
            // Unimod lists a site once per classification; zpx needs it once.
            for (sites.items) |seen| {
                if (seen.site == entry.site and seen.position == entry.position) break;
            } else try sites.append(arena, entry);
        }
        try records.append(arena, .{ .accession = accession, .name = name, .tabulated = tabulated, .atoms = atoms.items, .sites = sites.items });
    }
    std.mem.sort(Record, records.items, {}, Record.lessThan);
    for (records.items[1..], records.items[0 .. records.items.len - 1]) |record, previous| {
        if (record.accession == previous.accession) return fail(record.accession, "repeated accession");
    }

    var out_buffer: [65536]u8 = undefined;
    const out_file = try std.Io.Dir.cwd().createFile(io, args[3], .{});
    defer out_file.close(io);
    var file_writer = out_file.writer(io, &out_buffer);
    const out = &file_writer.interface;
    try out.print(
        \\//! Every modification of the Unimod snapshot of {s}: accession, PSI-MS name, tabulated
        \\//! monoisotopic mass, elemental composition, and sites, sorted by accession ({d} records).
        \\//!
        \\//! Generated by `zig build unimod` from `unimod.xml` (SHA-256 {x}); do not edit.
        \\//!
        \\//! Derived from Unimod (https://www.unimod.org), Copyright (C) 2002-2006 Unimod, distributed
        \\//! under the Design Science License (DSL.txt); see NOTICE. This derivative keeps five fields
        \\//! of each record and drops everything else.
        \\
        \\const mass = @import("mass");
        \\
        \\pub const snapshot = "{s}";
        \\
        \\/// Where a specificity puts a modification.
        \\pub const Position = enum {{ anywhere, any_n_term, any_c_term, protein_n_term, protein_c_term }};
        \\
        \\/// A residue letter, or 'n' and 'c' for the termini, and where.
        \\pub const Site = struct {{ u8, Position }};
        \\
        \\/// Accession, name, tabulated monoisotopic mass in daltons, composition, and sites.
        \\pub const Record = struct {{ u16, []const u8, []const u8, []const struct {{ mass.Element, i32 }}, []const Site }};
        \\
        \\pub const records = [_]Record{{
        \\
    , .{ args[2], records.items.len, digest, args[2] });
    for (records.items) |record| {
        try out.print("    .{{ {d}, \"{f}\", \"{s}\", &.{{", .{ record.accession, std.zig.fmtString(record.name), record.tabulated });
        // Laid out as `zig fmt` lays it out: one element hugs its braces, several get spaces.
        const spaced = record.atoms.len > 1;
        if (spaced) try out.writeAll(" ");
        for (record.atoms, 0..) |atom, index| {
            if (index > 0) try out.writeAll(", ");
            try out.print(".{{ {f}, {d} }}", .{ enumLiteral(atom.element), atom.count });
        }
        try out.writeAll(if (spaced) " }, &.{" else "}, &.{");
        // The same layout for the sites.
        const sites_spaced = record.sites.len > 1;
        if (sites_spaced) try out.writeAll(" ");
        for (record.sites, 0..) |site, index| {
            if (index > 0) try out.writeAll(", ");
            try out.print(".{{ '{c}', .{s} }}", .{ site.site, position_names[site.position] });
        }
        try out.writeAll(if (sites_spaced) " } },\n" else "} },\n");
    }
    try out.writeAll(
        \\};
        \\
        \\/// Unimod's own element masses, which reproduce every tabulated mass; zpx computes with AME2020.
        \\pub const element_masses = [_]struct { mass.Element, []const u8 }{
        \\
    );
    for (std.enums.values(mass.Element)) |element| {
        const text = unimod_masses.get(element) orelse continue;
        try out.print("    .{{ {f}, \"{s}\" }},\n", .{ enumLiteral(element), text });
    }
    try out.writeAll("};\n");
    try out.flush();
}

fn fail(accession: u16, reason: []const u8) error{InvalidRecord} {
    std.debug.print("record {d}: {s}\n", .{ accession, reason });
    return error.InvalidRecord;
}

const EnumLiteral = struct {
    element: mass.Element,

    pub fn format(self: EnumLiteral, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        const name = @tagName(self.element);
        if (std.ascii.isDigit(name[0])) {
            try writer.print(".@\"{s}\"", .{name});
        } else {
            try writer.print(".{s}", .{name});
        }
    }
};

fn enumLiteral(element: mass.Element) EnumLiteral {
    return .{ .element = element };
}

/// The start tags beginning with `prefix`, in order; `at` is the offset just past the last one.
const Tags = struct {
    text: []const u8,
    prefix: []const u8,
    at: usize = 0,

    fn init(text: []const u8, prefix: []const u8) Tags {
        return .{ .text = text, .prefix = prefix };
    }

    fn next(self: *Tags) ?[]const u8 {
        const start = std.mem.indexOfPos(u8, self.text, self.at, self.prefix) orelse return null;
        const end = std.mem.indexOfScalarPos(u8, self.text, start, '>') orelse return null;
        self.at = end + 1;
        return self.text[start..end];
    }
};

/// The value of attribute `key` in `tag`, with XML's five entities decoded.
fn attribute(allocator: std.mem.Allocator, tag: []const u8, key: []const u8) ![]const u8 {
    var from: usize = 0;
    while (std.mem.indexOfPos(u8, tag, from, key)) |at| {
        from = at + key.len;
        const preceded = at > 0 and std.ascii.isWhitespace(tag[at - 1]);
        if (!preceded or !std.mem.startsWith(u8, tag[from..], "=\"")) continue;
        const value_start = from + 2;
        const value_end = std.mem.indexOfScalarPos(u8, tag, value_start, '"') orelse return error.UnclosedAttribute;
        return decodeEntities(allocator, tag[value_start..value_end]);
    }
    return error.MissingAttribute;
}

fn decodeEntities(allocator: std.mem.Allocator, raw: []const u8) ![]const u8 {
    if (std.mem.indexOfScalar(u8, raw, '&') == null) return raw;
    var decoded: std.ArrayList(u8) = .empty;
    var at: usize = 0;
    while (at < raw.len) {
        if (raw[at] != '&') {
            try decoded.append(allocator, raw[at]);
            at += 1;
            continue;
        }
        const end = std.mem.indexOfScalarPos(u8, raw, at, ';') orelse return error.InvalidEntity;
        const entity = raw[at + 1 .. end];
        const byte: u8 = if (std.mem.eql(u8, entity, "amp")) '&' else if (std.mem.eql(u8, entity, "lt")) '<' else if (std.mem.eql(u8, entity, "gt")) '>' else if (std.mem.eql(u8, entity, "quot")) '"' else if (std.mem.eql(u8, entity, "apos")) '\'' else return error.InvalidEntity;
        try decoded.append(allocator, byte);
        at = end + 1;
    }
    return decoded.items;
}

/// A decimal number of daltons in units of 1e-10 Da, exactly.
fn scaled(text: []const u8) !i128 {
    var rest = text;
    const negative = rest.len > 0 and rest[0] == '-';
    if (negative) rest = rest[1..];
    const dot = std.mem.indexOfScalar(u8, rest, '.');
    const whole = if (dot) |at| rest[0..at] else rest;
    const fraction = if (dot) |at| rest[at + 1 ..] else "";
    if (whole.len == 0 or fraction.len > scale_digits) return error.InvalidNumber;
    var value: i128 = try std.fmt.parseInt(i128, whole, 10);
    var digits: usize = 0;
    for (fraction) |byte| {
        if (!std.ascii.isDigit(byte)) return error.InvalidNumber;
        value = value * 10 + (byte - '0');
        digits += 1;
    }
    while (digits < scale_digits) : (digits += 1) value *= 10;
    return if (negative) -value else value;
}
