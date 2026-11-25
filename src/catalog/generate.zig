//! Writes `src/catalog/unimod.zig` from a Unimod `unimod.xml` (schema `unimod_2`): every modification's
//! accession, name, tabulated monoisotopic mass, elemental composition, and sites (each
//! specificity's residue or terminal group and position, once each), sorted by accession, in the
//! types of `catalog.zig`.
//!
//! usage: generate UNIMOD_XML SNAPSHOT_DATE OUTPUT
//!
//! Before writing, it checks every record: the composition summed with the file's own element
//! masses must equal the tabulated mass at its printed precision, and every element, in the
//! records and in the file's element table (the electron excepted), must be one `mass.Element`
//! names. No two names may be equal ignoring case, and a terminal group may sit only at its own
//! end. A failed check names the record or the element and writes nothing.

const std = @import("std");

const mass = @import("mass");

const SCALE_DIGITS = 10;

const POSITIONS = [_][]const u8{ "Anywhere", "Any N-term", "Any C-term", "Protein N-term", "Protein C-term" };
// `catalog.Position` for each of POSITIONS: a terminal group listed at Anywhere is at its terminus.
const RESIDUE_POSITIONS = [_][]const u8{ "anywhere", "n_term", "c_term", "protein_n_term", "protein_c_term" };
const N_TERM_POSITIONS = [_]?[]const u8{ "n_term", "n_term", null, "protein_n_term", null };
const C_TERM_POSITIONS = [_]?[]const u8{ "c_term", null, "c_term", null, "protein_c_term" };

const Site = struct { residue: ?u8, position: []const u8 };

const Record = struct {
    accession: u16,
    name: []const u8,
    tabulated: []const u8,
    atoms: []const mass.Atoms,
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

    var unimod_masses = std.enums.EnumArray(mass.Element, ?[]const u8).initFill(null);
    var elements_tag = Tags.init(xml, "<umod:elem ");
    while (elements_tag.next()) |tag| {
        const title = try attribute(arena, tag, "title");
        const element = std.meta.stringToEnum(mass.Element, title) orelse {
            if (std.mem.eql(u8, title, "e")) continue; // the electron: no composition uses it
            std.debug.print("element {s}: not in mass.Element\n", .{title});
            return error.InvalidRecord;
        };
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
        var atoms: std.ArrayList(mass.Atoms) = .empty;
        var element_tags = Tags.init(body[deltas.at..delta_end], "<umod:element ");
        var sum: i128 = 0;
        while (element_tags.next()) |element_tag| {
            const symbol = try attribute(arena, element_tag, "symbol");
            const element = std.meta.stringToEnum(mass.Element, symbol) orelse return fail(accession, symbol);
            const count = try std.fmt.parseInt(i32, try attribute(arena, element_tag, "number"), 10);
            if (count == 0) continue;
            try atoms.append(arena, .{ .element = element, .count = count });
            const element_mass = unimod_masses.get(element) orelse return fail(accession, "element without a mass");
            sum += @as(i128, count) * try scaled(element_mass);
        }
        const tabulated = try attribute(arena, delta_tag, "mono_mass");
        const decimals = if (std.mem.indexOfScalar(u8, tabulated, '.')) |dot| tabulated.len - dot - 1 else 0;
        const half_unit = @divExact(std.math.pow(i128, 10, SCALE_DIGITS - decimals), 2);
        if (@abs(sum - try scaled(tabulated)) > half_unit) return fail(accession, "composition does not give the tabulated mass");
        var sites: std.ArrayList(Site) = .empty;
        var specificities = Tags.init(body, "<umod:specificity ");
        while (specificities.next()) |specificity| {
            const site_text = try attribute(arena, specificity, "site");
            const position_text = try attribute(arena, specificity, "position");
            const position = for (POSITIONS, 0..) |known, index| {
                if (std.mem.eql(u8, known, position_text)) break index;
            } else return fail(accession, position_text);
            const entry: Site = if (std.mem.eql(u8, site_text, "N-term"))
                .{ .residue = null, .position = N_TERM_POSITIONS[position] orelse return fail(accession, "N-term at a C-terminal position") }
            else if (std.mem.eql(u8, site_text, "C-term"))
                .{ .residue = null, .position = C_TERM_POSITIONS[position] orelse return fail(accession, "C-term at an N-terminal position") }
            else if (site_text.len == 1 and std.ascii.isUpper(site_text[0]))
                .{ .residue = site_text[0], .position = RESIDUE_POSITIONS[position] }
            else
                return fail(accession, site_text);
            for (sites.items) |seen| {
                if (seen.residue == entry.residue and std.mem.eql(u8, seen.position, entry.position)) break;
            } else try sites.append(arena, entry);
        }
        try records.append(arena, .{ .accession = accession, .name = name, .tabulated = tabulated, .atoms = atoms.items, .sites = sites.items });
    }
    std.mem.sort(Record, records.items, {}, Record.lessThan);
    for (records.items[1..], records.items[0 .. records.items.len - 1]) |record, previous| {
        if (record.accession == previous.accession) return fail(record.accession, "repeated accession");
    }
    for (records.items, 0..) |record, index| {
        for (records.items[index + 1 ..]) |other| {
            if (std.ascii.eqlIgnoreCase(record.name, other.name)) return fail(other.accession, "name equal to another's ignoring case");
        }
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
        \\const mass = @import("../mass.zig");
        \\
        \\const catalog = @import("catalog.zig");
        \\
        \\pub const snapshot = "{s}";
        \\
        \\/// Accession, name, tabulated monoisotopic mass in daltons, composition, and sites.
        \\pub const Record = struct {{ u16, []const u8, []const u8, []const mass.Atoms, []const catalog.Site }};
        \\
        \\pub const records = [_]Record{{
        \\
    , .{ args[2], records.items.len, digest, args[2] });
    for (records.items) |record| {
        try out.print("    .{{ {d}, \"{f}\", \"{s}\", &.{{", .{ record.accession, std.zig.fmtString(record.name), record.tabulated });
        const spaced = record.atoms.len > 1;
        if (spaced) try out.writeAll(" ");
        for (record.atoms, 0..) |atom, index| {
            if (index > 0) try out.writeAll(", ");
            try out.print(".{{ .element = {f}, .count = {d} }}", .{ enumLiteral(atom.element), atom.count });
        }
        try out.writeAll(if (spaced) " }, &.{" else "}, &.{");
        const sites_spaced = record.sites.len > 1;
        if (sites_spaced) try out.writeAll(" ");
        for (record.sites, 0..) |site, index| {
            if (index > 0) try out.writeAll(", ");
            if (site.residue) |residue| {
                try out.print(".{{ .residue = '{c}', .position = .{s} }}", .{ residue, site.position });
            } else {
                try out.print(".{{ .position = .{s} }}", .{site.position});
            }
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

fn scaled(text: []const u8) !i128 {
    var rest = text;
    const negative = rest.len > 0 and rest[0] == '-';
    if (negative) rest = rest[1..];
    const dot = std.mem.indexOfScalar(u8, rest, '.');
    const whole = if (dot) |at| rest[0..at] else rest;
    const fraction = if (dot) |at| rest[at + 1 ..] else "";
    if (whole.len == 0 or fraction.len > SCALE_DIGITS) return error.InvalidNumber;
    var value: i128 = try std.fmt.parseInt(i128, whole, 10);
    var digits: usize = 0;
    for (fraction) |byte| {
        if (!std.ascii.isDigit(byte)) return error.InvalidNumber;
        value = value * 10 + (byte - '0');
        digits += 1;
    }
    while (digits < SCALE_DIGITS) : (digits += 1) value *= 10;
    return if (negative) -value else value;
}
