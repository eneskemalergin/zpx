//! Parses `zpx mods` arguments and writes the compiled Unimod table, one modification's
//! explanation, or the records and pairs of records matching a mass shift.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const mass = @import("mass");
const mods = @import("mods");

const HELP_TEXT =
    "Usage: zpx mods --list\n" ++
    "       zpx mods --explain MOD\n" ++
    "       zpx mods --mass DELTA [--tolerance DA] [--combinations 1|2]\n" ++
    "\n" ++
    "The Unimod snapshot of " ++ mods.unimod_snapshot ++ ", every record compiled in; deltas sum AME2020 element masses over each composition.\n" ++
    "--list writes TSV: accession, name, delta, unimod_delta (as Unimod tabulates it), formula (usable as Formula:), and sites (Unimod's specificities as positions, ; between them).\n" ++
    "--explain MOD explains a declaration ([Oxidation]@M^2) or a bare term (Oxidation, UNIMOD:35, Formula:C2H3NO, +15.994915), one key per line: term, accession, name, delta, unimod_delta, formula, and unimod_sites, then for a declaration positions, cap, and within_unimod_sites (whether Unimod's sites cover every position).\n" ++
    "--mass DELTA writes TSV of every record whose delta is within --tolerance daltons of DELTA (default 0.01); --combinations 2 (default 1) adds every unordered pair of records whose summed delta is.\n" ++
    "Its columns are error (delta minus DELTA), delta, accessions, and names, a pair's joined by +; the closest come first.\n" ++
    "Masses are read and written as exact decimals with at most nine places.\n";

/// Runs one `zpx mods` request; it reads no files, so `io` goes unused.
pub fn run(
    allocator: std.mem.Allocator,
    _: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !void {
    if (diagnostic) |detail| detail.* = .{};
    const Mode = enum { list, explain, mass };
    var mode: ?Mode = null;
    var explained: []const u8 = "";
    var target: mods.Delta = 0;
    var tolerance: ?mass.Mass = null;
    var combinations: ?usize = null;
    if (try args.help(writer, HELP_TEXT)) return;
    while (args.next()) |arg| {
        if (std.mem.eql(u8, arg, "--list")) {
            if (mode != null) return error.ConflictingModes;
            mode = .list;
        } else if (std.mem.eql(u8, arg, "--explain")) {
            if (mode != null) return error.ConflictingModes;
            mode = .explain;
            explained = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--mass")) {
            if (mode != null) return error.ConflictingModes;
            mode = .mass;
            const value = try args.requireValue();
            target = mass.parseSignedDaltons(value) catch {
                if (diagnostic) |detail| detail.value = value;
                return error.InvalidDaltons;
            };
        } else if (std.mem.eql(u8, arg, "--tolerance")) {
            if (tolerance != null) return error.RepeatedOption;
            const value = try args.requireValue();
            tolerance = mass.parseDaltons(value) catch {
                if (diagnostic) |detail| detail.value = value;
                return error.InvalidDaltons;
            };
        } else if (std.mem.eql(u8, arg, "--combinations")) {
            if (combinations != null) return error.RepeatedOption;
            const value = try args.requireValue();
            combinations = if (std.mem.eql(u8, value, "1")) 1 else if (std.mem.eql(u8, value, "2")) 2 else return error.InvalidCombinations;
        } else if (arg.len > 0 and arg[0] == '-') {
            return error.UnknownOption;
        } else {
            return error.UnexpectedArgument;
        }
    }
    const chosen = mode orelse return error.MissingMode;
    if (chosen != .mass and (tolerance != null or combinations != null)) return error.MassOptionsWithoutMass;
    switch (chosen) {
        .list => try writeList(writer),
        .explain => try writeExplanation(explained, writer, diagnostic),
        .mass => try writeMatches(allocator, target, tolerance orelse 10_000_000, (combinations orelse 1) == 2, writer),
    }
}

fn writeList(writer: *std.Io.Writer) !void {
    try writer.writeAll("accession\tname\tdelta\tunimod_delta\tformula\tsites\n");
    for (0..mods.unimod_count) |index| {
        try writer.print("{d}\t{s}\t", .{ mods.unimodAccession(index), mods.unimodName(index) });
        try writeSigned(mods.unimodDelta(index), writer);
        try writer.print("\t{s}\t", .{mods.unimodTabulated(index)});
        try mods.writeUnimodFormula(index, writer);
        try writer.writeByte('\t');
        try writeSites(index, ";", writer);
        try writer.writeByte('\n');
    }
}

fn writeSites(index: usize, separator: []const u8, writer: *std.Io.Writer) !void {
    for (mods.unimodSites(index), 0..) |site, at| {
        if (at > 0) try writer.writeAll(separator);
        try mods.writeSite(site, writer);
    }
}

fn writeExplanation(text: []const u8, writer: *std.Io.Writer, diagnostic: ?*command.Diagnostic) !void {
    const is_declaration = text.len > 0 and text[0] == '[';
    const declaration = (if (is_declaration) mods.parseDeclaration(text) else mods.parseTerm(text)) catch |err| {
        if (diagnostic) |detail| detail.value = text;
        return err;
    };
    try writer.print("term: {s}\n", .{declaration.term});
    if (declaration.record) |record| {
        try writer.print("accession: UNIMOD:{d}\nname: {s}\n", .{ mods.unimodAccession(record), mods.unimodName(record) });
    }
    try writer.writeAll("delta: ");
    try writeSigned(declaration.delta, writer);
    try writer.writeByte('\n');
    if (declaration.record) |record| {
        try writer.print("unimod_delta: {s}\nformula: ", .{mods.unimodTabulated(record)});
        try mods.writeUnimodFormula(record, writer);
        try writer.writeAll("\nunimod_sites: ");
        try writeSites(record, ", ", writer);
        try writer.writeByte('\n');
    } else if (std.mem.startsWith(u8, declaration.term, "Formula:")) {
        try writer.print("formula: {s}\n", .{declaration.term["Formula:".len..]});
    }
    if (!is_declaration) return;
    // The declared positions, as written, and whether Unimod lists each.
    const at = std.mem.lastIndexOfScalar(u8, text, '@').?;
    const positions = if (std.mem.lastIndexOfScalar(u8, text, '^')) |caret| text[at + 1 .. caret] else text[at + 1 ..];
    try writer.print("positions: {s}\n", .{positions});
    if (declaration.cap != 0) try writer.print("cap: {d}\n", .{declaration.cap});
    if (declaration.record) |record| {
        var covered = true;
        for (declaration.targetSlice()) |target| covered = covered and mods.siteCovers(record, target);
        try writer.print("within_unimod_sites: {}\n", .{covered});
    }
}

fn writeMatches(allocator: std.mem.Allocator, target: mods.Delta, tolerance: mass.Mass, pairs: bool, writer: *std.Io.Writer) !void {
    var found = try mods.MassMatches.find(allocator, target, tolerance, pairs);
    defer found.deinit(allocator);
    try writer.writeAll("error\tdelta\taccessions\tnames\n");
    for (found.matches.items) |match| {
        try writeSigned(match.error_nda, writer);
        try writer.writeByte('\t');
        try writeSigned(match.error_nda + target, writer);
        try writer.print("\t{d}", .{mods.unimodAccession(match.first)});
        if (match.second) |second| try writer.print("+{d}", .{mods.unimodAccession(second)});
        try writer.print("\t{s}", .{mods.unimodName(match.first)});
        if (match.second) |second| try writer.print("+{s}", .{mods.unimodName(second)});
        try writer.writeByte('\n');
    }
}

/// Writes a signed number of daltons with nine decimals, `-` for negatives.
fn writeSigned(value: mods.Delta, writer: *std.Io.Writer) !void {
    if (value < 0) try writer.writeByte('-');
    try mass.formatDaltons(@abs(value), writer);
}

// --- Tests ---

test "[unit] - [mods command]: signed daltons keep nine decimals" {
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeSigned(-18_010_564_683, &writer);
    try writer.writeByte(' ');
    try writeSigned(0, &writer);
    try writer.writeByte(' ');
    try writeSigned(1, &writer);
    try std.testing.expectEqualStrings("-18.010564683 0.000000000 0.000000001", writer.buffered());
}
