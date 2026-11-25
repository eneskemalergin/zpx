//! The `zpx mods` job: the compiled Unimod table, one modification's explanation, and the
//! records and pairs of records matching a mass shift.

const std = @import("std");

const catalog = @import("../catalog/catalog.zig");
const mass = @import("../mass.zig");
const mods = @import("mods.zig");

/// The mass search's tolerance when the request names none: 0.01 Da.
pub const DEFAULT_TOLERANCE: mass.Mass = 10_000_000;

/// TSV of every record: accession, name, delta, Unimod's tabulated delta, formula, and sites.
pub fn writeTable(writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try writer.writeAll("accession\tname\tdelta\tunimod_delta\tformula\tunimod_sites\n");
    for (0..catalog.COUNT) |index| {
        const record: catalog.Record = @enumFromInt(index);
        try writer.print("{d}\t{s}\t", .{ record.accession(), record.name() });
        try mass.formatDelta(record.delta(), writer);
        try writer.print("\t{s}\t", .{record.tabulated()});
        try record.writeFormula(writer);
        try writer.writeByte('\t');
        try writeSites(record, writer);
        try writer.writeByte('\n');
    }
}

/// One key per line for a declaration (`[Oxidation]@M^2`, starting with `[`) or a bare term.
pub fn writeExplanation(writer: *std.Io.Writer, text: []const u8) (mods.DeclarationError || std.Io.Writer.Error)!void {
    const is_declaration = text.len > 0 and text[0] == '[';
    const declaration = try if (is_declaration) mods.parseDeclaration(text) else mods.parseTerm(text);
    try writer.print("term: {s}\n", .{declaration.term});
    if (declaration.record) |record| {
        try writer.print("accession: {d}\nname: {s}\n", .{ record.accession(), record.name() });
    }
    try writer.writeAll("delta: ");
    try mass.formatDelta(declaration.delta, writer);
    try writer.writeByte('\n');
    if (declaration.record) |record| {
        try writer.print("unimod_delta: {s}\nformula: ", .{record.tabulated()});
        try record.writeFormula(writer);
        try writer.writeAll("\nunimod_sites: ");
        try writeSites(record, writer);
        try writer.writeByte('\n');
    } else if (std.mem.startsWith(u8, declaration.term, "Formula:")) {
        try writer.print("formula: {s}\n", .{declaration.term["Formula:".len..]});
    }
    if (!is_declaration) return;
    try writer.print("positions: {s}\n", .{declaration.positions});
    if (declaration.cap != 0) try writer.print("cap: {d}\n", .{declaration.cap});
    if (declaration.withinUnimodSites()) |within| try writer.print("within_unimod_sites: {}\n", .{within});
}

/// TSV of every record, and with `pairs` every unordered pair of records, whose delta is within
/// `tolerance` of `target`, closest first.
pub fn writeMatches(allocator: std.mem.Allocator, writer: *std.Io.Writer, target: mass.Delta, tolerance: mass.Mass, pairs: bool) (std.mem.Allocator.Error || std.Io.Writer.Error)!void {
    var found = try catalog.MassMatches.find(allocator, target, tolerance, pairs);
    defer found.deinit(allocator);
    try writer.writeAll("error\tdelta\taccessions\tnames\n");
    for (found.matches.items) |match| {
        try mass.formatDelta(match.error_nda, writer);
        try writer.writeByte('\t');
        try mass.formatDelta(match.error_nda + target, writer);
        try writer.print("\t{d}", .{match.first.accession()});
        if (match.second) |second| try writer.print("+{d}", .{second.accession()});
        try writer.print("\t{s}", .{match.first.name()});
        if (match.second) |second| try writer.print("+{s}", .{second.name()});
        try writer.writeByte('\n');
    }
}

fn writeSites(record: catalog.Record, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    for (record.sites(), 0..) |site, at| {
        if (at > 0) try writer.writeByte(',');
        try catalog.writeSite(site, writer);
    }
}

test "[unit] - [mods job]: the default tolerance is 0.01 Da, inclusive" {
    try std.testing.expectEqual(try mass.parseDaltons("0.01"), DEFAULT_TOLERANCE);
    const oxidation = catalog.byName("Oxidation").?.delta();
    for ([_]mass.Delta{ 0, 1 }, [_]bool{ true, false }) |beyond, found| {
        var output: std.Io.Writer.Allocating = .init(std.testing.allocator);
        defer output.deinit();
        try writeMatches(std.testing.allocator, &output.writer, oxidation + DEFAULT_TOLERANCE + beyond, DEFAULT_TOLERANCE, false);
        try std.testing.expectEqual(found, std.mem.indexOf(u8, output.written(), "\t35\tOxidation\n") != null);
    }
}
