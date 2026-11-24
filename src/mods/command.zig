//! Parses `zpx mods` arguments into one of the job's three calls.

const std = @import("std");

const catalog = @import("catalog");
const cli = @import("cli");
const command = @import("command");
const job = @import("mods_job");
const mass = @import("mass");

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
    var target: mass.Delta = 0;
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
            combinations = if (std.mem.eql(u8, value, "1")) 1 else if (std.mem.eql(u8, value, "2")) 2 else {
                if (diagnostic) |detail| detail.value = value;
                return error.InvalidCombinations;
            };
        } else if (arg.len > 0 and arg[0] == '-') {
            return error.UnknownOption;
        } else {
            return error.UnexpectedArgument;
        }
    }
    const chosen = mode orelse return error.MissingMode;
    if (chosen != .mass and (tolerance != null or combinations != null)) return error.MassOptionsWithoutMass;
    switch (chosen) {
        .list => try job.writeTable(writer),
        .explain => job.writeExplanation(writer, explained) catch |err| {
            if (err != error.WriteFailed) if (diagnostic) |detail| {
                detail.value = explained;
            };
            return err;
        },
        .mass => try job.writeMatches(allocator, writer, target, tolerance orelse job.DEFAULT_TOLERANCE, (combinations orelse 1) == 2),
    }
}

const HELP_TEXT =
    "Usage: zpx mods --list\n" ++
    "       zpx mods --explain MOD\n" ++
    "       zpx mods --mass DELTA [--tolerance DA] [--combinations 1|2]\n" ++
    "\n" ++
    "The Unimod snapshot of " ++ catalog.SNAPSHOT ++ ", every record compiled in; deltas sum AME2020 element masses over each composition.\n" ++
    "--list writes TSV: accession, name, delta, unimod_delta (as Unimod tabulates it), formula (usable as Formula:), and unimod_sites (Unimod's specificities as ProForma positions, joined by commas so they read as a declaration's POSITIONS).\n" ++
    "--explain MOD explains a declaration ([Oxidation]@M^2) or a bare term (Oxidation, UNIMOD:35, Formula:C2H3NO, +15.994915), one key per line, in --list's formats: term, accession, name, delta, unimod_delta, formula, and unimod_sites, then for a declaration positions, cap, and within_unimod_sites (whether Unimod's sites cover every position).\n" ++
    "--mass DELTA writes TSV of every record whose delta is within --tolerance daltons of DELTA (default 0.01); --combinations 2 (default 1) adds every unordered pair of records whose summed delta is.\n" ++
    "Its columns are error (delta minus DELTA), delta, accessions, and names, a pair's joined by +; the closest come first.\n" ++
    "Masses are read and written as exact decimals with at most nine places.\n";
