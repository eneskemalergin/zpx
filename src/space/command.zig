//! Parses `zpx space` arguments, reads its inputs, and writes the search space, its counts, or its
//! plan.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const definition = @import("definition");
const digest = @import("digest");
const identity = @import("identity");
const inputs = @import("inputs");
const mass = @import("mass");
const mods = @import("mods");
const output = @import("output");
const rules = @import("rules");
const space = @import("space");
const spill = @import("spill");

/// Runs one `zpx space` request. Resets `diagnostic` and fills it on failure.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    scratch_parent: []const u8,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !void {
    if (diagnostic) |detail| detail.* = .{};
    if (try args.help(writer, HELP_TEXT)) return;

    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var plan: mods.Plan = .{};
    var request: Request = .{};
    var set = command.SetOptions{ .plan = &plan };
    while (args.next()) |arg| {
        if (!try request.take(arg, args)) try set.take(arg, args, diagnostic);
    }
    const parsed = try set.finish(allocator, io, &owned_rule, &owned_definition, .set, diagnostic);

    if (request.targets == 0) return error.MissingInput;
    if (request.inputs.standardInputs() > 1) return error.RepeatedStandardInput;

    var settings = space.Settings{ .set = parsed.options.set, .modifications = parsed.options.modifications };
    if (request.decoys) |decoys| settings.decoys = decoys;
    if (request.identity) |policy| settings.identity = policy;
    var scratch = spill.Scratch.init(allocator, io, command.scratchPlace(scratch_parent, request.in_memory));
    defer scratch.deinit();
    var built = try space.Space.init(allocator, settings, &scratch);
    defer built.deinit();
    for (request.inputs.items(), 0..) |input, index| {
        var opened = try command.openInput(allocator, io, input.path, @intCast(index), diagnostic);
        defer opened.deinit();
        built.add(&opened.reader, input.role) catch |err| {
            if (err == error.ScratchFailed) command.describeScratch(&scratch, diagnostic) else command.recordInputFailure(&opened, input.path, err, diagnostic);
            return err;
        };
    }

    const format = request.format orelse .tsv;
    if (format == .plan) {
        const counts = built.plan() catch |err| return describe(&built, &scratch, &request.inputs, err, diagnostic);
        return writeCounts(writer, counts, parsed.options.set, false);
    }
    var entries = built.iterator() catch |err| return describe(&built, &scratch, &request.inputs, err, diagnostic);
    defer entries.deinit();
    if (format == .count) {
        entries.finish() catch |err| return describe(&built, &scratch, &request.inputs, err, diagnostic);
        return writeCounts(writer, built.counts, parsed.options.set, true);
    }
    writeTable(&entries, writer) catch |err| return describe(&built, &scratch, &request.inputs, err, diagnostic);
}

const HELP_TEXT =
    "Usage: zpx space INPUT... RULE [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]\n" ++
    "                 [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites] [--ambiguity skip|reject]\n" ++
    "                 [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
    "                 [--decoys enzyme-reverse|none] [--identity il|exact] [--format tsv|count|plan] [--in-memory]\n" ++
    "       zpx space INPUT --definition PATH [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
    "                 [--decoys enzyme-reverse|none] [--identity il|exact] [--format tsv|count|plan] [--in-memory]\n" ++
    "\n" ++
    "Writes the search space of one set definition: every distinct target peptidoform with its exact mass, how many proteins hold it and the first of them, and its decoy.\n" ++
    "RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES; RULE and the digestion and modification options are those of zpx digest (see zpx digest --help).\n" ++
    "--mass bounds each peptidoform's mass, its modifications included.\n" ++
    "Each INPUT is a target input, read in the order given; --contaminants and --entrapment add target-side inputs, and --decoy-input a database that already holds decoys (it needs --decoys none). Each may repeat. One input may be - for standard input.\n" ++
    "Defaults: --decoys enzyme-reverse --identity il --format tsv\n" ++
    "\n" ++
    "--decoys enzyme-reverse gives each distinct target peptidoform one decoy: its residues reversed with the cleavage-side residue kept in place (the C-terminal one for rules that cut after a residue, the N-terminal one for rules that cut before), modifications moving with their residues and terminal group modifications staying. It needs a rule with one cleavage side. --decoys none makes no decoys.\n" ++
    "A decoy whose residues equal a target's is kept and flagged as a collision; modifications are not compared. --identity il reads I as L in that comparison, exact compares the residues as written; entries stay distinct by their residues as written either way.\n" ++
    "Peptides containing B, J, X, or Z have no mass and are left out and counted as skipped; under --ambiguity reject, the records holding them are left out whole and counted as rejected. A peptide longer than 65,534 residues fails the build; bound --length to avoid one.\n" ++
    "The proteins and their identifiers are spooled to scratch disk, about 1.1 bytes per residue, and the space is built in slices of peptide mass in about 40 MB of memory whatever the input, more only for a peptide mass that occurs more often than a slice's 16 MiB hold, which takes a slice of its own: Swiss-Prot's single residue K at default lengths, 1.5 million times, about 90 MB. A peptide mass occurring more than 1,572,864 times fails the build. One pass over the proteins serves up to 256 slices: it keeps the first in memory and writes each span occurrence of the others to scratch, 20 bytes and its residues, and each slice is read back in turn; with trypsin, 2 missed cleavages, and lengths 7 to 50, about 8 bytes per residue in all full tryptic and 150 semi-specific, at most 4 GiB per pass. Scratch goes into a directory under $TMPDIR, else /var/tmp, removed at exit; a killed job leaves it behind. The output is the same whatever the slices and passes. One pass over the proteins serves up to 256 slices: it keeps the first in memory and writes each span occurrence of the others to scratch, 20 bytes and its residues, and each slice is read back in turn; with trypsin, 2 missed cleavages, and lengths 7 to 50, about 8 bytes per residue in all full tryptic and 150 semi-specific, at most 4 GiB per pass. Scratch goes into a directory under $TMPDIR, else /var/tmp, removed at exit; a killed job leaves it behind. The output is the same whatever the slices and passes.\n" ++
    "--in-memory holds the proteins in memory instead (one byte per residue, their identifiers, and 16 bytes per record) and reads them again for each slice, writing nothing to disk; use it only where the scratch disk is slow or small.\n" ++
    "\n" ++
    "Entries are ordered by peptide mass (residues, fixed modifications on residues anywhere, and water), then targets before decoys, then residues, then modifications by position.\n" ++
    "--format tsv writes one row per entry: entry, role, peptidoform (ProForma 2.1), mass, pair (a target's decoy or a decoy's target), collision (decoys), records and occurrences holding it, sources (the input roles), and the first occurrence: input, record, identifier, start, end. A decoy carries its target's occurrences.\n" ++
    "--format count writes the exact counts after the build: records, residues, occurrences (spans with a form in the mass bounds), skipped, peptidoforms (their forms in the bounds, before deduplication), rejected under --ambiguity reject, targets, decoys, collisions.\n" ++
    "--format plan writes the counts known before the build, from one counting pass that builds nothing: records, residues, occurrences, skipped, peptidoforms, and rejected under --ambiguity reject.\n" ++
    "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

const Format = enum { tsv, count, plan };

/// The peptide mass that did not fit one slice, for the diagnostic.
var overfull_text: [160]u8 = undefined;

/// Names the scratch directory that failed, the crowded peptide mass, or the record the build
/// stopped in, in the diagnostic, then returns `err`.
fn describe(built: *space.Space, scratch: *const spill.Scratch, job_inputs: *const inputs.Inputs, err: anyerror, diagnostic: ?*command.Diagnostic) anyerror {
    if (err == error.ScratchFailed) {
        command.describeScratch(scratch, diagnostic);
        return err;
    }
    if (built.stopped) |index| if (diagnostic) |detail| {
        const stored = built.record(index) catch return err;
        detail.source = job_inputs.items()[stored.input].path;
        detail.record = stored.ordinal;
    };
    if (err == error.PeptideMassTooCrowded) if (diagnostic) |detail| {
        var text = std.Io.Writer.fixed(&overfull_text);
        text.writeAll("peptide mass ") catch {};
        mass.formatDaltons(built.overfull.mass, &text) catch {};
        text.print(" Da occurs {d} times; a slice holds {d}", .{ built.overfull.spans, built.overfull.capacity }) catch {};
        detail.rule.message = text.buffered();
    };
    return err;
}

/// The options only `zpx space` takes; every other argument goes to the shared set options.
const Request = struct {
    inputs: inputs.Inputs = .{},
    decoys: ?space.Decoys = null,
    identity: ?identity.Policy = null,
    format: ?Format = null,
    targets: usize = 0,
    in_memory: bool = false,

    /// Takes `arg` and its value when `arg` is one of these options; false when it is not.
    fn take(self: *Request, arg: []const u8, args: *cli.Args) !bool {
        if (try command.takeRoleInput(&self.inputs, arg, args)) return true;
        if (std.mem.eql(u8, arg, "--decoys")) {
            if (self.decoys != null) return error.RepeatedOption;
            self.decoys = std.meta.stringToEnum(space.Decoys, try args.requireValue()) orelse return error.InvalidMethod;
        } else if (std.mem.eql(u8, arg, "--identity")) {
            if (self.identity != null) return error.RepeatedOption;
            self.identity = std.meta.stringToEnum(identity.Policy, try args.requireValue()) orelse return error.InvalidIdentity;
        } else if (std.mem.eql(u8, arg, "--format")) {
            if (self.format != null) return error.RepeatedOption;
            self.format = std.meta.stringToEnum(Format, try args.requireValue()) orelse return error.InvalidFormat;
        } else if (std.mem.eql(u8, arg, "--in-memory")) {
            if (self.in_memory) return error.RepeatedOption;
            self.in_memory = true;
        } else if (arg.len == 0 or arg[0] != '-' or std.mem.eql(u8, arg, "-")) {
            // Every positional input is a target.
            try self.inputs.add(.{ .path = arg, .role = .target });
            self.targets += 1;
        } else return false;
        return true;
    }
};

fn writeCounts(writer: *std.Io.Writer, counts: space.Counts, set: digest.SpanSet, built: bool) !void {
    try writer.print("records={d}\tresidues={d}\toccurrences={d}\tskipped={d}\tpeptidoforms={d}", .{
        counts.records, counts.residues, counts.occurrences, counts.skipped, counts.peptidoforms,
    });
    if (set.ambiguity == .reject) try writer.print("\trejected={d}", .{counts.rejected});
    if (built) try writer.print("\ttargets={d}\tdecoys={d}\tcollisions={d}", .{ counts.targets, counts.decoys, counts.collisions });
    try writer.writeByte('\n');
}

/// The header of `writeTable`.
const TABLE_HEADER = "entry\trole\tpeptidoform\tmass\tpair\tcollision\trecords\toccurrences\tsources\tinput\trecord\tidentifier\tstart\tend\n";

/// Writes `value` in decimal straight into the writer's buffer.
fn writeDecimal(writer: *std.Io.Writer, value: usize) std.Io.Writer.Error!void {
    const digits = output.decimalLength(value);
    output.writeDecimal(try writer.writableSlice(digits), value);
}

/// Writes the entries `entries` hands out as the `zpx space` table: one row per entry, its
/// id, role, peptidoform, mass, pair, collision flag, records, occurrences, source roles, and
/// representative occurrence (input, record, identifier, start, end). The header waits for the
/// first entry, so a build failing early writes nothing; an empty space writes the header
/// alone. On failure the writer may hold part of the table, which the caller discards.
fn writeTable(entries: *space.Iterator, writer: *std.Io.Writer) !void {
    const built = entries.space;
    var wrote_header = false;
    var spread: space.Spread = undefined;
    var last: ?space.Occurrences = null;
    // Each row's fields, written straight into the output buffer.
    while (try entries.next()) |entry| {
        if (!wrote_header) {
            try writer.writeAll(TABLE_HEADER);
            wrote_header = true;
        }
        try writeDecimal(writer, entry.id);
        try writer.writeAll(if (entry.role == .target) "\ttarget\t" else "\tdecoy\t");
        try built.writePeptidoform(entry, writer);
        try writer.writeByte('\t');
        try mass.formatDaltons(entry.mass, writer);
        try writer.writeByte('\t');
        if (entry.pair) |pair| try writeDecimal(writer, pair);
        try writer.writeAll(if (entry.role == .target) "\t" else if (entry.collision) "\t1" else "\t0");

        // A decoy shares its target's occurrences: the spread is reused, not walked again.
        const occurrences = entry.occurrences;
        if (last == null or !last.?.same(occurrences)) {
            spread = occurrences.spread();
            last = occurrences;
        }
        try writer.writeByte('\t');
        try writeDecimal(writer, spread.records);
        try writer.writeByte('\t');
        try writeDecimal(writer, occurrences.len());
        try writer.writeByte('\t');
        var first_source = true;
        for (std.enums.values(inputs.Role)) |role| {
            if (!spread.sources.contains(role)) continue;
            if (!first_source) try writer.writeByte(',');
            first_source = false;
            try writer.writeAll(@tagName(role));
        }
        const first = spread.first;
        const holder = spread.holder;
        try writer.writeByte('\t');
        try writeDecimal(writer, holder.input);
        try writer.writeByte('\t');
        try writeDecimal(writer, holder.ordinal);
        try writer.writeByte('\t');
        try writer.writeAll(holder.identifier);
        try writer.writeByte('\t');
        try writeDecimal(writer, first.start);
        try writer.writeByte('\t');
        try writeDecimal(writer, first.end);
        try writer.writeByte('\n');
    }
    // The header waits for the first entry so that a build failing early writes nothing.
    if (!wrote_header) try writer.writeAll(TABLE_HEADER);
}
