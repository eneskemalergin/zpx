//! Parses `zpx space` arguments, reads its inputs, and writes the search space, its counts, or its
//! plan.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const definition = @import("definition");
const identity = @import("identity");
const inputs = @import("inputs");
const mass = @import("mass");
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

    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var request: Request = .{};
    var set = command.SetOptions{};
    while (args.next()) |arg| {
        if (!try request.take(arg, args)) try set.take(arg, args, diagnostic);
    }
    const parsed_request = try set.finish(allocator, io, &owned_definition, .set, diagnostic);

    if (request.targets == 0) return error.MissingInput;
    if (request.inputs.standardInputs() > 1) return error.RepeatedStandardInput;

    // The space's decoys and identity policy, where the definition states none: the options,
    // else the space's defaults. The definition records what the space uses.
    const parsed = &owned_definition.?;
    // A definition file that states one leaves no room for the option, as it does for every
    // digestion option.
    if (parsed_request.from_file) {
        const stated = [_]struct { bool, []const u8 }{
            .{ request.decoys != null and parsed.decoys != null, "--decoys" },
            .{ request.identity != null and parsed.identity != null, "--identity" },
        };
        for (stated) |option| if (option[0]) {
            if (diagnostic) |detail| detail.value = option[1];
            return error.ConflictingDefinition;
        };
    }
    try parsed.fill(if (request.decoys) |method| .{ .method = method } else space.DEFAULT_DECOYS, request.identity orelse space.DEFAULT_IDENTITY);

    var scratch = spill.Scratch.init(allocator, io, command.scratchPlace(scratch_parent, request.in_memory));
    defer scratch.deinit();
    var built = try space.Space.init(allocator, parsed, &scratch);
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
        const planned = built.plan() catch |err| return describe(&built, &scratch, &request.inputs, err, diagnostic);
        return writeCounts(writer, planned, parsed);
    }
    var entries = built.iterator() catch |err| return describe(&built, &scratch, &request.inputs, err, diagnostic);
    defer entries.deinit();
    if (format == .count) {
        const totals = entries.finish() catch |err| return describe(&built, &scratch, &request.inputs, err, diagnostic);
        return writeCounts(writer, totals, parsed);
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
    "With --definition, --decoys and --identity set what the file leaves unstated; for a setting its decoys or identity field states, the option is refused.\n" ++
    "\n" ++
    "--decoys enzyme-reverse gives each distinct target peptidoform one decoy: its residues reversed with the cleavage-side residue kept in place (the C-terminal one for rules that cut after a residue, the N-terminal one for rules that cut before), modifications moving with their residues and terminal group modifications staying. It needs a rule with one cleavage side. --decoys none makes no decoys.\n" ++
    "A decoy whose residues equal a target's is kept and flagged as a collision; modifications are not compared. --identity il reads I as L in that comparison, exact compares the residues as written; entries stay distinct by their residues as written either way.\n" ++
    "Peptides containing B, J, X, or Z have no mass and are left out and counted as skipped; under --ambiguity reject, the records holding them are left out whole and counted as rejected. A peptide longer than 65,534 residues fails the build; bound --length to avoid one.\n" ++
    "The proteins and their identifiers are spooled to scratch disk, about 1.1 bytes per residue, and the space is built in slices of peptide mass in about 40 MB of memory whatever the input, more only for a peptide mass that occurs more often than a slice's 16 MiB hold, which takes a slice of its own: Swiss-Prot's single residue K at default lengths, 1.5 million times, about 90 MB. A peptide mass occurring more than 1,572,864 times is sorted on scratch in a pass of its own, and one with more than 131,072 modified forms is built again on scratch one peptide at a time; either takes about 25 MB more while its entries are written. One pass over the proteins serves up to 128 slices: it keeps the first in memory and writes each span occurrence of the others to scratch, 20 bytes and its residues, and each slice is read back in turn; with trypsin, 2 missed cleavages, and lengths 7 to 50, about 8 bytes per residue in all full tryptic and 150 semi-specific, at most 2 GiB per pass. Scratch goes into a directory under $TMPDIR, else /var/tmp, removed at exit; a killed job leaves it behind. The output is the same whatever the slices and passes.\n" ++
    "--in-memory holds the proteins in memory instead (one byte per residue, their identifiers, and 16 bytes per record) and reads them again for each slice, writing nothing to disk; use it only where the scratch disk is slow or small.\n" ++
    "\n" ++
    "Entries are ordered by peptide mass (residues, fixed modifications on residues anywhere, and water), then targets before decoys, then residues, then modifications by position.\n" ++
    "--format tsv writes one line, # and the whole set definition as a zpx.definition.v3 document with the decoys and the identity policy used, then the column header and one row per entry: entry, role, peptidoform (ProForma 2.1), mass, pair (a target's decoy or a decoy's target), collision (decoys), records and occurrences holding it, sources (the input roles), and the first occurrence: input, record, identifier, start, end. A decoy carries its target's occurrences.\n" ++
    "--format count writes the exact counts after the build: records, residues, occurrences (spans with a form in the mass bounds), skipped, peptidoforms (their forms in the bounds, before deduplication), rejected under --ambiguity reject, targets, decoys, collisions.\n" ++
    "--format plan writes the counts known before the build, from one counting pass that builds nothing: records, residues, occurrences, skipped, peptidoforms, and rejected under --ambiguity reject.\n" ++
    "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

const Format = enum { tsv, count, plan };

/// Names the scratch directory that failed, or the record the build stopped in, in the
/// diagnostic, then returns `err`.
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
    return err;
}

/// The options only `zpx space` takes; every other argument goes to the shared set options.
const Request = struct {
    inputs: inputs.Inputs = .{},
    decoys: ?definition.Decoys.Method = null,
    identity: ?identity.Policy = null,
    format: ?Format = null,
    targets: usize = 0,
    in_memory: bool = false,

    /// Takes `arg` and its value when `arg` is one of these options; false when it is not.
    fn take(self: *Request, arg: []const u8, args: *cli.Args) !bool {
        if (try command.takeRoleInput(&self.inputs, arg, args)) return true;
        if (std.mem.eql(u8, arg, "--decoys")) {
            if (self.decoys != null) return error.RepeatedOption;
            self.decoys = std.meta.stringToEnum(definition.Decoys.Method, try args.requireValue()) orelse return error.InvalidMethod;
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

/// Writes a plan's counts as one line, or a build's, which adds its targets, decoys, and collisions.
fn writeCounts(writer: *std.Io.Writer, counts: anytype, set: *const definition.Definition) !void {
    try writer.print("records={d}\tresidues={d}\toccurrences={d}\tskipped={d}\tpeptidoforms={d}", .{
        counts.records, counts.residues, counts.occurrences, counts.skipped, counts.peptidoforms,
    });
    if (set.ambiguity == .reject) try writer.print("\trejected={d}", .{counts.rejected});
    if (@TypeOf(counts) == space.Built) try writer.print("\ttargets={d}\tdecoys={d}\tcollisions={d}", .{ counts.targets, counts.decoys, counts.collisions });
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
    while (try entries.next()) |entry| {
        if (!wrote_header) {
            try writeTableHead(built, writer);
            wrote_header = true;
        }
        // A decoy shares its target's occurrences: the spread is reused, not walked again.
        const occurrences = entry.occurrences;
        if (last == null or !last.?.same(occurrences)) {
            spread = occurrences.spread();
            last = occurrences;
        }
        // A row whose bound fits the buffer is written there in one piece.
        const bound = ROW_FIELDS_BYTES + built.peptidoformBound(entry) + spread.holder.identifier.len;
        if (bound <= writer.buffer.len) {
            writer.advance(renderRow(built, entry, spread, try writer.writableSliceGreedy(bound)));
        } else {
            try writeRow(built, entry, spread, writer);
        }
    }
    // The header waits for the first entry so that a build failing early writes nothing.
    if (!wrote_header) try writeTableHead(built, writer);
}

/// Writes the line recording the space's set definition, then the column header.
fn writeTableHead(built: *const space.Space, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try definition.writeLine(built.definition, writer);
    try writer.writeAll(TABLE_HEADER);
}

/// The most bytes of a row besides its peptidoform and identifier: nine numbers of at most
/// twenty digits, the mass, the role, the collision flag, the source roles, and the separators.
const ROW_FIELDS_BYTES = 9 * output.MAX_DECIMAL_DIGITS + mass.MAX_DALTONS_TEXT + "\tdecoy\t".len + "\t1".len + "target,contaminant,entrapment,decoy".len + 16;

/// Writes one row of the table at the start of `out`, which holds at least its bound, and
/// returns its length.
fn renderRow(built: *const space.Space, entry: space.Entry, spread: space.Spread, out: []u8) usize {
    var at = putDecimal(out, 0, entry.id);
    at = put(out, at, if (entry.role == .target) "\ttarget\t" else "\tdecoy\t");
    at += built.renderPeptidoform(entry, out[at..]);
    out[at] = '\t';
    at += 1;
    at += mass.renderDaltons(entry.mass, out[at..]);
    out[at] = '\t';
    at += 1;
    if (entry.pair) |pair| at = putDecimal(out, at, pair);
    at = put(out, at, if (entry.role == .target) "\t" else if (entry.collision) "\t1" else "\t0");
    out[at] = '\t';
    at = putDecimal(out, at + 1, spread.records);
    out[at] = '\t';
    at = putDecimal(out, at + 1, entry.occurrences.len());
    out[at] = '\t';
    at += 1;
    at = put(out, at, SOURCE_TEXT[spread.sources.bits.mask]);
    const holder = spread.holder;
    out[at] = '\t';
    at = putDecimal(out, at + 1, holder.input);
    out[at] = '\t';
    at = putDecimal(out, at + 1, holder.ordinal);
    out[at] = '\t';
    at = put(out, at + 1, holder.identifier);
    out[at] = '\t';
    at = putDecimal(out, at + 1, spread.first.start);
    out[at] = '\t';
    at = putDecimal(out, at + 1, spread.first.end);
    out[at] = '\n';
    return at + 1;
}

/// The source roles field of each set of roles, by the set's bits: the roles' names in their
/// order, joined by commas.
const SOURCE_TEXT = blk: {
    const roles = std.enums.values(inputs.Role);
    var texts: [1 << roles.len][]const u8 = undefined;
    for (&texts, 0..) |*text, mask| {
        var joined: []const u8 = "";
        for (roles) |role| {
            var set: std.EnumSet(inputs.Role) = .{};
            set.bits.mask = mask;
            if (!set.contains(role)) continue;
            joined = if (joined.len == 0) @tagName(role) else joined ++ "," ++ @tagName(role);
        }
        text.* = joined;
    }
    break :blk texts;
};

/// Writes `bytes` into `out` at `at` and returns the end; a field is short, so it is copied in a
/// few moves rather than a library call.
inline fn put(out: []u8, at: usize, bytes: []const u8) usize {
    output.copyShort(out[at..][0..bytes.len], bytes);
    return at + bytes.len;
}

/// Writes `value` in decimal into `out` at `at` and returns the end.
inline fn putDecimal(out: []u8, at: usize, value: usize) usize {
    const len = output.decimalLength(value);
    output.writeDecimal(out[at..][0..len], value);
    return at + len;
}

/// Writes one row of the table a field at a time, for a writer whose buffer is shorter than the
/// row's bound.
fn writeRow(built: *const space.Space, entry: space.Entry, spread: space.Spread, writer: *std.Io.Writer) !void {
    try writeDecimal(writer, entry.id);
    try writer.writeAll(if (entry.role == .target) "\ttarget\t" else "\tdecoy\t");
    try built.writePeptidoform(entry, writer);
    try writer.writeByte('\t');
    try mass.formatDaltons(entry.mass, writer);
    try writer.writeByte('\t');
    if (entry.pair) |pair| try writeDecimal(writer, pair);
    try writer.writeAll(if (entry.role == .target) "\t" else if (entry.collision) "\t1" else "\t0");
    try writer.writeByte('\t');
    try writeDecimal(writer, spread.records);
    try writer.writeByte('\t');
    try writeDecimal(writer, entry.occurrences.len());
    try writer.writeByte('\t');
    try writer.writeAll(SOURCE_TEXT[spread.sources.bits.mask]);
    const holder = spread.holder;
    try writer.writeByte('\t');
    try writeDecimal(writer, holder.input);
    try writer.writeByte('\t');
    try writeDecimal(writer, holder.ordinal);
    try writer.writeByte('\t');
    try writer.writeAll(holder.identifier);
    try writer.writeByte('\t');
    try writeDecimal(writer, spread.first.start);
    try writer.writeByte('\t');
    try writeDecimal(writer, spread.first.end);
    try writer.writeByte('\n');
}

test "[property] - [space command]: a row renders the same into one slice as a field at a time" {
    const allocator = std.testing.allocator;
    const fasta = @import("fasta");
    const set = try definition.init(.{
        .rule = try rules.resolve("trypsin"),
        .missed = 2,
        .modifications = &.{ .{ .kind = .variable, .text = "[Oxidation]@M" }, .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" } },
        .max_variable = 2,
    }, null);
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var built = try space.Space.init(allocator, &set, &scratch);
    defer built.deinit();
    // Every input role, a peptide shared by two records, and a long identifier.
    const roles = [_]struct { inputs.Role, []const u8 }{
        .{ .target, ">sp|P00001|ALPHA_HUMAN\nMCPEPTIDEKAAMKLLCGRSTYK\n>beta\nAAMKLLCGRPEPTIDEK\n" },
        .{ .contaminant, ">contaminant_with_a_long_identifier_that_runs_on_and_on_and_on\nMKCLLAGEPK\n" },
        .{ .entrapment, ">trap\nPEPTIDEKMCMR\n" },
    };
    for (roles) |input| {
        var source = std.Io.Reader.fixed(input[1]);
        var reader = fasta.Reader.init(allocator, &source, 0, .strict);
        defer reader.deinit();
        try built.add(&reader, input[0]);
    }
    var entries = try built.iterator();
    defer entries.deinit();
    var rendered: std.ArrayList(u8) = .empty;
    defer rendered.deinit(allocator);
    var rows: usize = 0;
    while (try entries.next()) |entry| {
        const spread = entry.occurrences.spread();
        try rendered.resize(allocator, ROW_FIELDS_BYTES + built.peptidoformBound(entry) + spread.holder.identifier.len);
        const len = renderRow(&built, entry, spread, rendered.items);
        var fields: std.Io.Writer.Allocating = .init(allocator);
        defer fields.deinit();
        try writeRow(&built, entry, spread, &fields.writer);
        try std.testing.expectEqualStrings(fields.written(), rendered.items[0..len]);
        rows += 1;
    }
    try std.testing.expect(rows > 20);
}
