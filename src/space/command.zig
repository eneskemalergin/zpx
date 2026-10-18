//! Parses `zpx space` arguments, reads its inputs, and writes the search space, its counts, or its
//! plan.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const definition = @import("definition");
const digest = @import("digest");
const mass = @import("mass");
const mods = @import("mods");
const rules = @import("rules");
const space = @import("space");

const HELP_TEXT =
    "Usage: zpx space INPUT RULE [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]\n" ++
    "                 [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites] [--ambiguity skip|reject]\n" ++
    "                 [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
    "                 [--decoys enzyme-reverse|none] [--identity il|exact] [--format tsv|count|plan]\n" ++
    "       zpx space INPUT --definition PATH [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
    "                 [--decoys enzyme-reverse|none] [--identity il|exact] [--format tsv|count|plan]\n" ++
    "\n" ++
    "Writes the search space of one set definition: every distinct target peptidoform with its exact mass, how many proteins hold it and the first of them, and its decoy.\n" ++
    "RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES; RULE and the digestion and modification options are those of zpx digest (see zpx digest --help).\n" ++
    "--mass bounds each peptidoform's mass, its modifications included.\n" ++
    "INPUT holds the targets; --contaminants and --entrapment add target-side inputs, and --decoy-input a database that already holds decoys (it needs --decoys none). Each may repeat. One input may be - for standard input.\n" ++
    "Defaults: --decoys enzyme-reverse --identity il --format tsv\n" ++
    "\n" ++
    "--decoys enzyme-reverse gives each distinct target peptidoform one decoy: its residues reversed with the cleavage-side residue kept in place (the C-terminal one for rules that cut after a residue, the N-terminal one for rules that cut before), modifications moving with their residues and terminal group modifications staying. It needs a rule with one cleavage side. --decoys none makes no decoys.\n" ++
    "A decoy whose residues equal a target's is kept and flagged as a collision; modifications are not compared. --identity il reads I as L in that comparison, exact compares the residues as written; entries stay distinct by their residues as written either way.\n" ++
    "Peptides containing B, J, X, or Z have no mass and are left out and counted as skipped; under --ambiguity reject, the records holding them are left out whole and counted as rejected. A peptide longer than 65,534 residues fails the build; bound --length to avoid one.\n" ++
    "Memory holds the input proteins (one byte per residue, their identifiers, and 16 bytes per record) and a working set of fixed size; a larger space is built in more slices of peptide mass, with the same output.\n" ++
    "\n" ++
    "Entries are ordered by peptide mass (residues, fixed modifications on residues anywhere, and water), then targets before decoys, then residues, then modifications by position.\n" ++
    "--format tsv writes one row per entry: entry, role, peptidoform (ProForma 2.1), mass, pair (a target's decoy or a decoy's target), collision (decoys), records and occurrences holding it, sources (the input roles), and the first occurrence: input, record, identifier, start, end. A decoy carries its target's occurrences.\n" ++
    "--format count writes the exact counts after the build: records, residues, spans (peptide occurrences), skipped, forms (peptidoform occurrences), slices, largest (span occurrences in the largest slice), rejected under --ambiguity reject, targets, decoys, collisions.\n" ++
    "--format plan writes the counts known before the build, from one counting pass that builds nothing: records, residues, spans, skipped, forms, slices, largest, and rejected under --ambiguity reject.\n" ++
    "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

const Format = enum { tsv, count, plan };

/// The peptide mass that did not fit one slice, for the diagnostic.
var overfull_text: [160]u8 = undefined;

/// Runs one `zpx space` request. Resets `diagnostic` and fills it on failure.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !void {
    if (diagnostic) |detail| detail.* = .{};
    if (try args.help(writer, HELP_TEXT)) return;

    var request = try Request.parse(allocator, args);
    defer request.deinit(allocator);
    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var plan: mods.Plan = .{};
    var rest = cli.Args.init(request.rest.items);
    const parsed = command.parseSetOptions(allocator, io, &rest, &owned_rule, &owned_definition, &plan, diagnostic) catch |err| {
        // Name the argument from the arguments the set parser read, not this command's.
        if (diagnostic) |detail| {
            if (detail.value == null and cli.namesArgument(err)) detail.value = rest.last;
        }
        return err;
    };

    request.inputs.finish(parsed.input);
    if (request.inputs.standardInputs() > 1) return error.RepeatedStandardInput;

    var built = try space.Space.init(allocator, .{
        .set = parsed.options.set,
        .modifications = parsed.options.modifications,
        .decoys = request.decoys,
        .identity = request.identity,
    });
    defer built.deinit();
    for (request.inputs.items()) |input| {
        var reader = try command.openInput(allocator, io, input.path, diagnostic);
        defer reader.deinit();
        built.add(&reader, input.role) catch |err| {
            command.recordInputFailure(&reader, input.path, err, diagnostic);
            return err;
        };
    }

    if (request.format == .plan) {
        const counts = built.plan() catch |err| return describe(&built, &request.inputs, err, diagnostic);
        return writeCounts(writer, counts, parsed.options.set, false);
    }
    var entries = built.iterator() catch |err| return describe(&built, &request.inputs, err, diagnostic);
    defer entries.deinit();
    if (request.format == .count) {
        try entries.finish();
        return writeCounts(writer, built.counts, parsed.options.set, true);
    }
    try built.writeTable(&entries, writer);
}

/// Names the crowded peptide mass, or the record the build stopped in, in the diagnostic, then
/// returns `err`.
fn describe(built: *const space.Space, inputs: *const command.Inputs, err: anyerror, diagnostic: ?*command.Diagnostic) anyerror {
    if (built.stopped) |index| if (diagnostic) |detail| {
        const stored = built.record(index);
        detail.source = inputs.items()[stored.input].path;
        detail.record = stored.ordinal;
    };
    if (err == error.PeptideMassTooCrowded) if (diagnostic) |detail| {
        var text = std.Io.Writer.fixed(&overfull_text);
        text.writeAll("peptide mass ") catch {};
        mass.formatDaltons(built.overfull.min, &text) catch {};
        text.print(" Da occurs {d} times; a slice holds {d}", .{ built.overfull.spans, space.slice_capacity }) catch {};
        detail.rule.message = text.buffered();
    };
    return err;
}

/// The options only `zpx space` takes; every other argument goes to the shared set-definition parser.
const Request = struct {
    rest: std.ArrayList([]const u8) = .empty,
    inputs: command.Inputs = .{},
    decoys: space.Decoys = .@"enzyme-reverse",
    identity: space.Identity = .il,
    format: Format = .tsv,

    fn parse(allocator: std.mem.Allocator, args: *cli.Args) !Request {
        var request: Request = .{};
        errdefer request.deinit(allocator);
        var decoys_seen = false;
        var identity_seen = false;
        var format_seen = false;
        while (args.next()) |arg| {
            if (try request.inputs.take(arg, args)) continue;
            if (std.mem.eql(u8, arg, "--decoys")) {
                if (decoys_seen) return error.RepeatedOption;
                decoys_seen = true;
                request.decoys = std.meta.stringToEnum(space.Decoys, try args.requireValue()) orelse return error.InvalidMethod;
            } else if (std.mem.eql(u8, arg, "--identity")) {
                if (identity_seen) return error.RepeatedOption;
                identity_seen = true;
                request.identity = std.meta.stringToEnum(space.Identity, try args.requireValue()) orelse return error.InvalidIdentity;
            } else if (std.mem.eql(u8, arg, "--format")) {
                if (format_seen) return error.RepeatedOption;
                format_seen = true;
                request.format = std.meta.stringToEnum(Format, try args.requireValue()) orelse return error.InvalidFormat;
            } else {
                try request.rest.append(allocator, arg);
            }
        }
        return request;
    }

    fn deinit(self: *Request, allocator: std.mem.Allocator) void {
        self.rest.deinit(allocator);
    }
};

fn writeCounts(writer: *std.Io.Writer, counts: space.Counts, set: digest.SpanSet, built: bool) !void {
    try writer.print("records={d}\tresidues={d}\tspans={d}\tskipped={d}\tforms={d}\tslices={d}\tlargest={d}", .{
        counts.records, counts.residues, counts.spans, counts.skipped, counts.forms, counts.slices, counts.largest,
    });
    if (set.ambiguity == .reject) try writer.print("\trejected={d}", .{counts.rejected});
    if (built) try writer.print("\ttargets={d}\tdecoys={d}\tcollisions={d}", .{ counts.targets, counts.decoys, counts.collisions });
    try writer.writeByte('\n');
}
