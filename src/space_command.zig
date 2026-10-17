//! Parses `zpx space` arguments, reads its inputs, and writes the search space, its counts, or its
//! plan.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const definition = @import("definition");
const mass = @import("mass");
const mods = @import("mods");
const rules = @import("rules");
const space = @import("space");

pub const HELP_TEXT =
    "Usage: zpx space INPUT RULE [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]\n" ++
    "                 [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites]\n" ++
    "                 [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
    "                 [--decoys enzyme-reverse|none] [--identity il|exact] [--format tsv|count|plan]\n" ++
    "       zpx space INPUT --definition PATH [inputs, --decoys, --identity, --format]\n" ++
    "\n" ++
    "Writes the search space of one set definition: every distinct target peptidoform, its decoy, their exact masses, and the proteins each occurs in.\n" ++
    "RULE and the digestion and modification options are those of zpx digest; see zpx digest --help.\n" ++
    "INPUT holds the targets; --contaminants and --entrapment add target-side inputs, and --decoy-input a database that already holds decoys (it needs --decoys none). Each may repeat. One input may be - for standard input.\n" ++
    "Defaults: --decoys enzyme-reverse --identity il --format tsv\n" ++
    "--decoys enzyme-reverse gives each distinct target peptidoform one decoy: its residues reversed with the cleavage-side residue kept in place (the C-terminal one for rules that cut after a residue, the N-terminal one for rules that cut before), modifications moving with their residues and terminal group modifications staying. It needs a rule with one cleavage side.\n" ++
    "A decoy whose residues equal a target's, I read as L under --identity il, is kept and flagged as a collision; modifications are not compared.\n" ++
    "Memory holds the inputs, one byte per residue, and a fixed working set; a larger space is built in more slices of peptide mass, with the same output.\n" ++
    "Peptides containing B, J, X, or Z have no mass and are left out and counted as skipped. A peptide longer than 65,534 residues fails the build; bound --length to avoid one.\n" ++
    "Entries are ordered by peptide mass (residues, fixed modifications on residues anywhere, and water), then targets before decoys, then residues, then modifications by position.\n" ++
    "--format tsv writes one row per entry: entry, role, peptidoform (ProForma 2.1), mass, pair (a target's decoy or a decoy's target), collision (decoys), records and occurrences holding it, sources (the input roles), and the first occurrence: input, record, identifier, start, end. A decoy carries its target's occurrences.\n" ++
    "--format count writes the exact counts after the build: records, residues, spans, skipped, forms (peptidoform occurrences), slices, largest (span occurrences in the largest slice), targets, decoys, collisions.\n" ++
    "--format plan writes the counts known before the build, from one counting pass that builds nothing.\n" ++
    "Record numbers and coordinates are zero-based; spans are [start, end) in normalized proteins.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

pub const Format = enum { tsv, count, plan };

const max_inputs = 64;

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
    if (args.peek()) |first| {
        if (std.mem.eql(u8, first, "--help")) {
            _ = args.next();
            try args.requireEnd();
            return writer.writeAll(HELP_TEXT);
        }
    }

    var request = try Request.parse(allocator, args);
    defer request.deinit(allocator);
    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var plan: mods.Plan = .{};
    var rest = cli.Args.init(request.rest.items);
    const options = try command.parseSetOptions(allocator, io, &rest, &owned_rule, &owned_definition, &plan, diagnostic);

    var inputs: [max_inputs]Input = undefined;
    inputs[0] = .{ .path = options.input, .role = .target };
    var input_count: usize = 1;
    for ([_]space.InputRole{ .contaminant, .entrapment, .decoy }) |role| {
        for (request.roles.items) |input| {
            if (input.role != role) continue;
            if (input_count == max_inputs) return error.TooManyInputs;
            inputs[input_count] = input;
            input_count += 1;
        }
    }
    var stdin_inputs: usize = 0;
    for (inputs[0..input_count]) |input| stdin_inputs += @intFromBool(std.mem.eql(u8, input.path, "-"));
    if (stdin_inputs > 1) return error.RepeatedStandardInput;

    var built = try space.Space.init(allocator, .{
        .profile = options.profile,
        .specificity = options.specificity,
        .missed = options.missed,
        .min_len = options.min_len,
        .max_len = options.max_len,
        .initiator_met = options.initiator_met,
        .mass = options.mass,
        .modifications = options.modifications,
        .decoys = request.decoys,
        .identity = request.identity,
    });
    defer built.deinit();
    for (inputs[0..input_count]) |input| {
        var reader = try command.openInput(allocator, io, input.path, diagnostic);
        defer reader.deinit();
        built.add(&reader, input.role) catch |err| {
            command.recordInputFailure(&reader, input.path, diagnostic);
            return err;
        };
    }

    if (request.format == .plan) {
        const counts = built.plan() catch |err| return crowded(&built, err, diagnostic);
        return writeCounts(writer, counts, false);
    }
    var entries = built.iterator() catch |err| return crowded(&built, err, diagnostic);
    defer entries.deinit();
    if (request.format == .count) {
        try entries.finish();
        return writeCounts(writer, built.counts, true);
    }
    try writeRows(&built, &entries, writer);
}

/// Names the crowded peptide mass in the diagnostic, then returns `err`.
fn crowded(built: *const space.Space, err: anyerror, diagnostic: ?*command.Diagnostic) anyerror {
    if (err == error.PeptideMassTooCrowded) if (diagnostic) |detail| {
        var text = std.Io.Writer.fixed(&overfull_text);
        text.writeAll("peptide mass ") catch {};
        mass.formatDaltons(built.overfull.min, &text) catch {};
        text.print(" Da occurs {d} times; a slice holds {d}", .{ built.overfull.spans, space.slice_capacity }) catch {};
        detail.rule.message = text.buffered();
    };
    return err;
}

const Input = struct {
    path: []const u8,
    role: space.InputRole,
};

/// The options only `zpx space` takes; every other argument goes to the shared set-definition parser.
const Request = struct {
    rest: std.ArrayList([]const u8) = .empty,
    roles: std.ArrayList(Input) = .empty,
    decoys: space.Decoys = .@"enzyme-reverse",
    identity: space.Identity = .il,
    format: Format = .tsv,

    fn parse(allocator: std.mem.Allocator, args: *cli.Args) !Request {
        var request: Request = .{};
        errdefer request.deinit(allocator);
        var decoys_seen = false;
        var identity_seen = false;
        var format_seen = false;
        const role_options = [_]struct { []const u8, space.InputRole }{
            .{ "--contaminants", .contaminant },
            .{ "--entrapment", .entrapment },
            .{ "--decoy-input", .decoy },
        };
        arguments: while (args.next()) |arg| {
            for (role_options) |option| {
                if (std.mem.eql(u8, arg, option[0])) {
                    try request.roles.append(allocator, .{ .path = try args.requireValue(), .role = option[1] });
                    continue :arguments;
                }
            }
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
        self.roles.deinit(allocator);
    }
};

fn writeCounts(writer: *std.Io.Writer, counts: space.Counts, built: bool) !void {
    try writer.print("records={d}\tresidues={d}\tspans={d}\tskipped={d}\tforms={d}\tslices={d}\tlargest={d}", .{
        counts.records, counts.residues, counts.spans, counts.skipped, counts.forms, counts.slices, counts.largest,
    });
    if (built) try writer.print("\ttargets={d}\tdecoys={d}\tcollisions={d}", .{ counts.targets, counts.decoys, counts.collisions });
    try writer.writeByte('\n');
}

const header = "entry\trole\tpeptidoform\tmass\tpair\tcollision\trecords\toccurrences\tsources\tinput\trecord\tidentifier\tstart\tend\n";

fn writeRows(built: *space.Space, entries: *space.Iterator, writer: *std.Io.Writer) !void {
    var wrote_header = false;
    var spread: space.Spread = undefined;
    var last: ?space.Occurrences = null;
    // Each row's fields, written straight into the output buffer.
    while (try entries.next()) |entry| {
        if (!wrote_header) {
            try writer.writeAll(header);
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
        for ([_]space.InputRole{ .target, .contaminant, .entrapment, .decoy }) |role| {
            if (!spread.sources.contains(role)) continue;
            if (!first_source) try writer.writeByte(',');
            first_source = false;
            try writer.writeAll(@tagName(role));
        }
        const first = spread.first;
        const record = built.record(first.record);
        try writer.writeByte('\t');
        try writeDecimal(writer, record.input);
        try writer.writeByte('\t');
        try writeDecimal(writer, record.ordinal);
        try writer.writeByte('\t');
        try writer.writeAll(record.identifier);
        try writer.writeByte('\t');
        try writeDecimal(writer, first.start);
        try writer.writeByte('\t');
        try writeDecimal(writer, first.end);
        try writer.writeByte('\n');
    }
    // The header waits for the first entry so that a build failing early writes nothing.
    if (!wrote_header) try writer.writeAll(header);
}

/// Writes `value` in decimal straight into the writer's buffer.
fn writeDecimal(writer: *std.Io.Writer, value: u64) std.Io.Writer.Error!void {
    var digits: usize = 1;
    var rest = value / 10;
    while (rest != 0) : (rest /= 10) digits += 1;
    const out = try writer.writableSlice(digits);
    rest = value;
    var at = digits;
    while (at > 0) {
        at -= 1;
        out[at] = '0' + @as(u8, @intCast(rest % 10));
        rest /= 10;
    }
}
