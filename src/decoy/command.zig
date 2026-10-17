//! Parses `zpx decoy` arguments, opens its files, and runs the decoy job.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const decoy = @import("decoy");
const definition = @import("definition");
const digest = @import("digest");
const rules = @import("rules");

pub const HELP_TEXT =
    "Usage: zpx decoy INPUT [--method reverse|reverse-switch|pseudo-reverse|shuffle] [RULE] [--keep-initiator] [--seed N] [--tag TEXT] [--tagged fail|pass] [--order interleaved|targets-first|decoys-only] [--report PATH]\n" ++
    "                 [--contaminants PATH]... [--contaminant-decoys yes|no] [--entrapment PATH]... [--decoy-input PATH]...\n" ++
    "                 [--entrapment-copies N [--entrapment-tag TEXT]] [--overlap DEFINITION]\n" ++
    "\n" ++
    "Writes a target-decoy protein FASTA: each target record, and a decoy of it whose identifier starts with the tag.\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "Defaults: --method reverse --tag rev_ --tagged fail --order interleaved --seed 0\n" ++
    "reverse reads each protein backwards.\n" ++
    "reverse-switch reverses each protein, then moves each cleavage residue past the residue next to it, back to its rule's side of the bond.\n" ++
    "pseudo-reverse reverses each segment between the rule's cleavage sites, keeping the residue at each site in place.\n" ++
    "shuffle permutes each protein with xoshiro256** seeded from --seed, the identifier, and the residues; it is meant for entrapment and comparisons, not searches.\n" ++
    "RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES.\n" ++
    "reverse-switch and pseudo-reverse need a RULE whose cleavage residues sit on one side of the bond; restrictions do not change which residues move. The other methods take a RULE only with --entrapment-copies, which uses the same RULE.\n" ++
    "--keep-initiator keeps a leading M first; it applies to reverse and shuffle. --seed applies to shuffle and entrapment generation.\n" ++
    "--tagged fail stops at an input record whose identifier already starts with the tag; pass writes such records as targets and never decoys them again.\n" ++
    "INPUT holds the targets. --contaminants and --entrapment add target-side inputs (an entrapment input is a proteome absent from the sample); --decoy-input adds a database of decoys. Each may repeat.\n" ++
    "--entrapment-copies N (1 to 16) writes N shuffled-peptide entrapment proteins after each target, named TAG, the copy number, _, and the target's identifier (--entrapment-tag, default entrap_), each with its decoy. It needs a RULE: each piece between sites is shuffled among letters the rule treats alike, so sites, lengths, and composition stay; a piece of 5 or more residues equal to a target-side piece under I = L is shuffled again, up to 20 times, else left as the target's. It reads the inputs twice and needs paths.\n" ++
    "--overlap DEFINITION digests every written record under a zpx.definition.v2 file (v1 is also read) and adds an overlap section to the report (it needs --report): distinct peptides per role, target-side peptides also among the decoys (exact and I = L), the decoy-to-target peptide ratio, length and mass distances, the entrapment ratio, and duplicate identifiers and sequences. It holds every written residue and one key per peptide.\n" ++
    "Contaminants get decoys unless --contaminant-decoys no. Decoy-input records are written as decoys, with the tag in front when they lack it, and never transformed.\n" ++
    "--order targets-first writes every target-side record, then every decoy, reading the inputs twice; it needs paths. Decoy-input records come last in every order.\n" ++
    "Records are written as > identifier, a space and the description when there is one, then the uppercase sequence on one line.\n" ++
    "--report PATH writes a zpx.decoy-report.v2 JSON document with the settings and, per role, the records, residues, and decoys written.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

/// Runs one `zpx decoy` request. Resets `diagnostic` and fills it on failure.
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

    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();
    const request = try parse(allocator, io, args, &owned_rule, diagnostic);

    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var analysis: ?decoy.overlap.Analysis = null;
    defer if (analysis) |*found| found.deinit();
    if (request.overlap) |path| {
        const parsed = try command.loadDefinition(allocator, io, path, &owned_definition, diagnostic);
        analysis = try decoy.overlap.Analysis.init(allocator, parsed.set);
    }

    var decoyer = decoy.Decoyer.init(allocator, request.options) catch |err| {
        if (err == error.InvalidTag) if (diagnostic) |detail| {
            detail.value = request.options.tag;
        };
        return err;
    };
    defer decoyer.deinit();

    const passes: []const decoy.Pass = switch (request.order) {
        .interleaved => &.{.interleaved},
        .@"targets-first" => &.{ .targets, .decoys },
        .@"decoys-only" => &.{.decoys},
    };
    var entrapper: ?decoy.Entrapper = null;
    defer if (entrapper) |*generator| generator.deinit();
    if (request.options.entrapment_copies > 0) {
        decoy.checkTag(request.options.entrapment_tag) catch |err| {
            if (diagnostic) |detail| detail.value = request.options.entrapment_tag;
            return err;
        };
        entrapper = decoy.Entrapper.init(allocator, request.options.profile.?.rule, request.options.seed);
        // A first pass indexes every target-side piece, which entrapment pieces must not equal.
        for (request.inputs.items()) |input| {
            if (input.role == .decoy) continue;
            var reader = try command.openInput(allocator, io, input.path, diagnostic);
            defer reader.deinit();
            while (reader.next() catch |err| {
                command.recordInputFailure(&reader, input.path, diagnostic);
                return err;
            }) |record| try entrapper.?.addTargetSide(record.sequence);
        }
        try entrapper.?.finishIndex();
    }

    var counts: decoy.Counts = .{};
    const output = decoy.Output{ .writer = writer, .counts = &counts, .analysis = if (analysis) |*found| found else null };
    for (passes) |pass| {
        for (request.inputs.items()) |input| {
            if (input.role == .decoy) continue;
            try writeInput(allocator, io, &decoyer, if (entrapper) |*generator| generator else null, input, pass, output, diagnostic);
        }
    }
    for (request.inputs.items()) |input| {
        if (input.role != .decoy) continue;
        var reader = try command.openInput(allocator, io, input.path, diagnostic);
        defer reader.deinit();
        decoy.writeDecoyInput(&reader, request.options.tag, output) catch |err| {
            command.recordInputFailure(&reader, input.path, diagnostic);
            return err;
        };
    }
    const found = if (analysis) |*pending| blk: {
        var overlap = try pending.finish();
        overlap.duplicates = try pending.duplicates();
        break :blk overlap;
    } else null;
    if (request.report) |path| try writeReportFile(io, path, &request, counts, found, diagnostic);
}

const Request = struct {
    /// The inputs in reading order: the target, then contaminants, entrapment, and decoy inputs,
    /// each role's in argument order.
    inputs: command.Inputs = .{},
    options: decoy.Options,
    order: decoy.Order,
    report: ?[]const u8,
    /// A definition file path for the overlap sections.
    overlap: ?[]const u8 = null,
};

fn writeInput(
    allocator: std.mem.Allocator,
    io: std.Io,
    decoyer: *decoy.Decoyer,
    entrapper: ?*decoy.Entrapper,
    input: decoy.Input,
    pass: decoy.Pass,
    output: decoy.Output,
    diagnostic: ?*command.Diagnostic,
) !void {
    var reader = try command.openInput(allocator, io, input.path, diagnostic);
    defer reader.deinit();
    var failed_record: usize = 0;
    decoy.writeReader(decoyer, entrapper, &reader, input.role, pass, output, &failed_record) catch |err| {
        command.recordInputFailure(&reader, input.path, diagnostic);
        if (err == error.TaggedInput) if (diagnostic) |detail| {
            detail.source = input.path;
            detail.value = decoyer.options.tag;
            detail.record = failed_record;
        };
        return err;
    };
}

fn writeReportFile(io: std.Io, path: []const u8, request: *const Request, counts: decoy.Counts, found: ?decoy.overlap.Overlap, diagnostic: ?*command.Diagnostic) !void {
    errdefer if (diagnostic) |detail| {
        detail.source = path;
    };
    const file = std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
        if (diagnostic) |detail| detail.cause = err;
        return error.ReportWriteFailed;
    };
    defer file.close(io);
    var buffer: [4096]u8 = undefined;
    var file_writer = file.writer(io, &buffer);
    decoy.writeReport(&file_writer.interface, request.inputs.items(), request.options, request.order, counts, request.overlap, found) catch {
        if (diagnostic) |detail| detail.cause = file_writer.err;
        return error.ReportWriteFailed;
    };
    file_writer.interface.flush() catch {
        if (diagnostic) |detail| detail.cause = file_writer.err;
        return error.ReportWriteFailed;
    };
}

fn parse(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    owned_rule: *?rules.OwnedRule,
    diagnostic: ?*command.Diagnostic,
) !Request {
    var input: ?[]const u8 = null;
    var method: ?decoy.Method = null;
    var order: ?decoy.Order = null;
    var tagged: ?decoy.Tagged = null;
    var tag: ?[]const u8 = null;
    var seed: ?u64 = null;
    var keep_initiator = false;
    var report: ?[]const u8 = null;
    var rule: command.RuleOptions = .{};
    var contaminant_decoys: ?bool = null;
    var entrapment_copies: ?u8 = null;
    var entrapment_tag: ?[]const u8 = null;
    var overlap_path: ?[]const u8 = null;
    var inputs: command.Inputs = .{};

    while (args.next()) |arg| {
        if (try rule.take(arg, args)) continue;
        if (try inputs.take(arg, args)) continue;
        if (std.mem.eql(u8, arg, "--entrapment-copies")) {
            if (entrapment_copies != null) return error.RepeatedOption;
            const copies = command.parseDecimal(u8, try args.requireValue()) catch return error.InvalidEntrapmentCopies;
            if (copies == 0 or copies > decoy.max_entrapment_copies) return error.InvalidEntrapmentCopies;
            entrapment_copies = copies;
            continue;
        }
        if (std.mem.eql(u8, arg, "--overlap")) {
            if (overlap_path != null) return error.RepeatedOption;
            overlap_path = try args.requireValue();
            continue;
        }
        if (std.mem.eql(u8, arg, "--entrapment-tag")) {
            if (entrapment_tag != null) return error.RepeatedOption;
            entrapment_tag = try args.requireValue();
            continue;
        }
        if (std.mem.eql(u8, arg, "--contaminant-decoys")) {
            if (contaminant_decoys != null) return error.RepeatedOption;
            const value = try args.requireValue();
            contaminant_decoys = if (std.mem.eql(u8, value, "yes")) true else if (std.mem.eql(u8, value, "no")) false else return error.InvalidValue;
            continue;
        }
        if (std.mem.eql(u8, arg, "--method")) {
            if (method != null) return error.RepeatedOption;
            method = std.meta.stringToEnum(decoy.Method, try args.requireValue()) orelse return error.InvalidMethod;
        } else if (std.mem.eql(u8, arg, "--order")) {
            if (order != null) return error.RepeatedOption;
            order = std.meta.stringToEnum(decoy.Order, try args.requireValue()) orelse return error.InvalidOrder;
        } else if (std.mem.eql(u8, arg, "--tagged")) {
            if (tagged != null) return error.RepeatedOption;
            tagged = std.meta.stringToEnum(decoy.Tagged, try args.requireValue()) orelse return error.InvalidTaggedPolicy;
        } else if (std.mem.eql(u8, arg, "--tag")) {
            if (tag != null) return error.RepeatedOption;
            tag = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--seed")) {
            if (seed != null) return error.RepeatedOption;
            seed = try command.parseDecimal(u64, try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--keep-initiator")) {
            if (keep_initiator) return error.RepeatedOption;
            keep_initiator = true;
        } else if (std.mem.eql(u8, arg, "--report")) {
            if (report != null) return error.RepeatedOption;
            report = try args.requireValue();
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            if (input != null) return error.UnexpectedArgument;
            input = arg;
        }
    }

    const chosen = method orelse .reverse;
    const has_rule = rule.given();
    const generates_entrapment = entrapment_copies != null;
    if (entrapment_tag != null and !generates_entrapment) return error.EntrapmentTagWithoutCopies;
    if (has_rule and !chosen.usesRule() and !generates_entrapment) return error.UnexpectedDecoyRule;
    if (!has_rule and (chosen.usesRule() or generates_entrapment)) return error.MissingDecoyRule;
    if (seed != null and !chosen.usesSeed() and !generates_entrapment) return error.SeedWithoutShuffle;
    if (keep_initiator and !chosen.usesInitiator()) return error.InitiatorNotKept;
    const input_value = input orelse return error.MissingInput;
    const chosen_order = order orelse .interleaved;

    if (overlap_path != null and report == null) return error.OverlapWithoutReport;
    inputs.finish(input_value);
    var request: Request = .{ .options = undefined, .order = chosen_order, .report = report, .overlap = overlap_path, .inputs = inputs };
    // Standard input can be read once, and only by a single pass.
    const stdin_inputs = inputs.standardInputs();
    if (stdin_inputs > 0 and chosen_order == .@"targets-first") return error.TargetsFirstFromStdin;
    if (stdin_inputs > 0 and generates_entrapment) return error.EntrapmentFromStdin;
    if (stdin_inputs > 1) return error.RepeatedStandardInput;

    const profile = try rule.resolve(allocator, io, owned_rule, diagnostic);

    request.options = .{
        .method = chosen,
        .profile = profile,
        .seed = seed orelse 0,
        .keep_initiator = keep_initiator,
        .tag = tag orelse "rev_",
        .tagged = tagged orelse .fail,
        .contaminant_decoys = contaminant_decoys orelse true,
        .entrapment_copies = entrapment_copies orelse 0,
        .entrapment_tag = entrapment_tag orelse "entrap_",
    };
    return request;
}
