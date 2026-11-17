//! Parses `zpx decoy` arguments, opens its files, and runs the decoy job.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const decoy = @import("decoy");
const definition = @import("definition");
const fasta = @import("fasta");
const inputs = @import("inputs");
const overlap = @import("overlap");
const spill = @import("spill");
const rules = @import("rules");

/// Runs one `zpx decoy` request. Resets `diagnostic` and fills it on failure.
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
    const request = try parse(allocator, io, args, &owned_rule, diagnostic);

    var scratch = spill.Scratch.init(allocator, io, command.scratchPlace(scratch_parent, request.in_memory));
    defer scratch.deinit();
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var analysis: ?overlap.Analysis = null;
    defer if (analysis) |*found| found.deinit();
    if (request.overlap) |path| {
        const parsed = try command.loadDefinition(allocator, io, path, &owned_definition, diagnostic);
        analysis = overlap.Analysis.init(allocator, parsed, &scratch, .{ .duplicates = true });
    }

    // The job checks its tags too; here a bad one is named in the diagnostic.
    const tags = [_][]const u8{ request.options.tag, request.options.entrapment_tag };
    for (tags[0..if (request.options.entrapment_copies > 0) 2 else 1]) |tag| {
        decoy.checkTag(tag) catch |err| {
            if (diagnostic) |detail| detail.value = tag;
            return err;
        };
    }

    var failure: inputs.Failure = .{};
    const job = decoy.Job{
        .options = request.options,
        .order = request.order,
        .inputs = &request.inputs,
        .analysis = if (analysis) |*found| found else null,
        .scratch = &scratch,
    };
    const result = decoy.run(allocator, io, job, writer, &failure) catch |err| {
        if (err == error.ScratchFailed) command.describeScratch(&scratch, diagnostic) else command.describeFailure(failure, request.inputs.items(), diagnostic);
        if (err == error.TaggedInput) if (diagnostic) |detail| {
            detail.value = request.options.tag;
        };
        return err;
    };
    if (request.report) |path| try writeReportFile(io, path, &request, if (analysis) |*found| found.definition() else null, result, diagnostic);
}

const HELP_TEXT =
    "Usage: zpx decoy INPUT... [--method reverse|reverse-switch|pseudo-reverse|shuffle] [RULE] [--keep-initiator] [--seed N] [--tag TEXT] [--tagged fail|pass] [--order interleaved|targets-first|decoys-only] [--report PATH]\n" ++
    "                 [--contaminants PATH]... [--contaminant-decoys yes|no] [--entrapment PATH]... [--decoy-input PATH]...\n" ++
    "                 [--entrapment-copies N [--entrapment-tag TEXT]] [--overlap DEFINITION] [--in-memory]\n" ++
    "\n" ++
    "Writes a target-decoy protein FASTA: each target record, and a decoy of it whose identifier starts with the tag.\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES, as in zpx digest.\n" ++
    "Defaults: --method reverse --tag rev_ --tagged fail --order interleaved --seed 0 --contaminant-decoys yes --entrapment-tag entrap_\n" ++
    "\n" ++
    "reverse reads each protein backwards.\n" ++
    "reverse-switch reverses each protein, then moves each cleavage residue past the residue next to it, back to its rule's side of the bond.\n" ++
    "pseudo-reverse reverses each segment between the rule's cleavage sites, keeping the residue at each site in place.\n" ++
    "shuffle permutes each protein with xoshiro256** seeded from --seed, the identifier, and the residues; it is meant for entrapment and comparisons, not searches.\n" ++
    "reverse-switch and pseudo-reverse need a RULE whose cleavage residues sit on one side of the bond; restrictions do not change which residues move. The other methods take a RULE only with --entrapment-copies, which uses the same RULE.\n" ++
    "--keep-initiator keeps a leading M first; it applies to reverse and shuffle. --seed applies to shuffle and entrapment generation.\n" ++
    "\n" ++
    "Each INPUT is a target input, read in the order given. --contaminants and --entrapment add target-side inputs (an entrapment input is a proteome absent from the sample); --decoy-input adds a database of decoys. Each may repeat.\n" ++
    "Contaminants get decoys unless --contaminant-decoys no. Decoy-input records are written as decoys, with the tag in front when they lack it, and never transformed.\n" ++
    "--tagged fail stops at a target-side record whose identifier already starts with the tag; pass writes such a record where the target-side records go, never decoys it again, and counts it as a decoy in the report.\n" ++
    "--order interleaved writes each target-side record, then its decoy; targets-first writes every target-side record, then every decoy; decoys-only writes the decoys alone. Decoy-input records come last in every order.\n" ++
    "Records are written as >IDENTIFIER, a space and the description when there is one, then the uppercase sequence on one line.\n" ++
    "\n" ++
    "--entrapment-copies N (1 to 16) writes N shuffled-peptide entrapment proteins after each target, named TAG, the copy number, _, and the target's identifier (--entrapment-tag), each with its decoy. It needs a RULE: each piece between sites is shuffled among letters the rule treats alike, so sites, lengths, and composition stay; a piece of 5 or more residues equal to a target-side piece under I = L is shuffled again, up to 20 times, else left as the target's.\n" ++
    "--order targets-first and --entrapment-copies read the target-side inputs more than once, so they need paths, not -.\n" ++
    "Entrapment generation sorts the target side's pieces, and the shuffles that may equal one, on scratch disk in at most about 55 MiB of memory, whatever the input, less for a small target side (its filter of the target side's pieces takes two bits per input byte, up to 16 MiB): about 1 byte per target-side residue, and 1 to 1.6 bytes per target residue for each copy, in a directory under $TMPDIR, else /var/tmp, removed at exit (a killed job leaves it behind); --in-memory keeps them in memory instead.\n" ++
    "\n" ++
    "--report PATH writes a zpx.decoy-report.v4 JSON document: the set definition of --overlap, written out whole, or null; the settings; per role, the records and residues read and the decoys written; the tagged records passed; the entrapment pieces shuffled; and with --overlap, the peptide and duplicates sections.\n" ++
    "--overlap DEFINITION adds the peptide section to the report (it needs --report). DEFINITION is a zpx.definition.v3 file (v2 is also read), as --definition elsewhere; every record read and every decoy written is digested under it.\n" ++
    "The section gives per role the occurrences, distinct peptides, peptides shared by two or more records, and unique ones; distinct peptides per side; target-side peptides also among the decoys, exactly and under I = L; distinct decoy peptides over distinct target-side peptides; the total variation distance between their length distributions; and with entrapment, its peptides also among the targets and contaminants and the entrapment ratio. The duplicates section counts duplicate identifiers and sequences.\n" ++
    "Equal peptides are grouped exactly in a 16 MiB table; past it, every peptide occurrence goes to scratch disk in partitions by hash, about 25 bytes each: about 13 bytes per input residue full tryptic and 110 semi-specific, since decoys double what is written. Duplicates are counted the same way, every identifier and sequence in tables of 2 MiB, past which they go there too, about 2.4 bytes per input residue. The job holds about 40 MiB of memory whatever the input, and writes into a directory under $TMPDIR, else /var/tmp, removed at exit; a killed job leaves it behind. It reads and writes at disk speed: use a fast SSD.\n" ++
    "--in-memory keeps that scratch data in memory instead, as much memory as the disk it saves; use it only where the scratch disk is slow or small.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";

const Request = struct {
    inputs: inputs.Inputs = .{},
    options: decoy.Options,
    order: decoy.Order,
    report: ?[]const u8,
    /// A definition file path for the overlap sections.
    overlap: ?[]const u8 = null,
    /// Spill to memory instead of the scratch directory.
    in_memory: bool = false,
};

fn writeReportFile(io: std.Io, path: []const u8, request: *const Request, set: ?*const definition.Definition, result: decoy.Result, diagnostic: ?*command.Diagnostic) !void {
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
    decoy.writeReport(&file_writer.interface, request.inputs.items(), request.options, request.order, request.overlap, set, result) catch {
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
    var targets: usize = 0;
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
    var job_inputs: inputs.Inputs = .{};
    var in_memory = false;

    while (args.next()) |arg| {
        if (try rule.take(arg, args)) continue;
        if (try command.takeRoleInput(&job_inputs, arg, args)) continue;
        if (std.mem.eql(u8, arg, "--entrapment-copies")) {
            if (entrapment_copies != null) return error.RepeatedOption;
            const copies = command.parseDecimal(u8, try args.requireValue()) catch return error.InvalidEntrapmentCopies;
            if (copies == 0 or copies > decoy.MAX_ENTRAPMENT_COPIES) return error.InvalidEntrapmentCopies;
            entrapment_copies = copies;
            continue;
        }
        if (std.mem.eql(u8, arg, "--in-memory")) {
            if (in_memory) return error.RepeatedOption;
            in_memory = true;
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
            try job_inputs.add(.{ .path = arg, .role = .target });
            targets += 1;
        }
    }

    const chosen = method orelse (decoy.Options{}).method;
    const has_rule = rule.given();
    const generates_entrapment = entrapment_copies != null;
    if (entrapment_tag != null and !generates_entrapment) return error.EntrapmentTagWithoutCopies;
    if (has_rule and !chosen.usesRule() and !generates_entrapment) return error.UnexpectedDecoyRule;
    if (!has_rule and (chosen.usesRule() or generates_entrapment)) return error.MissingDecoyRule;
    if (seed != null and !chosen.usesSeed() and !generates_entrapment) return error.SeedWithoutShuffle;
    if (keep_initiator and !chosen.usesInitiator()) return error.InitiatorNotKept;
    if (targets == 0) return error.MissingInput;
    const chosen_order = order orelse .interleaved;

    if (overlap_path != null and report == null) return error.OverlapWithoutReport;
    var request: Request = .{ .options = undefined, .order = chosen_order, .report = report, .overlap = overlap_path, .inputs = job_inputs, .in_memory = in_memory };
    // Standard input can be read once, and only by a single pass.
    const stdin_inputs = job_inputs.standardInputs();
    if (stdin_inputs > 0 and chosen_order == .@"targets-first") return error.TargetsFirstFromStdin;
    if (stdin_inputs > 0 and generates_entrapment) return error.EntrapmentFromStdin;
    if (stdin_inputs > 1) return error.RepeatedStandardInput;

    const profile = try rule.resolve(allocator, io, owned_rule, diagnostic);

    // The library's defaults stand for every option not given.
    var options: decoy.Options = .{ .method = chosen, .profile = profile, .keep_initiator = keep_initiator };
    if (seed) |value| options.seed = value;
    if (tag) |value| options.tag = value;
    if (tagged) |value| options.tagged = value;
    if (contaminant_decoys) |value| options.contaminant_decoys = value;
    if (entrapment_copies) |value| options.entrapment_copies = value;
    if (entrapment_tag) |value| options.entrapment_tag = value;
    request.options = options;
    return request;
}
