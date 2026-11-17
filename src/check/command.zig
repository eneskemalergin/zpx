//! Parses `zpx check` arguments, reads its inputs leniently, and writes the check report.

const std = @import("std");

const check = @import("check");
const cli = @import("cli");
const command = @import("command");
const decoy = @import("decoy");
const definition = @import("definition");
const fasta = @import("fasta");
const inputs = @import("inputs");
const overlap = @import("overlap");
const spill = @import("spill");

/// Runs one `zpx check` request and writes its report; returns whether no record is malformed.
/// Resets `diagnostic` and fills it on failure.
pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    scratch_parent: []const u8,
    writer: *std.Io.Writer,
    diagnostic: ?*command.Diagnostic,
) !bool {
    if (diagnostic) |detail| detail.* = .{};
    if (try args.help(writer, HELP_TEXT)) return true;

    var job_inputs: inputs.Inputs = .{};
    // `Checker.init` refuses more extra tags than it has room for.
    var tags: std.ArrayList([]const u8) = .empty;
    defer tags.deinit(allocator);
    var definition_path: ?[]const u8 = null;
    var decoy_tag: ?[]const u8 = null;
    var targets: usize = 0;
    var in_memory = false;
    while (args.next()) |arg| {
        if (try command.takeRoleInput(&job_inputs, arg, args)) continue;
        if (std.mem.eql(u8, arg, "--tag")) {
            const tag = try args.requireValue();
            decoy.checkTag(tag) catch |err| {
                if (diagnostic) |detail| detail.value = tag;
                return err;
            };
            try tags.append(allocator, tag);
        } else if (std.mem.eql(u8, arg, "--decoy-tag")) {
            if (decoy_tag != null) return error.RepeatedOption;
            const tag = try args.requireValue();
            decoy.checkTag(tag) catch |err| {
                if (diagnostic) |detail| detail.value = tag;
                return err;
            };
            decoy_tag = tag;
        } else if (std.mem.eql(u8, arg, "--in-memory")) {
            if (in_memory) return error.RepeatedOption;
            in_memory = true;
        } else if (std.mem.eql(u8, arg, "--definition")) {
            if (definition_path != null) return error.RepeatedOption;
            definition_path = try args.requireValue();
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            try job_inputs.add(.{ .path = arg, .role = .target });
            targets += 1;
        }
    }
    if (targets == 0) return error.MissingInput;
    if (decoy_tag != null and definition_path == null) return error.DecoyTagWithoutDefinition;
    if (job_inputs.standardInputs() > 1) return error.RepeatedStandardInput;

    var scratch = spill.Scratch.init(allocator, io, command.scratchPlace(scratch_parent, in_memory));
    defer scratch.deinit();
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var analysis: ?overlap.Analysis = null;
    defer if (analysis) |*found| found.deinit();
    if (definition_path) |path| {
        const parsed = try command.loadDefinition(allocator, io, path, &owned_definition, diagnostic);
        analysis = overlap.Analysis.init(allocator, parsed, &scratch, .{});
    }

    var failure: inputs.Failure = .{};
    return check.run(allocator, io, &job_inputs, tags.items, decoy_tag, if (analysis) |*found| found else null, &scratch, writer, &failure) catch |err| {
        if (err == error.ScratchFailed) command.describeScratch(&scratch, diagnostic) else command.describeFailure(failure, job_inputs.items(), diagnostic);
        return err;
    };
}

const HELP_TEXT =
    "Usage: zpx check INPUT... [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]... [--tag TEXT]... [--definition PATH [--decoy-tag TEXT]] [--in-memory]\n" ++
    "\n" ++
    "Reads every input to the end and writes a zpx.check-report.v4 JSON report: the set definition of --definition, written out whole, or null; the declared decoy tag; per input, whether it starts with a byte-order mark, its records, residues, empty records, and shortest and longest sequence; records and residues per role; the residue census and the records holding B, J, O, U, X, or Z; malformed records with their locations; duplicate identifiers and sequences; records carrying decoy tags; and valid, whether no record is malformed.\n" ++
    "Each INPUT is a target input, read in the order given; --contaminants, --entrapment, and --decoy-input add inputs with those roles. Each may repeat. One input may be - for standard input.\n" ++
    "Malformed records are logged, not fatal: a non-blank line before the first header is skipped, a blank or control-byte identifier and a description with a control byte other than tab are kept as read, and a byte that is not a letter in a sequence is dropped. All are counted; the first 100 are listed with input, line, column, and byte. A UTF-8 byte-order mark at the start of an input is skipped.\n" ++
    "Common decoy tags are the prefixes rev_, REV_, DECOY_, decoy_, XXX_, ##, shuffled_, and random_ and the suffixes _REVERSED, -REVERSED, _reversed, _DECOY, _decoy, _shuffled, and _random; --tag adds a prefix to look for, up to 16 of them. A tag found is counted; it moves no record unless --decoy-tag declares it.\n" ++
    "--definition PATH digests every record under a zpx.definition.v3 file (v2 is also read) and adds the peptide section of zpx decoy --overlap: counts per role (occurrences, distinct, shared by two or more records, unique), distinct peptides per side, collisions between them exactly and under I = L, the distinct ratio, the length distance, and with entrapment, its known peptides and ratio. The decoy side there is the decoy inputs and, with --decoy-tag TEXT, the records whose identifier starts with TEXT; tags found otherwise are reported, never acted on. Equal peptides are grouped exactly in a 16 MiB table; past it, every peptide occurrence goes to scratch disk in partitions by hash, about 25 bytes each: about 6 bytes per residue full tryptic, 55 semi-specific.\n" ++
    "Duplicates are counted in two reads. The first sorts a 16-byte pair for each identifier and each sequence, its hash and its record's place, on scratch disk; the second reads again only the records whose hash another record shares, and counts their bytes, so the counts are exact and a hash collision costs time, never a count. An input that changes between the reads fails the check. Standard input is first copied to the scratch, as many bytes as it holds, and then read twice like a path. Without --definition the check holds under 6 MiB of memory whatever the input; with it, about 24 MiB. It writes into a directory under $TMPDIR, else /var/tmp, removed at exit; a killed check leaves it behind. It reads and writes at disk speed: use a fast SSD.\n" ++
    "--in-memory keeps that scratch data in memory instead, as much memory as the disk it saves; use it only where the scratch disk is slow or small.\n" ++
    "Exit status: 0 when no record is malformed, 3 when the report is complete but some record is malformed, 1 when the check fails, 2 for usage errors, 141 when the reader closes the output early.\n" ++
    "Output from a failed command may be partial and must be discarded.\n";
