//! Runs the `zpx` command: dispatches to each subcommand, prints its diagnostics, and sets the
//! exit status.

const std = @import("std");

const cli = @import("cli");
const command = @import("command");
const check_command = @import("check_command");
const decoy_command = @import("decoy_command");
const digest_command = @import("digest_command");
const mods_command = @import("mods_command");
const rules_command = @import("rules_command");
const space_command = @import("space_command");
const zpx = @import("zpx");

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    var cursor = cli.Args.init(args);
    _ = cursor.next() orelse return error.MissingExecutableArgument;

    // Row output can be gigabytes; 64 KiB per write keeps the syscall count low on files and pipes.
    // Both streams write where the file's offset stands, after whatever a shell or an earlier
    // command wrote to the same file, never from its start.
    var stdout_buffer: [64 * 1024]u8 = undefined;
    var stdout_writer = std.Io.File.stdout().writerStreaming(init.io, &stdout_buffer);

    var stderr_buffer: [4096]u8 = undefined;
    var stderr_writer = std.Io.File.stderr().writerStreaming(init.io, &stderr_buffer);

    var exit_code = try run(
        init.gpa,
        init.io,
        &cursor,
        scratchParent(init.environ_map.get("TMPDIR")),
        &stdout_writer.interface,
        &stderr_writer.interface,
    );
    const flushed = if (stdout_writer.interface.flush()) true else |_| false;
    // A reader that closed the output early, as `head` does, leaves it partial, so the run is no
    // success; stopping was the reader's choice, so there is no diagnostic.
    if (stdout_writer.err) |err| if (err == error.BrokenPipe) std.process.exit(@intFromEnum(cli.Status.closed));
    if (!flushed) {
        if (exit_code == .success) {
            stderr_writer.interface.print("error: {s}\n", .{errorText(error.WriteFailed)}) catch {};
        }
        exit_code = .failure;
    }
    stderr_writer.interface.flush() catch {
        exit_code = .failure;
    };

    if (exit_code != .success) std.process.exit(@intFromEnum(exit_code));
}

const HELP_TEXT =
    "Usage: zpx COMMAND [OPTIONS]\n" ++
    "       zpx --help | --version\n" ++
    "\n" ++
    "Turns protein FASTA into exactly defined peptide sets.\n" ++
    "\n" ++
    "Commands:\n" ++
    "  digest   digest proteins into peptides or peptidoforms under one rule and its limits\n" ++
    "  rules    list the cleavage rules, explain one, or compare two on a database\n" ++
    "  decoy    write a target-decoy protein database, with entrapment proteins and a report\n" ++
    "  check    report a database's records, residues, malformed records, duplicates, and decoy tags\n" ++
    "  mods     look up Unimod modifications by name, accession, or mass\n" ++
    "  space    build the target-decoy search space of one set definition\n" ++
    "\n" ++
    "Run zpx COMMAND --help for its options.\n" ++
    "Exit status: 0 success, 1 failure, 2 usage error, 3 when check finds malformed records, 141 when the reader closes the output early.\n";

// --- Command dispatch ---

/// The parent of every job's scratch directory: `TMPDIR` when it is set and nonempty, else
/// `/var/tmp`, never `/tmp`, which many systems hold in memory.
fn scratchParent(tmpdir: ?[]const u8) []const u8 {
    const directory = tmpdir orelse return "/var/tmp";
    return if (directory.len > 0) directory else "/var/tmp";
}

fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    scratch_parent: []const u8,
    stdout: *std.Io.Writer,
    stderr: *std.Io.Writer,
) !cli.Status {
    const first = args.next() orelse {
        try stdout.writeAll(HELP_TEXT);
        return .success;
    };

    const help = std.mem.eql(u8, first, "--help");
    if (help or std.mem.eql(u8, first, "--version")) {
        if (args.next()) |extra| {
            try stderr.print("error: unexpected argument: {s}\n{s}", .{ extra, HELP_TEXT });
            return .usage;
        }
        if (help) try stdout.writeAll(HELP_TEXT) else try stdout.print("{f}\n", .{zpx.version});
        return .success;
    }

    inline for (COMMANDS) |entry| {
        if (std.mem.eql(u8, first, entry[0])) {
            var diagnostic: command.Diagnostic = .{};
            // The commands whose jobs spill take the scratch parent.
            const spills = @typeInfo(@TypeOf(entry[1])).@"fn".params.len == 6;
            const outcome = (if (spills) entry[1](allocator, io, args, scratch_parent, stdout, &diagnostic) else entry[1](allocator, io, args, stdout, &diagnostic)) catch |err| {
                if (diagnostic.value == null and cli.namesArgument(err)) diagnostic.value = args.last;
                try writeDiagnostic(stderr, err, diagnostic);
                return if (isUsageError(err)) .usage else .failure;
            };
            // `check` tells whether the database is free of malformed records.
            return if (@TypeOf(outcome) == bool and !outcome) .findings else .success;
        }
    }

    const what = if (first.len > 0 and first[0] == '-') "option" else "command";
    try stderr.print("error: unknown {s}: {s}\n{s}", .{ what, first, HELP_TEXT });
    return .usage;
}

/// The commands by name. Each takes the allocator, I/O, its arguments, the scratch parent when its
/// job spills, standard output, and a diagnostic to fill on failure.
const COMMANDS = .{
    .{ "digest", digest_command.run },
    .{ "rules", rules_command.run },
    .{ "decoy", decoy_command.run },
    .{ "check", check_command.run },
    .{ "mods", mods_command.run },
    .{ "space", space_command.run },
};

// --- Diagnostics ---

fn writeDiagnostic(writer: *std.Io.Writer, err: anyerror, detail: command.Diagnostic) !void {
    try writer.print("error: {s}", .{errorText(err)});
    if (detail.value) |value| try writer.print(": \"{f}\"", .{std.zig.fmtString(value)});
    try writer.writeByte('\n');
    if (detail.source) |source| {
        try writer.print("  source: \"{f}\"", .{std.zig.fmtString(source)});
        if (detail.line != 0) try writer.print(":{d}:{d}", .{ detail.line, detail.column });
        try writer.writeByte('\n');
    }
    if (detail.byte) |byte| try writer.print("  byte: 0x{x:0>2}\n", .{byte});
    if (detail.record) |record| try writer.print("  record: {d}\n", .{record});
    if (detail.rule.field()) |field| {
        try writer.print("  field: \"{f}\"{s}\n", .{ std.zig.fmtString(field), if (detail.rule.field_truncated) " (truncated)" else "" });
    }
    if (detail.rule.message) |message| try writer.print("  detail: {s}\n", .{message});
    if (detail.cause) |cause| try writer.print("  cause: {s}\n", .{@errorName(cause)});
}

/// What each error says, and whether it is a usage error (status 2) or the job's failure
/// (status 1). An error not listed fails with its name.
const FAILURES = [_]struct { anyerror, enum { usage, failure }, []const u8 }{
    .{ error.MissingInput, .usage, "missing FASTA input" },
    .{ error.MissingDigest, .usage, "missing rule: --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES" },
    .{ error.MissingOptionValue, .usage, "missing option value" },
    .{ error.RepeatedOption, .usage, "repeated option" },
    .{ error.UnexpectedArgument, .usage, "unexpected argument" },
    .{ error.UnknownOption, .usage, "unknown option" },
    .{ error.UnknownProfile, .usage, "unknown digest profile" },
    .{ error.ConflictingProfileRule, .usage, "profile and custom rule are both specified" },
    .{ error.EmptyCustomRule, .usage, "empty custom rule" },
    .{ error.ConflictingRuleDirections, .usage, "custom rule has conflicting directions" },
    .{ error.InvalidRuleResidue, .usage, "custom rule has invalid residue set" },
    .{ error.RuleTooLong, .usage, "custom rule residue set is too long" },
    .{ error.InvalidFormat, .usage, "invalid output format" },
    .{ error.InvalidSpecificity, .usage, "invalid specificity" },
    .{ error.InvalidAmbiguity, .usage, "invalid ambiguity policy" },
    .{ error.ScratchFailed, .failure, "scratch directory failed" },
    .{ error.MissedWithNonSpecific, .usage, "missed cleavages do not apply to non-specific digestion" },
    .{ error.InvalidLength, .usage, "invalid length range" },
    .{ error.InvalidMass, .usage, "invalid mass range" },
    .{ error.InvalidDaltons, .usage, "invalid mass: expected daltons, at most nine decimals" },
    .{ error.InvalidModification, .usage, "invalid modification" },
    .{ error.ResidueWithoutMass, .usage, "fixed modification leaves a residue weighing zero or less" },
    .{ error.UnknownModification, .usage, "unknown modification" },
    .{ error.FixedModsWithoutMass, .usage, "fixed modifications change span output only with a mass range" },
    .{ error.ModificationsNeedForms, .usage, "variable and terminal modifications need --format forms or count" },
    .{ error.VariableWithoutLimit, .usage, "variable modifications need --max-variable" },
    .{ error.LimitWithoutVariable, .usage, "--max-variable needs variable modifications" },
    .{ error.InvalidVariableLimit, .usage, "--max-variable must be 0 to 5" },
    .{ error.OutsideUnimodSites, .usage, "modification declared outside its Unimod sites" },
    .{ error.ConflictingModes, .usage, "choose one of --list, --explain, and --mass" },
    .{ error.MissingMode, .usage, "missing --list, --explain, or --mass" },
    .{ error.MissingRulesMode, .usage, "missing --list, --explain, or --compare" },
    .{ error.MissingComparedRules, .usage, "--compare takes two rules, then INPUT" },
    .{ error.MassOptionsWithoutMass, .usage, "--tolerance and --combinations need --mass" },
    .{ error.SettingsWithExplain, .usage, "--explain takes a rule alone, or a definition file" },
    .{ error.InvalidCombinations, .usage, "--combinations must be 1 or 2" },
    .{ error.InvalidValue, .usage, "invalid numeric value" },
    .{ error.InvalidMethod, .usage, "invalid decoy method" },
    .{ error.InvalidOrder, .usage, "invalid output order" },
    .{ error.InvalidTaggedPolicy, .usage, "invalid tagged-record policy" },
    .{ error.InvalidTag, .usage, "invalid decoy tag" },
    .{ error.MissingDecoyRule, .usage, "decoy method needs a rule" },
    .{ error.UnexpectedDecoyRule, .usage, "decoy method takes no rule" },
    .{ error.RuleWithoutCleavageSide, .usage, "rule has no single cleavage side" },
    .{ error.SeedWithoutShuffle, .usage, "--seed applies only to shuffle and entrapment generation" },
    .{ error.InitiatorNotKept, .usage, "--keep-initiator applies only to reverse and shuffle" },
    .{ error.TargetsFirstFromStdin, .usage, "targets-first reads its input twice and needs a path" },
    .{ error.RepeatedStandardInput, .usage, "standard input given for more than one input" },
    .{ error.TooManyInputs, .usage, "too many inputs" },
    .{ error.InvalidEntrapmentCopies, .usage, "entrapment copies must be 1 to 16" },
    .{ error.EntrapmentTagWithoutCopies, .usage, "--entrapment-tag needs --entrapment-copies" },
    .{ error.EntrapmentFromStdin, .usage, "entrapment generation reads its inputs twice and needs paths" },
    .{ error.OverlapWithoutReport, .usage, "--overlap needs --report" },
    .{ error.TooManyTags, .usage, "too many tags" },
    .{ error.InvalidIdentity, .usage, "invalid identity policy" },
    .{ error.DecoyInputWithDecoys, .usage, "--decoy-input needs --decoys none" },
    .{ error.IlMassMismatch, .usage, "--identity il needs I and L to carry the same fixed modifications" },
    .{ error.PeptideTooLong, .failure, "a peptide of the space is longer than 65,534 residues" },
    .{ error.PlanMismatch, .failure, "internal error: the build differs from its plan" },
    .{ error.TaggedInput, .failure, "input record already carries the decoy tag" },
    .{ error.ReportWriteFailed, .failure, "cannot write report" },
    .{ error.InputOpenFailed, .failure, "cannot open FASTA input" },
    .{ error.InputChangedDuringCheck, .failure, "an input changed between the check's two reads" },
    .{ error.RuleFileOpenFailed, .failure, "cannot open rule file" },
    .{ error.RuleFileReadFailed, .failure, "rule file read failed" },
    .{ error.RuleFileTooLarge, .usage, "rule file is too large" },
    .{ error.InvalidRuleFile, .usage, "invalid rule file" },
    .{ error.SameRuleNames, .usage, "the compared rules share a name" },
    .{ error.InvalidDefinitionFile, .usage, "invalid definition file" },
    .{ error.DefinitionFileOpenFailed, .failure, "cannot open definition file" },
    .{ error.DefinitionFileReadFailed, .failure, "definition file read failed" },
    .{ error.DefinitionFileTooLarge, .usage, "definition file is too large" },
    .{ error.ConflictingDefinition, .usage, "definition file and digest options are both specified" },
    .{ error.ReadFailed, .failure, "FASTA read failed" },
    .{ error.SequenceBeforeHeader, .failure, "sequence before FASTA header" },
    .{ error.EmptyIdentifier, .failure, "empty FASTA identifier" },
    .{ error.InvalidIdentifierByte, .failure, "invalid FASTA identifier byte" },
    .{ error.InvalidDescriptionByte, .failure, "invalid FASTA description byte" },
    .{ error.DecoyTagWithoutDefinition, .usage, "--decoy-tag needs --definition" },
    .{ error.InvalidSequenceByte, .failure, "invalid FASTA sequence byte" },
    .{ error.InputTooLarge, .failure, "input too large" },
    .{ error.CounterOverflow, .failure, "a count passed 2^64 - 1" },
    .{ error.InvalidField, .failure, "invalid tabular output field" },
    .{ error.WriteFailed, .failure, "output write failed" },
};

fn isUsageError(err: anyerror) bool {
    inline for (FAILURES) |entry| {
        if (err == entry[0]) return entry[1] == .usage;
    }
    return false;
}

fn errorText(err: anyerror) []const u8 {
    inline for (FAILURES) |entry| {
        if (err == entry[0]) return entry[2];
    }
    return @errorName(err);
}

const TestRun = struct {
    exit_code: cli.Status,
    stdout: []const u8,
    stderr: []const u8,
};

fn runForTest(args: []const []const u8, stdout_buffer: []u8, stderr_buffer: []u8) !TestRun {
    var test_args = cli.Args.init(args);
    var stdout = std.Io.Writer.fixed(stdout_buffer);
    var stderr = std.Io.Writer.fixed(stderr_buffer);

    const exit_code = try run(
        std.testing.allocator,
        std.testing.io,
        &test_args,
        "/nonexistent/zpx-scratch-parent",
        &stdout,
        &stderr,
    );
    try stdout.flush();
    try stderr.flush();

    return .{
        .exit_code = exit_code,
        .stdout = stdout.buffered(),
        .stderr = stderr.buffered(),
    };
}

// --- Tests ---

test "[unit] - [zpx]: the scratch parent is TMPDIR when set and nonempty, else /var/tmp" {
    try std.testing.expectEqualStrings("/scratch/fast", scratchParent("/scratch/fast"));
    try std.testing.expectEqualStrings("/tmp", scratchParent("/tmp"));
    try std.testing.expectEqualStrings("/var/tmp", scratchParent(""));
    try std.testing.expectEqualStrings("/var/tmp", scratchParent(null));
}

test "[unit] - [zpx]: writes help to stdout for empty and explicit help arguments" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;

    const empty_args = [_][]const u8{};
    const empty_result = try runForTest(empty_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, empty_result.exit_code);
    try std.testing.expectEqualStrings(HELP_TEXT, empty_result.stdout);
    try std.testing.expectEqualStrings("", empty_result.stderr);

    const help_args = [_][]const u8{"--help"};
    const help_result = try runForTest(help_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, help_result.exit_code);
    try std.testing.expectEqualStrings(HELP_TEXT, help_result.stdout);
    try std.testing.expectEqualStrings("", help_result.stderr);
}

test "[unit] - [zpx]: writes its version to stdout" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const version_args = [_][]const u8{"--version"};

    const result = try runForTest(version_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expect(result.stdout.len > 0);
    try std.testing.expectEqual(@as(u8, '\n'), result.stdout[result.stdout.len - 1]);
    var expected: [64]u8 = undefined;
    try std.testing.expectEqualStrings(
        try std.fmt.bufPrint(&expected, "{f}", .{zpx.version}),
        result.stdout[0 .. result.stdout.len - 1],
    );
    try std.testing.expectEqualStrings("", result.stderr);
}

test "[unit] - [zpx]: rejects unknown arguments on stderr with usage status" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const unknown_args = [_][]const u8{"--unknown"};

    const result = try runForTest(unknown_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(
        "error: unknown option: --unknown\n" ++ HELP_TEXT,
        result.stderr,
    );

    const command_args = [_][]const u8{"search"};
    const unknown_command = try runForTest(command_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, unknown_command.exit_code);
    try std.testing.expectEqualStrings("error: unknown command: search\n" ++ HELP_TEXT, unknown_command.stderr);
}

test "[unit] - [zpx]: rejects extra arguments without partial output" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const extra_args = [_][]const u8{ "--help", "extra" };

    const result = try runForTest(extra_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(
        "error: unexpected argument: extra\n" ++ HELP_TEXT,
        result.stderr,
    );
}

test "[integration] - [digest]: rejects malformed command options with usage status" {
    const cases = [_]struct {
        args: []const []const u8,
        message: []const u8,
    }{
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa" },
            .message = "error: missing rule: --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "unknown" },
            .message = "error: unknown digest profile: \"unknown\"\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "--digest",
                "trypsin",
                "--length",
                "0:4",
            },
            .message = "error: invalid length range\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "--digest",
                "trypsin",
                "--missed",
                "1",
                "--missed",
                "2",
            },
            .message = "error: repeated option: \"--missed\"\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--definition", "tests/data/digest-definition.json", "--missed", "1" },
            .message = "error: definition file and digest options are both specified\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "partial" },
            .message = "error: invalid specificity\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "none", "--missed", "1" },
            .message = "error: missed cleavages do not apply to non-specific digestion\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "tests/data/digest.fa",
                "--digest",
                "trypsin",
            },
            .message = "error: unexpected argument: \"tests/data/digest.fa\"\n",
        },
    };

    for (cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }
}

test "[cli] - [decoy]: reports usage errors and tagged input with its record" {
    const usage_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--method", "pseudo-reverse" }, .message = "error: decoy method needs a rule\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--digest", "trypsin" }, .message = "error: decoy method takes no rule\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--method", "reverse-switch", "--digest", "formic-acid" }, .message = "error: rule has no single cleavage side\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--tag", "rev " }, .message = "error: invalid decoy tag: \"rev \"\n" },
        .{ .args = &.{ "decoy", "-", "--order", "targets-first" }, .message = "error: targets-first reads its input twice and needs a path\n" },
    };
    for (usage_cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">P1\nAK\n>rev_P1\nKA\n" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const result = try runForTest(&.{ "decoy", input_path }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.failure, result.exit_code);
    var expected_buffer: [512]u8 = undefined;
    const expected = try std.fmt.bufPrint(&expected_buffer, "error: input record already carries the decoy tag: \"rev_\"\n  source: \"{f}\"\n  record: 1\n", .{std.zig.fmtString(input_path)});
    try std.testing.expectEqualStrings(expected, result.stderr);
}

test "[cli] - [check]: exits 0 for a clean database, 3 for malformed records, 2 for usage errors" {
    var stdout_buffer: [16384]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const clean = try runForTest(&.{ "check", "tests/data/decoy.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, clean.exit_code);
    try std.testing.expect(std.mem.endsWith(u8, clean.stdout, "\"valid\": true\n}\n"));
    try std.testing.expectEqualStrings("", clean.stderr);

    const malformed = try runForTest(&.{ "check", "tests/data/check-malformed.fa", "--tag", "good" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.findings, malformed.exit_code);
    try std.testing.expect(std.mem.endsWith(u8, malformed.stdout, "\"valid\": false\n}\n"));
    try std.testing.expectEqualStrings("", malformed.stderr);

    const usage_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{"check"}, .message = "error: missing FASTA input\n" },
        .{ .args = &.{ "check", "-", "--decoy-input", "-" }, .message = "error: standard input given for more than one input\n" },
        .{ .args = &.{ "check", "tests/data/decoy.fa", "--tag", "rev " }, .message = "error: invalid decoy tag: \"rev \"\n" },
    };
    for (usage_cases) |case| {
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }

    const missing = try runForTest(&.{ "check", "tests/data/missing.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.failure, missing.exit_code);
    try std.testing.expectEqualStrings("", missing.stdout);
    try std.testing.expectEqualStrings("error: cannot open FASTA input\n  source: \"tests/data/missing.fa\"\n  cause: FileNotFound\n", missing.stderr);
}

test "[cli] - [mods]: explains a modification, and reports usage errors with status 2" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const explained = try runForTest(&.{ "mods", "--explain", "UNIMOD:21" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, explained.exit_code);
    try std.testing.expect(std.mem.startsWith(u8, explained.stdout, "term: UNIMOD:21\naccession: 21\nname: Phospho\ndelta: 79.966330887\n"));
    try std.testing.expectEqualStrings("", explained.stderr);
    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{"mods"}, .message = "error: missing --list, --explain, or --mass\n" },
        .{ .args = &.{ "mods", "--mass", "1", "--combinations", "3" }, .message = "error: --combinations must be 1 or 2: \"3\"\n" },
        .{ .args = &.{ "mods", "--explain", "Oxidised" }, .message = "error: unknown modification: \"Oxidised\"\n" },
    };
    for (cases) |case| {
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }
}

test "[cli] - [space]: writes counts, and reports usage errors with status 2" {
    var stdout_buffer: [512]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const counts = try runForTest(&.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, counts.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=50\toccurrences=9\tskipped=0\tpeptidoforms=9\ttargets=7\tdecoys=7\tcollisions=3\n", counts.stdout);
    try std.testing.expectEqualStrings("", counts.stderr);

    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--identity", "loose" }, .message = "error: invalid identity policy\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--decoy-input", "tests/data/decoy-decoys.fa" }, .message = "error: --decoy-input needs --decoys none\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--fixed", "[+1]@L" }, .message = "error: --identity il needs I and L to carry the same fixed modifications\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "formic-acid" }, .message = "error: rule has no single cleavage side\n" },
    };
    for (cases) |case| {
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings(case.message, result.stderr);
        try std.testing.expectEqualStrings("", result.stdout);
    }
}

test "[cli] - [profile listing]: writes canonical semantic and source metadata" {
    var stdout_buffer: [32768]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--list" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expect(std.mem.startsWith(
        u8,
        result.stdout,
        "name\tkind\tsummary\tevidence\n" ++
            "trypsin\tcontext\tafter KR; block P; allow WKP and MRP\t",
    ));
    try std.testing.expect(std.mem.indexOf(
        u8,
        result.stdout,
        "Pyteomics expasy_rules:pyteomics:trypsin@5.0.2",
    ) != null);
}

test "[cli] - [profile inspection]: writes the resolved rule, policy, and evidence" {
    var stdout_buffer: [4096]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--explain", "trypsin-no-proline" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expectEqualStrings(
        "profile: trypsin-no-proline\n" ++
            "summary: after KR; no next-residue restriction\n" ++
            "rule:\n" ++
            "  kind: pockets\n" ++
            "  direction: after\n" ++
            "  cut: [KR]\n" ++
            "  restrict: []\n" ++
            "policy:\n" ++
            "  specificity: selected per run: full (default), semi, or none\n" ++
            "  terminal: implicit protein ends; no terminal cleavage site or empty peptide\n" ++
            "  missed: maximum N; emits spans with 0 through N internal sites; not applied to non-specific spans\n" ++
            "  length: inclusive bounds supplied to the digest command\n" ++
            "  normalization: ASCII lowercase is uppercased\n" ++
            "  alphabet: literal A-Z residues; ambiguity is not expanded\n" ++
            "  coordinates: zero-based half-open [start,end)\n" ++
            "  order: input record, then increasing start, then increasing end\n" ++
            "evidence:\n" ++
            "  [0]\n" ++
            "    class: project_owned\n" ++
            "    relation: exact\n" ++
            "    source: project\n" ++
            "    selector: project:trypsin_p\n" ++
            "    revision: zpx\n" ++
            "    expression: cut after KR\n" ++
            "    note: \n" ++
            "  [1]\n" ++
            "    class: implementation_exact\n" ++
            "    relation: equivalent\n" ++
            "    source: Pyteomics psims_rules\n" ++
            "    selector: Trypsin/P\n" ++
            "    revision: 5.0.2\n" ++
            "    expression: (?<=[KR])\n" ++
            "    note: root terminal policy is explicit\n" ++
            "  [2]\n" ++
            "    class: peer_comparator\n" ++
            "    relation: equivalent\n" ++
            "    source: Sage adapter\n" ++
            "    selector: sage:trypsin_p\n" ++
            "    revision: v0.15.0-beta.2@df921995\n" ++
            "    expression: cut after KR; no suffix restriction\n" ++
            "    note: Sage additionally deduplicates peptide strings per protein\n",
        result.stdout,
    );
}

test "[cli] - [profile inspection]: explains a definition file with every setting explicit" {
    var stdout_buffer: [8192]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--explain", "--definition", "tests/data/digest-definition.json" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expect(std.mem.startsWith(u8, result.stdout, "profile: trypsin\n"));
    try std.testing.expect(std.mem.endsWith(
        u8,
        result.stdout,
        "settings:\n  specificity: semi\n  missed: 2\n  length: 7:50\n  initiator_met: true\n  ambiguity: skip\n",
    ));
}

test "[cli] - [profile inspection]: rejects unknown names without output" {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--explain", "unknown" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings("error: unknown digest profile: \"unknown\"\n", result.stderr);
}

test "[failure] - [digest diagnostics]: reports FASTA positions and file errors" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = "" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);

    const cases = [_]struct { input: []const u8, message: []const u8, location: []const u8 }{
        .{ .input = "\n \tAC\n", .message = "sequence before FASTA header", .location = ":2:3\n" },
        .{ .input = ">id\r\n \tAc* \r\n", .message = "invalid FASTA sequence byte", .location = ":2:5\n  byte: 0x2a\n" },
        .{ .input = ">bad\x7f\nA\n", .message = "invalid FASTA identifier byte", .location = ":1:5\n  byte: 0x7f\n" },
        .{ .input = "\n> \t\n", .message = "empty FASTA identifier", .location = ":2:4\n" },
        .{ .input = ">first\r\nAK\r\n>next\r\nAT\x00\r\n", .message = "invalid FASTA sequence byte", .location = ":4:3\n  byte: 0x00\n" },
        .{ .input = ">id\nA\xc3", .message = "invalid FASTA sequence byte", .location = ":2:2\n  byte: 0xc3\n" },
    };
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [1024]u8 = undefined;
    var expected_buffer: [1024]u8 = undefined;
    for (cases) |case| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = case.input });
        const result = try runForTest(&.{ "digest", input_path, "--digest", "trypsin", "--format", "count" }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        const expected = try std.fmt.bufPrint(&expected_buffer, "error: {s}\n  source: \"{f}\"{s}", .{ case.message, std.zig.fmtString(input_path), case.location });
        try std.testing.expectEqualStrings(expected, result.stderr);
    }

    try directory.dir.deleteFile(std.testing.io, "input.fa");
    const file_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "digest", input_path, "--digest", "trypsin" }, .message = "cannot open FASTA input" },
        .{ .args = &.{ "rules", "--explain", "--rule-file", input_path }, .message = "cannot open rule file" },
    };
    for (file_cases) |case| {
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        const expected = try std.fmt.bufPrint(&expected_buffer, "error: {s}\n  source: \"{f}\"\n  cause: FileNotFound\n", .{ case.message, std.zig.fmtString(input_path) });
        try std.testing.expectEqualStrings(expected, result.stderr);
    }
}

test "[failure] - [digest diagnostics]: identifies invalid rule fields and JSON positions" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = "" });
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"diagnostic","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const cases = [_]struct { document: []const u8, detail: []const u8 }{
        .{ .document = "{\n]", .detail = ":2:1\n  cause: SyntaxError\n" },
        .{ .document = "[]", .detail = "\n  field: \"$\"\n  detail: expected an object\n" },
        .{ .document = "{}", .detail = "\n  field: \"schema\"\n  detail: required field\n" },
        .{ .document = prefix ++ "\"kind\":\"regex\"}", .detail = "\n  field: \"kind\"\n  detail: expected pockets, context, or no_cleavage\n" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":true}]}", .detail = "\n  field: \"accept[0].before\"\n  detail: expected an array\n" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[\"k\"]}]}", .detail = "\n  field: \"accept[0].before[0]\"\n  detail: expected at most 26 uppercase A-Z bytes\n" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"anchor\":\"start\"}]}", .detail = "\n  field: \"accept[0].anchor\"\n  detail: start requires a nonempty before array\n" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{}],\"reject\":[{\"reject\":[]}]}", .detail = "\n  field: \"reject[0].reject\"\n  detail: unknown field\n" },
        .{ .document = prefix ++ "\"kind\":\"no_cleavage\",\"bad\\nfield\":true}", .detail = "\n  field: \"[\\\"bad\\\\nfield\\\"]\"\n  detail: unknown field\n" },
        .{ .document = prefix ++ "\"kind\":\"no_cleavage\",\"" ++ "x" ** 129 ++ "\":true}", .detail = "\n  field: \"" ++ "x" ** 128 ++ "\" (truncated)\n  detail: unknown field\n" },
    };
    for (cases) |case| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = case.document });
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [1024]u8 = undefined;
        const result = try runForTest(&.{ "rules", "--explain", "--rule-file", rule_path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        var expected_buffer: [1024]u8 = undefined;
        const expected = try std.fmt.bufPrint(&expected_buffer, "error: invalid rule file\n  source: \"{f}\"{s}", .{ std.zig.fmtString(rule_path), case.detail });
        try std.testing.expectEqualStrings(expected, result.stderr);
    }
}

test "[cli] - [profile inspection]: explains each custom rule kind without FASTA input" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = "" });
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"inspection","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const cases = [_]struct { fields: []const u8, kind: []const u8, rule: []const u8 }{
        .{ .fields = "\"kind\":\"pockets\",\"direction\":\"before\",\"cut\":\"DP\",\"restrict\":\"P\"}", .kind = "pockets", .rule = "  direction: before\n  cut: [DP]\n  restrict: [P]\n" },
        .{ .fields = "\"kind\":\"context\",\"accept\":[{\"before\":[\"K\"],\"reject\":[{\"after\":[\"P\"]}]}],\"reject\":[{\"before\":[\"K\",\"D\"]}]}", .kind = "context", .rule = "  accept[0]: before=[[K]] after=[] anchor=none\n  accept[0].reject[0]: before=[] after=[[P]] anchor=none\n  reject[0]: before=[[K],[D]] after=[] anchor=none\n" },
        .{ .fields = "\"kind\":\"no_cleavage\"}", .kind = "no_cleavage", .rule = "" },
    };
    const policy_and_evidence =
        "policy:\n" ++
        "  specificity: selected per run: full (default), semi, or none\n" ++
        "  terminal: implicit protein ends; no terminal cleavage site or empty peptide\n" ++
        "  missed: maximum N; emits spans with 0 through N internal sites; not applied to non-specific spans\n" ++
        "  length: inclusive bounds supplied to the digest command\n" ++
        "  normalization: ASCII lowercase is uppercased\n" ++
        "  alphabet: literal A-Z residues; ambiguity is not expanded\n" ++
        "  coordinates: zero-based half-open [start,end)\n" ++
        "  order: input record, then increasing start, then increasing end\n" ++
        "evidence:\n" ++
        "  [0]\n" ++
        "    class: project_owned\n" ++
        "    relation: exact\n" ++
        "    source: project\n" ++
        "    selector: custom\n" ++
        "    revision: zpx\n" ++
        "    expression: bounded pockets, contexts, or no cleavage\n" ++
        "    note: executable custom input; no comparator is implied\n";
    for (cases) |case| {
        const document = try std.mem.concat(std.testing.allocator, u8, &.{ prefix, case.fields });
        defer std.testing.allocator.free(document);
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = document });
        var stdout_buffer: [4096]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(&.{ "rules", "--explain", "--rule-file", rule_path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.success, result.exit_code);
        try std.testing.expectEqualStrings("", result.stderr);
        var expected_buffer: [4096]u8 = undefined;
        const expected = try std.fmt.bufPrint(
            &expected_buffer,
            "profile: inspection\nsummary: user-supplied bounded rule\nrule:\n  kind: {s}\n{s}{s}{s}",
            .{
                case.kind,
                case.rule,
                if (std.mem.eql(u8, case.kind, "context"))
                    "  context order: nearest to the bond first on each side\n" ++
                        "  example: MQD|A uses before=[[D],[Q],[M]] after=[[A]]\n" ++
                        "  anchor=start requires before to reach the protein start\n" ++
                        "  rejection: local reject blocks its accept alternative; global reject blocks every alternative\n" ++
                        "  example: a second accept for WK|P permits that cut despite a local reject for K|P, but a global reject for K|P blocks it\n"
                else
                    "",
                policy_and_evidence,
            },
        );
        try std.testing.expectEqualStrings(expected, result.stdout);
    }
}

test "[cli] - [profile inspection]: renders context and no-cleavage rules" {
    var stdout_buffer: [8192]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;

    const context_args = [_][]const u8{ "rules", "--explain", "trypsin" };
    const context_result = try runForTest(context_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, context_result.exit_code);
    try std.testing.expectEqualStrings("", context_result.stderr);
    try std.testing.expect(std.mem.indexOf(
        u8,
        context_result.stdout,
        "summary: after KR; block P; allow WKP and MRP\nrule:\n" ++
            "  kind: context\n" ++
            "  accept[0]: before=[[KR]] after=[] anchor=none\n" ++
            "  accept[0].reject[0]: before=[[KR]] after=[[P]] anchor=none\n",
    ) != null);

    const no_cleavage_args = [_][]const u8{ "rules", "--explain", "no-cleavage" };
    const no_cleavage_result = try runForTest(no_cleavage_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, no_cleavage_result.exit_code);
    try std.testing.expectEqualStrings("", no_cleavage_result.stderr);
    try std.testing.expect(std.mem.indexOf(
        u8,
        no_cleavage_result.stdout,
        "summary: no internal cleavage sites\nrule:\n  kind: no_cleavage\n",
    ) != null);
}

test "[cli] - [profile inspection]: accepts residue flags and rejects digestion options" {
    var stdout_buffer: [4096]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const valid = try runForTest(
        &.{ "rules", "--explain", "--cut-after", "KR", "--restrict", "P" },
        &stdout_buffer,
        &stderr_buffer,
    );
    try std.testing.expectEqual(cli.Status.success, valid.exit_code);
    try std.testing.expectEqualStrings("", valid.stderr);
    try std.testing.expect(std.mem.startsWith(
        u8,
        valid.stdout,
        "profile: custom\n" ++
            "summary: user-supplied bounded rule\nrule:\n" ++
            "  kind: pockets\n  direction: after\n  cut: [KR]\n  restrict: [P]\n",
    ));
    for ([_][]const []const u8{
        &.{ "rules", "--explain", "--cut-before", "D", "input.fa" },
        &.{ "rules", "--explain", "--cut-before", "D", "--missed", "1" },
        &.{ "rules", "--explain", "--cut-before", "D", "--length", "1:10" },
        &.{ "rules", "--explain", "--cut-before", "D", "--format", "count" },
        &.{ "rules", "--explain", "--cut-before", "D", "--specificity", "semi" },
        &.{ "rules", "--explain", "--cut-before", "D", "--initiator-met" },
    }) |args| {
        const invalid = try runForTest(args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, invalid.exit_code);
        try std.testing.expectEqualStrings("", invalid.stdout);
        try std.testing.expectEqualStrings("error: --explain takes a rule alone, or a definition file\n", invalid.stderr);
    }
}

test "[cli] - [digest]: executes and rejects bounded custom rules" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const custom_args = [_][]const u8{
        "digest",
        "tests/data/digest.fa",
        "--cut-after",
        "K",
        "--format",
        "count",
    };
    const custom_result = try runForTest(custom_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, custom_result.exit_code);
    try std.testing.expectEqualStrings("records=4\tresidues=19\tsites=4\toccurrences=7\n", custom_result.stdout);
    try std.testing.expectEqualStrings("", custom_result.stderr);

    const conflict_args = [_][]const u8{
        "digest",
        "tests/data/digest.fa",
        "--digest",
        "trypsin",
        "--cut-after",
        "K",
    };
    const conflict_result = try runForTest(conflict_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, conflict_result.exit_code);
    try std.testing.expectEqualStrings(
        "error: profile and custom rule are both specified\n",
        conflict_result.stderr,
    );

    const invalid_args = [_][]const u8{
        "digest",
        "tests/data/digest.fa",
        "--cut-after",
        "k",
    };
    const invalid_result = try runForTest(invalid_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, invalid_result.exit_code);
    try std.testing.expectEqualStrings("error: custom rule has invalid residue set\n", invalid_result.stderr);
}

test "[cli] - [digest]: loads a bounded versioned rule file" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "input.fa",
        .data = ">protein\nAAKRR\n",
    });
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "rule.json",
        .data =
        \\{"schema":"zpx.rule.v1","name":"fixture","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"KR"}
        ,
    });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);

    const args = [_][]const u8{
        "digest",
        input_path,
        "--rule-file",
        rule_path,
        "--format",
        "count",
    };
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings(
        "records=1\tresidues=5\tsites=2\toccurrences=3\n",
        result.stdout,
    );
    try std.testing.expectEqualStrings("", result.stderr);
}

test "[cli] - [rule comparison]: reports the bonds only one rule cuts, with context, and counts them" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const rows = try runForTest(&.{ "rules", "--compare", "trypsin", "trypsin-no-proline", "tests/data/digest-profiles.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, rows.exit_code);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tbond\tcut_by\tcontext\n" ++
            "1\tprofile-differences\t3\ttrypsin-no-proline\tAAK|PAKR\n",
        rows.stdout,
    );
    try std.testing.expectEqualStrings("", rows.stderr);

    const counts = try runForTest(&.{ "rules", "--compare", "trypsin", "trypsin-no-proline", "tests/data/digest-profiles.fa", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, counts.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=23\tfirst_sites=4\tsecond_sites=5\tfirst_only=0\tsecond_only=1\n", counts.stdout);

    // A rule file stands in for a profile when its path has a slash.
    const file = try runForTest(&.{ "rules", "--compare", "tests/data/digest-rule-pockets.json", "trypsin-no-proline", "tests/data/digest-profiles.fa", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, file.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=23\tfirst_sites=2\tsecond_sites=5\tfirst_only=0\tsecond_only=3\n", file.stdout);
}

test "[cli] - [rule comparison]: rejects incomplete and unknown requests with usage status" {
    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{"rules"}, .message = "error: missing --list, --explain, or --compare\n" },
        .{ .args = &.{ "rules", "trypsin" }, .message = "error: unexpected argument: \"trypsin\"\n" },
        .{ .args = &.{ "rules", "--list", "extra" }, .message = "error: unexpected argument: \"extra\"\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin" }, .message = "error: --compare takes two rules, then INPUT\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low" }, .message = "error: missing FASTA input\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "Trypsin", "tests/data/digest.fa" }, .message = "error: unknown digest profile: \"Trypsin\"\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "--format", "fasta" }, .message = "error: invalid output format\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "--format", "tsv", "--format", "count" }, .message = "error: repeated option: \"--format\"\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "tests/data/digest.fa" }, .message = "error: unexpected argument: \"tests/data/digest.fa\"\n" },
        .{ .args = &.{ "digest", "--list-profiles" }, .message = "error: unknown option: \"--list-profiles\"\n" },
    };
    for (cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }
}
