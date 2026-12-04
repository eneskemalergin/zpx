//! The `zpx` command line through `cli.run`: usage and syntax errors and their exit statuses, the
//! line each library failure prints with its code and hint, the help and version texts, and the
//! refusals a command makes while it parses its arguments, before any job runs. A fuzz target
//! feeds mutated argument lists to each command's grammar and checks that every parse gives a
//! request, or a syntax error that names one of the arguments given.

const std = @import("std");

const zpx = @import("zpx");
const Failure = zpx.failure.Failure;
const fuzz = @import("fuzz");
const cli = @import("main").cli;
const check_command = @import("main").check_command;
const decoy_command = @import("main").decoy_command;
const digest_command = @import("main").digest_command;
const mods_command = @import("main").mods_command;
const rules_command = @import("main").rules_command;
const space_command = @import("main").space_command;

const FIXTURE_PATH = "tests/data/decoy.fa";

test "[unit] - [failures]: the limits a failure's text states are the library's constants" {
    const Limit = struct { err: anyerror, stated: []const u8 };
    const limits = [_]Limit{
        .{ .err = error.TooManyInputs, .stated = std.fmt.comptimePrint("more than {d} inputs", .{zpx.streams.MAX_INPUTS}) },
        .{ .err = error.TooManyModifications, .stated = std.fmt.comptimePrint("{d} fixed or {d} variable", .{ zpx.mods.MAX_DECLARATIONS, zpx.mods.MAX_DECLARATIONS }) },
        .{ .err = error.InvalidVariableLimit, .stated = std.fmt.comptimePrint("0 to {d}", .{zpx.mods.MAX_VARIABLE_LIMIT}) },
        .{ .err = error.InvalidEntrapmentCopies, .stated = std.fmt.comptimePrint("1 to {d}", .{zpx.decoy.MAX_ENTRAPMENT_COPIES}) },
        .{ .err = error.InvalidTag, .stated = std.fmt.comptimePrint("1 to {d} bytes", .{zpx.decoy.MAX_TAG_LEN}) },
        .{ .err = error.PeptideTooLong, .stated = std.fmt.comptimePrint("{d},{d:0>3} residues", .{ zpx.mods.MAX_PEPTIDE_LEN / 1000, zpx.mods.MAX_PEPTIDE_LEN % 1000 }) },
        .{ .err = error.RuleFileTooLarge, .stated = std.fmt.comptimePrint("{d} MiB", .{zpx.rules.MAX_BYTES >> 20}) },
        .{ .err = error.DefinitionFileTooLarge, .stated = std.fmt.comptimePrint("{d} MiB", .{zpx.definition.MAX_BYTES >> 20}) },
        .{ .err = error.TooManyRecords, .stated = "more than 4,294,967,295 records" },
    };
    for (limits) |limit| {
        const text = zpx.failure.describe(limit.err).?.template;
        if (std.mem.indexOf(u8, text, limit.stated) == null) {
            std.debug.print("{s}: \"{s}\" does not state \"{s}\"\n", .{ @errorName(limit.err), text, limit.stated });
            return error.TestUnexpectedResult;
        }
    }
}

test "[unit] - [failures]: every error a command can return has a row of the catalog" {
    var missing: usize = 0;
    inline for (cli.COMMANDS) |entry| {
        const Return = @typeInfo(@TypeOf(entry[1])).@"fn".return_type.?;
        const errors = @typeInfo(@typeInfo(Return).error_union.error_set).error_set orelse @compileError("an open error set: " ++ entry[0]);
        inline for (errors) |each| {
            if (zpx.failure.describe(@field(anyerror, each.name)) == null) {
                std.debug.print("zpx {s} can return {s}, which has no row\n", .{ entry[0], each.name });
                missing += 1;
            }
        }
    }
    try std.testing.expectEqual(@as(usize, 0), missing);
}

const TestRun = struct {
    exit_code: cli.Status,
    stdout: []const u8,
    stderr: []const u8,
};

fn runForTest(args: []const []const u8, stdout_buffer: []u8, stderr_buffer: []u8) !TestRun {
    var stdout = std.Io.Writer.fixed(stdout_buffer);
    var stderr = std.Io.Writer.fixed(stderr_buffer);

    const exit_code = cli.run(std.testing.allocator, std.testing.io, args, "/nonexistent/zpx-scratch-parent", &stdout, null, &stderr);
    try stdout.flush();
    try stderr.flush();

    return .{
        .exit_code = exit_code,
        .stdout = stdout.buffered(),
        .stderr = stderr.buffered(),
    };
}

fn expectUsageRefusal(args: []const []const u8, message: []const u8) !void {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const result = try runForTest(args, &stdout_buffer, &stderr_buffer);
    errdefer std.debug.print("args: {f}\n", .{std.json.fmt(args, .{})});
    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(message, result.stderr);
}

test "[cli] - [syntax]: each syntax error exits 2 with its own text" {
    const fa = "tests/data/digest.fa";
    const cases = [_]struct { args: []const []const u8, stderr: []const u8 }{
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--bogus" }, .stderr = "zpx: usage error: unknown option --bogus [usage.unknown-option]\n" },
        .{ .args = &.{ "digest", fa, "--digest" }, .stderr = "zpx: usage error: --digest needs a value [usage.missing-value]\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--digest", "lys-c" }, .stderr = "zpx: usage error: --digest given twice [usage.repeated-option]\n" },
        .{ .args = &.{ "space", fa, "--digest", "trypsin", "--in-memory", "--in-memory" }, .stderr = "zpx: usage error: --in-memory given twice [usage.repeated-option]\n" },
        .{ .args = &.{ "digest", fa, "extra.fa", "--digest", "trypsin" }, .stderr = "zpx: usage error: unexpected argument extra.fa; only one INPUT is read [usage.unexpected-argument]\n" },
        .{ .args = &.{ "mods", "--list", "extra" }, .stderr = "zpx: usage error: unexpected argument extra [usage.unexpected-argument]\n" },
        .{ .args = &.{"check"}, .stderr = "zpx: usage error: no FASTA input given [usage.missing-input]\n" },
        .{ .args = &.{ "decoy", fa, "--order", "sideways" }, .stderr = "zpx: --order sideways: settings error: expected interleaved, targets-first, or decoys-only [settings.choice]\n" },
        .{ .args = &.{ "decoy", fa, "--method", "shuffle", "--seed", "1x" }, .stderr = "zpx: --seed 1x: settings error: expected a non-negative integer [settings.number]\n" },
        .{ .args = &.{ "mods", "--mass", "1", "--tolerance", "x" }, .stderr = "zpx: --tolerance x: settings error: expected daltons, with at most nine decimals [settings.mass-text]\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--length", "1:2:3" }, .stderr = "zpx: --length 1:2:3: settings error: expected MIN:MAX, such as 7:50 or 7: [settings.length]\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--length", "0:" }, .stderr = "zpx: --length 0:: settings error: expected a positive integer [settings.length]\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--ambiguity", "keep" }, .stderr = "zpx: --ambiguity keep: settings error: expected skip or reject [settings.choice]\n" },
        .{ .args = &.{ "rules", "--explain", "trypsin", "extra" }, .stderr = "zpx: usage error: unexpected argument extra [usage.unexpected-argument]\n" },
        .{ .args = &.{ "mods", "--list", "--combinations", "2" }, .stderr = "zpx: usage error: --combinations needs --mass [usage.needs]\n" },
        .{ .args = &.{ "space", fa, "--digest", "trypsin", "--mass", "1:x" }, .stderr = "zpx: --mass 1:x: settings error: expected MIN:MAX in daltons, with at most nine decimals [settings.mass-text]\n" },
        .{ .args = &.{"mods"}, .stderr = "zpx: usage error: choose one of --list, --explain, or --mass [usage.mode]\n" },
        .{ .args = &.{ "mods", "--list", "--mass", "1" }, .stderr = "zpx: usage error: --list and --mass given together; choose one [usage.mode]\n" },
        .{ .args = &.{ "mods", "--list", "--tolerance", "1" }, .stderr = "zpx: usage error: --tolerance needs --mass [usage.needs]\n" },
        .{ .args = &.{"rules"}, .stderr = "zpx: usage error: choose one of --list, --explain, or --compare [usage.mode]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin" }, .stderr = "zpx: usage error: --compare takes two rules, then INPUT [usage.mode]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "--format", "count", "x.fa" }, .stderr = "zpx: usage error: --compare takes two rules, then INPUT [usage.mode]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "-" }, .stderr = "zpx: usage error: --compare takes two rules, then INPUT [usage.mode]\n" },
        .{ .args = &.{ "rules", "--compar", "trypsin", "lys-c", "x.fa" }, .stderr = "zpx: usage error: unknown option --compar; did you mean --compare? [usage.unknown-option]\n" },
        .{ .args = &.{ "rules", "--lst" }, .stderr = "zpx: usage error: unknown option --lst; did you mean --list? [usage.unknown-option]\n" },
        .{ .args = &.{ "rules", "--bogus" }, .stderr = "zpx: usage error: unknown option --bogus [usage.unknown-option]\n" },
        .{ .args = &.{ "rules", "--explain", "--digest", "trypsin", "--missed", "1" }, .stderr = "zpx: usage error: --explain takes a rule alone, or a definition file [usage.not-applicable]\n" },
        .{ .args = &.{ "digest", fa }, .stderr = "zpx: usage error: no rule given; use --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES [usage.missing-rule]\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--cut-after", "K" }, .stderr = "zpx: usage error: --digest and --cut-after given together; choose one rule [usage.conflict]\n" },
        .{ .args = &.{ "digest", fa, "--definition", "tests/data/digest-definition.json", "--missed", "1" }, .stderr = "zpx: usage error: --missed given with --definition; the file states the settings [usage.conflict]\n" },
        .{ .args = &.{ "decoy", fa, "--digest", "trypsin" }, .stderr = "zpx: usage error: --method reverse takes no rule; got --digest [usage.not-applicable]\n" },
        .{ .args = &.{ "decoy", fa, "--method", "reverse-switch" }, .stderr = "zpx: usage error: --method reverse-switch needs a rule [usage.missing-rule]\n" },
        .{ .args = &.{ "decoy", fa, "--seed", "1" }, .stderr = "zpx: usage error: --seed applies only to --method shuffle and entrapment [usage.not-applicable]\n" },
        .{ .args = &.{ "decoy", fa, "--method", "pseudo-reverse", "--digest", "trypsin", "--keep-initiator" }, .stderr = "zpx: usage error: --keep-initiator applies only to reverse and shuffle; got pseudo-reverse [usage.not-applicable]\n" },
        .{ .args = &.{ "decoy", fa, "--entrapment-tag", "e_" }, .stderr = "zpx: usage error: --entrapment-tag needs --entrapment-copies [usage.needs]\n" },
        .{ .args = &.{ "decoy", fa, "--overlap", "tests/data/decoy-overlap.json" }, .stderr = "zpx: usage error: --overlap needs --report [usage.needs]\n" },
        .{ .args = &.{ "check", fa, "--decoy-tag", "rev_" }, .stderr = "zpx: usage error: --decoy-tag needs --definition [usage.needs]\n" },
    };
    for (cases) |case| {
        try expectUsageRefusal(case.args, case.stderr);
    }
}

test "[cli] - [errors]: each failure prints one line, where, its fault, what, and its code, and a hint where its fix is known" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const files = [_][2][]const u8{
        .{ "seq.fa", ">P1\nMK\n>P2\nAAA\nMS1GK\n" },
        .{ "idbyte.fa", ">P1\nMK\n>P2\nAA\n>P\x01Q x\nKK\n" },
        .{ "emptyid.fa", ">P1\nMK\n>P2\nAA\n> \nKK\n" },
        .{ "desc.fa", ">P1\nMK\n>P2\nAA\n>P3 de\x07sc\nKK\n" },
        .{ "nohead.fa", "MK\n" },
        .{ "tagged.fa", ">rev_P1\nMK\n" },
        .{ "def2.json", "{\"schema\":\"zpx.definition.v3\",\n \"missed\":\"two\",\"rule\":\"trypsin\"}" },
        .{ "def.json", "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"length\":{\"min\":5,\"max\":3}}" },
        .{ "custom.json", "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\n\"cut\":\"K\",\n  \"kind\": \"regex\"}" },
        .{ "mods.json", "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"fixed\":[\"[Carbamidomethyl]@C\",\"[Acetyl]@C\"]}" },
        .{ "same-a.json", "{\"schema\":\"zpx.rule.v1\",\"name\":\"same\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\"}" },
        .{ "same-b.json", "{\"schema\":\"zpx.rule.v1\",\"name\":\"same\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"R\"}" },
        .{ "lead.fa", "> P\x01Q x\nKK\n" },
        .{ "wide.fa", ">" ++ "\u{20ac}" ** 30 ++ "\nM1K\n" },
    };
    for (files) |file| try directory.dir.writeFile(std.testing.io, .{ .sub_path = file[0], .data = file[1] });
    const protein = try allocator.alloc(u8, 66_000);
    defer allocator.free(protein);
    @memset(protein, 'A');
    const long = try std.mem.concat(allocator, u8, &.{ ">short\nMK\n>long\n", protein, "\n" });
    defer allocator.free(long);
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "long.fa", .data = long });
    const big = try allocator.alloc(u8, zpx.rules.MAX_BYTES + 1);
    defer allocator.free(big);
    @memset(big, ' ');
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "big.json", .data = big });
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const dir_slash = try std.fmt.allocPrint(allocator, "{s}/", .{dir});
    defer allocator.free(dir_slash);

    const Case = struct { args: []const []const u8, status: cli.Status, stderr: []const u8 };
    const cases = [_]Case{
        .{ .args = &.{ "digest", "%seq.fa", "--digets", "trypsin" }, .status = .usage, .stderr = "zpx: usage error: unknown option --digets; did you mean --digest? [usage.unknown-option]\n" },
        .{ .args = &.{ "decoy", "%seq.fa", "--method", "shuffle", "--digest", "trypsin" }, .status = .usage, .stderr = "zpx: usage error: --method shuffle takes no rule; got --digest [usage.not-applicable]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--definition", "tests/data/space-definition-decoys.json", "--decoys", "none" }, .status = .usage, .stderr = "zpx: usage error: --decoys given, and the definition file states it [usage.conflict]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--digest", "trypsin", "--format", "mzpithos" }, .status = .usage, .stderr = "zpx: usage error: --format mzpithos needs --output [usage.needs]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--digest", "trypsin", "--output", "%space.mzpithos" }, .status = .usage, .stderr = "zpx: usage error: --output applies only to --format mzpithos [usage.not-applicable]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", "-" }, .status = .usage, .stderr = "zpx: usage error: --output needs a regular file or a path that names nothing yet; got - [usage.output]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", "tests/data" }, .status = .usage, .stderr = "zpx: usage error: --output needs a regular file or a path that names nothing yet; got tests/data [usage.output]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--format", "bogus" }, .status = .usage, .stderr = "zpx: --format bogus: settings error: expected tsv, fasta, count, or forms [settings.choice]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--missed", "two" }, .status = .usage, .stderr = "zpx: --missed two: settings error: expected a non-negative integer [settings.number]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--max-variable", "9", "--format", "count" }, .status = .usage, .stderr = "zpx: --max-variable 9: settings error: expected 0 to 5 [settings.range]\n" },
        .{ .args = &.{ "decoy", "%seq.fa", "--digest", "trypsin", "--entrapment-copies", "40" }, .status = .usage, .stderr = "zpx: --entrapment-copies 40: settings error: expected 1 to 16 [settings.range]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--length", "5" }, .status = .usage, .stderr = "zpx: --length 5: settings error: expected MIN:MAX, such as 7:50 or 7: [settings.length]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--length", "9:3" }, .status = .usage, .stderr = "zpx: --length 9:3: settings error: the minimum is above the maximum [settings.length]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--mass", "1.0000000001:" }, .status = .usage, .stderr = "zpx: --mass 1.0000000001:: settings error: expected MIN:MAX in daltons, with at most nine decimals [settings.mass-text]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--mass", "900:500" }, .status = .usage, .stderr = "zpx: --mass 900:500: settings error: the minimum is above the maximum [settings.mass-range]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsine" }, .status = .usage, .stderr = "zpx: --digest trypsine: settings error: no profile has this name; did you mean trypsin? [settings.profile]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--cut-after", "K1" }, .status = .usage, .stderr = "zpx: --cut-after K1: settings error: '1' is no residue; residues are A to Z [settings.residues]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--cut-after", "K", "--cut-before", "R" }, .status = .usage, .stderr = "zpx: settings error: --cut-after and --cut-before given together; a custom rule cuts on one side [settings.residues]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--cut-after", "", "--cut-before", "K" }, .status = .usage, .stderr = "zpx: settings error: --cut-after and --cut-before given together; a custom rule cuts on one side [settings.residues]\n" },
        .{ .args = &.{ "decoy", "%seq.fa", "--method", "reverse-switch", "--digest", "formic-acid" }, .status = .usage, .stderr = "zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin", "%seq.fa" }, .status = .usage, .stderr = "zpx: settings error: both compared rules are named trypsin [settings.same-rule]\n" },
        .{ .args = &.{ "rules", "--compare", "%same-a.json", "%same-b.json", "%seq.fa" }, .status = .usage, .stderr = "zpx: settings error: both compared rules are named same [settings.same-rule]\n" },
        .{ .args = &.{ "mods", "--explain", "--list", "--mass", "1" }, .status = .usage, .stderr = "zpx: usage error: --explain and --mass given together; choose one [usage.mode]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--definition", "--digest", "--missed", "1" }, .status = .usage, .stderr = "zpx: usage error: --missed given with --definition; the file states the settings [usage.conflict]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--definition", "%def.json", "--length", "7:", "--digest", "trypsin" }, .status = .usage, .stderr = "zpx: usage error: --length given with --definition; the file states the settings [usage.conflict]\n" },
        .{ .args = &.{ "decoy", "%seq.fa", "--digest", "formic-acid", "--method", "reverse-switch", "--tag", "--digest" }, .status = .usage, .stderr = "zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--specificity", "none", "--missed", "1" }, .status = .usage, .stderr = "zpx: --missed 1: settings error: missed cleavages do not apply to --specificity none [settings.missed]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]M", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Oxidation]M: settings error: expected [TERM]@POSITIONS, such as [Oxidation]@M [settings.modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Formula:C2H3NQ]@K", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Formula:C2H3NQ]@K: settings error: expected elements with counts, such as Formula:C2H3NO [settings.formula]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxydation]@M", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Oxydation]@M: settings error: no Unimod record has this name; did you mean Oxidation? [settings.unknown-modification]\n" },
        .{ .args = &.{ "mods", "--explain", "Oxydation" }, .status = .usage, .stderr = "zpx: --explain Oxydation: settings error: no Unimod record has this name; did you mean Oxidation? [settings.unknown-modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Carbamidomethyl]@C", "--fixed", "[Carbamidomethyl]@C", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [Carbamidomethyl]@C: settings error: declared twice [settings.repeated-modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Carbamidomethyl]@C", "--fixed", "[Oxidation]@C", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [Oxidation]@C: settings error: a position already carries another fixed modification [settings.fixed-clash]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Oxidation]@M^2", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [Oxidation]@M^2: settings error: a fixed modification takes no cap [settings.fixed-cap]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Phospho]@G", "--strict-sites", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [Phospho]@G: settings error: Unimod lists no such site for it, and --strict-sites is on [settings.outside-sites]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[-200.0]@G", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [-200.0]@G: settings error: leaves a residue weighing zero or less [settings.weightless]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Carbamidomethyl]@C" }, .status = .usage, .stderr = "zpx: settings error: a fixed modification changes span output only with --mass [settings.needs-mass]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--max-variable", "1" }, .status = .usage, .stderr = "zpx: settings error: variable and terminal modifications need --format forms or count [settings.needs-forms]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--format", "count" }, .status = .usage, .stderr = "zpx: usage error: --variable needs --max-variable [usage.needs]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M^6", "--max-variable", "2", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Oxidation]@M^6: settings error: a cap ^N takes 1 to 5 [settings.modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[+1.0000000001]@M", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [+1.0000000001]@M: settings error: a mass delta takes at most nine decimals [settings.modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M,M", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Oxidation]@M,M: settings error: names one position twice [settings.modification]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--digest", "trypsin", "--fixed", "[+1]@I", "--identity", "il" }, .status = .usage, .stderr = "zpx: settings error: I and L weigh differently after the fixed modifications [settings.il-mass]\n" },
        .{ .args = &.{ "check", "%seq.fa", "--tag", "rev P" }, .status = .usage, .stderr = "zpx: --tag \"rev P\": settings error: a tag is 1 to 64 bytes, with no space or control byte [settings.tag]\n" },
        .{ .args = &.{ "check", "%seq.fa", "--tag", "", "--definition", "%absent.json" }, .status = .usage, .stderr = "zpx: --tag \"\": settings error: a tag is 1 to 64 bytes, with no space or control byte [settings.tag]\n" },
        .{ .args = &.{ "rules", "--explain", "--rule-file", "%custom.json" }, .status = .usage, .stderr = "zpx: %custom.json:3:3: settings error: \"kind\": expected pockets, context, or no_cleavage [settings.rule-file]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--definition", "%def2.json" }, .status = .usage, .stderr = "zpx: %def2.json:2:2: settings error: \"missed\": expected a non-negative integer [settings.definition-file]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--definition", "%def.json" }, .status = .usage, .stderr = "zpx: %def.json:1:66: settings error: \"length.max\": expected null or at least min [settings.definition-file]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--definition", "%mods.json" }, .status = .usage, .stderr = "zpx: %mods.json:1:79: settings error: \"fixed[1]\": two fixed modifications on one position [settings.definition-file]\n" },
        .{ .args = &.{ "digest", "%nohead.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %nohead.fa:1:1: input error: sequence before the first header [input.sequence-before-header]\n" },
        .{ .args = &.{ "digest", "%emptyid.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %emptyid.fa:5:3: input error: record 3 has an empty identifier [input.empty-identifier]\n" },
        .{ .args = &.{ "digest", "%idbyte.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %idbyte.fa:5:3: input error: identifier byte 0x01, in record 3 (P\\x01Q) [input.identifier-byte]\n" },
        .{ .args = &.{ "digest", "%lead.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %lead.fa:1:4: input error: identifier byte 0x01, in record 1 (P\\x01Q) [input.identifier-byte]\n" },
        .{ .args = &.{ "digest", "%wide.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %wide.fa:2:2: input error: byte '1' is not a residue, in record 1 (" ++ "\u{20ac}" ** 21 ++ "...; 90 bytes) [input.sequence-byte]\n" },
        .{ .args = &.{ "digest", "%desc.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %desc.fa:5:7: input error: description byte 0x07, in record 3 (P3) [input.description-byte]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %seq.fa:5:3: input error: byte '1' is not a residue, in record 2 (P2) [input.sequence-byte]\n" },
        .{ .args = &.{ "decoy", "%tagged.fa" }, .status = .failure, .stderr = "zpx: %tagged.fa: input error: record 1 (rev_P1) already carries the decoy tag rev_ [input.decoy-tag]\n  hint: pass --tagged pass, or give its decoys with --decoy-input\n" },
        .{ .args = &.{ "digest", "tests/data/mass-overflow.fa", "--digest", "trypsin", "--fixed", "[+500000000]@W", "--mass", "1:" }, .status = .failure, .stderr = "zpx: tests/data/mass-overflow.fa: input error: record 2 (heavy) weighs more than 2^64 nanodaltons [input.protein-mass]\n" },
        .{ .args = &.{ "digest", "%long.fa", "--digest", "trypsin", "--length", "1:70000", "--variable", "[Oxidation]@M", "--max-variable", "1", "--format", "forms" }, .status = .usage, .stderr = "zpx: settings error: peptidoforms and the search space hold peptides of at most 65,534 residues [settings.length]\n" },
        .{ .args = &.{ "space", "%long.fa", "--digest", "trypsin", "--length", "1:70000", "--format", "count" }, .status = .usage, .stderr = "zpx: settings error: peptidoforms and the search space hold peptides of at most 65,534 residues [settings.length]\n" },
        .{ .args = &.{ "rules", "--explain", "--rule-file", "%big.json" }, .status = .failure, .stderr = "zpx: %big.json: limit error: a rule file holds at most 1 MiB [limit.file-size]\n" },
        .{ .args = &.{ "digest", "%missing.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %missing.fa: system error: cannot open: no such file [system.open]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "lys-c", "%missing.fa" }, .status = .failure, .stderr = "zpx: %missing.fa: system error: cannot open: no such file [system.open]\n" },
        .{ .args = &.{ "digest", "tests/data", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: tests/data: system error: read failed: is a directory [system.read]\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--report", "%missing/report.json" }, .status = .failure, .stderr = "zpx: %missing/report.json: system error: cannot write the report: no such file [system.write]\n" },
        .{ .args = &.{ "space", "tests/data/digest.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", "%missing/space.mzpithos" }, .status = .failure, .stderr = "zpx: %missing/space.mzpithos: system error: cannot write the output: no such file [system.write]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", "%space.mzpithos" }, .status = .failure, .stderr = "zpx: %seq.fa:5:3: input error: byte '1' is not a residue, in record 2 (P2) [input.sequence-byte]\n" },
    };
    for (cases) |case| {
        var args: [16][]const u8 = undefined;
        var owned: [16][]u8 = undefined;
        var owned_len: usize = 0;
        defer for (owned[0..owned_len]) |text| allocator.free(text);
        for (case.args, 0..) |arg, index| {
            if (arg.len == 0 or arg[0] != '%') {
                args[index] = arg;
                continue;
            }
            owned[owned_len] = try std.fs.path.join(allocator, &.{ dir, arg[1..] });
            args[index] = owned[owned_len];
            owned_len += 1;
        }
        const expected = try std.mem.replaceOwned(u8, allocator, case.stderr, "%", dir_slash);
        defer allocator.free(expected);
        var stdout_buffer: [4096]u8 = undefined;
        var stderr_buffer: [1024]u8 = undefined;
        const result = try runForTest(args[0..case.args.len], &stdout_buffer, &stderr_buffer);
        errdefer std.debug.print("args: {f}\n", .{std.json.fmt(case.args, .{})});
        try std.testing.expectEqual(case.status, result.exit_code);
        try std.testing.expectEqualStrings(expected, result.stderr);
    }
}

test "[cli] - [help]: every option a command's grammar takes is named in its help" {
    const rules_options = cli.RuleOptions.OPTIONS ++ [_]cli.Option{.{ .name = "--definition", .value = .text, .field = "definition_path" }};
    const Entry = struct { []const cli.Option, []const u8 };
    const entries = .{
        Entry{ digest_command.GRAMMAR.options, digest_command.HELP_TEXT },
        Entry{ decoy_command.GRAMMAR.options, decoy_command.HELP_TEXT },
        Entry{ check_command.GRAMMAR.options, check_command.HELP_TEXT },
        Entry{ space_command.GRAMMAR.options, space_command.HELP_TEXT },
        Entry{ mods_command.GRAMMAR.options, mods_command.HELP_TEXT },
        Entry{ rules_command.COMPARE_GRAMMAR.options, rules_command.HELP_TEXT },
        Entry{ &rules_options, rules_command.HELP_TEXT },
    };
    inline for (entries) |entry| {
        inline for (entry[0]) |option| {
            if (!namedIn(entry[1], option.name)) {
                std.debug.print("{s} is not named in its help\n", .{option.name});
                return error.TestUnexpectedResult;
            }
        }
    }
    for ([_][]const u8{ "--list", "--explain", "--compare" }) |mode| try std.testing.expect(namedIn(rules_command.HELP_TEXT, mode));
    try std.testing.expect(!namedIn("[--tagged fail|pass]", "--tag"));
}

fn namedIn(text: []const u8, name: []const u8) bool {
    var from: usize = 0;
    while (std.mem.indexOfPos(u8, text, from, name)) |at| : (from = at + 1) {
        const end = at + name.len;
        if (end == text.len or !(std.ascii.isAlphanumeric(text[end]) or text[end] == '-')) return true;
    }
    return false;
}

test "[unit] - [help]: the numbers in each help match their constants and the default tolerance" {
    const copies = std.fmt.comptimePrint("(1 to {d})", .{zpx.decoy.MAX_ENTRAPMENT_COPIES});
    const tags = std.fmt.comptimePrint("up to {d} of them", .{zpx.check.MAX_EXTRA_TAGS});
    const residues = std.fmt.comptimePrint("at most {d},{d:0>3} residues", .{ zpx.mods.MAX_PEPTIDE_LEN / 1000, zpx.mods.MAX_PEPTIDE_LEN % 1000 });
    try expectStated(decoy_command.HELP_TEXT, copies);
    try expectStated(check_command.HELP_TEXT, tags);
    try expectStated(digest_command.HELP_TEXT, residues);
    try expectStated(space_command.HELP_TEXT, residues);
    try expectStated(mods_command.HELP_TEXT, "(default 0.01)");
}

fn expectStated(help: []const u8, phrase: []const u8) !void {
    if (std.mem.indexOf(u8, help, phrase) == null) {
        std.debug.print("help does not state \"{s}\"\n", .{phrase});
        return error.TestUnexpectedResult;
    }
}

test "[cli] - [decoy]: an unwritable report path fails before any output, naming the path" {
    var stdout_buffer: [4096]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const result = try runForTest(&.{ "decoy", "tests/data/decoy.fa", "--report", "/nonexistent/zpx-report-dir/report.json" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.failure, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings("zpx: /nonexistent/zpx-report-dir/report.json: system error: cannot write the report: no such file [system.write]\n", result.stderr);
}

test "[cli] - [errors]: a failed output write names the cause its writer kept" {
    var stdout_buffer: [8]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    var stdout = std.Io.Writer.fixed(&stdout_buffer);
    var stderr = std.Io.Writer.fixed(&stderr_buffer);
    const kept: ?std.Io.File.Writer.Error = error.NoSpaceLeft;
    const status = cli.run(std.testing.allocator, std.testing.io, &.{ "digest", "tests/data/digest.fa", "--digest", "trypsin" }, "/nonexistent/zpx-scratch-parent", &stdout, &kept, &stderr);
    try std.testing.expectEqual(cli.Status.failure, status);
    try std.testing.expectEqualStrings("zpx: system error: cannot write the output: no space left on device [system.write]\n", stderr.buffered());
}

test "[cli] - [decoy]: a refused request leaves the report path as it was" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "report.json", .data = "kept\n" });
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const kept = try std.fs.path.join(allocator, &.{ dir, "report.json" });
    defer allocator.free(kept);
    const absent = try std.fs.path.join(allocator, &.{ dir, "absent.json" });
    defer allocator.free(absent);
    const refusals = [_][]const []const u8{
        &.{ "--tag", "a b" },
        &.{ "--method", "reverse-switch", "--digest", "formic-acid" },
        &.{ "--digest", "trypsin", "--entrapment-copies", "17" },
        &.{ "--digest", "trypsin", "--entrapment-copies", "1", "--entrapment-tag", "e e" },
    };
    for (refusals) |refusal| {
        for ([_][]const u8{ kept, absent }) |report| {
            var args: [12][]const u8 = undefined;
            args[0..2].* = .{ "decoy", FIXTURE_PATH };
            @memcpy(args[2..][0..refusal.len], refusal);
            args[2 + refusal.len ..][0..2].* = .{ "--report", report };
            var stdout_buffer: [256]u8 = undefined;
            var stderr_buffer: [512]u8 = undefined;
            const result = try runForTest(args[0 .. refusal.len + 4], &stdout_buffer, &stderr_buffer);
            try std.testing.expectEqual(cli.Status.usage, result.exit_code);
            try std.testing.expectEqualStrings("", result.stdout);
        }
        const text = try directory.dir.readFileAlloc(std.testing.io, "report.json", allocator, .limited(64));
        defer allocator.free(text);
        try std.testing.expectEqualStrings("kept\n", text);
        try std.testing.expectError(error.FileNotFound, directory.dir.access(std.testing.io, "absent.json", .{}));
    }
}

test "[cli] - [decoy]: a job that fails leaves the report path as it was, and no other file" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "tagged.fa", .data = ">P1\nMK\n>rev_P2\nKA\n" });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "report.json", .data = "kept\n" });
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const input = try std.fs.path.join(allocator, &.{ dir, "tagged.fa" });
    defer allocator.free(input);
    for ([_][]const u8{ "report.json", "absent.json" }) |name| {
        const report = try std.fs.path.join(allocator, &.{ dir, name });
        defer allocator.free(report);
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const result = try runForTest(&.{ "decoy", input, "--report", report }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
    }
    const text = try directory.dir.readFileAlloc(std.testing.io, "report.json", allocator, .limited(64));
    defer allocator.free(text);
    try std.testing.expectEqualStrings("kept\n", text);
    try expectNames(&directory.dir, &.{ "tagged.fa", "report.json" });
}

test "[cli] - [decoy]: a report to a device or through a link is written in place" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "target.json", .data = "kept\n" });
    try directory.dir.symLink(std.testing.io, "target.json", "link.json", .{});
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const link = try std.fs.path.join(allocator, &.{ dir, "link.json" });
    defer allocator.free(link);
    for ([_][]const u8{ "/dev/null", link }) |report| {
        var stdout_buffer: [4096]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const result = try runForTest(&.{ "decoy", FIXTURE_PATH, "--report", report }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.success, result.exit_code);
        try std.testing.expectEqualStrings("", result.stderr);
    }
    const text = try directory.dir.readFileAlloc(std.testing.io, "target.json", allocator, .limited(1 << 16));
    defer allocator.free(text);
    try std.testing.expect(std.mem.startsWith(u8, text, "{\n  \"schema\": \"zpx.decoy-report.v4\""));
    var buffer: [64]u8 = undefined;
    const target = buffer[0..try directory.dir.readLink(std.testing.io, "link.json", &buffer)];
    try std.testing.expectEqualStrings("target.json", target);
}

test "[cli] - [space]: a space file replaces its path only when the build succeeds, and leaves no other file" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "bad.fa", .data = ">P1\nMK\n>P2\nMS1GK\n" });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "space.mzpithos", .data = "kept\n" });
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const bad = try std.fs.path.join(allocator, &.{ dir, "bad.fa" });
    defer allocator.free(bad);
    const kept = try std.fs.path.join(allocator, &.{ dir, "space.mzpithos" });
    defer allocator.free(kept);
    const absent = try std.fs.path.join(allocator, &.{ dir, "absent.mzpithos" });
    defer allocator.free(absent);
    for ([_][]const u8{ kept, absent }) |path| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const failed = try runForTest(&.{ "space", bad, "--digest", "trypsin", "--format", "mzpithos", "--output", path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, failed.exit_code);
        try std.testing.expectEqualStrings("", failed.stdout);
    }
    const text = try directory.dir.readFileAlloc(std.testing.io, "space.mzpithos", allocator, .limited(64));
    defer allocator.free(text);
    try std.testing.expectEqualStrings("kept\n", text);
    try expectNames(&directory.dir, &.{ "bad.fa", "space.mzpithos" });

    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const built = try runForTest(&.{ "space", "tests/data/digest.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", kept }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, built.exit_code);
    try std.testing.expectEqualStrings("", built.stderr);
    var diagnostic: zpx.mzpithos.Diagnostic = .{};
    var reader = try zpx.space.FileReader.openPath(allocator, std.testing.io, kept, &diagnostic);
    defer reader.deinit();
    try std.testing.expectEqual(@as(u64, 4), reader.counts.records);
    var line_buffer: [256]u8 = undefined;
    const line = try std.fmt.bufPrint(&line_buffer, "records=4\tresidues=19\toccurrences=7\tskipped=0\tpeptidoforms=7\ttargets=5\tdecoys=5\tcollisions=4\tidentity={x:0>16}\n", .{reader.identity()});
    try std.testing.expectEqualStrings(line, built.stdout);
    try expectNames(&directory.dir, &.{ "bad.fa", "space.mzpithos" });
}

test "[cli] - [space]: a space file to a device or through a link is refused before the build, leaving both as they were" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "target.mzpithos", .data = "kept\n" });
    try directory.dir.symLink(std.testing.io, "target.mzpithos", "link.mzpithos", .{});
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const link = try std.fs.path.join(allocator, &.{ dir, "link.mzpithos" });
    defer allocator.free(link);
    for ([_][]const u8{ "/dev/null", link }) |path| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const result = try runForTest(&.{ "space", "tests/data/digest.fa", "--digest", "trypsin", "--format", "mzpithos", "--output", path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expect(std.mem.endsWith(u8, result.stderr, "[usage.output]\n"));
    }
    const text = try directory.dir.readFileAlloc(std.testing.io, "target.mzpithos", allocator, .limited(64));
    defer allocator.free(text);
    try std.testing.expectEqualStrings("kept\n", text);
    var buffer: [64]u8 = undefined;
    const target = buffer[0..try directory.dir.readLink(std.testing.io, "link.mzpithos", &buffer)];
    try std.testing.expectEqualStrings("target.mzpithos", target);
}

fn expectNames(dir: *const std.Io.Dir, expected: []const []const u8) !void {
    var entries = dir.iterate();
    var names: usize = 0;
    while (try entries.next(std.testing.io)) |entry| {
        var found = false;
        for (expected) |name| found = found or std.mem.eql(u8, entry.name, name);
        if (!found) std.debug.print("unexpected file {s}\n", .{entry.name});
        try std.testing.expect(found);
        names += 1;
    }
    try std.testing.expectEqual(expected.len, names);
}

test "[cli] - [decoy]: --report and --overlap write the library's records and report" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const overlap_path = "tests/data/decoy-overlap.json";
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const dir = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(dir);
    const report_path = try std.fs.path.join(allocator, &.{ dir, "report.json" });
    defer allocator.free(report_path);

    var records: std.Io.Writer.Allocating = .init(allocator);
    defer records.deinit();
    var cursor = cli.Args.init(&.{ FIXTURE_PATH, "--method", "shuffle", "--seed", "7", "--report", report_path, "--overlap", overlap_path });
    try decoy_command.run(allocator, io, &cursor, dir, &records.writer, null);
    const report = try directory.dir.readFileAlloc(io, "report.json", allocator, .limited(1 << 20));
    defer allocator.free(report);

    const document = try std.Io.Dir.cwd().readFileAlloc(io, overlap_path, allocator, .limited(1 << 20));
    defer allocator.free(document);
    var set = try zpx.definition.parse(allocator, document, null);
    defer set.deinit();
    const inputs = try zpx.streams.Inputs.init(&.{.{ .path = FIXTURE_PATH, .role = .target }});
    var scratch = zpx.spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    var expected_records: std.Io.Writer.Allocating = .init(allocator);
    defer expected_records.deinit();
    var expected_report: std.Io.Writer.Allocating = .init(allocator);
    defer expected_report.deinit();
    var failure: Failure = .{};
    _ = try zpx.decoy.run(allocator, io, .{
        .inputs = &inputs,
        .settings = .{ .method = .{ .shuffle = .{ .seed = 7 } } },
        .overlap = &set,
        .overlap_path = overlap_path,
        .scratch = &scratch,
    }, .{ .data = &expected_records.writer, .report = &expected_report.writer }, &failure);
    try std.testing.expectEqualStrings(expected_records.written(), records.written());
    try std.testing.expectEqualStrings(expected_report.written(), report);
}

test "[cli] - [options]: each digest, space, and mods option reaches the library as the request it names" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const trypsin = try zpx.rules.resolve("trypsin");

    var digested: std.Io.Writer.Allocating = .init(allocator);
    defer digested.deinit();
    var digest_args = cli.Args.init(&.{ "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "semi", "--missed", "1", "--length", "2:5", "--initiator-met", "--mass", "100:2000" });
    _ = try digest_command.run(allocator, io, &digest_args, &digested.writer, null);
    const set = try zpx.definition.init(.{
        .rule = trypsin,
        .specificity = .semi,
        .missed = 1,
        .length = .{ .min = 2, .max = 5 },
        .initiator_met = true,
        .mass = .{ .min = 100_000_000_000, .max = 2_000_000_000_000 },
    }, null);
    var expected_digest: std.Io.Writer.Allocating = .init(allocator);
    defer expected_digest.deinit();
    var failure: Failure = .{};
    _ = try zpx.digest.run(allocator, io, .{ .input = "tests/data/digest.fa", .definition = &set, .format = .tsv }, &expected_digest.writer, &failure);
    try std.testing.expectEqualStrings(expected_digest.written(), digested.written());

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    var spaced: std.Io.Writer.Allocating = .init(allocator);
    defer spaced.deinit();
    var space_args = cli.Args.init(&.{ "tests/data/digest.fa", "--digest", "trypsin", "--contaminants", "tests/data/decoy.fa", "--decoys", "none", "--identity", "exact", "--format", "count" });
    try space_command.run(allocator, io, &space_args, parent, &spaced.writer, null);
    const plain = try zpx.definition.init(.{ .rule = trypsin }, null);
    const inputs = try zpx.streams.Inputs.init(&.{ .{ .path = "tests/data/digest.fa", .role = .target }, .{ .path = "tests/data/decoy.fa", .role = .contaminant } });
    var scratch = zpx.spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    var expected_space: std.Io.Writer.Allocating = .init(allocator);
    defer expected_space.deinit();
    _ = try zpx.space.run(allocator, io, .{ .inputs = &inputs, .definition = &plain, .decoys = .none, .identity = .exact, .format = .count, .scratch = &scratch }, &expected_space.writer, &failure);
    try std.testing.expectEqualStrings(expected_space.written(), spaced.written());

    var listed: std.Io.Writer.Allocating = .init(allocator);
    defer listed.deinit();
    var list_args = cli.Args.init(&.{"--list"});
    try mods_command.run(allocator, io, &list_args, &listed.writer, null);
    var expected_list: std.Io.Writer.Allocating = .init(allocator);
    defer expected_list.deinit();
    try zpx.mods.writeTable(&expected_list.writer);
    try std.testing.expectEqualStrings(expected_list.written(), listed.written());

    var matched: std.Io.Writer.Allocating = .init(allocator);
    defer matched.deinit();
    var mass_args = cli.Args.init(&.{ "--mass", "15.994915", "--tolerance", "0.01", "--combinations", "2" });
    try mods_command.run(allocator, io, &mass_args, &matched.writer, null);
    var expected_matches: std.Io.Writer.Allocating = .init(allocator);
    defer expected_matches.deinit();
    try zpx.mods.writeMatches(allocator, &expected_matches.writer, 15_994_915_000, 10_000_000, true);
    try std.testing.expectEqualStrings(expected_matches.written(), matched.written());
}

test "[unit] - [arguments]: an option and its value are found by the grammar, in the order given" {
    const options = decoy_command.GRAMMAR.options;
    const args = [_][]const u8{ "in.fa", "--digest", "formic-acid", "--tag", "--digest", "--keep-initiator", "--report" };
    try std.testing.expectEqualStrings("formic-acid", cli.valueGiven(options, &args, "--digest").?);
    try std.testing.expectEqualStrings("--digest", cli.valueGiven(options, &args, "--tag").?);
    try std.testing.expectEqual(null, cli.valueGiven(options, &args, "--report"));
    try std.testing.expectEqual(null, cli.valueGiven(options, &args, "--seed"));
    var index: usize = 0;
    for ([_][]const u8{ "--digest", "--tag", "--keep-initiator", "--report" }) |name| {
        try std.testing.expectEqualStrings(name, cli.nextGiven(options, &args, &index).?.name);
    }
    try std.testing.expectEqual(null, cli.nextGiven(options, &args, &index));
}

fn runRuleFileCommand(allocator: std.mem.Allocator, input_path: []const u8, rule_path: []const u8, format: []const u8) !void {
    const explain = std.mem.eql(u8, format, "explain");
    var args = cli.Args.init(if (explain) &.{ "--explain", "--rule-file", rule_path } else &.{ input_path, "--rule-file", rule_path, "--format", format });
    var output_buffer: [2048]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    if (explain) {
        try rules_command.run(allocator, std.testing.io, &args, &writer, null);
    } else {
        _ = try digest_command.run(allocator, std.testing.io, &args, &writer, null);
    }
    try std.testing.expect(writer.buffered().len != 0);
}

test "[integration] - [custom rule file]: a command run through a rule file passes allocation failures on and frees its state" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">protein\nAKPAKAA\n>empty\n>second\nMRKP\n" });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data =
        \\{"schema":"zpx.rule.v1","name":"allocation","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","accept":[{"before":["K"],"reject":[{"after":["P"]}]}],"reject":[{"before":["K","D"]}]}
    });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);
    for ([_][]const u8{ "count", "tsv", "fasta", "explain" }) |format| {
        try std.testing.checkAllAllocationFailures(std.testing.allocator, runRuleFileCommand, .{ input_path, rule_path, format });
    }
}

test "[unit] - [zpx]: the scratch parent is TMPDIR when set and nonempty, else /var/tmp" {
    try std.testing.expectEqualStrings("/scratch/fast", cli.scratchParent("/scratch/fast"));
    try std.testing.expectEqualStrings("/tmp", cli.scratchParent("/tmp"));
    try std.testing.expectEqualStrings("/var/tmp", cli.scratchParent(""));
    try std.testing.expectEqualStrings("/var/tmp", cli.scratchParent(null));
}

test "[unit] - [zpx]: writes help to stdout for empty and explicit help arguments" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;

    const empty_args = [_][]const u8{};
    const empty_result = try runForTest(empty_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, empty_result.exit_code);
    try std.testing.expectEqualStrings(cli.USAGE_TEXT, empty_result.stdout);
    try std.testing.expectEqualStrings("", empty_result.stderr);

    const help_args = [_][]const u8{"--help"};
    const help_result = try runForTest(help_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, help_result.exit_code);
    try std.testing.expectEqualStrings(cli.USAGE_TEXT, help_result.stdout);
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
        "zpx: usage error: unknown option --unknown [usage.unknown-option]\n" ++ cli.USAGE_TEXT,
        result.stderr,
    );

    const command_args = [_][]const u8{"search"};
    const unknown_command = try runForTest(command_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, unknown_command.exit_code);
    try std.testing.expectEqualStrings("zpx: usage error: unknown command search [usage.unknown-command]\n" ++ cli.USAGE_TEXT, unknown_command.stderr);
}

test "[unit] - [zpx]: rejects extra arguments without partial output" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const extra_args = [_][]const u8{ "--help", "extra" };

    const result = try runForTest(extra_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(
        "zpx: usage error: unexpected argument extra [usage.unexpected-argument]\n" ++ cli.USAGE_TEXT,
        result.stderr,
    );
}

test "[integration] - [digest]: rejects malformed command options with usage status" {
    const cases = [_]struct {
        args: []const []const u8,
        message: []const u8,
    }{
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "unknown" },
            .message = "zpx: --digest unknown: settings error: no profile has this name [settings.profile]\n",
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
            .message = "zpx: --length 0:4: settings error: expected a positive integer [settings.length]\n",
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
            .message = "zpx: usage error: --missed given twice [usage.repeated-option]\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "partial" },
            .message = "zpx: --specificity partial: settings error: expected full, semi, or none [settings.choice]\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "none", "--missed", "1" },
            .message = "zpx: --missed 1: settings error: missed cleavages do not apply to --specificity none [settings.missed]\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "tests/data/digest.fa",
                "--digest",
                "trypsin",
            },
            .message = "zpx: usage error: unexpected argument tests/data/digest.fa; only one INPUT is read [usage.unexpected-argument]\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M^1", "--variable", "[Oxidation]@W^1", "--max-variable", "2", "--format", "count" },
            .message = "zpx: --variable [Oxidation]@W^1: settings error: declared twice [settings.repeated-modification]\n",
        },
    };

    for (cases) |case| {
        try expectUsageRefusal(case.args, case.message);
    }
}

test "[cli] - [decoy]: the command's defaults are the library's" {
    const zpx_decoy = zpx.decoy;
    var owned: ?zpx.rules.OwnedRule = null;
    var failure: Failure = .{};
    var plain_args = cli.Args.init(&.{"tests/data/decoy.fa"});
    const plain = (try decoy_command.parse(std.testing.allocator, std.testing.io, &plain_args, &owned, &failure)).options;
    const defaults = zpx_decoy.Options{};
    try std.testing.expectEqual(std.meta.activeTag(defaults.method), std.meta.activeTag(plain.method));
    try std.testing.expectEqual(defaults.method.keepsInitiator(), plain.method.keepsInitiator());
    try std.testing.expectEqualStrings(defaults.tag, plain.tag);
    try std.testing.expectEqual(defaults.tagged, plain.tagged);
    try std.testing.expectEqual(defaults.contaminant_decoys, plain.contaminant_decoys);
    try std.testing.expectEqual(null, plain.entrapment);
    var entrapment_args = cli.Args.init(&.{ "tests/data/decoy.fa", "--entrapment-copies", "1", "--digest", "trypsin" });
    const entrapment = (try decoy_command.parse(std.testing.allocator, std.testing.io, &entrapment_args, &owned, &failure)).options.entrapment.?;
    const library = zpx_decoy.Entrapment{ .copies = 1, .rule = entrapment.rule };
    try std.testing.expectEqualStrings(library.tag, entrapment.tag);
    try std.testing.expectEqual(library.seed, entrapment.seed);
    try std.testing.expectEqualStrings("trypsin", entrapment.rule.canonical_id);
}

test "[cli] - [decoy]: reports usage errors and tagged input with its record" {
    const usage_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--method", "pseudo-reverse" }, .message = "zpx: usage error: --method pseudo-reverse needs a rule [usage.missing-rule]\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--digest", "trypsin" }, .message = "zpx: usage error: --method reverse takes no rule; got --digest [usage.not-applicable]\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--method", "reverse-switch", "--digest", "formic-acid" }, .message = "zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--tag", "rev " }, .message = "zpx: --tag \"rev \": settings error: a tag is 1 to 64 bytes, with no space or control byte [settings.tag]\n" },
    };
    for (usage_cases) |case| {
        try expectUsageRefusal(case.args, case.message);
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
    const expected = try std.fmt.bufPrint(&expected_buffer, "zpx: {s}: input error: record 2 (rev_P1) already carries the decoy tag rev_ [input.decoy-tag]\n  hint: pass --tagged pass, or give its decoys with --decoy-input\n", .{input_path});
    try std.testing.expectEqualStrings(expected, result.stderr);
}

test "[cli] - [limits]: too many inputs, tags, and modifications exit 1, as limits" {
    var inputs: [2 + zpx.streams.MAX_INPUTS][]const u8 = undefined;
    inputs[0] = "check";
    for (inputs[1..]) |*input| input.* = "tests/data/decoy.fa";
    var tag_names: [17][4]u8 = undefined;
    var tags: [2 + 2 * tag_names.len][]const u8 = undefined;
    tags[0..2].* = .{ "check", "tests/data/decoy.fa" };
    for (&tag_names, 0..) |*name, index| tags[2 + 2 * index ..][0..2].* = .{ "--tag", std.fmt.bufPrint(name, "t{d}_", .{index}) catch unreachable };
    var masses: [33][8]u8 = undefined;
    var declarations: [6 + 2 * masses.len][]const u8 = undefined;
    declarations[0..5].* = .{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--max-variable" };
    declarations[5] = "1";
    for (&masses, 0..) |*text, index| declarations[6 + 2 * index ..][0..2].* = .{ "--variable", std.fmt.bufPrint(text, "[+{d}]@M", .{index + 1}) catch unreachable };
    const cases = [_]struct { args: []const []const u8, first_line: []const u8 }{
        .{ .args = &inputs, .first_line = "zpx: limit error: more than 64 inputs given [limit.inputs]\n" },
        .{ .args = &tags, .first_line = "zpx: --tag: limit error: more than 16 tags given [limit.tags]\n" },
        .{ .args = &declarations, .first_line = "zpx: --variable [+33]@M: limit error: more than 32 fixed or 32 variable modifications declared [limit.modifications]\n" },
    };
    for (cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expect(std.mem.startsWith(u8, result.stderr, case.first_line));
    }
}

test "[cli] - [scratch]: an unopenable scratch parent fails check, space, and decoy, and --in-memory lets each finish" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    for (0..2200) |index| try text.writer.print(">P{d}\n{s}\n", .{ index, "ACDEFGHIKL" ** 100 });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "repeated.fa", .data = text.written() });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "repeated.fa", allocator);
    defer allocator.free(path);

    const spilling = [_][]const []const u8{
        &.{ "check", path },
        &.{ "space", path, "--digest", "trypsin", "--format", "count" },
        &.{ "decoy", path, "--entrapment-copies", "1", "--digest", "trypsin" },
    };
    for (spilling) |args| {
        var discard: std.Io.Writer.Discarding = .init(&.{});
        var stderr_buffer: [256]u8 = undefined;
        var stderr = std.Io.Writer.fixed(&stderr_buffer);
        const status = cli.run(allocator, std.testing.io, args, "/nonexistent/zpx-scratch-parent", &discard.writer, null, &stderr);
        try std.testing.expectEqual(cli.Status.failure, status);
        try std.testing.expectEqualStrings("zpx: /nonexistent/zpx-scratch-parent: system error: cannot make a scratch directory: no such file [system.scratch]\n  hint: set TMPDIR to another disk, or pass --in-memory\n", stderr.buffered());
    }

    const in_memory = [_][]const []const u8{
        &.{ "check", path, "--in-memory" },
        &.{ "space", path, "--digest", "trypsin", "--format", "count", "--in-memory" },
        &.{ "decoy", path, "--entrapment-copies", "1", "--digest", "trypsin", "--in-memory" },
    };
    for (in_memory) |args| {
        var discard: std.Io.Writer.Discarding = .init(&.{});
        var stderr_buffer: [256]u8 = undefined;
        var stderr = std.Io.Writer.fixed(&stderr_buffer);
        const status = cli.run(allocator, std.testing.io, args, "/nonexistent/zpx-scratch-parent", &discard.writer, null, &stderr);
        try std.testing.expectEqual(cli.Status.success, status);
        try std.testing.expectEqualStrings("", stderr.buffered());
    }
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
        .{ .args = &.{"check"}, .message = "zpx: usage error: no FASTA input given [usage.missing-input]\n" },
        .{ .args = &.{ "check", "-", "--decoy-input", "-" }, .message = "zpx: usage error: standard input (-) given for two inputs [usage.stdin]\n" },
        .{ .args = &.{ "check", "tests/data/decoy.fa", "--tag", "rev " }, .message = "zpx: --tag \"rev \": settings error: a tag is 1 to 64 bytes, with no space or control byte [settings.tag]\n" },
    };
    for (usage_cases) |case| {
        try expectUsageRefusal(case.args, case.message);
    }

    const missing = try runForTest(&.{ "check", "tests/data/missing.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.failure, missing.exit_code);
    try std.testing.expectEqualStrings("", missing.stdout);
    try std.testing.expectEqualStrings("zpx: tests/data/missing.fa: system error: cannot open: no such file [system.open]\n", missing.stderr);
}

test "[cli] - [mods]: explains a modification, and reports usage errors with status 2" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const explained = try runForTest(&.{ "mods", "--explain", "UNIMOD:21" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, explained.exit_code);
    try std.testing.expect(std.mem.startsWith(u8, explained.stdout, "term: UNIMOD:21\naccession: 21\nname: Phospho\ndelta: 79.966330887\n"));
    try std.testing.expectEqualStrings("", explained.stderr);
    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "mods", "--mass", "1", "--combinations", "3" }, .message = "zpx: --combinations 3: settings error: expected 1 or 2 [settings.choice]\n" },
        .{ .args = &.{ "mods", "--explain", "Oxidised" }, .message = "zpx: --explain Oxidised: settings error: no Unimod record has this name [settings.unknown-modification]\n" },
    };
    for (cases) |case| {
        try expectUsageRefusal(case.args, case.message);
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
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--identity", "loose" }, .message = "zpx: --identity loose: settings error: expected exact or il [settings.choice]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--decoy-input", "tests/data/decoy-decoys.fa" }, .message = "zpx: usage error: --decoy-input needs --decoys none [usage.not-applicable]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--fixed", "[+1]@L" }, .message = "zpx: settings error: I and L weigh differently after the fixed modifications [settings.il-mass]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "formic-acid" }, .message = "zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--definition", "tests/data/space-definition-decoys.json", "--decoys", "none" }, .message = "zpx: usage error: --decoys given, and the definition file states it [usage.conflict]\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--definition", "tests/data/digest-definition.json", "--digest", "trypsin" }, .message = "zpx: usage error: --digest given with --definition; the file states the settings [usage.conflict]\n" },
    };
    for (cases) |case| {
        try expectUsageRefusal(case.args, case.message);
    }
}

test "[cli] - [space]: a plan counts a record holding an ambiguous residue as rejected under --ambiguity reject" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">P1\nBAAK\n>P2\nMKAA\n" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const result = try runForTest(&.{ "space", input_path, "--digest", "trypsin", "--ambiguity", "reject", "--format", "plan" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("records=2\tresidues=8\toccurrences=2\tskipped=0\tpeptidoforms=2\trejected=1\n", result.stdout);
    try std.testing.expectEqualStrings("", result.stderr);
}

test "[cli] - [space]: the default output states the decoy method and identity, then the TSV header" {
    var stdout_buffer: [8192]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const result = try runForTest(&.{ "space", "tests/data/digest.fa", "--digest", "trypsin" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);

    var lines = std.mem.splitScalar(u8, result.stdout, '\n');
    const definition_line = lines.next().?;
    try std.testing.expect(std.mem.startsWith(u8, definition_line, "#{"));
    try std.testing.expect(std.mem.indexOf(u8, definition_line, "\"decoys\":{\"method\":\"enzyme-reverse\"") != null);
    try std.testing.expect(std.mem.indexOf(u8, definition_line, "\"identity\":\"il\"") != null);
    try std.testing.expectEqualStrings("entry\trole\tpeptidoform\tmass\tpair\tcollision\trecords\toccurrences\tsources\tinput\trecord\tidentifier\tstart\tend", lines.next().?);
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
        "name\tkind\tsummary\tsources\n" ++
            "trypsin\tcontext\tafter KR; block P; allow WKP and MRP\tPyteomics expasy_rules,Sage adapter\n",
    ));
}

test "[cli] - [profile inspection]: writes the resolved rule and its evidence" {
    var stdout_buffer: [4096]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--explain", "trypsin-no-proline" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expect(std.mem.startsWith(
        u8,
        result.stdout,
        "profile: trypsin-no-proline\n" ++
            "summary: after KR; no next-residue restriction\n" ++
            "rule:\n" ++
            "  kind: pockets\n" ++
            "  direction: after\n" ++
            "  cut: [KR]\n" ++
            "  restrict: []\n" ++
            "evidence:\n" ++
            "  [0]\n",
    ));
    try std.testing.expect(std.mem.endsWith(
        u8,
        result.stdout,
        "  [2]\n" ++
            "    class: peer_comparator\n" ++
            "    relation: equivalent\n" ++
            "    source: Sage adapter\n" ++
            "    selector: sage:trypsin_p\n" ++
            "    revision: v0.15.0-beta.2@df921995\n" ++
            "    expression: cut after KR; no suffix restriction\n" ++
            "    note: Sage additionally deduplicates peptide strings per protein\n",
    ));
}

test "[cli] - [profile inspection]: --digest NAME writes the bytes the bare NAME writes" {
    var named_buffer: [4096]u8 = undefined;
    var named_stderr: [256]u8 = undefined;
    const named = try runForTest(&.{ "rules", "--explain", "--digest", "trypsin-no-proline" }, &named_buffer, &named_stderr);
    var bare_buffer: [4096]u8 = undefined;
    var bare_stderr: [256]u8 = undefined;
    const bare = try runForTest(&.{ "rules", "--explain", "trypsin-no-proline" }, &bare_buffer, &bare_stderr);

    try std.testing.expectEqual(cli.Status.success, named.exit_code);
    try std.testing.expectEqualStrings("", named.stderr);
    try std.testing.expectEqual(cli.Status.success, bare.exit_code);
    try std.testing.expect(std.mem.startsWith(u8, bare.stdout, "profile: trypsin-no-proline\n"));
    try std.testing.expectEqualStrings(bare.stdout, named.stdout);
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
    try std.testing.expectEqualStrings("zpx: --explain unknown: settings error: no profile has this name [settings.profile]\n", result.stderr);
}

test "[failure] - [digest diagnostics]: reports FASTA positions and file errors" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = "" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);

    const cases = [_]struct { input: []const u8, line: []const u8 }{
        .{ .input = "\n \tAC\n", .line = ":2:3: input error: sequence before the first header [input.sequence-before-header]\n" },
        .{ .input = ">id\r\n \tAc* \r\n", .line = ":2:5: input error: byte '*' is not a residue, in record 1 (id) [input.sequence-byte]\n" },
        .{ .input = ">bad\x7f\nA\n", .line = ":1:5: input error: identifier byte 0x7f, in record 1 (bad\\x7f) [input.identifier-byte]\n" },
        .{ .input = "\n> \t\n", .line = ":2:4: input error: record 1 has an empty identifier [input.empty-identifier]\n" },
        .{ .input = ">first\r\nAK\r\n>next\r\nAT\x00\r\n", .line = ":4:3: input error: byte 0x00 is not a residue, in record 2 (next) [input.sequence-byte]\n" },
        .{ .input = ">id\nA\xc3", .line = ":2:2: input error: byte 0xc3 is not a residue, in record 1 (id) [input.sequence-byte]\n" },
    };
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [1024]u8 = undefined;
    var expected_buffer: [1024]u8 = undefined;
    for (cases) |case| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = case.input });
        const result = try runForTest(&.{ "digest", input_path, "--digest", "trypsin", "--format", "count" }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        const expected = try std.fmt.bufPrint(&expected_buffer, "zpx: {s}{s}", .{ input_path, case.line });
        try std.testing.expectEqualStrings(expected, result.stderr);
    }

    try directory.dir.deleteFile(std.testing.io, "input.fa");
    for ([_][]const []const u8{ &.{ "digest", input_path, "--digest", "trypsin" }, &.{ "rules", "--explain", "--rule-file", input_path } }) |args| {
        const result = try runForTest(args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        const expected = try std.fmt.bufPrint(&expected_buffer, "zpx: {s}: system error: cannot open: no such file [system.open]\n", .{input_path});
        try std.testing.expectEqualStrings(expected, result.stderr);
    }
}

test "[failure] - [digest diagnostics]: names an invalid rule field with the position of its key, and a JSON error with its own" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = "" });
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"diagnostic","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const cases = [_]struct { document: []const u8, at: ?[]const u8 = null, position: []const u8 = "", what: []const u8 }{
        .{ .document = "{\n]", .position = ":2:1", .what = "invalid JSON: syntax error" },
        .{ .document = "[]", .at = "[]", .what = "\"$\": expected an object" },
        .{ .document = "{}", .what = "\"schema\": required field" },
        .{ .document = prefix ++ "\"kind\":\"regex\"}", .at = "\"kind\"", .what = "\"kind\": expected pockets, context, or no_cleavage" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":true}]}", .at = "\"before\"", .what = "\"accept[0].before\": expected an array" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[\"k\"]}]}", .at = "\"k\"", .what = "\"accept[0].before[0]\": expected at most 26 uppercase A-Z bytes" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"anchor\":\"start\"}]}", .at = "\"anchor\"", .what = "\"accept[0].anchor\": start requires a nonempty before array" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{}],\"reject\":[{\"reject\":[]}]}", .at = "\"reject\":[]", .what = "\"reject[0].reject\": unknown field" },
        .{ .document = prefix ++ "\"kind\":\"no_cleavage\",\"bad\\nfield\":true}", .at = "\"bad\\nfield\"", .what = "\"[\\\"bad\\\\nfield\\\"]\": unknown field" },
        .{ .document = prefix ++ "\"kind\":\"no_cleavage\",\"" ++ "x" ** 129 ++ "\":true}", .what = "\"" ++ "x" ** 128 ++ "...\": unknown field" },
    };
    for (cases) |case| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = case.document });
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [1024]u8 = undefined;
        const result = try runForTest(&.{ "rules", "--explain", "--rule-file", rule_path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        var position_buffer: [32]u8 = undefined;
        const position = if (case.at) |at| try std.fmt.bufPrint(&position_buffer, ":1:{d}", .{std.mem.indexOf(u8, case.document, at).? + 1}) else case.position;
        var expected_buffer: [1024]u8 = undefined;
        const expected = try std.fmt.bufPrint(&expected_buffer, "zpx: {s}{s}: settings error: {s} [settings.rule-file]\n", .{ rule_path, position, case.what });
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
    const evidence =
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
            "profile: inspection\nrule:\n  kind: {s}\n{s}{s}{s}",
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
                evidence,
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
        "profile: custom\nrule:\n" ++
            "  kind: pockets\n  direction: after\n  cut: [KR]\n  restrict: [P]\n",
    ));
    for ([_][2][]const u8{
        .{ "input.fa", "zpx: usage error: unexpected argument input.fa [usage.unexpected-argument]\n" },
        .{ "--format", "zpx: usage error: unknown option --format [usage.unknown-option]\n" },
    }) |case| {
        const refused = try runForTest(&.{ "rules", "--explain", "--cut-before", "D", case[0] }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, refused.exit_code);
        try std.testing.expectEqualStrings(case[1], refused.stderr);
    }
    for ([_][]const []const u8{
        &.{ "rules", "--explain", "--cut-before", "D", "--missed", "1" },
        &.{ "rules", "--explain", "--cut-before", "D", "--length", "1:10" },
        &.{ "rules", "--explain", "--cut-before", "D", "--specificity", "semi" },
        &.{ "rules", "--explain", "--cut-before", "D", "--initiator-met" },
    }) |args| {
        const invalid = try runForTest(args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, invalid.exit_code);
        try std.testing.expectEqualStrings("", invalid.stdout);
        try std.testing.expectEqualStrings("zpx: usage error: --explain takes a rule alone, or a definition file [usage.not-applicable]\n", invalid.stderr);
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
        "zpx: usage error: --digest and --cut-after given together; choose one rule [usage.conflict]\n",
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
    try std.testing.expectEqualStrings("zpx: --cut-after k: settings error: 'k' is no residue; residues are A to Z [settings.residues]\n", invalid_result.stderr);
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

    const file = try runForTest(&.{ "rules", "--compare", "tests/data/digest-rule-pockets.json", "trypsin-no-proline", "tests/data/digest-profiles.fa", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, file.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=23\tfirst_sites=2\tsecond_sites=5\tfirst_only=0\tsecond_only=3\n", file.stdout);
}

test "[cli] - [rule comparison]: writes no rows when no bond differs" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">p\nAAAA\n" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const result = try runForTest(&.{ "rules", "--compare", "trypsin", "trypsin-no-proline", input_path }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings("", result.stderr);
}

test "[cli] - [rule comparison]: rejects incomplete and unknown requests with usage status" {
    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{"rules"}, .message = "zpx: usage error: choose one of --list, --explain, or --compare [usage.mode]\n" },
        .{ .args = &.{ "rules", "trypsin" }, .message = "zpx: usage error: unexpected argument trypsin [usage.unexpected-argument]\n" },
        .{ .args = &.{ "rules", "--list", "extra" }, .message = "zpx: usage error: unexpected argument extra [usage.unexpected-argument]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin" }, .message = "zpx: usage error: --compare takes two rules, then INPUT [usage.mode]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low" }, .message = "zpx: usage error: no FASTA input given [usage.missing-input]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "Trypsin", "tests/data/digest.fa" }, .message = "zpx: --compare Trypsin: settings error: no profile has this name; did you mean trypsin? [settings.profile]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "tests/data/digest.fa" }, .message = "zpx: --compare tests/data/digest.fa: settings error: no profile has this name [settings.profile]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "--format", "fasta" }, .message = "zpx: --format fasta: settings error: expected tsv or count [settings.choice]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "--format", "tsv", "--format", "count" }, .message = "zpx: usage error: --format given twice [usage.repeated-option]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "tests/data/digest.fa" }, .message = "zpx: usage error: unexpected argument tests/data/digest.fa; only one INPUT is read [usage.unexpected-argument]\n" },
        .{ .args = &.{ "digest", "--list-profiles" }, .message = "zpx: usage error: unknown option --list-profiles [usage.unknown-option]\n" },
    };
    for (cases) |case| {
        try expectUsageRefusal(case.args, case.message);
    }
}

test "[integration] - [custom rule file]: bounds bytes read through EOF" {
    const document =
        \\{"schema":"zpx.rule.v1","name":"bounded","kind":"no_cleavage","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal"}
    ;
    const limit = 1 << 20;
    const bytes = try std.testing.allocator.alloc(u8, limit + 1);
    defer std.testing.allocator.free(bytes);
    @memset(bytes, ' ');
    @memcpy(bytes[0..document.len], document);

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = "" });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">id\nAA\n" });
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);

    for ([_]usize{ 0, document.len, limit - 1, limit, limit + 1 }) |length| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = bytes[0..length] });
        var args = cli.Args.init(&.{ input_path, "--rule-file", rule_path, "--format", "count" });
        var buffer: [128]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        if (length == 0 or length > limit) {
            const expected = if (length == 0) error.InvalidRuleFile else error.RuleFileTooLarge;
            try std.testing.expectError(expected, digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, null));
            try std.testing.expectEqualStrings("", writer.buffered());
        } else {
            _ = try digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, null);
            try std.testing.expectEqualStrings("records=1\tresidues=2\tsites=0\toccurrences=1\n", writer.buffered());
        }
    }
}

test "[integration] - [definition file]: bounds bytes read through EOF" {
    const document =
        \\{"schema":"zpx.definition.v3","rule":"trypsin"}
    ;
    const limit = zpx.definition.MAX_BYTES;
    const bytes = try std.testing.allocator.alloc(u8, limit + 1);
    defer std.testing.allocator.free(bytes);
    @memset(bytes, ' ');
    @memcpy(bytes[0..document.len], document);

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">id\nAA\n" });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "definition.json", .data = "" });
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(dir);
    const input_path = try std.fs.path.join(std.testing.allocator, &.{ dir, "input.fa" });
    defer std.testing.allocator.free(input_path);
    const definition_path = try std.fs.path.join(std.testing.allocator, &.{ dir, "definition.json" });
    defer std.testing.allocator.free(definition_path);

    for ([_]usize{ limit, limit + 1 }) |length| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "definition.json", .data = bytes[0..length] });
        var stdout_buffer: [128]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(&.{ "digest", input_path, "--definition", definition_path, "--format", "count" }, &stdout_buffer, &stderr_buffer);
        if (length > limit) {
            try std.testing.expectEqual(cli.Status.failure, result.exit_code);
            try std.testing.expectEqualStrings("", result.stdout);
            var expected_buffer: [512]u8 = undefined;
            const expected = try std.fmt.bufPrint(&expected_buffer, "zpx: {s}: limit error: a definition file holds at most 1 MiB [limit.file-size]\n", .{definition_path});
            try std.testing.expectEqualStrings(expected, result.stderr);
        } else {
            try std.testing.expectEqual(cli.Status.success, result.exit_code);
            try std.testing.expectEqualStrings("records=1\tresidues=2\tsites=0\toccurrences=1\n", result.stdout);
            try std.testing.expectEqualStrings("", result.stderr);
        }
    }
}

test "[failure] - [mass window]: rejects malformed mass options" {
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--fixed", "[Carbamidomethyl]@C" }, .err = error.FixedModsWithoutMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--fixed", "[Acetyl]@N-term", "--mass", "1:" }, .err = error.ModificationsNeedForms },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--max-variable", "1" }, .err = error.ModificationsNeedForms },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--format", "forms" }, .err = error.VariableWithoutLimit },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--max-variable", "1", "--format", "forms" }, .err = error.LimitWithoutVariable },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--max-variable", "6", "--format", "forms" }, .err = error.InvalidVariableLimit },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--variable", "[Oxidised]@M", "--max-variable", "1", "--format", "forms" }, .err = error.UnknownModification },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--fixed", "[-60]@G", "--format", "forms" }, .err = error.ResidueWithoutMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "5:1" }, .err = error.InvertedMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "500" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", ":500" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1.0000000001:" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "18446744073.709551615:" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--mass", "2:" }, .err = error.RepeatedOption },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--fixed", "[1]@C" }, .err = error.UnknownModification },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--fixed", "[+1]@C,C" }, .err = error.RepeatedPosition },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--fixed", "[+1]@c" }, .err = error.InvalidModification },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--fixed", "[+1]@C," }, .err = error.InvalidModification },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--fixed", "[+1]@B" }, .err = error.InvalidModification },
    };
    for (cases) |case| {
        var args = cli.Args.init(case.args);
        var buffer: [256]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        try std.testing.expectError(case.err, digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, null));
        try std.testing.expectEqualStrings("", writer.buffered());
    }
    var args = cli.Args.init(&.{ "--explain", "--digest", "trypsin", "--mass", "1:" });
    var buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try std.testing.expectError(error.SettingsWithExplain, rules_command.run(std.testing.allocator, std.testing.io, &args, &writer, null));
    try std.testing.expectEqualStrings("", writer.buffered());
}

test "[cli] - [digest]: a definition file given with a rule or a setting option is refused, and writes nothing" {
    const definition_path = "tests/data/digest-definition.json";
    const conflicts = [_][]const []const u8{
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--digest", "trypsin" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--missed", "1" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--specificity", "full" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--initiator-met" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--cut-after", "K" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--ambiguity", "skip" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--mass", "1:" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--fixed", "[Carbamidomethyl]@C" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--variable", "[Oxidation]@M" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--max-variable", "1" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--strict-sites" },
    };
    var buffer: [4096]u8 = undefined;
    for (conflicts) |conflict| {
        var conflict_args = cli.Args.init(conflict);
        var conflict_writer = std.Io.Writer.fixed(&buffer);
        try std.testing.expectError(error.ConflictingDefinition, digest_command.run(std.testing.allocator, std.testing.io, &conflict_args, &conflict_writer, null));
        try std.testing.expectEqualStrings("", conflict_writer.buffered());
    }
    var space_output: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer space_output.deinit();
    var space_args = cli.Args.init(&.{ "tests/data/digest.fa", "--definition", definition_path, "--missed", "1" });
    try std.testing.expectError(error.ConflictingDefinition, space_command.run(std.testing.allocator, std.testing.io, &space_args, "/nonexistent/zpx-scratch-parent", &space_output.writer, null));
    try std.testing.expectEqualStrings("", space_output.written());
}

test "[failure] - [mods command]: rejects missing, conflicting, and invalid requests" {
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{}, .err = error.MissingMode },
        .{ .args = &.{ "--list", "--mass", "1" }, .err = error.ConflictingModes },
        .{ .args = &.{ "--list", "--tolerance", "1" }, .err = error.MassOptionsWithoutMass },
        .{ .args = &.{ "--mass", "1e3" }, .err = error.InvalidDaltons },
        .{ .args = &.{ "--mass", "1", "--tolerance", "-1" }, .err = error.InvalidDaltons },
        .{ .args = &.{ "--mass", "1", "--combinations", "3" }, .err = error.InvalidChoice },
        .{ .args = &.{ "--mass", "1", "--combinations", "1", "--combinations", "2" }, .err = error.RepeatedOption },
        .{ .args = &.{ "--explain", "Oxidised" }, .err = error.UnknownModification },
        .{ .args = &.{ "--explain", "[Oxidation]@Z" }, .err = error.InvalidModification },
        .{ .args = &.{"--explain"}, .err = error.MissingOptionValue },
        .{ .args = &.{ "--list", "extra" }, .err = error.UnexpectedArgument },
        .{ .args = &.{"--unknown"}, .err = error.UnknownOption },
    };
    for (cases) |case| {
        var output: std.Io.Writer.Allocating = .init(std.testing.allocator);
        defer output.deinit();
        var cursor = cli.Args.init(case.args);
        try std.testing.expectError(case.err, mods_command.run(std.testing.allocator, std.testing.io, &cursor, &output.writer, null));
    }
}

test "[failure] - [check command]: rejects incomplete and repeated requests" {
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{}, .err = error.MissingInput },
        .{ .args = &.{ "-", "--contaminants", "-" }, .err = error.RepeatedStandardInput },
        .{ .args = &.{ "a.fa", "--definition", "x", "--definition", "y" }, .err = error.RepeatedOption },
        .{ .args = &.{ "a.fa", "--tag", "a b" }, .err = error.InvalidTag },
        .{ .args = &.{ "a.fa", "--decoy-tag", "rev_" }, .err = error.DecoyTagWithoutDefinition },
        .{ .args = &.{ "a.fa", "--definition", "tests/data/decoy-overlap.json", "--decoy-tag", "a\tb" }, .err = error.InvalidTag },
        .{ .args = &.{ "a.fa", "--definition", "x", "--decoy-tag", "rev_", "--decoy-tag", "rev_" }, .err = error.RepeatedOption },
        .{ .args = &.{ "a.fa", "--mass", "1:2" }, .err = error.UnknownOption },
    };
    for (cases) |case| {
        var buffer: [256]u8 = undefined;
        try std.testing.expectError(case.err, runCheckCommand(case.args, &buffer));
    }
}

fn runCheckCommand(args: []const []const u8, buffer: []u8) !void {
    var cursor = cli.Args.init(args);
    var writer = std.Io.Writer.fixed(buffer);
    var failure: Failure = .{};
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(parent);
    _ = try check_command.run(std.testing.allocator, std.testing.io, &cursor, parent, &writer, &failure);
}

test "[failure] - [decoy command]: rejects requests that do not fit the method" {
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{}, .err = error.MissingInput },
        .{ .args = &.{ FIXTURE_PATH, "--method", "decoy" }, .err = error.InvalidChoice },
        .{ .args = &.{ FIXTURE_PATH, "--order", "random" }, .err = error.InvalidChoice },
        .{ .args = &.{ FIXTURE_PATH, "--tagged", "skip" }, .err = error.InvalidChoice },
        .{ .args = &.{ FIXTURE_PATH, "--digest", "trypsin" }, .err = error.UnexpectedDecoyRule },
        .{ .args = &.{ FIXTURE_PATH, "--method", "pseudo-reverse" }, .err = error.MissingDecoyRule },
        .{ .args = &.{ FIXTURE_PATH, "--seed", "1" }, .err = error.SeedWithoutShuffle },
        .{ .args = &.{ FIXTURE_PATH, "--method", "shuffle", "--seed", "-1" }, .err = error.InvalidValue },
        .{ .args = &.{ FIXTURE_PATH, "--method", "shuffle", "--seed", "1_000" }, .err = error.InvalidValue },
        .{ .args = &.{ FIXTURE_PATH, "--method", "shuffle", "--seed", "+7" }, .err = error.InvalidValue },
        .{ .args = &.{ FIXTURE_PATH, "--method", "pseudo-reverse", "--digest", "trypsin", "--keep-initiator" }, .err = error.InitiatorNotKept },
        .{ .args = &.{ FIXTURE_PATH, "--tag", "" }, .err = error.InvalidTag },
        .{ .args = &.{ FIXTURE_PATH, "--tag", "a", "--tag", "b" }, .err = error.RepeatedOption },
        .{ .args = &.{ FIXTURE_PATH, "--method", "reverse-switch", "--digest", "trypsin", "--cut-after", "K" }, .err = error.ConflictingProfileRule },
        .{ .args = &.{ FIXTURE_PATH, "--mass", "1:2" }, .err = error.UnknownOption },
        .{ .args = &.{ FIXTURE_PATH, "--contaminants", "-", "--decoy-input", "-" }, .err = error.RepeatedStandardInput },
        .{ .args = &.{ FIXTURE_PATH, "--contaminant-decoys", "maybe" }, .err = error.InvalidChoice },
        .{ .args = &.{ FIXTURE_PATH, "--contaminant-decoys", "no", "--contaminant-decoys", "yes" }, .err = error.RepeatedOption },
        .{ .args = &.{ FIXTURE_PATH, "--contaminants" }, .err = error.MissingOptionValue },
        .{ .args = &.{ FIXTURE_PATH, "--digest", "trypsin", "--entrapment-copies", "0" }, .err = error.InvalidEntrapmentCopies },
        .{ .args = &.{ FIXTURE_PATH, "--digest", "trypsin", "--entrapment-copies", "17" }, .err = error.InvalidEntrapmentCopies },
        .{ .args = &.{ FIXTURE_PATH, "--digest", "trypsin", "--entrapment-copies", "0_2" }, .err = error.InvalidValue },
        .{ .args = &.{ FIXTURE_PATH, "--entrapment-copies", "1" }, .err = error.MissingDecoyRule },
        .{ .args = &.{ FIXTURE_PATH, "--entrapment-tag", "e_" }, .err = error.EntrapmentTagWithoutCopies },
        .{ .args = &.{ FIXTURE_PATH, "--digest", "trypsin", "--entrapment-copies", "1", "--entrapment-tag", "e e" }, .err = error.InvalidTag },
        .{ .args = &.{ FIXTURE_PATH, "--overlap", "tests/data/decoy-overlap.json" }, .err = error.OverlapWithoutReport },
    };
    for (cases) |case| {
        var buffer: [256]u8 = undefined;
        var failure: Failure = .{};
        try std.testing.expectError(case.err, runDecoyCommand(case.args, &buffer, &failure));
        if (case.err == error.InvalidChoice) try std.testing.expectEqualStrings(case.args[1], failure.option.?);
    }
}
fn runDecoyCommand(args: []const []const u8, buffer: []u8, failure: *Failure) !void {
    var cursor = cli.Args.init(args);
    var writer = std.Io.Writer.fixed(buffer);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(parent);
    try decoy_command.run(std.testing.allocator, std.testing.io, &cursor, parent, &writer, failure);
}

test "[failure] - [space command]: rejects requests that do not fit the job" {
    const allocator = std.testing.allocator;
    const cases = [_]struct { args: []const []const u8, err: anyerror }{
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--decoys", "shuffle" }, .err = error.InvalidChoice },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--identity", "loose" }, .err = error.InvalidChoice },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "fasta" }, .err = error.InvalidChoice },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--format", "tsv", "--format", "count" }, .err = error.RepeatedOption },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--decoy-input", "tests/data/decoy.fa" }, .err = error.DecoyInputWithDecoys },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "formic-acid" }, .err = error.RuleWithoutCleavageSide },
        .{ .args = &.{ "-", "--digest", "trypsin", "--contaminants", "-" }, .err = error.RepeatedStandardInput },
        .{ .args = &.{ "--digest", "trypsin" }, .err = error.MissingInput },
    };
    for (cases) |case| {
        var failure: Failure = .{};
        try std.testing.expectError(case.err, runSpaceCommand(allocator, case.args, &failure));
        if (case.err == error.InvalidChoice) try std.testing.expectEqualStrings(case.args[3], failure.option.?);
    }
}

fn runSpaceCommand(allocator: std.mem.Allocator, args: []const []const u8, failure: ?*Failure) !void {
    var output: std.Io.Writer.Allocating = .init(allocator);
    defer output.deinit();
    var cursor = cli.Args.init(args);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    try space_command.run(allocator, std.testing.io, &cursor, parent, &output.writer, failure);
}

test "[fuzz] - [arguments]: every argument list parses to a request or a syntax error that names one of its arguments" {
    rounds = 0;
    parsed = 0;
    try fuzz.run(fuzzArguments, &.{
        &.{"digest\x00tests/data/digest.fa\x00--digest\x00trypsin\x00--missed\x002\x00--length\x007:30\x00--format\x00count"},
        &.{"digest\x00in.fa\x00--cut-after\x00KR\x00--restrict\x00P\x00--variable\x00[Oxidation]@M\x00--max-variable\x002\x00--mass\x00500:5000"},
        &.{"decoy\x00a.fa\x00b.fa\x00--method\x00shuffle\x00--seed\x007\x00--tag\x00rev_\x00--order\x00targets-first\x00--report\x00r.json"},
        &.{"decoy\x00a.fa\x00--contaminants\x00c.fa\x00--digest\x00trypsin\x00--entrapment-copies\x002\x00--contaminant-decoys\x00no"},
        &.{"check\x00a.fa\x00--tag\x00x_\x00--tag\x00y_\x00--decoy-tag\x00rev_\x00--definition\x00d.json\x00--in-memory"},
        &.{"space\x00a.fa\x00--digest\x00trypsin\x00--decoys\x00none\x00--identity\x00il\x00--format\x00plan\x00--decoy-input\x00d.fa"},
        &.{"mods\x00--mass\x00+15.995\x00--tolerance\x000.02\x00--combinations\x002"},
        &.{"compare\x00in.fa\x00--format\x00tsv"},
        &.{"explain\x00--digest\x00trypsin\x00--missed\x001"},
    });
    try std.testing.expect(rounds > 0 and parsed * 2 > rounds);
}

var rounds: usize = 0;
var parsed: usize = 0;

const MAX_FUZZ_ARGS = 32;

fn fuzzArguments(_: void, smith: *std.testing.Smith) !void {
    var bytes: [fuzz.MAX_PART]u8 = undefined;
    const line = bytes[0..smith.slice(&bytes)];
    var args: [MAX_FUZZ_ARGS][]const u8 = undefined;
    var count: usize = 0;
    var pieces = std.mem.splitScalar(u8, line, 0);
    while (pieces.next()) |piece| {
        if (count == args.len) break;
        args[count] = piece;
        count += 1;
    }
    rounds += 1;
    const command = args[0];
    var cursor = cli.Args.init(args[1..count]);
    var failure: Failure = .{};
    const allocator = std.testing.allocator;
    const outcome = blk: {
        if (std.mem.eql(u8, command, "decoy")) {
            var arguments: decoy_command.Arguments = .{};
            break :blk cli.parse(decoy_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, command, "check")) {
            var arguments: check_command.Arguments = .{};
            defer arguments.tags.deinit(allocator);
            break :blk cli.parse(check_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, command, "space")) {
            var arguments: space_command.Arguments = .{};
            defer arguments.set.deinit(allocator);
            break :blk cli.parse(space_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, command, "mods")) {
            var arguments: mods_command.Arguments = .{};
            break :blk cli.parse(mods_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, command, "compare")) {
            var arguments: rules_command.Compared = .{};
            break :blk cli.parse(rules_command.COMPARE_GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, command, "explain")) {
            var set: cli.SetOptions = .{};
            defer set.deinit(allocator);
            break :blk cli.parse(.{ .options = &cli.SetOptions.OPTIONS }, allocator, &cursor, &set, &failure);
        }
        var arguments: digest_command.Arguments = .{};
        defer arguments.set.deinit(allocator);
        break :blk cli.parse(digest_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
    };
    if (cursor.index > 0) parsed += 1;
    outcome catch |err| switch (err) {
        error.MissingInput, error.TooManyInputs => {},
        error.UnknownOption, error.UnexpectedArgument, error.MissingOptionValue, error.RepeatedOption => try expectNamed(failure.value, args[1..count]),
        error.InvalidChoice, error.InvalidValue, error.InvalidDaltons, error.InvalidLength, error.InvalidMass => {
            try expectNamed(failure.option, args[1..count]);
            try expectNamed(failure.value, args[1..count]);
        },
        else => return err,
    };
}

fn expectNamed(named: ?[]const u8, args: []const []const u8) !void {
    const text = named orelse return error.SyntaxErrorNamesNoArgument;
    for (args) |arg| {
        if (std.mem.eql(u8, arg, text)) return;
    }
    return error.SyntaxErrorNamesAnotherArgument;
}
