//! The `zpx` command line through `cli.run`: usage and syntax errors and their exit statuses, the
//! line each library failure prints with its code and hint, the help and version texts, and the
//! refusals a command makes while it parses its arguments, before any job runs. A fuzz target
//! feeds mutated argument lists to each command's grammar and checks that every parse gives a
//! request, or a syntax error that names one of the arguments given.

const std = @import("std");

const zpx = @import("zpx");
const Failure = zpx.failure.Failure;
const fuzz = @import("fuzz");
const command = @import("command");
const cli = @import("main").cli;
const check_command = @import("main").check_command;
const decoy_command = @import("main").decoy_command;
const digest_command = @import("main").digest_command;
const mods_command = @import("main").mods_command;
const rules_command = @import("main").rules_command;
const space_command = @import("main").space_command;

// --- Tests ---

test "[unit] - [failures]: the limits a failure's text states are the library's constants" {
    const Limit = struct { err: anyerror, stated: []const u8 };
    const limits = [_]Limit{
        .{ .err = error.TooManyInputs, .stated = std.fmt.comptimePrint("more than {d},{d} inputs", .{ zpx.streams.MAX_INPUTS / 1000, zpx.streams.MAX_INPUTS % 1000 }) },
        .{ .err = error.TooManyModifications, .stated = std.fmt.comptimePrint("{d} fixed or {d} variable", .{ zpx.mods.MAX_DECLARATIONS, zpx.mods.MAX_DECLARATIONS }) },
        .{ .err = error.InvalidVariableLimit, .stated = std.fmt.comptimePrint("0 to {d}", .{zpx.mods.MAX_VARIABLE_LIMIT}) },
        .{ .err = error.InvalidEntrapmentCopies, .stated = std.fmt.comptimePrint("1 to {d}", .{zpx.decoy.MAX_ENTRAPMENT_COPIES}) },
        .{ .err = error.TooManyTags, .stated = std.fmt.comptimePrint("more than {d} tags", .{zpx.check.MAX_EXTRA_TAGS}) },
        .{ .err = error.PeptideTooLong, .stated = std.fmt.comptimePrint("{d},{d:0>3} residues", .{ zpx.mods.MAX_PEPTIDE_LEN / 1000, zpx.mods.MAX_PEPTIDE_LEN % 1000 }) },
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

test "[cli] - [usage]: each syntax error exits 2 with its own text" {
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
        .{ .args = &.{ "digest", fa }, .stderr = "zpx: usage error: no rule given; use --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES; without an enzyme, use --specificity none [usage.missing-rule]\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--cut-after", "K" }, .stderr = "zpx: usage error: --digest and --cut-after given together; choose one rule [usage.conflict]\n" },
        .{ .args = &.{ "digest", fa, "--definition", "tests/data/digest-definition.json", "--missed", "1" }, .stderr = "zpx: usage error: --missed given with --definition; the file states the settings [usage.conflict]\n" },
        .{ .args = &.{ "decoy", fa, "--digest", "trypsin" }, .stderr = "zpx: usage error: --method reverse takes no rule; got --digest [usage.not-applicable]\n" },
        .{ .args = &.{ "decoy", fa, "--entrapment-copies", "1" }, .stderr = "zpx: usage error: --entrapment-copies needs the rule of the search, such as --digest trypsin; for a search without an enzyme, use --digest no-cleavage [usage.missing-rule]\n" },
        .{ .args = &.{ "decoy", fa, "--method", "reverse-switch" }, .stderr = "zpx: usage error: --method reverse-switch needs a rule [usage.missing-rule]\n" },
        .{ .args = &.{ "decoy", fa, "--seed", "1" }, .stderr = "zpx: usage error: --seed applies only to --method shuffle and entrapment [usage.not-applicable]\n" },
        .{ .args = &.{ "decoy", fa, "--method", "pseudo-reverse", "--digest", "trypsin", "--keep-initiator" }, .stderr = "zpx: usage error: --keep-initiator applies only to reverse and shuffle; got pseudo-reverse [usage.not-applicable]\n" },
        .{ .args = &.{ "decoy", fa, "--entrapment-tag", "e_" }, .stderr = "zpx: usage error: --entrapment-tag needs --entrapment-copies [usage.needs]\n" },
        .{ .args = &.{ "decoy", fa, "--overlap", "tests/data/decoy-overlap.json" }, .stderr = "zpx: usage error: --overlap needs --report [usage.needs]\n" },
        .{ .args = &.{ "check", fa, "--decoy-tag", "rev_" }, .stderr = "zpx: usage error: --decoy-tag needs --definition [usage.needs]\n" },
    };
    for (cases) |case| {
        try command.expectUsageRefusal(case.args, case.stderr);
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
    const dir = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir);
    const dir_slash = try std.fmt.allocPrint(allocator, "{s}/", .{dir});
    defer allocator.free(dir_slash);

    const Case = struct { args: []const []const u8, status: cli.Status, stderr: []const u8, quiet: bool = false };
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
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--max-variable", "13", "--format", "count" }, .status = .usage, .stderr = "zpx: --max-variable 13: settings error: expected 0 to 12 [settings.range]\n" },
        .{ .args = &.{ "decoy", "%seq.fa", "--digest", "trypsin", "--entrapment-copies", "300" }, .status = .usage, .stderr = "zpx: --entrapment-copies 300: settings error: expected 1 to 255 [settings.range]\n" },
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
        .{ .args = &.{ "digest", "%seq.fa", "--specificity", "none" }, .status = .usage, .stderr = "zpx: --specificity none: settings error: a set without an enzyme needs a longest peptide, such as --length 8:12 for HLA class I or 12:25 for class II [settings.length]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--specificity", "none", "--length", "8:", "--format", "count" }, .status = .usage, .stderr = "zpx: --specificity none: settings error: a set without an enzyme needs a longest peptide, such as --length 8:12 for HLA class I or 12:25 for class II [settings.length]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--length", "8:", "--specificity", "none" }, .status = .usage, .stderr = "zpx: --specificity none: settings error: a set without an enzyme needs a longest peptide, such as --length 8:12 for HLA class I or 12:25 for class II [settings.length]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--specificity", "semi", "--length", "8:12" }, .status = .usage, .stderr = "zpx: usage error: no rule given; use --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES; without an enzyme, use --specificity none [usage.missing-rule]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--specificity", "none", "--missed", "1" }, .status = .usage, .stderr = "zpx: --missed 1: settings error: missed cleavages do not apply to --specificity none [settings.missed]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]M", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Oxidation]M: settings error: expected [TERM]@POSITIONS, such as [Oxidation]@M [settings.modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Formula:C2H3NQ]@K", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Formula:C2H3NQ]@K: settings error: expected elements with counts, such as Formula:C2H3NO [settings.formula]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxydation]@M", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Oxydation]@M: settings error: no Unimod record has this name; did you mean Oxidation? [settings.unknown-modification]\n" },
        .{ .args = &.{ "mods", "--explain", "Oxydation" }, .status = .usage, .stderr = "zpx: --explain Oxydation: settings error: no Unimod record has this name; did you mean Oxidation? [settings.unknown-modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Carbamidomethyl]@C", "--fixed", "[Carbamidomethyl]@C", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [Carbamidomethyl]@C: settings error: declared twice; one declaration lists every site, as in [Phospho]@S,T,Y [settings.repeated-modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Carbamidomethyl]@C", "--fixed", "[Oxidation]@C", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [Oxidation]@C: settings error: a position already carries another fixed modification [settings.fixed-clash]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Oxidation]@M^2", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [Oxidation]@M^2: settings error: a fixed modification takes no cap [settings.fixed-cap]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Phospho]@G", "--strict-sites", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [Phospho]@G: settings error: Unimod lists no such site for it, and --strict-sites is on [settings.outside-sites]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[-200.0]@G", "--mass", "1:" }, .status = .usage, .stderr = "zpx: --fixed [-200.0]@G: settings error: leaves a residue weighing zero or less [settings.weightless]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--fixed", "[Carbamidomethyl]@C" }, .status = .usage, .stderr = "zpx: settings error: a fixed modification changes span output only with --mass [settings.needs-mass]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--max-variable", "1" }, .status = .usage, .stderr = "zpx: settings error: variable and terminal modifications need --format forms or count [settings.needs-forms]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M", "--format", "count" }, .status = .usage, .stderr = "zpx: usage error: --variable needs --max-variable [usage.needs]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M^13", "--max-variable", "2", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Oxidation]@M^13: settings error: a cap ^N takes 1 to 12 [settings.modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[+1.0000000001]@M", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [+1.0000000001]@M: settings error: a mass delta takes at most nine decimals [settings.modification]\n" },
        .{ .args = &.{ "digest", "%seq.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M,M", "--max-variable", "1", "--format", "count" }, .status = .usage, .stderr = "zpx: --variable [Oxidation]@M,M: settings error: names one position twice [settings.modification]\n" },
        .{ .args = &.{ "space", "%seq.fa", "--digest", "trypsin", "--fixed", "[+1]@I", "--identity", "il" }, .status = .usage, .stderr = "zpx: settings error: I and L weigh differently after the fixed modifications [settings.il-mass]\n" },
        .{ .args = &.{ "check", "%seq.fa", "--tag", "rev P" }, .status = .usage, .stderr = "zpx: --tag \"rev P\": settings error: a tag is not empty and holds no space or control byte [settings.tag]\n" },
        .{ .args = &.{ "check", "%seq.fa", "--tag", "", "--definition", "%absent.json" }, .status = .usage, .stderr = "zpx: --tag \"\": settings error: a tag is not empty and holds no space or control byte [settings.tag]\n" },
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
        .{ .args = &.{ "digest", "tests/data/mass-overflow.fa", "--digest", "trypsin", "--fixed", "[+280000000]@W", "--mass", "1:" }, .status = .failure, .stderr = "zpx: tests/data/mass-overflow.fa: input error: record 2 (heavy) weighs more than 2^64 nanodaltons [input.protein-mass]\n" },
        .{ .args = &.{ "digest", "%long.fa", "--digest", "trypsin", "--length", "1:70000", "--variable", "[Oxidation]@M", "--max-variable", "1", "--format", "forms" }, .status = .usage, .stderr = "zpx: settings error: peptidoforms and the search space hold peptides of at most 65,534 residues [settings.length]\n" },
        .{ .args = &.{ "space", "%long.fa", "--digest", "trypsin", "--length", "1:70000", "--format", "count" }, .status = .usage, .stderr = "zpx: settings error: peptidoforms and the search space hold peptides of at most 65,534 residues [settings.length]\n" },
        .{ .args = &.{ "digest", "%missing.fa", "--digest", "trypsin" }, .status = .failure, .stderr = "zpx: %missing.fa: system error: cannot open: no such file [system.open]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "lys-c", "%missing.fa" }, .status = .failure, .stderr = "zpx: %missing.fa: system error: cannot open: no such file [system.open]\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--report", "%missing/report.json" }, .status = .failure, .stderr = "zpx: %missing/report.json: system error: cannot write the report: no such file [system.write]\n", .quiet = true },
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
        const result = try command.run(args[0..case.args.len], &stdout_buffer, &stderr_buffer);
        errdefer std.debug.print("args: {f}\n", .{std.json.fmt(case.args, .{})});
        try std.testing.expectEqual(case.status, result.exit_code);
        if (case.status == .usage or case.quiet) try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(expected, result.stderr);
    }
}

test "[unit] - [help]: every option a command's grammar takes is named in its help" {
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

test "[cli] - [options]: --specificity none without a rule writes the bytes of --digest no-cleavage, and a definition file may leave the longest peptide open" {
    var buffers: [2][16 << 10]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const fa = "tests/data/digest.fa";
    const jobs = [_][3][]const u8{ .{ "digest", "--format", "tsv" }, .{ "digest", "--format", "fasta" }, .{ "digest", "--format", "count" }, .{ "digest", "--format", "forms" }, .{ "space", "--format", "tsv" }, .{ "space", "--format", "count" }, .{ "space", "--format", "plan" } };
    for (jobs) |job| {
        const plain = try command.run(&.{ job[0], fa, job[1], job[2], "--specificity", "none", "--length", "2:4" }, &buffers[0], &stderr_buffer);
        try std.testing.expectEqual(cli.Status.success, plain.exit_code);
        const named = try command.run(&.{ job[0], fa, job[1], job[2], "--digest", "no-cleavage", "--specificity", "none", "--length", "2:4" }, &buffers[1], &stderr_buffer);
        try std.testing.expect(plain.stdout.len > 0);
        try std.testing.expectEqualStrings(named.stdout, plain.stdout);
    }

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "open.json", .data = "{\"schema\":\"zpx.definition.v3\",\"rule\":\"no-cleavage\",\"specificity\":\"none\",\"length\":{\"min\":1,\"max\":null}}" });
    const path = try directory.dir.realPathFileAlloc(std.testing.io, "open.json", std.testing.allocator);
    defer std.testing.allocator.free(path);
    const open = try command.run(&.{ "digest", fa, "--definition", path, "--format", "count" }, &buffers[0], &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, open.exit_code);
}

test "[cli] - [options]: the digest, space, and mods options given here reach the library as the requests they name" {
    var failure: Failure = .{};
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const trypsin = try zpx.rules.resolve("trypsin");

    var digested: std.Io.Writer.Allocating = .init(allocator);
    defer digested.deinit();
    var digest_args = cli.Args.init(&.{ "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "semi", "--missed", "1", "--length", "2:5", "--initiator-met", "--mass", "100:2000" });
    _ = try digest_command.run(allocator, io, &digest_args, &digested.writer, &failure);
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
    failure = .{};
    _ = try zpx.digest.run(allocator, io, .{ .input = "tests/data/digest.fa", .definition = &set, .format = .tsv }, &expected_digest.writer, &failure);
    try std.testing.expectEqualStrings(expected_digest.written(), digested.written());

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    var spaced: std.Io.Writer.Allocating = .init(allocator);
    defer spaced.deinit();
    var space_args = cli.Args.init(&.{ "tests/data/digest.fa", "--digest", "trypsin", "--contaminants", "tests/data/decoy.fa", "--decoys", "none", "--identity", "exact", "--format", "count" });
    try space_command.run(allocator, io, &space_args, parent, &spaced.writer, &failure);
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
    try mods_command.run(allocator, io, &list_args, &listed.writer, &failure);
    var expected_list: std.Io.Writer.Allocating = .init(allocator);
    defer expected_list.deinit();
    try zpx.mods.writeTable(&expected_list.writer);
    try std.testing.expectEqualStrings(expected_list.written(), listed.written());

    var matched: std.Io.Writer.Allocating = .init(allocator);
    defer matched.deinit();
    var mass_args = cli.Args.init(&.{ "--mass", "15.994915", "--tolerance", "0.01", "--combinations", "2" });
    try mods_command.run(allocator, io, &mass_args, &matched.writer, &failure);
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
    var failure: Failure = .{};
    const explain = std.mem.eql(u8, format, "explain");
    var args = cli.Args.init(if (explain) &.{ "--explain", "--rule-file", rule_path } else &.{ input_path, "--rule-file", rule_path, "--format", format });
    var output_buffer: [2048]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    if (explain) {
        try rules_command.run(allocator, std.testing.io, &args, &writer, &failure);
    } else {
        _ = try digest_command.run(allocator, std.testing.io, &args, &writer, &failure);
    }
    try std.testing.expect(writer.buffered().len != 0);
}

test "[integration] - [custom rule file]: a command run through a rule file passes allocation failures on, frees its state, and counts a pockets rule's sites" {
    var failure: Failure = .{};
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

    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "pockets.fa", .data = ">protein\nAAKRR\n" });
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "pockets.json",
        .data =
        \\{"schema":"zpx.rule.v1","name":"fixture","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"KR"}
        ,
    });
    const pockets_input = try directory.dir.realPathFileAlloc(std.testing.io, "pockets.fa", std.testing.allocator);
    defer std.testing.allocator.free(pockets_input);
    const pockets_rule = try directory.dir.realPathFileAlloc(std.testing.io, "pockets.json", std.testing.allocator);
    defer std.testing.allocator.free(pockets_rule);
    var pockets_args = cli.Args.init(&.{ pockets_input, "--rule-file", pockets_rule, "--format", "count" });
    var counts_buffer: [256]u8 = undefined;
    var counts = std.Io.Writer.fixed(&counts_buffer);
    _ = try digest_command.run(std.testing.allocator, std.testing.io, &pockets_args, &counts, &failure);
    try std.testing.expectEqualStrings("records=1\tresidues=5\tsites=2\toccurrences=3\n", counts.buffered());
}

test "[unit] - [scratch parent]: is TMPDIR when set and nonempty, else /var/tmp" {
    try std.testing.expectEqualStrings("/scratch/fast", cli.scratchParent("/scratch/fast"));
    try std.testing.expectEqualStrings("x", cli.scratchParent("x"));
    try std.testing.expectEqualStrings("/tmp", cli.scratchParent("/tmp"));
    try std.testing.expectEqualStrings("/var/tmp", cli.scratchParent(""));
    try std.testing.expectEqualStrings("/var/tmp", cli.scratchParent(null));
}

test "[cli] - [help]: writes help to stdout for empty and explicit help arguments" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;

    const empty_args = [_][]const u8{};
    const empty_result = try command.run(empty_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, empty_result.exit_code);
    try std.testing.expectEqualStrings(cli.USAGE_TEXT, empty_result.stdout);
    try std.testing.expectEqualStrings("", empty_result.stderr);

    const help_args = [_][]const u8{"--help"};
    const help_result = try command.run(help_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, help_result.exit_code);
    try std.testing.expectEqualStrings(cli.USAGE_TEXT, help_result.stdout);
    try std.testing.expectEqualStrings("", help_result.stderr);
}

test "[cli] - [version]: writes its version to stdout" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const version_args = [_][]const u8{"--version"};

    const result = try command.run(version_args[0..], &stdout_buffer, &stderr_buffer);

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

test "[cli] - [usage]: rejects unknown or extra top-level arguments with usage status and no standard output" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const unknown_args = [_][]const u8{"--unknown"};

    const result = try command.run(unknown_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(
        "zpx: usage error: unknown option --unknown [usage.unknown-option]\n" ++ cli.USAGE_TEXT,
        result.stderr,
    );

    const command_args = [_][]const u8{"search"};
    const unknown_command = try command.run(command_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, unknown_command.exit_code);
    try std.testing.expectEqualStrings("zpx: usage error: unknown command search [usage.unknown-command]\n" ++ cli.USAGE_TEXT, unknown_command.stderr);

    const extra_args = [_][]const u8{ "--help", "extra" };
    const extra = try command.run(extra_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, extra.exit_code);
    try std.testing.expectEqualStrings("", extra.stdout);
    try std.testing.expectEqualStrings("zpx: usage error: unexpected argument extra [usage.unexpected-argument]\n" ++ cli.USAGE_TEXT, extra.stderr);
}

test "[cli] - [inputs]: more inputs than a word has bits are each read, listed, and counted" {
    const allocator = std.testing.allocator;
    const count = 65;
    var args: std.ArrayList([]const u8) = .empty;
    defer args.deinit(allocator);
    try args.appendSlice(allocator, &.{ "space", "--contaminants", "tests/data/decoy-contaminants.fa" });
    try args.appendNTimes(allocator, "tests/data/digest.fa", count - 1);
    try args.appendSlice(allocator, &.{ "--digest", "trypsin", "--format", "count" });
    const buffer = try allocator.alloc(u8, 1 << 16);
    defer allocator.free(buffer);
    var stderr_buffer: [1024]u8 = undefined;
    const counted = try command.run(args.items, buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, counted.exit_code);
    var lines = std.mem.splitScalar(u8, counted.stdout, '\n');
    _ = lines.next();
    for (0..count) |index| {
        const role = if (index < count - 1) "target" else "contaminant";
        var start: [64]u8 = undefined;
        try std.testing.expectStringStartsWith(lines.next().?, try std.fmt.bufPrint(&start, "input={d}\trole={s}\tpeptides=", .{ index, role }));
    }
    try std.testing.expectStringStartsWith(lines.next().?, "role=target\tpeptides=");

    args.items[0] = "check";
    args.shrinkRetainingCapacity(args.items.len - 4);
    const checked = try command.run(args.items, buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, checked.exit_code);
    const report = try std.json.parseFromSlice(std.json.Value, allocator, checked.stdout, .{});
    defer report.deinit();
    try std.testing.expectEqual(count, report.value.object.get("inputs").?.array.items.len);
}

test "[cli] - [limits]: too many inputs, tags, and modifications exit 1, as limits" {
    const inputs = try std.testing.allocator.alloc([]const u8, 2 + zpx.streams.MAX_INPUTS);
    defer std.testing.allocator.free(inputs);
    inputs[0] = "check";
    @memset(inputs[1..], "tests/data/decoy.fa");
    var tag_names: [zpx.check.MAX_EXTRA_TAGS + 1][4]u8 = undefined;
    var tags: [2 + 2 * tag_names.len][]const u8 = undefined;
    tags[0..2].* = .{ "check", "tests/data/decoy.fa" };
    for (&tag_names, 0..) |*name, index| tags[2 + 2 * index ..][0..2].* = .{ "--tag", std.fmt.bufPrint(name, "t{d}_", .{index}) catch unreachable };
    var masses: [33][8]u8 = undefined;
    var declarations: [6 + 2 * masses.len][]const u8 = undefined;
    declarations[0..5].* = .{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--max-variable" };
    declarations[5] = "1";
    for (&masses, 0..) |*text, index| declarations[6 + 2 * index ..][0..2].* = .{ "--variable", std.fmt.bufPrint(text, "[+{d}]@M", .{index + 1}) catch unreachable };
    const cases = [_]struct { args: []const []const u8, first_line: []const u8 }{
        .{ .args = inputs, .first_line = "zpx: limit error: more than 65,535 inputs given [limit.inputs]\n" },
        .{ .args = &tags, .first_line = "zpx: --tag: limit error: more than 49 tags given [limit.tags]\n" },
        .{ .args = &declarations, .first_line = "zpx: --variable [+33]@M: limit error: more than 32 fixed or 32 variable modifications declared [limit.modifications]\n" },
    };
    for (cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const result = try command.run(case.args, &stdout_buffer, &stderr_buffer);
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
    for (0..30000) |index| try text.writer.print(">P{d}\n{s}\n", .{ index, "ACDEFGHIKL" });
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
    const clean = try command.run(&.{ "check", "tests/data/decoy.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, clean.exit_code);
    try std.testing.expect(std.mem.endsWith(u8, clean.stdout, "\"valid\": true\n}\n"));
    try std.testing.expectEqualStrings("", clean.stderr);

    const malformed = try command.run(&.{ "check", "tests/data/check-malformed.fa", "--tag", "good" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.findings, malformed.exit_code);
    try std.testing.expect(std.mem.endsWith(u8, malformed.stdout, "\"valid\": false\n}\n"));
    try std.testing.expectEqualStrings("", malformed.stderr);

    const usage_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "check", "-", "--decoy-input", "-" }, .message = "zpx: usage error: standard input (-) given for two inputs [usage.stdin]\n" },
        .{ .args = &.{ "check", "tests/data/decoy.fa", "--tag", "rev " }, .message = "zpx: --tag \"rev \": settings error: a tag is not empty and holds no space or control byte [settings.tag]\n" },
    };
    for (usage_cases) |case| {
        try command.expectUsageRefusal(case.args, case.message);
    }

    const missing = try command.run(&.{ "check", "tests/data/missing.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.failure, missing.exit_code);
    try std.testing.expectEqualStrings("", missing.stdout);
    try std.testing.expectEqualStrings("zpx: tests/data/missing.fa: system error: cannot open: no such file [system.open]\n", missing.stderr);
}

test "[failure] - [inputs]: a path that opens and cannot be read is named with its cause, whatever read it" {
    const directory = "tests/data";
    const fa = "tests/data/digest.fa";
    for ([_][]const []const u8{
        &.{ "digest", directory, "--digest", "trypsin" },
        &.{ "digest", fa, "--definition", directory },
        &.{ "digest", fa, "--rule-file", directory },
        &.{ "rules", "--compare", "trypsin", "lys-c", directory },
        &.{ "decoy", directory },
        &.{ "decoy", directory, "--order", "targets-first" },
        &.{ "decoy", fa, "--contaminants", directory, "--digest", "trypsin", "--entrapment-copies", "1", "--in-memory" },
        &.{ "check", directory, "--in-memory" },
        &.{ "check", fa, "--contaminants", directory, "--definition", "tests/data/digest-definition.json", "--in-memory" },
        &.{ "space", directory, "--digest", "trypsin", "--in-memory" },
    }) |args| {
        var stdout_buffer: [4096]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        errdefer std.debug.print("args: {f}\n", .{std.json.fmt(args, .{})});
        const result = try command.run(args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("zpx: tests/data: system error: read failed: is a directory [system.read]\n", result.stderr);
    }
}

test "[failure] - [decoy report]: a report that cannot be made, written, or put in place is named, and no other file is left" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    try directory.dir.createDir(std.testing.io, "taken", .default_dir);
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    const taken = try std.fs.path.join(allocator, &.{ parent, "taken" });
    defer allocator.free(taken);
    const absent = try std.fs.path.join(allocator, &.{ parent, "absent", "r.json" });
    defer allocator.free(absent);
    var many: std.ArrayList([]const u8) = .empty;
    defer many.deinit(allocator);
    try many.append(allocator, "decoy");
    try many.appendNTimes(allocator, "tests/data/digest.fa", 65);
    const one = [_][]const u8{ "decoy", "tests/data/digest.fa" };
    const full = if (std.Io.Dir.cwd().access(std.testing.io, "/dev/full", .{})) true else |_| false;
    for ([_]struct { args: []const []const u8, path: []const u8, cause: []const u8, runs: bool }{
        .{ .args = &one, .path = taken, .cause = "is a directory", .runs = true },
        .{ .args = &one, .path = absent, .cause = "no such file", .runs = true },
        .{ .args = &one, .path = "/dev/full", .cause = "no space left on device", .runs = full },
        .{ .args = many.items, .path = "/dev/full", .cause = "no space left on device", .runs = full },
    }) |case| {
        if (!case.runs) continue;
        const args = try std.mem.concat(allocator, []const u8, &.{ case.args, &.{ "--report", case.path } });
        defer allocator.free(args);
        const stdout_buffer = try allocator.alloc(u8, 1 << 20);
        defer allocator.free(stdout_buffer);
        var stderr_buffer: [1024]u8 = undefined;
        errdefer std.debug.print("report: {s}, {d} inputs\n", .{ case.path, case.args.len - 1 });
        const result = try command.run(args, stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        const wanted = try std.fmt.allocPrint(allocator, "zpx: {s}: system error: cannot write the report: {s} [system.write]\n", .{ case.path, case.cause });
        defer allocator.free(wanted);
        try std.testing.expectEqualStrings(wanted, result.stderr);
    }
    try command.expectNames(&directory.dir, &.{"taken"});
}

test "[cli] - [outputs]: a job refuses to write a file it reads, through any path to it, and leaves it as it was" {
    const io = std.testing.io;
    const allocator = std.testing.allocator;
    const files = [_][2][]const u8{ .{ "db.fa", ">a\nMKWVTFISLLK\n" }, .{ "c.fa", ">c\nPEPTIDEK\n" }, .{ "d.json", "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\"}" } };
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    for (files) |file| try directory.dir.writeFile(io, .{ .sub_path = file[0], .data = file[1] });
    try directory.dir.symLink(io, "db.fa", "link.fa", .{});
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    const cases = [_]struct { args: []const []const u8, option: []const u8, output: []const u8, read: []const u8 }{
        .{ .args = &.{ "decoy", "%db.fa" }, .option = "--report", .output = "%db.fa", .read = "%db.fa" },
        .{ .args = &.{ "decoy", "%db.fa" }, .option = "--report", .output = "%link.fa", .read = "%db.fa" },
        .{ .args = &.{ "decoy", "%db.fa", "--contaminants", "%c.fa" }, .option = "--report", .output = "%./c.fa", .read = "%c.fa" },
        .{ .args = &.{ "decoy", "%db.fa", "--overlap", "%d.json" }, .option = "--report", .output = "%d.json", .read = "%d.json" },
        .{ .args = &.{ "space", "%db.fa", "--digest", "trypsin", "--format", "mzpithos" }, .option = "--output", .output = "%db.fa", .read = "%db.fa" },
        .{ .args = &.{ "space", "%db.fa", "--definition", "%d.json", "--format", "mzpithos" }, .option = "--output", .output = "%d.json", .read = "%d.json" },
    };
    for (cases) |case| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        var args: [10][]const u8 = undefined;
        var count: usize = 0;
        for ([_][]const []const u8{ case.args, &.{ case.option, case.output } }) |part| for (part) |arg| {
            args[count] = try std.mem.replaceOwned(u8, arena.allocator(), arg, "%", try std.fmt.allocPrint(arena.allocator(), "{s}/", .{parent}));
            count += 1;
        };
        const message = try std.fmt.allocPrint(arena.allocator(), "zpx: usage error: {s} is {s}/{s}, a file this job reads [usage.output]\n", .{ case.option, parent, case.read[1..] });
        try command.expectUsageRefusal(args[0..count], message);
        for (files) |file| {
            var held: [64]u8 = undefined;
            try std.testing.expectEqualStrings(file[1], try directory.dir.readFile(io, file[0], &held));
        }
    }
    try command.expectNames(&directory.dir, &.{ "db.fa", "c.fa", "d.json", "link.fa" });
}

test "[cli] - [help]: each command's --help is its usage on standard output alone, and takes nothing after it" {
    inline for (cli.COMMANDS) |entry| {
        const stdout_buffer = try std.testing.allocator.alloc(u8, 64 << 10);
        defer std.testing.allocator.free(stdout_buffer);
        var stderr_buffer: [256]u8 = undefined;
        const result = try command.run(&.{ entry[0], "--help" }, stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.success, result.exit_code);
        try std.testing.expect(std.mem.startsWith(u8, result.stdout, "Usage: zpx " ++ entry[0] ++ " "));
        try std.testing.expectEqualStrings("", result.stderr);
        try command.expectUsageRefusal(&.{ entry[0], "--help", "extra" }, "zpx: usage error: unexpected argument extra [usage.unexpected-argument]\n");
    }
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
    const name = args[0];
    var cursor = cli.Args.init(args[1..count]);
    var failure: Failure = .{};
    const allocator = std.testing.allocator;
    const outcome = blk: {
        if (std.mem.eql(u8, name, "decoy")) {
            var arguments: decoy_command.Arguments = .{};
            defer arguments.inputs.deinit(allocator);
            break :blk cli.parse(decoy_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, name, "check")) {
            var arguments: check_command.Arguments = .{};
            defer arguments.tags.deinit(allocator);
            defer arguments.inputs.deinit(allocator);
            break :blk cli.parse(check_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, name, "space")) {
            var arguments: space_command.Arguments = .{};
            defer arguments.set.deinit(allocator);
            defer arguments.inputs.deinit(allocator);
            break :blk cli.parse(space_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, name, "mods")) {
            var arguments: mods_command.Arguments = .{};
            break :blk cli.parse(mods_command.GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, name, "compare")) {
            var arguments: rules_command.Compared = .{};
            break :blk cli.parse(rules_command.COMPARE_GRAMMAR, allocator, &cursor, &arguments, &failure);
        }
        if (std.mem.eql(u8, name, "explain")) {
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
        error.MissingInput => {},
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
