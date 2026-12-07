//! Tests the rules job end to end: the rule catalog and each profile's sites against scalar and
//! independent oracles, custom rules and rule files, `zpx rules` profile inspection through
//! `rules.writeExplanation`, the rule comparison through `rules.compare` and `compareReader`, and
//! the rule-file fuzz target.

const std = @import("std");

const DocumentDiagnostic = @import("zpx").definition.Diagnostic;
const Failure = @import("zpx").failure.Failure;
const digest = @import("zpx").digest;
const definition = @import("zpx").definition;
const fasta = @import("zpx").fasta;
const fuzz = @import("fuzz");
const command = @import("command");
const oracle = @import("oracle");
const rules = @import("zpx").rules;
const cli = @import("main").cli;
const ResidueSet = @import("zpx").fasta.Set;
const rules_command = @import("main").rules_command;
const digest_command = @import("main").digest_command;

const VALID_FIXTURE = @embedFile("data/digest.fa");
const PROFILE_FIXTURE = @embedFile("data/digest-profiles.fa");

fn scalarSites(resolved: rules.Profile, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    for (sequence, 0..) |residue, index| {
        const next = if (index + 1 < sequence.len) sequence[index + 1] else null;
        const previous = if (index > 0) sequence[index - 1] else null;
        const cuts = scalarCut(resolved.canonical_id, residue, previous, next);
        if (!cuts or index + 1 == sequence.len) continue;
        out[count] = index + 1;
        count += 1;
    }
    return count;
}

fn scalarCut(
    canonical_id: []const u8,
    residue: u8,
    previous: ?u8,
    next: ?u8,
) bool {
    if (std.mem.eql(u8, canonical_id, "lys-c")) return residue == 'K';
    if (std.mem.eql(u8, canonical_id, "trypsin-no-proline")) {
        return residue == 'K' or residue == 'R';
    }
    if (std.mem.eql(u8, canonical_id, "trypsin") or
        std.mem.eql(u8, canonical_id, "trypsin-with-exceptions"))
    {
        if ((residue == 'K' or residue == 'R') and next != null and next.? != 'P') {
            return std.mem.eql(u8, canonical_id, "trypsin") or
                !isTrypsinException(previous, residue, next);
        }
        const positive_exception = previous != null and next != null and
            ((residue == 'K' and previous.? == 'W' and next.? == 'P') or
                (residue == 'R' and previous.? == 'M' and next.? == 'P'));
        if (positive_exception) return true;
        return false;
    }

    const cut_after = if (std.mem.eql(u8, canonical_id, "trypsin-with-x") or
        std.mem.eql(u8, canonical_id, "trypsin-with-x-no-proline"))
        "KRX"
    else if (std.mem.eql(u8, canonical_id, "lys-c-with-x") or
        std.mem.eql(u8, canonical_id, "lys-c-with-x-no-proline"))
        "KX"
    else
        return false;
    const restrict_next = if (std.mem.eql(u8, canonical_id, "trypsin-with-x-no-proline") or
        std.mem.eql(u8, canonical_id, "lys-c-with-x-no-proline"))
        ""
    else
        "P";
    return std.mem.indexOfScalar(u8, cut_after, residue) != null and
        next != null and std.mem.indexOfScalar(u8, restrict_next, next.?) == null;
}

fn isTrypsinException(previous: ?u8, residue: u8, next: ?u8) bool {
    if (previous == null or next == null) return false;
    return (residue == 'K' and next.? == 'D' and
        (previous.? == 'C' or previous.? == 'D')) or
        (residue == 'K' and previous.? == 'C' and
            (next.? == 'H' or next.? == 'Y')) or
        (residue == 'R' and previous.? == 'C' and next.? == 'K') or
        (residue == 'R' and previous.? == 'R' and
            (next.? == 'H' or next.? == 'R'));
}

fn expectPrefixSites(
    rule: rules.Rule,
    sequence: []const u8,
    context: anytype,
    comptime scalar: fn (@TypeOf(context), []const u8, []usize) usize,
) !void {
    var optimized: [128]usize = undefined;
    var whole: [128]usize = undefined;
    var expected: [128]usize = undefined;
    var found: std.ArrayList(usize) = .empty;
    defer found.deinit(std.testing.allocator);
    const finder = rules.SiteFinder.init(rule);
    const whole_count = scalar(context, sequence, &whole);
    for (0..sequence.len + 1) |length| {
        errdefer std.debug.print("length={d}, sequence={s}\n", .{ length, sequence[0..length] });
        const optimized_count = try findSitesWith(finder, &found, sequence[0..length], &optimized);
        var expected_count: usize = 0;
        for (whole[0..whole_count]) |site| {
            if (site >= length) continue;
            expected[expected_count] = site;
            expected_count += 1;
        }
        try std.testing.expectEqualSlices(usize, expected[0..expected_count], optimized[0..optimized_count]);
    }
}

const ResidueProgram = struct {
    direction: rules.Direction,
    cut: []const u8,
    restrict: []const u8,
};

fn scalarResidueSites(program: ResidueProgram, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    const cut = program.cut;
    const restrict = program.restrict;
    switch (program.direction) {
        .after => {
            for (sequence, 0..) |residue, index| {
                const site = index + 1;
                if (std.mem.indexOfScalar(u8, cut, residue) == null or site >= sequence.len) continue;
                if (std.mem.indexOfScalar(u8, restrict, sequence[site]) != null) continue;
                out[count] = site;
                count += 1;
            }
        },
        .before => {
            if (sequence.len < 2) return count;
            for (1..sequence.len) |site| {
                if (std.mem.indexOfScalar(u8, cut, sequence[site]) == null) continue;
                if (std.mem.indexOfScalar(u8, restrict, sequence[site]) != null) continue;
                out[count] = site;
                count += 1;
            }
        },
    }
    return count;
}

fn scalarFormicSites(_: void, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    if (sequence.len < 2) return 0;
    for (0..sequence.len - 1) |index| {
        if (std.mem.indexOfScalar(u8, "DBX", sequence[index]) == null or
            std.mem.indexOfScalar(u8, "DBX", sequence[index + 1]) == null) continue;
        out[count] = index + 1;
        count += 1;
    }
    return count;
}

fn scalarProlineEndopeptidaseSites(_: void, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    if (sequence.len < 3) return 0;
    for (1..sequence.len - 1) |index| {
        if (std.mem.indexOfScalar(u8, "PX", sequence[index]) == null or
            std.mem.indexOfScalar(u8, "HKRX", sequence[index - 1]) == null or
            sequence[index + 1] == 'P') continue;
        out[count] = index + 1;
        count += 1;
    }
    return count;
}

fn findSites(rule: rules.Rule, sequence: []const u8, out: []usize) !usize {
    var found: std.ArrayList(usize) = .empty;
    defer found.deinit(std.testing.allocator);
    return findSitesWith(rules.SiteFinder.init(rule), &found, sequence, out);
}

fn findSitesWith(finder: rules.SiteFinder, found: *std.ArrayList(usize), sequence: []const u8, out: []usize) !usize {
    const boundaries = try finder.boundaries(std.testing.allocator, found, sequence);
    const sites = boundaries[1 .. boundaries.len - 1];
    @memcpy(out[0..sites.len], sites);
    return sites.len;
}

fn runCustomFileWithAllocator(
    allocator: std.mem.Allocator,
    input_path: []const u8,
    document: []const u8,
    format: ?digest.Format,
    sites: usize,
) !void {
    var output_buffer: [2048]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    var owned = try rules.compile(allocator, document, null);
    defer owned.deinit();
    const profile = owned.profile();
    if (format) |chosen| {
        const set = try definition.init(.{ .rule = profile }, null);
        var failure: Failure = .{};
        const counts = try digest.run(allocator, std.testing.io, .{ .input = input_path, .definition = &set, .format = chosen }, &writer, &failure);
        try std.testing.expectEqual(digest.Summary{
            .records = 3,
            .residues = 11,
            .sites = sites,
            .occurrences = sites + 2,
        }, counts);
    } else {
        try rules.writeExplanation(&writer, profile, null);
    }
    try std.testing.expect(writer.buffered().len != 0);
}

test "[integration] - [custom rule file]: preserves allocation errors and frees rule and digest state" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "input.fa",
        .data = ">protein\nAKPAKAA\n>empty\n>second\nMRKP\n",
    });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);

    const cases = [_]struct { document: []const u8, sites: usize }{
        .{ .document =
        \\{"schema":"zpx.rule.v1","name":"allocation","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"KR","restrict":"P"}
        , .sites = 2 },
        .{ .document =
        \\{"schema":"zpx.rule.v1","name":"allocation","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","accept":[{"before":["K"],"reject":[{"after":["P"]}]}],"reject":[{"before":["K","D"]}]}
        , .sites = 1 },
        .{ .document =
        \\{"schema":"zpx.rule.v1","name":"allocation","kind":"no_cleavage","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal"}
        , .sites = 0 },
    };
    for (cases) |case| {
        for ([_]?digest.Format{ .count, .tsv, .fasta, null }) |format| {
            try std.testing.checkAllAllocationFailures(
                std.testing.allocator,
                runCustomFileWithAllocator,
                .{ input_path, case.document, format, case.sites },
            );
        }
    }
}

test "[property] - [digest profiles]: sites match a scalar oracle across dense cuts and boundaries" {
    const profile_names = [_][]const u8{
        "trypsin",
        "trypsin-with-exceptions",
        "trypsin-no-proline",
        "lys-c",
        "trypsin-with-x",
        "trypsin-with-x-no-proline",
        "lys-c-with-x",
        "lys-c-with-x-no-proline",
    };
    const sequences = [_][]const u8{
        "WAKRPAKXRMKRPWKRPAK" ** 4,
        "WAKRPAKXRMKRPWKRPAK" ** 3,
        "A" ** 96,
        "K" ** 96,
        "R" ** 96,
        "KR" ** 48,
        "X" ** 96,
        "WKP",
        "MRP",
        "CKD",
        "DKD",
        "CKH",
        "CKY",
        "CRK",
        "RRH",
        "RRR",
    };

    for (profile_names) |name| {
        errdefer std.debug.print("profile={s}\n", .{name});
        const resolved = try rules.resolve(name);
        for (sequences) |sequence| try expectPrefixSites(resolved.rule, sequence, resolved, scalarSites);

        for ([_]usize{ 30, 31, 32, 62, 63, 64 }) |cut_index| {
            for ([_][]const u8{ "AKA", "ARA", "AXA", "AKP", "ARP", "AXP", "WKP", "MRP" }) |context| {
                var sequence: [96]u8 = @splat('A');
                @memcpy(sequence[cut_index - 1 ..][0..context.len], context);
                try expectPrefixSites(resolved.rule, &sequence, resolved, scalarSites);
            }
        }
    }
}

test "[integration] - [digest profiles]: preserves canonical profile differences end to end" {
    const cases = [_]struct {
        name: []const u8,
        sites: usize,
        peptides: usize,
    }{
        .{ .name = "trypsin", .sites = 4, .peptides = 7 },
        .{ .name = "trypsin-no-proline", .sites = 5, .peptides = 8 },
        .{ .name = "lys-c", .sites = 3, .peptides = 6 },
        .{ .name = "trypsin-with-x", .sites = 3, .peptides = 6 },
        .{ .name = "trypsin-with-x-no-proline", .sites = 7, .peptides = 10 },
        .{ .name = "lys-c-with-x", .sites = 2, .peptides = 5 },
        .{ .name = "lys-c-with-x-no-proline", .sites = 5, .peptides = 8 },
    };

    for (cases) |case| {
        var reader = std.Io.Reader.fixed(PROFILE_FIXTURE);
        var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
        defer fasta_reader.deinit();

        var output_buffer: [128]u8 = undefined;
        var writer = std.Io.Writer.fixed(&output_buffer);
        const stats = try digest.runReader(std.testing.allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve(case.name) }, null)), .count, &writer);

        try std.testing.expectEqual(
            digest.Summary{ .records = 3, .residues = 23, .sites = case.sites, .occurrences = case.peptides },
            stats,
        );
    }
}

test "[integration] - [digest profiles]: cuts each source rule at its listed bonds" {
    const cases = [_]struct {
        name: []const u8,
        sequence: []const u8,
        sites: []const usize,
    }{
        .{ .name = "arg-c-after-r", .sequence = "ARAA", .sites = &.{2} },
        .{ .name = "asp-n-before-d", .sequence = "ABD", .sites = &.{2} },
        .{ .name = "trypsin-simple", .sequence = "AKRA", .sites = &.{ 2, 3 } },
        .{ .name = "lys-c-followed-by-residue", .sequence = "AKA", .sites = &.{2} },
        .{ .name = "iodosobenzoate-followed-by-residue", .sequence = "AWA", .sites = &.{2} },
        .{ .name = "chymotrypsin-high", .sequence = "AFWAG", .sites = &.{ 2, 3 } },
        .{ .name = "chymotrypsin-low", .sequence = "ALMAHA", .sites = &.{ 2, 3, 5 } },
        .{ .name = "chymotrypsin-low", .sequence = "AFYAWA", .sites = &.{ 2, 3, 5 } },
        .{ .name = "enterokinase", .sequence = "DEDEKAA", .sites = &.{5} },
        .{ .name = "factor-xa", .sequence = "AADGRA", .sites = &.{5} },
        .{ .name = "glutamyl-after-e", .sequence = "AEDEA", .sites = &.{ 2, 4 } },
        .{ .name = "caspase-1", .sequence = "FAHDAA", .sites = &.{4} },
        .{ .name = "caspase-2", .sequence = "DVADAA", .sites = &.{4} },
        .{ .name = "caspase-3", .sequence = "DMQDAA", .sites = &.{4} },
        .{ .name = "caspase-4", .sequence = "LEVDAA", .sites = &.{4} },
        .{ .name = "caspase-6", .sequence = "VEHDAA", .sites = &.{4} },
        .{ .name = "caspase-7", .sequence = "DEVDAA", .sites = &.{4} },
        .{ .name = "hydroxylamine", .sequence = "ANGAA", .sites = &.{2} },
        .{ .name = "lysarginase", .sequence = "AKAA", .sites = &.{1} },
        .{ .name = "lys-n-before-k", .sequence = "AKA", .sites = &.{1} },
        .{ .name = "neutrophil-elastase-after-av", .sequence = "AVAA", .sites = &.{ 1, 2, 3 } },
        .{ .name = "ntcb-before-c", .sequence = "AACA", .sites = &.{2} },
        .{ .name = "pepsin-ph2-start-anchored", .sequence = "AALQ", .sites = &.{2} },
        .{ .name = "pepsin-ph2", .sequence = "AALQ", .sites = &.{} },
        .{ .name = "pepsin-1-3", .sequence = "AAAFLA", .sites = &.{ 3, 4 } },
        .{ .name = "proline-endopeptidase-classic", .sequence = "AKPA", .sites = &.{3} },
        .{ .name = "proline-endopeptidase", .sequence = "APAA", .sites = &.{} },
        .{ .name = "proline-endopeptidase-with-hkr", .sequence = "APAA", .sites = &.{2} },
        .{ .name = "proline-endopeptidase", .sequence = "KPPA", .sites = &.{} },
        .{ .name = "proline-endopeptidase-with-hkr", .sequence = "KPPA", .sites = &.{ 2, 3 } },
        .{ .name = "proteinase-k-after-aefiltvwy", .sequence = "AKFQ", .sites = &.{ 1, 3 } },
        .{ .name = "staphylococcal-peptidase-after-non-e", .sequence = "AEEA", .sites = &.{2} },
        .{ .name = "thermolysin", .sequence = "AAFA", .sites = &.{ 1, 2, 3 } },
        .{ .name = "trypsin-low", .sequence = "AKRA", .sites = &.{ 2, 3 } },
        .{ .name = "trypsin-low", .sequence = "WKP", .sites = &.{} },
        .{ .name = "unspecific-cleavage", .sequence = "ABCD", .sites = &.{ 1, 2, 3 } },
        .{ .name = "no-cleavage", .sequence = "AKRPA", .sites = &.{} },
        .{ .name = "trypsin-with-x", .sequence = "AAKPAKRXPAA", .sites = &.{ 6, 7 } },
        .{ .name = "trypsin-with-x-no-proline", .sequence = "AAKPAKRXPAA", .sites = &.{ 3, 6, 7, 8 } },
        .{ .name = "lys-c-with-x", .sequence = "AAKPAKRXPAA", .sites = &.{6} },
        .{ .name = "lys-c-with-x-no-proline", .sequence = "AAKPAKRXPAA", .sites = &.{ 3, 6, 8 } },
        .{ .name = "lys-c-proline-blocked", .sequence = "AKPAKARPARA", .sites = &.{5} },
        .{ .name = "trypsin-lys-c", .sequence = "AKPAKARPARA", .sites = &.{ 2, 5, 10 } },
        .{ .name = "trypsin-low", .sequence = "AKPAKARPARA", .sites = &.{ 5, 10 } },
        .{ .name = "trypsin", .sequence = "WKPA", .sites = &.{2} },
        .{ .name = "trypsin", .sequence = "MRPA", .sites = &.{2} },
        .{ .name = "trypsin-with-x", .sequence = "WKPA", .sites = &.{} },
        .{ .name = "trypsin-with-x", .sequence = "MRPA", .sites = &.{} },
        .{ .name = "trypsin-no-proline", .sequence = "AAAK", .sites = &.{} },
    };

    for (cases) |case| {
        const profile = try rules.resolve(case.name);
        var sites: [32]usize = undefined;
        const count = try findSites(profile.rule, case.sequence, &sites);
        try std.testing.expectEqualSlices(usize, case.sites, sites[0..count]);
    }
}

test "[edge] - [digest profiles]: rejects excluded residues and incomplete contexts" {
    const cases = [_]struct {
        name: []const u8,
        positive: []const u8,
        site: usize,
        negative: []const []const u8,
    }{
        .{ .name = "chymotrypsin-high", .positive = "FA", .site = 1, .negative = &.{ "FP", "YP" } },
        .{ .name = "chymotrypsin-high", .positive = "WA", .site = 1, .negative = &.{ "WM", "WP" } },
        .{ .name = "chymotrypsin-low", .positive = "LA", .site = 1, .negative = &.{ "FP", "LP", "YP" } },
        .{ .name = "chymotrypsin-low", .positive = "WA", .site = 1, .negative = &.{ "WM", "WP" } },
        .{ .name = "chymotrypsin-low", .positive = "MA", .site = 1, .negative = &.{ "MP", "MY" } },
        .{ .name = "chymotrypsin-low", .positive = "HA", .site = 1, .negative = &.{ "HD", "HM", "HP", "HW" } },
        .{ .name = "enterokinase", .positive = "DDEKA", .site = 4, .negative = &.{"DAEKA"} },
        .{ .name = "factor-xa", .positive = "ADGRA", .site = 4, .negative = &.{"APGRA"} },
        .{ .name = "granzyme-b", .positive = "IEPDA", .site = 4, .negative = &.{"IEADA"} },
        .{ .name = "caspase-1", .positive = "FAHDA", .site = 4, .negative = &.{ "FAQDA", "FAHDP" } },
        .{ .name = "caspase-2", .positive = "DVADA", .site = 4, .negative = &.{"DVADP"} },
        .{ .name = "caspase-3", .positive = "DMQDA", .site = 4, .negative = &.{"DMQDP"} },
        .{ .name = "caspase-4", .positive = "LEVDA", .site = 4, .negative = &.{"LEVDP"} },
        .{ .name = "caspase-5", .positive = "LEHDA", .site = 4, .negative = &.{"LEADA"} },
        .{ .name = "caspase-6", .positive = "VEHDA", .site = 4, .negative = &.{"VEHDP"} },
        .{ .name = "caspase-7", .positive = "DEVDA", .site = 4, .negative = &.{"DEVDP"} },
        .{ .name = "caspase-9", .positive = "LEHDA", .site = 4, .negative = &.{"PEHDA"} },
        .{ .name = "caspase-10", .positive = "IEADA", .site = 4, .negative = &.{"AEADA"} },
        .{ .name = "hydroxylamine", .positive = "NG", .site = 1, .negative = &.{"NA"} },
        .{ .name = "lysarginase", .positive = "AK", .site = 1, .negative = &.{"AA"} },
        .{ .name = "ntcb-before-c", .positive = "AC", .site = 1, .negative = &.{"AA"} },
        .{ .name = "pepsin-ph2", .positive = "AAAFQ", .site = 3, .negative = &.{"HAAFQ"} },
        .{ .name = "pepsin-ph2", .positive = "AAFQQ", .site = 3, .negative = &.{"HAFQQ"} },
        .{ .name = "pepsin-ph2-start-anchored", .positive = "AAFQ", .site = 2, .negative = &.{ "PAFQ", "HAAFQ" } },
        .{ .name = "pepsin-ph2-start-anchored", .positive = "AFQQ", .site = 2, .negative = &.{"PFQQ"} },
        .{ .name = "pepsin-1-3", .positive = "AAFQ", .site = 2, .negative = &.{ "AAWQ", "HAAFQ" } },
        .{ .name = "pepsin-1-3", .positive = "AFQQ", .site = 2, .negative = &.{"PFQQ"} },
        .{ .name = "proline-endopeptidase-classic", .positive = "KPA", .site = 2, .negative = &.{ "APA", "KPP", "XPA" } },
        .{ .name = "proline-endopeptidase", .positive = "KPA", .site = 2, .negative = &.{ "APA", "KPP" } },
        .{ .name = "staphylococcal-peptidase-after-non-e", .positive = "AEA", .site = 2, .negative = &.{"EEA"} },
        .{ .name = "thermolysin", .positive = "QA", .site = 1, .negative = &.{ "DA", "EA", "QP" } },
        .{ .name = "thrombin", .positive = "GRG", .site = 2, .negative = &.{ "ARG", "GRA" } },
        .{ .name = "thrombin", .positive = "AFPRQA", .site = 4, .negative = &.{ "AFPRDA", "AFPRQD", "APPRQA" } },
    };
    for (cases) |case| {
        errdefer std.debug.print("profile={s}, positive={s}\n", .{ case.name, case.positive });
        const profile = try rules.resolve(case.name);
        var sites: [8]usize = undefined;
        const count = try findSites(profile.rule, case.positive, &sites);
        try std.testing.expectEqualSlices(usize, &.{case.site}, sites[0..count]);
        for (case.negative) |sequence| {
            try std.testing.expectEqual(@as(usize, 0), try findSites(profile.rule, sequence, &sites));
        }
        for (0..case.positive.len) |length| {
            try std.testing.expectEqual(@as(usize, 0), try findSites(profile.rule, case.positive[0..length], &sites));
        }
        for (1..case.positive.len) |start| {
            try std.testing.expectEqual(@as(usize, 0), try findSites(profile.rule, case.positive[start..], &sites));
        }
    }
}

test "[property] - [caspase-8]: blocks the source rule excluded following residues" {
    const profile = try rules.resolve("caspase-8");
    for (0..5) |length| {
        var sites: [5]usize = undefined;
        try std.testing.expectEqual(@as(usize, 0), try findSites(profile.rule, "IETDA"[0..length], &sites));
    }
    for (1..5) |start| {
        var sites: [5]usize = undefined;
        try std.testing.expectEqual(@as(usize, 0), try findSites(profile.rule, "IETDA"[start..], &sites));
    }
    for ("IL") |first| {
        var sequence = "IETDA".*;
        sequence[0] = first;
        for ('A'..'Z' + 1) |residue| {
            sequence[4] = @intCast(residue);
            var sites: [5]usize = undefined;
            const found = try findSites(profile.rule, &sequence, &sites);
            const expected: []const usize = if (std.mem.indexOfScalar(u8, "PEDQKR", sequence[4]) == null) &.{4} else &.{};
            try std.testing.expectEqualSlices(usize, expected, sites[0..found]);
        }
    }
}

const ContextSet = struct {
    include: []const u8,
    exclude: []const u8,

    fn contains(self: ContextSet, residue: u8) bool {
        return std.mem.indexOfScalar(u8, self.include, residue) != null and
            std.mem.indexOfScalar(u8, self.exclude, residue) == null;
    }
};

const ContextPattern = struct {
    before: []const ContextSet,
    after: []const ContextSet,
    anchor: []const u8,
    reject: ?[]const ContextPattern = null,

    fn matches(self: ContextPattern, sequence: []const u8, bond: usize) bool {
        if (bond < self.before.len or sequence.len - bond < self.after.len) return false;
        const start = bond - self.before.len;
        if (std.mem.eql(u8, self.anchor, "start") and start != 0) return false;
        for (sequence[start..bond], 0..) |residue, index| {
            if (!self.before[self.before.len - 1 - index].contains(residue)) return false;
        }
        for (sequence[bond..][0..self.after.len], self.after) |residue, set| {
            if (!set.contains(residue)) return false;
        }
        return true;
    }
};

fn generateContextPattern(random: std.Random, sets: *[16]ContextSet) ContextPattern {
    const includes = [_][]const u8{ "A", "KR", "DP", "WY", "AKRPDWY", "ABCDEFGHIJKLMNOPQRSTUVWXYZ" };
    const excludes = [_][]const u8{ "", "P", "K", "AD", "W", "AKRPDWY" };
    for (sets) |*set| {
        set.* = .{
            .include = includes[random.uintLessThan(usize, includes.len)],
            .exclude = excludes[random.uintLessThan(usize, excludes.len)],
        };
    }
    const before = sets[0..random.intRangeAtMost(usize, 0, 8)];
    return .{
        .before = before,
        .after = sets[8..][0..random.intRangeAtMost(usize, 0, 8)],
        .anchor = if (before.len > 0 and random.boolean()) "start" else "none",
    };
}

fn expectGeneratedContext(
    compiled: rules.Rule,
    alternatives: []const ContextPattern,
    rejected: []const ContextPattern,
    sequence: []const u8,
) !void {
    errdefer std.debug.print("sequence={s}\n", .{sequence});
    var expected: [64]usize = undefined;
    var count: usize = 0;
    for (1..@max(1, sequence.len)) |bond| {
        var accepts: usize = 0;
        for (alternatives) |alternative| {
            var matches = alternative.matches(sequence, bond);
            for (alternative.reject orelse &.{}) |reject| {
                matches = matches and !reject.matches(sequence, bond);
            }
            accepts += @intFromBool(matches);
        }
        for (rejected) |reject| {
            if (reject.matches(sequence, bond)) accepts = 0;
        }
        if (accepts == 0) continue;
        expected[count] = bond;
        count += 1;
    }
    var actual: [64]usize = undefined;
    const found = try findSites(compiled, sequence, &actual);
    try std.testing.expectEqualSlices(usize, expected[0..count], actual[0..found]);
}

test "[integration] - [custom rule file]: generated contexts match independent predicates" {
    var prng = std.Random.DefaultPrng.init(0x7e57);
    const random = prng.random();
    for (0..128) |iteration| {
        var sets: [14][16]ContextSet = undefined;
        var patterns: [14]ContextPattern = undefined;
        for (&patterns, &sets) |*pattern, *storage| {
            pattern.* = generateContextPattern(random, storage);
        }
        const specialized = iteration % 2 == 0;
        const alternative_count: usize = if (specialized) 3 else 4;
        for (patterns[0..alternative_count], 0..) |*alternative, index| {
            if (specialized) {
                alternative.before = sets[index][0..if (index == 0) @as(usize, 1) else 2];
                alternative.after = sets[index][8..][0..if (index == 0) @as(usize, 0) else 1];
                alternative.anchor = "none";
            }
            if (!specialized or index == 0) {
                alternative.reject = patterns[4 + index * 2 ..][0..random.intRangeAtMost(usize, 0, 2)];
            }
        }
        const alternatives = patterns[0..alternative_count];
        const rejected = patterns[12..][0..random.intRangeAtMost(usize, 0, 2)];
        const document = try std.json.Stringify.valueAlloc(std.testing.allocator, .{
            .schema = "zpx.rule.v1",
            .name = "generated",
            .kind = "context",
            .alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
            .boundary = "internal",
            .accept = alternatives,
            .reject = rejected,
        }, .{ .emit_null_optional_fields = false });
        defer std.testing.allocator.free(document);
        errdefer std.debug.print("iteration={d}, rule={s}\n", .{ iteration, document });
        var owned = try rules.compile(std.testing.allocator, document, null);
        defer owned.deinit();

        var sequence: [64]u8 = undefined;
        for (0..24) |_| {
            for (&sequence) |*residue| residue.* = 'A' + random.uintLessThan(u8, 26);
            try expectGeneratedContext(owned.rule, alternatives, rejected, sequence[0..random.intRangeAtMost(usize, 0, sequence.len)]);
        }
        for (patterns) |pattern| {
            const bond = @max(1, pattern.before.len);
            const length = bond + @max(1, pattern.after.len);
            @memset(&sequence, 'A');
            for (pattern.before, 0..) |set, index| {
                for (set.include) |residue| {
                    if (set.contains(residue)) {
                        sequence[bond - 1 - index] = residue;
                        break;
                    }
                }
            }
            for (pattern.after, 0..) |set, index| {
                for (set.include) |residue| {
                    if (set.contains(residue)) {
                        sequence[bond + index] = residue;
                        break;
                    }
                }
            }
            for (0..length + 1) |end| {
                try expectGeneratedContext(owned.rule, alternatives, rejected, sequence[0..end]);
            }
            for (0..length) |start| {
                try expectGeneratedContext(owned.rule, alternatives, rejected, sequence[start..length]);
            }
        }
    }
}

test "[integration] - [custom rule file]: documented examples produce the stated cuts" {
    const cases = [_]struct { document: []const u8, sequence: []const u8, sites: []const usize }{
        .{ .document = @embedFile("data/digest-rule-pockets.json"), .sequence = "AKPAKAR", .sites = &.{5} },
        .{ .document = @embedFile("data/digest-rule-context.json"), .sequence = "CKDAKPAWKP", .sites = &.{9} },
        .{ .document = @embedFile("data/digest-rule-no-cleavage.json"), .sequence = "CKDAKPAWKP", .sites = &.{} },
    };
    for (cases) |case| {
        var owned = try rules.compile(std.testing.allocator, case.document, null);
        defer owned.deinit();
        var sites: [16]usize = undefined;
        const count = try findSites(owned.rule, case.sequence, &sites);
        try std.testing.expectEqualSlices(usize, case.sites, sites[0..count]);
    }
}

test "[integration] - [custom rule file]: a fixed context cuts only where its exclusions allow" {
    const document =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "context-fixture",
        \\  "kind": "context",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "accept": [
        \\    {
        \\      "before": ["D", "Q", "M"],
        \\      "after": [
        \\        {
        \\          "include": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\          "exclude": "PEDQKR"
        \\        }
        \\      ]
        \\    }
        \\  ]
        \\}
    ;
    var owned = try rules.compile(std.testing.allocator, document, null);
    defer owned.deinit();

    switch (owned.rule) {
        .context => |context| {
            try std.testing.expectEqual(@as(usize, 1), context.alternatives.len);
            try std.testing.expectEqual(@as(usize, 3), context.alternatives[0].match.before.len);
            try std.testing.expectEqual(@as(usize, 1), context.alternatives[0].match.after.len);
            try std.testing.expect(context.alternatives[0].match.after[0].eql(fasta.ALL.without(fasta.Set.init("PEDQKR"))));
        },
        else => try std.testing.expect(false),
    }

    const profile = owned.profile();
    var sites: [16]usize = undefined;
    const count = try findSites(profile.rule, "DMQDA", &sites);
    try std.testing.expectEqualSlices(usize, &.{4}, sites[0..count]);
    for ("PEDQKR") |excluded| {
        const sequence = [_]u8{ 'D', 'M', 'Q', 'D', excluded };
        try std.testing.expectEqual(@as(usize, 0), try findSites(profile.rule, &sequence, &sites));
    }
}

test "[integration] - [custom rule file]: distinguishes local and global rejection" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"rejection","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","accept":[{"before":["K"],"reject":[{"after":["P"]}]},{"before":["K","W"],"after":["P"]}]
    ;
    const cases = [_]struct { suffix: []const u8, wkp_sites: []const usize }{
        .{ .suffix = "}", .wkp_sites = &.{2} },
        .{ .suffix = ",\"reject\":[{\"before\":[\"K\"],\"after\":[\"P\"]}]}", .wkp_sites = &.{} },
    };
    for (cases) |case| {
        const document = try std.mem.concat(std.testing.allocator, u8, &.{ prefix, case.suffix });
        defer std.testing.allocator.free(document);
        var owned = try rules.compile(std.testing.allocator, document, null);
        defer owned.deinit();
        var sites: [3]usize = undefined;
        const count = try findSites(owned.rule, "WKP", &sites);
        try std.testing.expectEqualSlices(usize, case.wkp_sites, sites[0..count]);
        try std.testing.expectEqual(@as(usize, 0), try findSites(owned.rule, "AKP", &sites));
        const ordinary_count = try findSites(owned.rule, "AKA", &sites);
        try std.testing.expectEqualSlices(usize, &.{2}, sites[0..ordinary_count]);
    }
}

test "[integration] - [profile inspection]: emits only rule source fields" {
    var catalog_buffer: [32768]u8 = undefined;
    var catalog = std.Io.Writer.fixed(&catalog_buffer);
    try rules.writeCatalog(&catalog);
    var profiles = std.mem.splitScalar(u8, catalog.buffered(), '\n');
    _ = profiles.next();

    while (profiles.next()) |row| {
        if (row.len == 0) continue;
        const name = row[0 .. std.mem.indexOfScalar(u8, row, '\t') orelse return error.TestUnexpectedResult];
        var buffer: [8192]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        try rules.writeExplanation(&writer, try rules.resolve(name), null);
        const text = writer.buffered();
        const start = std.mem.indexOf(u8, text, "evidence:\n") orelse return error.TestUnexpectedResult;
        var lines = std.mem.splitScalar(u8, text[start + "evidence:\n".len ..], '\n');
        var field_count: usize = 0;
        while (lines.next()) |line| {
            if (line.len == 0) continue;
            if (std.mem.startsWith(u8, line, "  [")) {
                try std.testing.expectEqual(@as(usize, 0), field_count % 7);
                continue;
            }
            try std.testing.expect(std.mem.startsWith(u8, line, "    "));
            const end = std.mem.indexOfScalar(u8, line, ':') orelse return error.TestUnexpectedResult;
            try std.testing.expect(end + 1 == line.len or line[end + 1] == ' ');
            const key = line[4..end];
            var allowed = false;
            for ([_][]const u8{ "class", "relation", "source", "selector", "revision", "expression", "note" }) |field| {
                if (std.mem.eql(u8, key, field)) allowed = true;
            }
            try std.testing.expect(allowed);
            field_count += 1;
        }
        try std.testing.expect(field_count >= 7);
        try std.testing.expectEqual(@as(usize, 0), field_count % 7);
    }
}

test "[integration] - [custom rule file]: owns its label and contexts after input is overwritten" {
    var document =
        \\{"schema":"zpx.rule.v1","name":"owned","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","accept":[{"before":["K"],"reject":[{"after":["P"]}]}],"reject":[{"before":["K","D"]}]}
    .*;
    var owned = try rules.compile(std.testing.allocator, &document, null);
    defer owned.deinit();
    @memset(&document, 0xdd);

    var sites: [8]usize = undefined;
    const count = try findSites(owned.rule, "AKADKA", &sites);
    try std.testing.expectEqualSlices(usize, &.{2}, sites[0..count]);
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try rules.writeExplanation(&writer, owned.profile(), null);
    try std.testing.expect(std.mem.startsWith(u8, writer.buffered(), "profile: owned\nrule:\n  kind: context\n"));
}

test "[integration] - [rules command]: an explanation writes every setting once, with modifications, strict sites, and a plain definition's values" {
    var failure: Failure = .{};
    var args = cli.Args.init(&.{ "--explain", "--definition", "tests/data/digest-definition-strict.json" });
    var command_buffer: [4096]u8 = undefined;
    var command_writer = std.Io.Writer.fixed(&command_buffer);
    try rules_command.run(std.testing.allocator, std.testing.io, &args, &command_writer, &failure);

    var set = try definition.parse(std.testing.allocator, @embedFile("data/digest-definition-strict.json"), null);
    defer set.deinit();
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try rules.writeExplanation(&writer, set.rule, &set);
    try std.testing.expectEqualStrings(writer.buffered(), command_writer.buffered());
    try std.testing.expect(std.mem.endsWith(u8, writer.buffered(), "  variable: [Oxidation]@M\n  max_variable: 1\n  strict_sites: true\n"));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, writer.buffered(), "specificity:"));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, writer.buffered(), "missed:"));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, writer.buffered(), "length:"));

    var plain_args = cli.Args.init(&.{ "--explain", "--definition", "tests/data/digest-definition.json" });
    var plain_buffer: [8192]u8 = undefined;
    var plain_writer = std.Io.Writer.fixed(&plain_buffer);
    try rules_command.run(std.testing.allocator, std.testing.io, &plain_args, &plain_writer, &failure);
    try std.testing.expect(std.mem.startsWith(u8, plain_writer.buffered(), "profile: trypsin\n"));
    try std.testing.expect(std.mem.endsWith(u8, plain_writer.buffered(), "settings:\n  specificity: semi\n  missed: 2\n  length: 7:50\n  initiator_met: true\n  ambiguity: skip\n"));
}

test "[failure] - [custom rule file]: refuses a rule named as a catalog profile or as custom" {
    for ([_][]const u8{ "trypsin", "custom" }) |name| {
        const document = try std.fmt.allocPrint(std.testing.allocator,
            \\{{"schema":"zpx.rule.v1","name":"{s}","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"K"}}
        , .{name});
        defer std.testing.allocator.free(document);
        var diagnostic: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, document, &diagnostic));
        try std.testing.expectEqualStrings("name", diagnostic.field.?.slice());
        try oracle.expectFieldPosition(document, &diagnostic);
    }
}

test "[integration] - [rule comparison]: the call reads its input as the reader call does, and refuses two rules with one name" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const trypsin = try rules.resolve("trypsin");
    const lys_c = try rules.resolve("lys-c");
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    const counts = try rules.compare(allocator, io, .{ .input = "tests/data/digest.fa", .first = trypsin, .second = lys_c }, &writer, &failure);
    var source = std.Io.Reader.fixed(VALID_FIXTURE);
    var reader = fasta.Reader.init(allocator, &source, 0, .strict);
    defer reader.deinit();
    var expected_buffer: [4096]u8 = undefined;
    var expected = std.Io.Writer.fixed(&expected_buffer);
    try std.testing.expectEqual(try rules.compareReader(allocator, &reader, trypsin, lys_c, .tsv, &expected), counts);
    try std.testing.expectEqualStrings(expected.buffered(), writer.buffered());
    try std.testing.expectError(error.SameRuleNames, rules.compare(allocator, io, .{ .input = "tests/data/digest.fa", .first = trypsin, .second = trypsin }, &writer, &failure));
    try std.testing.expectEqualStrings("trypsin", failure.identifier.?.slice());
}

test "[failure] - [custom rule file]: rejects nested exclusion fields" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"nested","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const bodies = [_][]const u8{
        \\"accept":[{"before":["K"]}],"reject":[{"before":["K"],"reject":123}]}
        ,
        \\"accept":[{"before":["K"]}],"reject":[{"before":["K"],"reject":[]}]}
        ,
        \\"accept":[{"before":["K"]}],"reject":[{"before":["K"],"reject":[{"after":["P"]}]}]}
        ,
        \\"accept":[{"before":["K"],"reject":[{"after":["P"],"reject":123}]}]}
        ,
        \\"accept":[{"before":["K"],"reject":[{"after":["P"],"reject":[]}]}]}
        ,
        \\"accept":[{"before":["K"],"reject":[{"after":["P"],"reject":[{"before":["W"]}]}]}]}
        ,
    };
    for (bodies) |body| {
        const document = try std.mem.concat(std.testing.allocator, u8, &.{ prefix, body });
        defer std.testing.allocator.free(document);
        var owned = rules.compile(std.testing.allocator, document, null) catch |err| {
            try std.testing.expectEqual(error.InvalidRuleFile, err);
            continue;
        };
        owned.deinit();
        return error.TestExpectedError;
    }
}

test "[failure] - [custom rule file]: identifies nested fields and array elements" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"paths","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const cases = [_]struct { body: []const u8, field: []const u8, message: []const u8, truncated: bool = false }{
        .{
            .body = "\"accept\":[{},null]}",
            .field = "accept[1]",
            .message = "expected an object",
        },
        .{
            .body = "\"accept\":[{},{\"before\":[\"A\",{\"include\":\"k\"}]}]}",
            .field = "accept[1].before[1].include",
            .message = "expected at most 26 uppercase A-Z bytes",
        },
        .{
            .body = "\"accept\":[{\"before\":[{\"exclude\":\"K\"}]}]}",
            .field = "accept[0].before[0].include",
            .message = "required field",
        },
        .{
            .body = "\"accept\":[{\"before\":[{\"include\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZA\"}]}]}",
            .field = "accept[0].before[0].include",
            .message = "expected at most 26 uppercase A-Z bytes",
        },
        .{
            .body = "\"accept\":[{\"before\":[null]}]}",
            .field = "accept[0].before[0]",
            .message = "expected a residue string or an include/exclude object",
        },
        .{
            .body = "\"accept\":[{\"after\":[\"\"]}]}",
            .field = "accept[0].after[0]",
            .message = "expected a nonempty residue set",
        },
        .{
            .body = "\"accept\":[{\"reject\":null}]}",
            .field = "accept[0].reject",
            .message = "expected an array",
        },
        .{
            .body = "\"accept\":[{\"reject\":[{},false]}]}",
            .field = "accept[0].reject[1]",
            .message = "expected an object",
        },
        .{
            .body = "\"accept\":[{\"reject\":[{},{\"after\":[{\"include\":\"A\",\"exclude\":true}]}]}]}",
            .field = "accept[0].reject[1].after[0].exclude",
            .message = "expected a string",
        },
        .{
            .body = "\"accept\":[{}],\"reject\":[{},{\"after\":[\"A\",{\"include\":\"\"}]}]}",
            .field = "reject[1].after[1].include",
            .message = "expected a nonempty residue set",
        },
        .{
            .body = "\"accept\":[{\"reject\":[{\"before\":null}]}]}",
            .field = "accept[0].reject[0].before",
            .message = "expected an array",
        },
        .{
            .body = "\"accept\":[{\"\":true}]}",
            .field = "accept[0][\"\"]",
            .message = "unknown field",
        },
        .{
            .body = "\"accept\":[{\"bad.key[0]\\n\":true}]}",
            .field = "accept[0][\"bad.key[0]\\n\"]",
            .message = "unknown field",
        },
        .{
            .body = "\"accept\":[{\"afte[\":true}]}",
            .field = "accept[0][\"afte[\"]",
            .message = "unknown field",
        },
        .{
            .body = "\"accept\":[{\"x\\\"[\":true}]}",
            .field = "accept[0][\"x\\\"[\"]",
            .message = "unknown field",
        },
        .{
            .body = "\"accept\":[{\"" ++ "x" ** 118 ++ "\":true}]}",
            .field = "accept[0]." ++ "x" ** 118,
            .message = "unknown field",
        },
        .{
            .body = "\"accept\":[{\"" ++ "x" ** 129 ++ "\":true}]}",
            .field = "accept[0]." ++ "x" ** 118,
            .message = "unknown field",
            .truncated = true,
        },
    };
    for (cases) |case| {
        const document = try std.mem.concat(std.testing.allocator, u8, &.{ prefix, case.body });
        defer std.testing.allocator.free(document);
        var diagnostic: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, document, &diagnostic));
        try std.testing.expectEqualStrings(case.field, diagnostic.field.?.slice());
        try std.testing.expectEqualStrings(case.message, diagnostic.message.?);
        try std.testing.expectEqual(case.truncated, diagnostic.field.?.truncated);
        try oracle.expectFieldPosition(document, &diagnostic);
        try std.testing.expect(diagnostic.cause == null);
        try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, document, null));
    }
}

test "[failure] - [custom rule file]: a repeated key refuses the document with DuplicateField" {
    const documents = [_][]const u8{
        \\{"schema":"zpx.rule.v1","name":"twice","name":"again","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"K"}
        ,
        \\{"schema":"zpx.rule.v1","name":"nested","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","accept":[{"before":["K"],"before":["R"]}]}
    };
    for (documents) |document| {
        var diagnostic: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, document, &diagnostic));
        try std.testing.expectEqual(error.DuplicateField, diagnostic.cause orelse return error.MissingCause);
        try std.testing.expect(diagnostic.position != null);
    }
}

test "[failure] - [custom rule file]: refuses a schema, alphabet, boundary, or name outside its accepted form, naming the field" {
    const head = "{\"schema\":\"zpx.rule.v1\",\"name\":\"own\",";
    const tail = "\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\"}";
    const name_message = "expected 1 through 128 bytes without ASCII whitespace or control bytes";
    const cases = [_]struct { document: []const u8, field: []const u8, message: []const u8 }{
        .{ .document = "{\"schema\":\"zpx.rule.v2\",\"name\":\"own\"," ++ tail, .field = "schema", .message = "expected zpx.rule.v1" },
        .{ .document = "{\"schema\":\"zpx.rule.v1\",\"name\":\"own\",\"kind\":\"pockets\",\"alphabet\":\"ACDEFGHIKLMNPQRSTVWY\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\"}", .field = "alphabet", .message = "expected ABCDEFGHIJKLMNOPQRSTUVWXYZ" },
        .{ .document = "{\"schema\":\"zpx.rule.v1\",\"name\":\"own\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"terminal\",\"direction\":\"after\",\"cut\":\"K\"}", .field = "boundary", .message = "expected internal" },
        .{ .document = "{\"schema\":\"zpx.rule.v1\",\"name\":\"a b\"," ++ tail, .field = "name", .message = name_message },
        .{ .document = "{\"schema\":\"zpx.rule.v1\",\"name\":\"a\\tb\"," ++ tail, .field = "name", .message = name_message },
        .{ .document = "{\"schema\":\"zpx.rule.v1\",\"name\":\"a\\u0001b\"," ++ tail, .field = "name", .message = name_message },
        .{ .document = "{\"schema\":\"zpx.rule.v1\",\"name\":\"a\x7fb\"," ++ tail, .field = "name", .message = name_message },
    };
    for (cases) |case| {
        var diagnostic: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, case.document, &diagnostic));
        try std.testing.expectEqualStrings(case.field, diagnostic.field.?.slice());
        try std.testing.expectEqualStrings(case.message, diagnostic.message.?);
        try oracle.expectFieldPosition(case.document, &diagnostic);
    }
    var accepted = try rules.compile(std.testing.allocator, head ++ tail, null);
    defer accepted.deinit();
    try std.testing.expectEqualStrings("own", accepted.label);
}

test "[edge] - [custom rule file]: enforces alternative, pattern, width, and name limits" {
    const cases = [_]struct {
        alternatives: usize = 1,
        local_reject: usize = 0,
        global_reject: usize = 0,
        before: usize = 1,
        after: usize = 0,
        name_bytes: usize = 1,
        valid: bool = true,
    }{
        .{},
        .{ .alternatives = 0, .valid = false },
        .{ .alternatives = 64 },
        .{ .alternatives = 65, .valid = false },
        .{ .alternatives = 64, .global_reject = 64 },
        .{ .alternatives = 64, .global_reject = 65, .valid = false },
        .{ .local_reject = 127 },
        .{ .local_reject = 128, .valid = false },
        .{ .alternatives = 2, .local_reject = 63 },
        .{ .alternatives = 2, .local_reject = 64, .valid = false },
        .{ .before = 8 },
        .{ .before = 9, .valid = false },
        .{ .before = 0, .after = 8 },
        .{ .before = 0, .after = 9, .valid = false },
        .{ .name_bytes = 0, .valid = false },
        .{ .name_bytes = 128 },
        .{ .name_bytes = 129, .valid = false },
    };
    const name = "n" ** 129;
    for (cases) |case| {
        var buffer: [16384]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        try writer.print(
            "{{\"schema\":\"zpx.rule.v1\",\"name\":\"{s}\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[",
            .{name[0..case.name_bytes]},
        );
        for (0..case.alternatives) |index| {
            if (index != 0) try writer.writeByte(',');
            try writer.writeAll("{\"before\":[");
            for (0..case.before) |position| {
                if (position != 0) try writer.writeByte(',');
                try writer.writeAll("\"K\"");
            }
            try writer.writeAll("],\"after\":[");
            for (0..case.after) |position| {
                if (position != 0) try writer.writeByte(',');
                try writer.writeAll("\"A\"");
            }
            try writer.writeAll("],\"reject\":[");
            for (0..case.local_reject) |reject| {
                if (reject != 0) try writer.writeByte(',');
                try writer.writeAll("{\"after\":[\"P\"]}");
            }
            try writer.writeAll("]}");
        }
        try writer.writeAll("],\"reject\":[");
        for (0..case.global_reject) |reject| {
            if (reject != 0) try writer.writeByte(',');
            try writer.writeAll("{\"after\":[\"P\"]}");
        }
        try writer.writeAll("]}");

        var diagnostic: DocumentDiagnostic = .{};
        var owned = rules.compile(std.testing.allocator, writer.buffered(), &diagnostic) catch |err| {
            if (case.valid) return err;
            try std.testing.expectEqual(error.InvalidRuleFile, err);
            try std.testing.expect(diagnostic.field != null);
            try std.testing.expect(diagnostic.message != null);
            try oracle.expectFieldPosition(writer.buffered(), &diagnostic);
            continue;
        };
        defer owned.deinit();
        try std.testing.expect(case.valid);
        try std.testing.expectEqual(case.alternatives, owned.rule.context.alternatives.len);
        try std.testing.expectEqualStrings(name[0..case.name_bytes], owned.label);
    }
}

test "[property] - [rule catalog]: source variants share internal cuts on literal residues" {
    const pairs = [_][2][]const u8{
        .{ "trypsin-no-proline", "trypsin-simple" },
        .{ "lys-c", "lys-c-followed-by-residue" },
        .{ "iodosobenzoate", "iodosobenzoate-followed-by-residue" },
    };
    var found: std.ArrayList(usize) = .empty;
    defer found.deinit(std.testing.allocator);
    for (pairs) |pair| {
        const left = try rules.resolve(pair[0]);
        const right = try rules.resolve(pair[1]);
        const left_finder = rules.SiteFinder.init(left.rule);
        const right_finder = rules.SiteFinder.init(right.rule);
        var sequence: [3]u8 = undefined;
        var left_sites: [3]usize = undefined;
        var right_sites: [3]usize = undefined;
        for (0..sequence.len + 1) |length| {
            var combinations: usize = 1;
            for (0..length) |_| combinations *= 26;
            for (0..combinations) |combination| {
                var value = combination;
                for (sequence[0..length]) |*residue| {
                    residue.* = 'A' + @as(u8, @intCast(value % 26));
                    value /= 26;
                }
                const left_count = try findSitesWith(left_finder, &found, sequence[0..length], &left_sites);
                const right_count = try findSitesWith(right_finder, &found, sequence[0..length], &right_sites);
                try std.testing.expectEqualSlices(usize, left_sites[0..left_count], right_sites[0..right_count]);
            }
        }
    }
}

test "[property] - [rule catalog]: canonical residue shapes match an independent oracle" {
    const cases = [_]struct {
        name: []const u8,
        direction: rules.Direction,
        cut: []const u8,
        restrict: []const u8,
    }{
        .{ .name = "iodosobenzoate-with-x", .direction = .after, .cut = "WX", .restrict = "" },
        .{ .name = "alpha-lytic-protease", .direction = .after, .cut = "TASVX", .restrict = "" },
        .{ .name = "arg-c-with-x", .direction = .after, .cut = "RX", .restrict = "P" },
        .{ .name = "arg-c-with-x-no-proline", .direction = .after, .cut = "RX", .restrict = "" },
        .{ .name = "asp-n", .direction = .before, .cut = "DBX", .restrict = "" },
        .{ .name = "asp-n-without-b", .direction = .before, .cut = "DX", .restrict = "" },
        .{ .name = "asp-n-with-e-z-x", .direction = .before, .cut = "DBEZX", .restrict = "" },
        .{ .name = "formic-acid-after-d", .direction = .after, .cut = "D", .restrict = "" },
        .{ .name = "cnbr-after-m", .direction = .after, .cut = "M", .restrict = "" },
        .{ .name = "chymotrypsin-with-x", .direction = .after, .cut = "FYWLJX", .restrict = "P" },
        .{ .name = "chymotrypsin-with-x-no-proline", .direction = .after, .cut = "FYWLJX", .restrict = "" },
        .{ .name = "acidic-cleavage-with-proline-block", .direction = .after, .cut = "DBEZX", .restrict = "P" },
        .{ .name = "lys-n-with-x", .direction = .before, .cut = "KX", .restrict = "" },
        .{ .name = "pepsin-a-with-x", .direction = .after, .cut = "FLJX", .restrict = "" },
        .{ .name = "pepsin-a-with-x-proline-blocked", .direction = .after, .cut = "FLJX", .restrict = "P" },
        .{ .name = "trypsin-chymotrypsin-with-x", .direction = .after, .cut = "FYWLJKRX", .restrict = "P" },
        .{ .name = "v8-e-with-proline-block", .direction = .after, .cut = "EZX", .restrict = "P" },
        .{ .name = "cnbr-with-x", .direction = .after, .cut = "MX", .restrict = "" },
        .{
            .name = "elastase-trypsin-chymotrypsin",
            .direction = .after,
            .cut = "ALIVKRWFYX",
            .restrict = "P",
        },
        .{ .name = "glutamyl-with-x", .direction = .after, .cut = "DBEZX", .restrict = "" },
        .{ .name = "iodosobenzoate", .direction = .after, .cut = "W", .restrict = "" },
        .{ .name = "leukocyte-elastase-with-x", .direction = .after, .cut = "ALIJVX", .restrict = "P" },
        .{ .name = "proline-endopeptidase-with-hkr", .direction = .after, .cut = "PX", .restrict = "" },
        .{ .name = "staphylococcal-protease-with-x", .direction = .after, .cut = "EZX", .restrict = "" },
    };
    const sequences = [_][]const u8{
        "WPAKRMXDBEZXFYWLJALIVKRWFYXPTASV",
        "A" ** 96,
        "PXPXHKRX",
        "DBDBEXZX",
    };

    for (cases) |case| {
        const resolved = try rules.resolve(case.name);
        for (sequences) |sequence| {
            const program = ResidueProgram{ .direction = case.direction, .cut = case.cut, .restrict = case.restrict };
            try expectPrefixSites(resolved.rule, sequence, program, scalarResidueSites);
        }
    }
}

test "[integration] - [rule catalog]: fixed context rules preserve boundaries" {
    const formic = try rules.resolve("formic-acid");
    const proline = try rules.resolve("proline-endopeptidase");
    try expectPrefixSites(formic.rule, "ADBXXDPA", {}, scalarFormicSites);
    try expectPrefixSites(proline.rule, "AKPAPHRXAP", {}, scalarProlineEndopeptidaseSites);

    var sites: [64]usize = undefined;
    var count = try findSites(formic.rule, "ADBXXDPA", &sites);
    try std.testing.expectEqualSlices(usize, &.{ 2, 3, 4, 5 }, sites[0..count]);

    count = try findSites(proline.rule, "AKPAPHRXAP", &sites);
    try std.testing.expectEqualSlices(usize, &.{ 3, 8 }, sites[0..count]);
}

test "[edge] - [site boundaries]: start at 0 and end at the length, and an empty sequence gives 0 and 0" {
    const trypsin = try rules.resolve("trypsin");
    const finder = rules.SiteFinder.init(trypsin.rule);
    var found: std.ArrayList(usize) = .empty;
    defer found.deinit(std.testing.allocator);
    try std.testing.expectEqualSlices(usize, &.{ 0, 2, 5 }, try finder.boundaries(std.testing.allocator, &found, "AKRPK"));
    try std.testing.expectEqualSlices(usize, &.{ 0, 0 }, try finder.boundaries(std.testing.allocator, &found, ""));
}

const TrypsinCase = struct {
    sequence: []const u8,
    plain_sites: []const usize,
    exception_sites: []const usize,
};

fn expectTrypsinCases(cases: []const TrypsinCase) !void {
    const plain = try rules.resolve("trypsin");
    const exceptions = try rules.resolve("trypsin-with-exceptions");
    for (cases) |case| {
        var plain_sites: [8]usize = undefined;
        var exception_sites: [8]usize = undefined;
        const plain_count = try findSites(plain.rule, case.sequence, &plain_sites);
        const exception_count = try findSites(exceptions.rule, case.sequence, &exception_sites);
        try std.testing.expectEqualSlices(usize, case.plain_sites, plain_sites[0..plain_count]);
        try std.testing.expectEqualSlices(usize, case.exception_sites, exception_sites[0..exception_count]);
    }
}

test "[unit] - [trypsin rules]: the W-K-P and M-R-P branches and an ordinary cut hold in both profiles" {
    try expectTrypsinCases(&.{
        .{ .sequence = "WKP", .plain_sites = &.{2}, .exception_sites = &.{2} },
        .{ .sequence = "MRP", .plain_sites = &.{2}, .exception_sites = &.{2} },
        .{ .sequence = "AAKR", .plain_sites = &.{3}, .exception_sites = &.{3} },
    });
}

test "[unit] - [trypsin rules]: exception precedence withholds the cuts the plain rule makes" {
    try expectTrypsinCases(&.{
        .{ .sequence = "CKD", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "DKD", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "CKH", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "CKY", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "CRK", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "RRH", .plain_sites = &.{ 1, 2 }, .exception_sites = &.{1} },
        .{ .sequence = "RRR", .plain_sites = &.{ 1, 2 }, .exception_sites = &.{1} },
    });
}

test "[integration] - [custom rule]: compiles after and before residue programs" {
    const after = try rules.compileCustom("KR", "", "P");
    var after_sites: [16]usize = undefined;
    const after_count = try findSites(after.rule, "AKPRAKR", &after_sites);
    try std.testing.expectEqualSlices(usize, &.{ 4, 6 }, after_sites[0..after_count]);

    const before = try rules.compileCustom("", "DP", "P");
    var before_sites: [16]usize = undefined;
    const before_count = try findSites(before.rule, "ADPA", &before_sites);
    try std.testing.expectEqualSlices(usize, &.{1}, before_sites[0..before_count]);
    try std.testing.expectEqualStrings("custom", before.canonical_id);
}

fn ruleLetters(rule: rules.Rule, letters: *[26]u8) []const u8 {
    var seen = ResidueSet{};
    rule.forEachSet(&seen, struct {
        fn add(into: *ResidueSet, from: ResidueSet) void {
            into.bits |= from.bits;
        }
    }.add);
    var len: usize = 0;
    for ('A'..'Z' + 1) |letter| {
        if (oracle.setHas(seen, @intCast(letter))) {
            letters[len] = @intCast(letter);
            len += 1;
        }
    }
    return letters[0..len];
}

test "[property] - [every profile]: sites match the definition on random sequences" {
    var prng = std.Random.DefaultPrng.init(0xe2e2);
    const random = prng.random();
    for (rules.catalogIds()) |name| {
        const profile = try rules.resolve(name);
        var letter_buffer: [26]u8 = undefined;
        const mentioned = ruleLetters(profile.rule, &letter_buffer);
        var sequence: [140]u8 = undefined;
        var expected: [sequence.len]usize = undefined;
        var actual: [sequence.len]usize = undefined;
        for (0..300) |round| {
            const len = random.uintLessThan(usize, sequence.len + 1);
            for (sequence[0..len]) |*byte| {
                byte.* = if (round % 3 != 0 and mentioned.len > 0 and random.uintLessThan(usize, 8) != 0)
                    mentioned[random.uintLessThan(usize, mentioned.len)]
                else
                    'A' + random.uintLessThan(u8, 26);
            }
            const want = oracle.sites(profile.rule, sequence[0..len], &expected);
            const got = try findSites(profile.rule, sequence[0..len], &actual);
            std.testing.expectEqualSlices(usize, expected[0..want], actual[0..got]) catch |err| {
                std.debug.print("profile {s}, sequence {s}\n", .{ name, sequence[0..len] });
                return err;
            };
        }
    }
}

test "[property] - [rule comparison]: rows are the bonds where exactly one rule's oracle cuts" {
    var prng = std.Random.DefaultPrng.init(0xc0a9);
    const random = prng.random();
    const ids = rules.catalogIds();
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(std.testing.allocator);
    var sequences: [6][120]u8 = undefined;
    var lengths: [6]usize = undefined;
    var first_sites: [120]usize = undefined;
    var second_sites: [120]usize = undefined;
    var compared: usize = 0;
    for (0..400) |round| {
        const first_index = random.uintLessThan(usize, ids.len);
        const offset = if (round % 2 == 0) 1 else random.uintLessThan(usize, ids.len);
        const first = try rules.resolve(ids[first_index]);
        const second = try rules.resolve(ids[(first_index + offset) % ids.len]);
        if (std.mem.eql(u8, first.canonical_id, second.canonical_id)) continue;
        var letters: [52]u8 = undefined;
        const first_letters = ruleLetters(first.rule, letters[0..26]);
        const second_letters = ruleLetters(second.rule, letters[26..52]);
        text.clearRetainingCapacity();
        for (&sequences, &lengths, 0..) |*sequence, *length, record| {
            length.* = random.uintLessThan(usize, sequence.len + 1);
            for (sequence[0..length.*]) |*byte| {
                const pick = random.uintLessThan(u8, 8);
                byte.* = if (pick < 3 and first_letters.len > 0)
                    first_letters[random.uintLessThan(usize, first_letters.len)]
                else if (pick < 6 and second_letters.len > 0)
                    second_letters[random.uintLessThan(usize, second_letters.len)]
                else
                    'A' + random.uintLessThan(u8, 26);
            }
            try text.print(std.testing.allocator, ">p{d}\n{s}\n", .{ record, sequence[0..length.*] });
        }

        var expected_buffer: [65536]u8 = undefined;
        var expected = std.Io.Writer.fixed(&expected_buffer);
        var first_only: usize = 0;
        var second_only: usize = 0;
        for (sequences, lengths, 0..) |sequence, length, record| {
            const a = oracle.sites(first.rule, sequence[0..length], &first_sites);
            const b = oracle.sites(second.rule, sequence[0..length], &second_sites);
            for (1..@max(length, 1)) |bond| {
                const in_first = std.mem.indexOfScalar(usize, first_sites[0..a], bond) != null;
                const in_second = std.mem.indexOfScalar(usize, second_sites[0..b], bond) != null;
                if (in_first == in_second) continue;
                if (in_first) first_only += 1 else second_only += 1;
                if (first_only + second_only == 1) try expected.writeAll("record\tidentifier\tbond\tcut_by\tcontext\n");
                const left = sequence[bond -| 4..bond];
                const right = sequence[bond..@min(length, bond + 4)];
                try expected.print("{d}\tp{d}\t{d}\t{s}\t{s}|{s}\n", .{ record, record, bond, if (in_first) first.canonical_id else second.canonical_id, left, right });
            }
        }

        var rows_buffer: [65536]u8 = undefined;
        var rows = std.Io.Writer.fixed(&rows_buffer);
        var input = std.Io.Reader.fixed(text.items);
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        const counts = try rules.compareReader(std.testing.allocator, &reader, first, second, .tsv, &rows);
        std.testing.expectEqualStrings(expected.buffered(), rows.buffered()) catch |err| {
            std.debug.print("{s} against {s}\n", .{ first.canonical_id, second.canonical_id });
            return err;
        };
        try std.testing.expectEqual(first_only, counts.first_only);
        try std.testing.expectEqual(second_only, counts.second_only);
        compared += @intFromBool(first_only + second_only > 0);
    }
    try std.testing.expect(compared > 200);
}

test "[failure] - [rule file]: a document over 1 MiB is refused before it is read" {
    const bytes = try std.testing.allocator.alloc(u8, rules.MAX_BYTES + 1);
    defer std.testing.allocator.free(bytes);
    @memset(bytes, ' ');
    var owned: ?rules.OwnedRule = null;
    try std.testing.expectError(error.RuleFileTooLarge, rules.load(std.testing.allocator, .{ .document = bytes }, &owned, null));
    try std.testing.expectEqual(null, owned);
}

test "[edge] - [rule file]: a document of exactly 1 MiB is parsed and refused as invalid" {
    const bytes = try std.testing.allocator.alloc(u8, rules.MAX_BYTES);
    defer std.testing.allocator.free(bytes);
    @memset(bytes, ' ');
    try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, bytes, null));
}

fn writtenAndRead(allocator: std.mem.Allocator, profile: rules.Profile, text: *std.Io.Writer.Allocating) !rules.OwnedRule {
    var jw: std.json.Stringify = .{ .writer = &text.writer };
    try profile.jsonStringify(&jw);
    return rules.compile(allocator, text.written(), null);
}

const SOURCES = [_][]const u8{
    "Bioconductor cleaver",  "ExPASy PeptideCutter", "OpenMS Enzymes.xml", "Pyteomics expasy_rules",
    "Pyteomics psims_rules", "Sage adapter",         "project",
};

test "[failure] - [profile resolver]: rejects source-qualified selectors" {
    for ([_][]const u8{
        "pyteomics:trypsin",
        "peptidecutter:trypsin",
        "cleaver:trypsin",
        "openms:Trypsin",
        "sage:trypsin",
    }) |selector| {
        try std.testing.expectError(error.UnknownProfile, rules.resolve(selector));
    }
}

test "[failure] - [profile resolver]: rejects non-canonical selector case" {
    const profile = try rules.resolve("trypsin");
    try std.testing.expectEqualStrings("trypsin", profile.canonical_id);
    try std.testing.expectError(error.UnknownProfile, rules.resolve("Trypsin"));
}

test "[failure] - [custom rule]: rejects empty, conflicting, oversized, and non-ASCII residue sets" {
    try std.testing.expectError(error.EmptyCustomRule, rules.compileCustom("", "", ""));
    try std.testing.expectError(error.ConflictingRuleDirections, rules.compileCustom("K", "D", ""));
    try std.testing.expectError(error.RuleTooLong, rules.compileCustom("ABCDEFGHIJKLMNOPQRSTUVWXYZK", "", ""));
    try std.testing.expectError(error.InvalidRuleResidue, rules.compileCustom("k", "", ""));
    const maximum = try rules.compileCustom("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "", "");
    try std.testing.expectEqualStrings("custom", maximum.canonical_id);
}

test "[unit] - [profile resolver]: each profile has its rule's kind" {
    try std.testing.expectEqual(.pockets, std.meta.activeTag((try rules.resolve("lys-c")).rule));
    try std.testing.expectEqual(.context, std.meta.activeTag((try rules.resolve("trypsin")).rule));
    try std.testing.expectEqual(.pockets, std.meta.activeTag((try rules.resolve("trypsin-no-proline")).rule));
    try std.testing.expectEqual(.context, std.meta.activeTag((try rules.resolve("formic-acid")).rule));
    try std.testing.expectEqual(.no_cleavage, std.meta.activeTag((try rules.resolve("no-cleavage")).rule));
}

test "[property] - [custom rule file]: every catalog rule, written as a rule object, compiles back to itself" {
    const allocator = std.testing.allocator;
    for (rules.catalogIds()) |name| {
        const profile = try rules.resolve(name);
        var text: std.Io.Writer.Allocating = .init(allocator);
        defer text.deinit();
        var read = try writtenAndRead(allocator, .{ .canonical_id = "copy", .rule = profile.rule, .summary = null, .evidence = profile.evidence }, &text);
        defer read.deinit();
        try std.testing.expectEqualStrings("copy", read.label);
        try std.testing.expectEqualDeep(profile.rule, read.rule);
        try std.testing.expect(std.mem.indexOfScalar(u8, text.written(), '\n') == null);
        var again: std.Io.Writer.Allocating = .init(allocator);
        defer again.deinit();
        var reread = try writtenAndRead(allocator, read.profile(), &again);
        defer reread.deinit();
        try std.testing.expectEqualStrings(text.written(), again.written());
    }
}

test "[unit] - [custom rule file]: a flag rule is written under a name made from its residues" {
    const allocator = std.testing.allocator;
    const cases = [_]struct { profile: rules.Profile, text: []const u8 }{
        .{
            .profile = try rules.compileCustom("RK", "", "P"),
            .text = "{\"schema\":\"zpx.rule.v1\",\"name\":\"custom-after-KR-restrict-P\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"KR\",\"restrict\":\"P\"}",
        },
        .{
            .profile = try rules.compileCustom("", "D", ""),
            .text = "{\"schema\":\"zpx.rule.v1\",\"name\":\"custom-before-D\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"before\",\"cut\":\"D\",\"restrict\":\"\"}",
        },
    };
    for (cases) |case| {
        var text: std.Io.Writer.Allocating = .init(allocator);
        defer text.deinit();
        var read = try writtenAndRead(allocator, case.profile, &text);
        defer read.deinit();
        try std.testing.expectEqualStrings(case.text, text.written());
        try std.testing.expectEqualDeep(case.profile.rule, read.rule);
    }
}

test "[unit] - [custom rule file]: writes an empty residue position as one residue minus itself" {
    const allocator = std.testing.allocator;
    var empty = try rules.compile(allocator,
        \\{"schema":"zpx.rule.v1","name":"never","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
        \\ "accept":[{"before":[{"include":"KR","exclude":"RK"}],"after":["A"],"anchor":"start"}]}
    , null);
    defer empty.deinit();
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    var read = try writtenAndRead(allocator, empty.profile(), &text);
    defer read.deinit();
    try std.testing.expectEqualStrings(
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"never\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\"," ++
            "\"accept\":[{\"before\":[{\"include\":\"A\",\"exclude\":\"A\"}],\"after\":[\"A\"],\"anchor\":\"start\",\"reject\":[]}],\"reject\":[]}",
        text.written(),
    );
    try std.testing.expectEqualDeep(empty.rule, read.rule);
}

test "[unit] - [custom rule file]: compiles pockets into the canonical rule" {
    const text =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "openms-trypsin",
        \\  "kind": "pockets",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "direction": "after",
        \\  "cut": "KRX",
        \\  "restrict": "P"
        \\}
    ;
    var owned = try rules.compile(std.testing.allocator, text, null);
    defer owned.deinit();

    try std.testing.expectEqualStrings("openms-trypsin", owned.profile().canonical_id);
    try std.testing.expectEqualDeep(rules.Rule{ .pockets = .{ .direction = .after, .cut = fasta.Set.init("KRX"), .restrict = fasta.Set.init("P") } }, owned.rule);
}

test "[unit] - [custom rule file]: preserves explicit start anchors" {
    const text =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "start-anchored",
        \\  "kind": "context",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "accept": [
        \\    {
        \\      "before": ["A", "A"],
        \\      "after": ["L", "Q"],
        \\      "anchor": "start"
        \\    }
        \\  ]
        \\}
    ;
    var owned = try rules.compile(std.testing.allocator, text, null);
    defer owned.deinit();

    switch (owned.rule) {
        .context => |context| {
            try std.testing.expectEqual(@as(usize, 1), context.alternatives.len);
            try std.testing.expectEqual(rules.PatternAnchor.start, context.alternatives[0].match.anchor);
        },
        else => try std.testing.expect(false),
    }
}

test "[failure] - [custom rule file]: owns diagnostic fields and resets reused details" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"diagnostic","kind":"no_cleavage","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal"
    ;
    const long_key = "x" ** 129;
    var diagnostic: DocumentDiagnostic = .{};
    for ([_]usize{ 0, 128, 129 }) |length| {
        var buffer: [1024]u8 = undefined;
        const text = try std.fmt.bufPrint(&buffer, "{s},\"{s}\":true}}", .{ prefix, long_key[0..length] });
        try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, text, &diagnostic));
        @memset(&buffer, 0xdd);
        const copied = diagnostic;
        diagnostic = .{};
        try std.testing.expectEqualStrings(if (length == 0) "[\"\"]" else long_key[0..@min(length, 128)], copied.field.?.slice());
        try std.testing.expectEqual(length > 128, copied.field.?.truncated);
        if (length > 128) try std.testing.expect(copied.position == null) else try std.testing.expectEqual(@as(u64, prefix.len + 2), copied.position.?.column);
        try std.testing.expectEqualStrings("unknown field", copied.message.?);
    }

    try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, "{\n]", &diagnostic));
    try std.testing.expectEqual(@as(u64, 2), diagnostic.position.?.line);
    try std.testing.expectEqual(@as(u64, 1), diagnostic.position.?.column);
    try std.testing.expectEqual(error.SyntaxError, diagnostic.cause.?);
    var owned = try rules.compile(std.testing.allocator, prefix ++ "}", &diagnostic);
    defer owned.deinit();
    try std.testing.expect(diagnostic.field == null);
    try std.testing.expect(diagnostic.message == null);
    try std.testing.expect(diagnostic.cause == null);
    try std.testing.expect(diagnostic.position == null);
    try std.testing.expectError(error.OutOfMemory, rules.compile(std.testing.failing_allocator, prefix ++ "}", &diagnostic));
    try std.testing.expect(diagnostic.cause == null);
    try std.testing.expect(diagnostic.field == null);
}

test "[failure] - [custom rule file]: rejects unbounded or malformed rule dialects" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"malformed","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const invalid_documents = [_][]const u8{
        "null",
        "{\"schema\":",
        prefix ++ "\"kind\":\"no_cleavage\"}{}",
        prefix ++ "\"kind\":\"no_cleavage\",\"schema\":\"zpx.rule.v1\"}",
        prefix ++ "\"kind\":false}",
        prefix ++ "\"kind\":\"pockets\",\"direction\":\"after\",\"cut\":\"K\",\"restrict\":null}",
        prefix ++ "\"kind\":\"context\",\"accept\":[17]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{\"include\":17}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{\"include\":\"K\",\"exclude\":false}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{}],\"reject\":false}",
        "{}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"regex\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\",\"regex\":\"K(?=A)\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"k\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\",\"accept\":[]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"accept\":[]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[\"K\"],\"after\":[],\"anchor\":\"middle\"}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[],\"after\":[],\"anchor\":\"start\"}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[\"K\",\"R\",\"D\",\"E\",\"F\",\"G\",\"H\",\"I\",\"L\"],\"after\":[]}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"no_cleavage\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"cut\":\"K\"}",
    };
    for (invalid_documents) |text| {
        try std.testing.expectError(
            error.InvalidRuleFile,
            rules.compile(std.testing.allocator, text, null),
        );
    }
}

test "[unit] - [profile listing]: one row per profile, its sources split into the seven source names" {
    var buffer: [16384]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try rules.writeCatalog(&writer);
    var lines = std.mem.splitScalar(u8, writer.buffered(), '\n');
    try std.testing.expectEqualStrings("name\tkind\tsummary\tsources", lines.next().?);
    try std.testing.expectEqualStrings(
        "trypsin\tcontext\tafter KR; block P; allow WKP and MRP\tPyteomics expasy_rules,Sage adapter",
        lines.next().?,
    );
    lines.reset();
    _ = lines.next();
    var seen = [_]bool{false} ** SOURCES.len;
    var rows: usize = 0;
    var pockets: usize = 0;
    var contexts: usize = 0;
    var no_cleavage: usize = 0;
    var evidence_total: usize = 0;
    while (lines.next()) |line| {
        if (line.len == 0) continue;
        rows += 1;
        var fields = std.mem.splitScalar(u8, line, '\t');
        const profile = try rules.resolve(fields.next().?);
        switch (profile.rule) {
            .pockets => pockets += 1,
            .context => contexts += 1,
            .no_cleavage => no_cleavage += 1,
        }
        evidence_total += profile.evidence.len;
        try std.testing.expectEqualStrings(@tagName(profile.rule), fields.next().?);
        try std.testing.expectEqualStrings(profile.summary.?, fields.next().?);
        var named: usize = 0;
        var sources = std.mem.splitScalar(u8, fields.next().?, ',');
        while (sources.next()) |source| : (named += 1) {
            const index = for (SOURCES, 0..) |known, i| {
                if (std.mem.eql(u8, known, source)) break i;
            } else return error.TestUnexpectedResult;
            seen[index] = true;
            var records: usize = 0;
            for (profile.evidence) |record| records += @intFromBool(std.mem.eql(u8, record.source, source));
            try std.testing.expect(records > 0);
            try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, line[std.mem.lastIndexOfScalar(u8, line, '\t').?..], source));
        }
        try std.testing.expect(named > 0);
        try std.testing.expect(fields.next() == null);
    }
    try std.testing.expectEqual(@as(usize, 73), rows);
    try std.testing.expectEqual(@as(usize, 39), pockets);
    try std.testing.expectEqual(@as(usize, 33), contexts);
    try std.testing.expectEqual(@as(usize, 1), no_cleavage);
    try std.testing.expectEqual(@as(usize, 7), SOURCES.len);
    try std.testing.expectEqual(@as(usize, 87), evidence_total);
    for (seen) |found| try std.testing.expect(found);
}

test "[property] - [profile inspection]: no line of any catalog profile's explanation ends in a space" {
    var buffer: [16 * 1024]u8 = undefined;
    for (rules.catalogIds()) |name| {
        var writer = std.Io.Writer.fixed(&buffer);
        try rules.writeExplanation(&writer, try rules.resolve(name), null);
        try std.testing.expect(std.mem.indexOf(u8, writer.buffered(), " \n") == null);
    }
}

test "[unit] - [profile inspection]: a catalog profile explains with its summary, rule, and every source record" {
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const profile = try rules.resolve("trypsin-no-proline");
    try rules.writeExplanation(&writer, profile, null);
    const text = writer.buffered();
    try std.testing.expect(std.mem.startsWith(
        u8,
        text,
        "profile: trypsin-no-proline\n" ++
            "summary: after KR; no next-residue restriction\n" ++
            "rule:\n" ++
            "  kind: pockets\n" ++
            "  direction: after\n" ++
            "  cut: [KR]\n" ++
            "  restrict: []\n" ++
            "evidence:\n" ++
            "  [0]\n" ++
            "    class: project_owned\n" ++
            "    relation: exact\n" ++
            "    source: project\n" ++
            "    selector: project:trypsin_p\n" ++
            "    revision: zpx\n" ++
            "    expression: cut after KR\n" ++
            "    note:\n" ++
            "  [1]\n",
    ));
    try std.testing.expectEqual(profile.evidence.len, std.mem.count(u8, text, "    class: "));
    try std.testing.expect(std.mem.indexOf(u8, text, "policy:") == null);
    try std.testing.expect(std.mem.indexOf(u8, text, "settings:") == null);
}

test "[unit] - [profile inspection]: a definition's settings follow, with its decoys and identity when it states them" {
    const trypsin = try rules.resolve("trypsin");
    var buffer: [4096]u8 = undefined;
    const open = try definition.init(.{ .rule = trypsin, .missed = 2, .length = .{ .min = 7 } }, null);
    var writer = std.Io.Writer.fixed(&buffer);
    try rules.writeExplanation(&writer, trypsin, &open);
    try std.testing.expect(std.mem.endsWith(u8, writer.buffered(), "settings:\n  specificity: full\n  missed: 2\n  length: 7:\n  initiator_met: false\n  ambiguity: skip\n"));
    const stated = try definition.init(.{ .rule = trypsin, .decoys = .{ .method = .none }, .identity = .exact }, null);
    writer = std.Io.Writer.fixed(&buffer);
    try rules.writeExplanation(&writer, trypsin, &stated);
    try std.testing.expect(std.mem.endsWith(u8, writer.buffered(), "  ambiguity: skip\n  decoys: none, collisions flag\n  identity: exact\n"));
    const none = try definition.init(.{ .rule = trypsin, .specificity = .none }, null);
    writer = std.Io.Writer.fixed(&buffer);
    try rules.writeExplanation(&writer, trypsin, &none);
    try std.testing.expect(std.mem.indexOf(u8, writer.buffered(), "settings:\n  specificity: none\n  missed: not applied\n") != null);
}

test "[fuzz] - [custom rule file]: any document compiles to a rule that cuts as defined, or is refused with a reason" {
    try fuzz.run(fuzzRuleFile, &.{
        &.{ @embedFile("data/digest-rule-pockets.json"), "AKRPKDDPEK" },
        &.{ @embedFile("data/digest-rule-context.json"), "KPRDPKAKKR" },
        &.{ @embedFile("data/digest-rule-no-cleavage.json"), "ACDK" },
    });
}

const MAX_FUZZ_SEQUENCE = 160;

fn fuzzRuleFile(_: void, smith: *std.testing.Smith) !void {
    var document: [fuzz.MAX_PART]u8 = undefined;
    const bytes = document[0..smith.slice(&document)];
    var diagnostic: DocumentDiagnostic = .{};
    var owned = rules.compile(std.testing.allocator, bytes, &diagnostic) catch |err| switch (err) {
        error.OutOfMemory => return err,
        else => {
            try std.testing.expect(diagnostic.cause != null or diagnostic.message != null);
            try oracle.expectFieldPosition(bytes, &diagnostic);
            return;
        },
    };
    defer owned.deinit();
    var letters: [MAX_FUZZ_SEQUENCE]u8 = undefined;
    const sequence = fuzz.letters(smith, &letters);
    var expected: [MAX_FUZZ_SEQUENCE]usize = undefined;
    var actual: [MAX_FUZZ_SEQUENCE]usize = undefined;
    const rule = owned.profile().rule;
    const want = oracle.sites(rule, sequence, &expected);
    const got = try findSites(rule, sequence, &actual);
    try std.testing.expectEqualSlices(usize, expected[0..want], actual[0..got]);
}

test "[cli] - [profile listing]: writes the header and the trypsin row with its summary and sources" {
    var stdout_buffer: [32768]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--list" };

    const result = try command.run(args[0..], &stdout_buffer, &stderr_buffer);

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

    const result = try command.run(args[0..], &stdout_buffer, &stderr_buffer);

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
    const named = try command.run(&.{ "rules", "--explain", "--digest", "trypsin-no-proline" }, &named_buffer, &named_stderr);
    var bare_buffer: [4096]u8 = undefined;
    var bare_stderr: [256]u8 = undefined;
    const bare = try command.run(&.{ "rules", "--explain", "trypsin-no-proline" }, &bare_buffer, &bare_stderr);

    try std.testing.expectEqual(cli.Status.success, named.exit_code);
    try std.testing.expectEqualStrings("", named.stderr);
    try std.testing.expectEqual(cli.Status.success, bare.exit_code);
    try std.testing.expect(std.mem.startsWith(u8, bare.stdout, "profile: trypsin-no-proline\n"));
    try std.testing.expectEqualStrings(bare.stdout, named.stdout);
}
test "[cli] - [profile inspection]: rejects unknown names without output" {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--explain", "unknown" };

    const result = try command.run(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings("zpx: --explain unknown: settings error: no profile has this name [settings.profile]\n", result.stderr);
}
test "[cli] - [rules command]: names an invalid rule field with the position of its key, and a JSON error with its own" {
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
        .{ .document = prefix ++ "\"kind\":\"regex\"}", .at = "\"kind\"", .what = "\"kind\": expected pockets, context, or no_cleavage" },
        .{ .document = prefix ++ "\"kind\":\"no_cleavage\",\"bad\\nfield\":true}", .at = "\"bad\\nfield\"", .what = "\"[\\\"bad\\\\nfield\\\"]\": unknown field" },
        .{ .document = prefix ++ "\"kind\":\"no_cleavage\",\"" ++ "x" ** 129 ++ "\":true}", .what = "\"" ++ "x" ** 128 ++ "...\": unknown field" },
    };
    for (cases) |case| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = case.document });
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [1024]u8 = undefined;
        const result = try command.run(&.{ "rules", "--explain", "--rule-file", rule_path }, &stdout_buffer, &stderr_buffer);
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
        const result = try command.run(&.{ "rules", "--explain", "--rule-file", rule_path }, &stdout_buffer, &stderr_buffer);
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
    const context_result = try command.run(context_args[0..], &stdout_buffer, &stderr_buffer);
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
    const no_cleavage_result = try command.run(no_cleavage_args[0..], &stdout_buffer, &stderr_buffer);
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
    const valid = try command.run(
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
        const refused = try command.run(&.{ "rules", "--explain", "--cut-before", "D", case[0] }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, refused.exit_code);
        try std.testing.expectEqualStrings(case[1], refused.stderr);
    }
    for ([_][]const []const u8{
        &.{ "rules", "--explain", "--cut-before", "D", "--missed", "1" },
        &.{ "rules", "--explain", "--cut-before", "D", "--length", "1:10" },
        &.{ "rules", "--explain", "--cut-before", "D", "--specificity", "semi" },
        &.{ "rules", "--explain", "--cut-before", "D", "--initiator-met" },
    }) |args| {
        const invalid = try command.run(args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, invalid.exit_code);
        try std.testing.expectEqualStrings("", invalid.stdout);
        try std.testing.expectEqualStrings("zpx: usage error: --explain takes a rule alone, or a definition file [usage.not-applicable]\n", invalid.stderr);
    }
}
test "[cli] - [rule comparison]: reports the bonds only one rule cuts, with context, and counts them" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const rows = try command.run(&.{ "rules", "--compare", "trypsin", "trypsin-no-proline", "tests/data/digest-profiles.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, rows.exit_code);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tbond\tcut_by\tcontext\n" ++
            "1\tprofile-differences\t3\ttrypsin-no-proline\tAAK|PAKR\n",
        rows.stdout,
    );
    try std.testing.expectEqualStrings("", rows.stderr);

    const counts = try command.run(&.{ "rules", "--compare", "trypsin", "trypsin-no-proline", "tests/data/digest-profiles.fa", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, counts.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=23\tfirst_sites=4\tsecond_sites=5\tfirst_only=0\tsecond_only=1\n", counts.stdout);

    const file = try command.run(&.{ "rules", "--compare", "tests/data/digest-rule-pockets.json", "trypsin-no-proline", "tests/data/digest-profiles.fa", "--format", "count" }, &stdout_buffer, &stderr_buffer);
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
    const result = try command.run(&.{ "rules", "--compare", "trypsin", "trypsin-no-proline", input_path }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings("", result.stderr);
}
test "[cli] - [rule comparison]: rejects incomplete and unknown requests with usage status" {
    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "rules", "trypsin" }, .message = "zpx: usage error: unexpected argument trypsin [usage.unexpected-argument]\n" },
        .{ .args = &.{ "rules", "--list", "extra" }, .message = "zpx: usage error: unexpected argument extra [usage.unexpected-argument]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low" }, .message = "zpx: usage error: no FASTA input given [usage.missing-input]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "Trypsin", "tests/data/digest.fa" }, .message = "zpx: --compare Trypsin: settings error: no profile has this name; did you mean trypsin? [settings.profile]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "tests/data/digest.fa" }, .message = "zpx: --compare tests/data/digest.fa: settings error: no profile has this name [settings.profile]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "--format", "fasta" }, .message = "zpx: --format fasta: settings error: expected tsv or count [settings.choice]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "--format", "tsv", "--format", "count" }, .message = "zpx: usage error: --format given twice [usage.repeated-option]\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "tests/data/digest.fa" }, .message = "zpx: usage error: unexpected argument tests/data/digest.fa; only one INPUT is read [usage.unexpected-argument]\n" },
        .{ .args = &.{ "digest", "--list-profiles" }, .message = "zpx: usage error: unknown option --list-profiles [usage.unknown-option]\n" },
    };
    for (cases) |case| {
        try command.expectUsageRefusal(case.args, case.message);
    }
}
test "[edge] - [custom rule file]: accepts a document up to the byte limit and refuses one that is empty or longer" {
    var failure: Failure = .{};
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
            try std.testing.expectError(expected, digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, &failure));
            try std.testing.expectEqualStrings("", writer.buffered());
        } else {
            _ = try digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, &failure);
            try std.testing.expectEqualStrings("records=1\tresidues=2\tsites=0\toccurrences=1\n", writer.buffered());
        }
    }
}
