//! Tests digestion end to end: spans and windows against reference constructions, the set
//! definition and its validator and file, and the digest job (`digest.run`, `digest.runReader`)
//! across input, cleavage, mass, and output. The rules job is in `test_rules.zig`.

const std = @import("std");

const cli = @import("main").cli;
const Failure = @import("zpx").failure.Failure;
const fasta = @import("zpx").fasta;
const fuzz = @import("fuzz");
const command = @import("command");
const DocumentDiagnostic = @import("zpx").definition.Diagnostic;
const digest = @import("zpx").digest;
const digest_command = @import("main").digest_command;
const rules_command = @import("main").rules_command;
const space_command = @import("main").space_command;
const rules = @import("zpx").rules;
const definition = @import("zpx").definition;
const mods = @import("zpx").mods;
const oracle = @import("oracle");
const mass = @import("zpx").mass;

fn digestText(allocator: std.mem.Allocator, input: []const u8, set: *const definition.Definition, format: digest.Format, writer: *std.Io.Writer) !digest.Summary {
    var reader = std.Io.Reader.fixed(input);
    var fasta_reader = fasta.Reader.init(allocator, &reader, 0, .strict);
    defer fasta_reader.deinit();
    return digest.runReader(allocator, &fasta_reader, set, format, writer);
}

fn expectEnd(cursor: *digest.Cursor) !void {
    try std.testing.expect(cursor.next() == null);
}

const VALID_FIXTURE = @embedFile("data/digest.fa");
const SCALAR_MAX = 64;

fn scalarSpans(
    specificity: digest.Specificity,
    initiator: bool,
    sites: []const usize,
    sequence_len: usize,
    missed: usize,
    min_len: usize,
    max_len: usize,
    out: []digest.Span,
) usize {
    std.debug.assert(sequence_len <= SCALAR_MAX);
    var cut = [_]bool{false} ** (SCALAR_MAX + 1);
    for (sites) |site| cut[site] = true;
    var cuts_before = [_]usize{0} ** (SCALAR_MAX + 2);
    for (0..sequence_len + 1) |at| cuts_before[at + 1] = cuts_before[at] + @intFromBool(cut[at]);
    var count: usize = 0;
    for (0..sequence_len) |start| {
        const start_bounded = start == 0 or cut[start] or (initiator and start == 1);
        if (specificity == .full and !start_bounded) continue;
        const last = @min(sequence_len, start +| max_len);
        var end = start +| @max(min_len, 1);
        while (end <= last) : (end += 1) {
            const end_bounded = end == sequence_len or cut[end];
            const accepted = switch (specificity) {
                .full => start_bounded and end_bounded,
                .semi => start_bounded or end_bounded,
                .none => true,
            };
            if (!accepted) continue;
            const internal = cuts_before[end] - cuts_before[start + 1];
            if (specificity != .none and internal > missed) continue;
            out[count] = .{ .start = start, .end = end, .missed = internal };
            count += 1;
        }
    }
    return count;
}

fn collectSites(sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    for (1..@max(sequence.len, 1)) |bond| {
        if (sequence[bond - 1] != 'K') continue;
        out[count] = bond;
        count += 1;
    }
    return count;
}

fn containsSpan(spans: []const digest.Span, start: usize, end: usize) bool {
    for (spans) |span| {
        if (span.start == start and span.end == end) return true;
    }
    return false;
}

fn spanLessThan(_: void, left: digest.Span, right: digest.Span) bool {
    return left.start < right.start or (left.start == right.start and left.end < right.end);
}

// --- Tests ---

test "[integration] - [digest]: TSV rows and FASTA records give the same accepted occurrences in order" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline"), .missed = 1, .length = .{ .min = 1, .max = 5 } }, null);
    const input = ">protein description\nAAKRR\n";

    var tsv_buffer: [512]u8 = undefined;
    var tsv_writer = std.Io.Writer.fixed(&tsv_buffer);
    const stats = try digestText(std.testing.allocator, input, &set, .tsv, &tsv_writer);

    try std.testing.expectEqual(digest.Summary{ .records = 1, .residues = 5, .sites = 2, .occurrences = 5 }, stats);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
            "0\tprotein\t0\t3\t0\tAAK\n" ++
            "0\tprotein\t0\t4\t1\tAAKR\n" ++
            "0\tprotein\t3\t4\t0\tR\n" ++
            "0\tprotein\t3\t5\t1\tRR\n" ++
            "0\tprotein\t4\t5\t0\tR\n",
        command.rowsOf(tsv_writer.buffered()),
    );
    try std.testing.expect(std.mem.startsWith(u8, tsv_writer.buffered(), "#{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin-no-proline\",\"specificity\":\"full\",\"missed\":1,\"length\":{\"min\":1,\"max\":5},\"initiator_met\":false,\"ambiguity\":\"skip\",\"mass\":null,\"fixed\":[],\"variable\":[],\"max_variable\":null,\"strict_sites\":false,\"decoys\":null,\"identity\":null}\nrecord\t"));

    var fasta_buffer: [256]u8 = undefined;
    var fasta_writer = std.Io.Writer.fixed(&fasta_buffer);
    try std.testing.expectEqual(stats, try digestText(std.testing.allocator, input, &set, .fasta, &fasta_writer));
    try std.testing.expectEqualStrings(
        ">protein\nAAK\n" ++
            ">protein\nAAKR\n" ++
            ">protein\nR\n" ++
            ">protein\nRR\n" ++
            ">protein\nR\n",
        fasta_writer.buffered(),
    );
}

test "[failure] - [digest]: span output refuses modifications it cannot write, and applies fixed ones" {
    const variable = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const fixed = [_]definition.Declaration{.{ .kind = .fixed, .text = "[Carbamidomethyl]@C" }};
    const terminal = [_]definition.Declaration{.{ .kind = .fixed, .text = "[Carbamidomethyl]@N-term" }};
    const restricted = [_]definition.Declaration{.{ .kind = .fixed, .text = "[+100]@N-term:K" }};
    const heavy = mass.Window{ .min = 350 * mass.PER_DALTON };
    const cases = [_]struct { modifications: []const definition.Declaration, max_variable: ?usize = null, mass: ?mass.Window, format: digest.Format, result: anyerror!usize }{
        .{ .modifications = &variable, .max_variable = 1, .mass = heavy, .format = .tsv, .result = error.ModificationsNeedForms },
        .{ .modifications = &variable, .max_variable = 1, .mass = heavy, .format = .fasta, .result = error.ModificationsNeedForms },
        .{ .modifications = &terminal, .mass = heavy, .format = .tsv, .result = error.ModificationsNeedForms },
        .{ .modifications = &terminal, .mass = heavy, .format = .fasta, .result = error.ModificationsNeedForms },
        .{ .modifications = &restricted, .mass = heavy, .format = .tsv, .result = error.ModificationsNeedForms },
        .{ .modifications = &restricted, .mass = heavy, .format = .fasta, .result = error.ModificationsNeedForms },
        .{ .modifications = &fixed, .mass = null, .format = .tsv, .result = error.FixedModsWithoutMass },
        .{ .modifications = &fixed, .mass = heavy, .format = .tsv, .result = 1 },
        .{ .modifications = &fixed, .mass = heavy, .format = .count, .result = 1 },
    };
    for (cases) |case| {
        var buffer: [1024]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        const set = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .length = .{ .max = 10 },
            .mass = case.mass,
            .modifications = case.modifications,
            .max_variable = case.max_variable,
        }, null);
        const found = digestText(std.testing.allocator, ">protein\nACK\n", &set, case.format, &writer);
        if (case.result) |occurrences| {
            try std.testing.expectEqual(occurrences, (try found).occurrences);
        } else |err| try std.testing.expectError(err, found);
    }
}

test "[edge] - [digest]: without a mass window, residues with no mass are written and never skipped" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    var buffer: [1024]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const stats = try digestText(std.testing.allocator, ">p\nAXKAK\n", &set, .tsv, &writer);
    try std.testing.expectEqual(digest.Summary{ .records = 1, .residues = 5, .sites = 1, .occurrences = 2 }, stats);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
            "0\tp\t0\t3\t0\tAXK\n" ++
            "0\tp\t3\t5\t0\tAK\n",
        command.rowsOf(writer.buffered()),
    );

    var counted: [128]u8 = undefined;
    var counted_writer = std.Io.Writer.fixed(&counted);
    _ = try digestText(std.testing.allocator, ">p\nAXKAK\n", &set, .count, &counted_writer);
    try std.testing.expectEqualStrings("records=1\tresidues=5\tsites=1\toccurrences=2\n", counted_writer.buffered());

    var spans = digest.Spans.init(std.testing.allocator, &set, .all);
    defer spans.deinit();
    try spans.prepare("AXKAK");
    try std.testing.expectEqual(@as(u64, 0), spans.skipped());
}

test "[integration] - [digest]: under reject, a record holding B, J, X, or Z is counted as rejected, and U or O is kept" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .ambiguity = .reject }, null);
    inline for ("BJXZUO") |letter| {
        var buffer: [128]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        const rejected: u64 = @intFromBool(std.mem.indexOfScalar(u8, "BJXZ", letter) != null);
        const stats = try digestText(std.testing.allocator, ">record\nA" ++ [_]u8{letter} ++ "K\n>kept\nAAK\n", &set, .count, &writer);
        try std.testing.expectEqual(digest.Summary{ .records = 2, .residues = 6, .sites = 0, .occurrences = 2 - rejected, .rejected = rejected }, stats);
        var line: [128]u8 = undefined;
        try std.testing.expectEqualStrings(try std.fmt.bufPrint(&line, "records=2\tresidues=6\tsites=0\toccurrences={d}\trejected={d}\n", .{ 2 - rejected, rejected }), writer.buffered());
    }
}

test "[integration] - [digest]: a peptide holding a residue without a mass gives no peptidoform and counts once as skipped" {
    const variable = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &variable, .max_variable = 1 }, null);
    var buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    _ = try digestText(std.testing.allocator, ">p\nAXKMKGBK\n", &set, .count, &writer);
    try std.testing.expectEqualStrings("records=1\tresidues=8\tsites=2\toccurrences=1\tskipped=2\tpeptidoforms=2\tmodifiable=1\tmost_forms=2\n", writer.buffered());
}

test "[edge] - [digest]: a peptidoform whose mass equals a window bound is kept at that bound" {
    const variable = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const residues = mass.Residues.standard();
    const unmodified = mass.WATER + residues.of('M') + residues.of('K');
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .mass = .{ .min = unmodified, .max = unmodified }, .modifications = &variable, .max_variable = 1 }, null);
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const stats = try digestText(std.testing.allocator, ">p\nMK\n", &set, .forms, &writer);
    try std.testing.expectEqual(@as(u64, 1), stats.peptidoforms);
}

test "[integration] - [no-cleavage]: emits records without allocating site scratch" {
    for ([_]digest.Format{ .count, .tsv, .fasta }) |format| {
        var input = std.Io.Reader.fixed(">protein\nAKRP\n");
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        var buffer: [1024]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        const counts = try digest.runReader(std.testing.failing_allocator, &reader, &(try definition.init(.{ .rule = try rules.resolve("no-cleavage") }, null)), format, &writer);
        try std.testing.expectEqual(digest.Summary{ .records = 1, .residues = 4, .occurrences = 1 }, counts);
        const expected = switch (format) {
            .forms => unreachable,
            .count => "records=1\tresidues=4\tsites=0\toccurrences=1\n",
            .tsv => "record\tidentifier\tstart\tend\tmissed\tpeptide\n0\tprotein\t0\t4\t0\tAKRP\n",
            .fasta => ">protein\nAKRP\n",
        };
        try std.testing.expectEqualStrings(expected, command.rowsOf(writer.buffered()));
        try std.testing.expectEqual(format == .tsv, writer.buffered()[0] == '#');
    }
}

test "[property] - [span oracle]: the scalar semi and non-specific spans match independent constructions" {
    var sites: [8]usize = undefined;
    var full: [36]digest.Span = undefined;
    var semi: [36]digest.Span = undefined;
    var none: [36]digest.Span = undefined;
    var constructed: [36]digest.Span = undefined;
    var filtered: [36]digest.Span = undefined;
    for (0..9) |length| {
        const layouts = @as(usize, 1) << @intCast(length -| 1);
        for (0..layouts) |layout| {
            var site_count: usize = 0;
            for (1..@max(length, 1)) |site| {
                if (layout & (@as(usize, 1) << @intCast(site - 1)) != 0) {
                    sites[site_count] = site;
                    site_count += 1;
                }
            }
            const internal_sites = sites[0..site_count];
            for ([_]usize{ 0, 1, 2, std.math.maxInt(usize) }) |missed| {
                const unfiltered = scalarSpans(.full, false, internal_sites, length, missed, 1, std.math.maxInt(usize), &full);
                var constructed_count: usize = 0;
                for (full[0..unfiltered]) |window| {
                    for (window.start..window.end) |cut| {
                        for ([_][2]usize{ .{ window.start, cut + 1 }, .{ cut, window.end } }) |bounds| {
                            if (containsSpan(constructed[0..constructed_count], bounds[0], bounds[1])) continue;
                            constructed[constructed_count] = .{ .start = bounds[0], .end = bounds[1], .missed = 0 };
                            constructed_count += 1;
                        }
                    }
                }
                std.mem.sort(digest.Span, constructed[0..constructed_count], {}, spanLessThan);

                for (1..10) |min_len| {
                    for (min_len..10) |max_len| {
                        var filtered_count: usize = 0;
                        for (constructed[0..constructed_count]) |span| {
                            if (span.end - span.start < min_len or span.end - span.start > max_len) continue;
                            filtered[filtered_count] = span;
                            filtered_count += 1;
                        }
                        const semi_count = scalarSpans(.semi, false, internal_sites, length, missed, min_len, max_len, &semi);
                        try std.testing.expectEqual(filtered_count, semi_count);
                        for (filtered[0..filtered_count], semi[0..semi_count]) |expected, actual| {
                            try std.testing.expectEqual(expected.start, actual.start);
                            try std.testing.expectEqual(expected.end, actual.end);
                        }

                        const none_count = scalarSpans(.none, false, internal_sites, length, missed, min_len, max_len, &none);
                        var closed_form: usize = 0;
                        if (min_len <= length) {
                            for (min_len..@min(max_len, length) + 1) |span_len| closed_form += length - span_len + 1;
                        }
                        try std.testing.expectEqual(closed_form, none_count);

                        const full_count = scalarSpans(.full, false, internal_sites, length, missed, min_len, max_len, &full);
                        for (full[0..full_count]) |span| try std.testing.expect(containsSpan(semi[0..semi_count], span.start, span.end));
                        for (semi[0..semi_count]) |span| try std.testing.expect(containsSpan(none[0..none_count], span.start, span.end));
                    }
                }
            }
        }
    }
}

test "[integration] - [digest]: specificity and initiator rows match the reviewed goldens" {
    const after_k = "{\"schema\":\"zpx.rule.v1\",\"name\":\"custom-after-K\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\",\"restrict\":\"\"}";
    const rest = "\"ambiguity\":\"skip\",\"mass\":null,\"fixed\":[],\"variable\":[],\"max_variable\":null,\"strict_sites\":false,\"decoys\":null,\"identity\":null}\nrecord\t";
    const cases = [_]struct { specificity: digest.Specificity, missed: ?usize, length: definition.Length, initiator_met: bool, golden: []const u8, definition: []const u8 }{
        .{
            .specificity = .semi,
            .missed = 1,
            .length = .{ .min = 2, .max = 5 },
            .initiator_met = false,
            .golden = @embedFile("golden/digest/semi.tsv"),
            .definition = "#{\"schema\":\"zpx.definition.v3\",\"rule\":" ++ after_k ++ ",\"specificity\":\"semi\",\"missed\":1,\"length\":{\"min\":2,\"max\":5},\"initiator_met\":false," ++ rest,
        },
        .{
            .specificity = .none,
            .missed = null,
            .length = .{ .min = 3, .max = 4 },
            .initiator_met = false,
            .golden = @embedFile("golden/digest/none.tsv"),
            .definition = "#{\"schema\":\"zpx.definition.v3\",\"rule\":" ++ after_k ++ ",\"specificity\":\"none\",\"missed\":null,\"length\":{\"min\":3,\"max\":4},\"initiator_met\":false," ++ rest,
        },
        .{
            .specificity = .full,
            .missed = 1,
            .length = .{},
            .initiator_met = true,
            .golden = @embedFile("golden/digest/initiator.tsv"),
            .definition = "#{\"schema\":\"zpx.definition.v3\",\"rule\":" ++ after_k ++ ",\"specificity\":\"full\",\"missed\":1,\"length\":{\"min\":1,\"max\":null},\"initiator_met\":true," ++ rest,
        },
    };
    for (cases) |case| {
        const set = try definition.init(.{
            .rule = try rules.compileCustom("K", "", ""),
            .specificity = case.specificity,
            .missed = case.missed,
            .length = case.length,
            .initiator_met = case.initiator_met,
        }, null);
        var failure: Failure = .{};
        var row_buffer: [4096]u8 = undefined;
        var row_writer = std.Io.Writer.fixed(&row_buffer);
        const rows = try digest.run(std.testing.allocator, std.testing.io, .{ .input = "tests/data/digest.fa", .definition = &set }, &row_writer, &failure);
        try std.testing.expectEqualStrings(case.golden, command.rowsOf(row_writer.buffered()));
        try std.testing.expect(std.mem.startsWith(u8, row_writer.buffered(), case.definition));

        var count_buffer: [128]u8 = undefined;
        var count_writer = std.Io.Writer.fixed(&count_buffer);
        const counts = try digest.run(std.testing.allocator, std.testing.io, .{ .input = "tests/data/digest.fa", .definition = &set, .format = .count }, &count_writer, &failure);
        try std.testing.expectEqual(rows.occurrences, counts.occurrences);
        try std.testing.expectEqual(std.mem.count(u8, case.golden, "\n") - 1, counts.occurrences);
    }
}

test "[unit] - [definition file]: applies every field and the documented defaults" {
    var minimal = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v3","rule":"trypsin"}
    , null);
    defer minimal.deinit();
    try std.testing.expectEqualStrings("trypsin", minimal.rule.canonical_id);
    try std.testing.expectEqual(digest.Specificity.full, minimal.specificity);
    try std.testing.expectEqual(@as(usize, 0), minimal.missed);
    try std.testing.expectEqual(@as(usize, 1), minimal.length.min);
    try std.testing.expectEqual(null, minimal.length.max);
    try std.testing.expect(!minimal.initiator_met);
    try std.testing.expectEqual(definition.Ambiguity.skip, minimal.ambiguity);
    try std.testing.expect(minimal.owned_rule == null);
    try std.testing.expect(minimal.decoys == null and minimal.identity == null);

    var complete = try definition.parse(std.testing.allocator, @embedFile("data/digest-definition.json"), null);
    defer complete.deinit();
    try std.testing.expectEqualStrings("trypsin", complete.rule.canonical_id);
    try std.testing.expectEqual(digest.Specificity.semi, complete.specificity);
    try std.testing.expectEqual(@as(usize, 2), complete.missed);
    try std.testing.expectEqual(@as(usize, 7), complete.length.min);
    try std.testing.expectEqual(@as(usize, 50), complete.length.max);
    try std.testing.expect(complete.initiator_met);

    var inline_rule = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v3","specificity":"none","length":{"min":3,"max":null},
        \\ "rule":{"schema":"zpx.rule.v1","name":"inline-k","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"K"}}
    , null);
    defer inline_rule.deinit();
    try std.testing.expectEqualStrings("inline-k", inline_rule.rule.canonical_id);
    try std.testing.expectEqual(digest.Specificity.none, inline_rule.specificity);
    try std.testing.expectEqual(@as(usize, 3), inline_rule.length.min);
    try std.testing.expectEqual(null, inline_rule.length.max);
    try std.testing.expect(inline_rule.mass == null);

    var rejecting = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v2","rule":"trypsin","ambiguity":"reject"}
    , null);
    defer rejecting.deinit();
    try std.testing.expectEqual(definition.Ambiguity.reject, rejecting.ambiguity);

    var masses = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v3","rule":"trypsin","mass":{"min":500,"max":4999.999999999},"fixed":["[+57.021464]@C","[-0.5]@S,T"]}
    , null);
    defer masses.deinit();
    const window = masses.mass orelse return error.MissingMass;
    try std.testing.expectEqual(@as(mass.Mass, 500_000_000_000), window.min);
    try std.testing.expectEqual(@as(?mass.Mass, 4_999_999_999_999), window.max);
    const standard = mass.Residues.standard();
    const residues = &masses.residue_masses;
    try std.testing.expectEqual(standard.of('C') + 57_021_464_000, residues.of('C'));
    try std.testing.expectEqual(standard.of('S') - 500_000_000, residues.of('S'));
    try std.testing.expectEqual(standard.of('T') - 500_000_000, residues.of('T'));
    try std.testing.expectEqual(standard.of('K'), residues.of('K'));

    var open = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v3","rule":"trypsin","mass":{"max":null}}
    , null);
    defer open.deinit();
    try std.testing.expectEqual(mass.Window{}, open.mass.?);

    var stated = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v3","rule":"trypsin","decoys":{"method":"none","collisions":"flag"},"identity":"exact"}
    , null);
    defer stated.deinit();
    try std.testing.expectEqual(definition.Decoys{ .method = .none, .collisions = .flag }, stated.decoys.?);
    try std.testing.expect(stated.identity.? == .exact);
    var defaulted = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v3","rule":"trypsin","decoys":{},"identity":"il"}
    , null);
    defer defaulted.deinit();
    try std.testing.expectEqual(definition.Decoys{ .method = .@"enzyme-reverse", .collisions = .flag }, defaulted.decoys.?);
    try std.testing.expect(defaulted.identity.? == .il);
    var unstated = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v3","rule":"trypsin","decoys":null,"identity":null}
    , null);
    defer unstated.deinit();
    try std.testing.expect(unstated.decoys == null and unstated.identity == null);
}

test "[failure] - [definition file]: reports the field path of each invalid document" {
    const prefix =
        \\{"schema":"zpx.definition.v3","rule":"trypsin",
    ;
    const mass_message = "expected a non-negative number of daltons with at most nine decimal places";
    const schema_message = "expected zpx.definition.v3 or zpx.definition.v2";
    const cases = [_]struct { document: []const u8, field: ?[]const u8, message: ?[]const u8, cause: ?definition.SyntaxError = null }{
        .{ .document = "[]", .field = "$", .message = "expected an object" },
        .{ .document = "{}", .field = "schema", .message = "required field" },
        .{ .document = "{\"schema\":\"zpx.rule.v1\"}", .field = "schema", .message = schema_message },
        .{ .document = "{\"schema\":3}", .field = "schema", .message = schema_message },
        .{ .document = "{\"schema\":\"zpx.definition.v4\",\"rule\":\"trypsin\"}", .field = "schema", .message = schema_message },
        .{ .document = "{\"schema\":\"zpx.definition.v1\",\"rule\":\"trypsin\"}", .field = "schema", .message = "zpx.definition.v1 is not read; write zpx.definition.v3" },
        .{ .document = "{\"schema\":\"zpx.definition.v3\"}", .field = "rule", .message = "required field" },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":7}", .field = "rule", .message = "expected a profile name or a zpx.rule.v1 object" },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":\"Trypsin\"}", .field = "rule", .message = "expected a supported profile name" },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":{\"schema\":\"zpx.rule.v1\"}}", .field = "rule.name", .message = "required field" },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":[]}", .field = "rule", .message = "expected a profile name or a zpx.rule.v1 object" },
        .{ .document = prefix ++ "\"specificity\":\"partial\"}", .field = "specificity", .message = "expected full, semi, or none" },
        .{ .document = prefix ++ "\"missed\":-1}", .field = "missed", .message = "expected a non-negative integer" },
        .{ .document = prefix ++ "\"missed\":1.5}", .field = "missed", .message = "expected a non-negative integer" },
        .{ .document = prefix ++ "\"specificity\":\"none\",\"missed\":0}", .field = "missed", .message = "does not apply to specificity none" },
        .{ .document = prefix ++ "\"length\":[7,50]}", .field = "length", .message = "expected an object" },
        .{ .document = prefix ++ "\"length\":{\"min\":0}}", .field = "length.min", .message = "expected a positive integer" },
        .{ .document = prefix ++ "\"length\":{\"min\":8,\"max\":7}}", .field = "length.max", .message = "expected null or at least min" },
        .{ .document = prefix ++ "\"length\":{\"low\":7}}", .field = "length.low", .message = "unknown field" },
        .{ .document = prefix ++ "\"initiator_met\":1}", .field = "initiator_met", .message = "expected true or false" },
        .{ .document = prefix ++ "\"mods\":[]}", .field = "mods", .message = "unknown field" },
        .{ .document = prefix ++ "\"missed\":-0}", .field = "missed", .message = "expected a non-negative integer" },
        .{ .document = prefix ++ "\"missed\":1e0}", .field = "missed", .message = "expected a non-negative integer" },
        .{ .document = prefix ++ "\"missed\":9223372036854775808}", .field = "missed", .message = "expected a non-negative integer" },
        .{ .document = prefix ++ "\"mass\":[500,5000]}", .field = "mass", .message = "expected an object" },
        .{ .document = prefix ++ "\"mass\":{\"min\":5e2}}", .field = "mass.min", .message = mass_message },
        .{ .document = prefix ++ "\"mass\":{\"min\":0.0000000001}}", .field = "mass.min", .message = mass_message },
        .{ .document = prefix ++ "\"mass\":{\"min\":-1}}", .field = "mass.min", .message = mass_message },
        .{ .document = prefix ++ "\"mass\":{\"max\":\"5000\"}}", .field = "mass.max", .message = mass_message },
        .{ .document = prefix ++ "\"mass\":{\"min\":500.5,\"max\":500.4}}", .field = "mass.max", .message = "expected null or at least min" },
        .{ .document = prefix ++ "\"mass\":{\"low\":500}}", .field = "mass.low", .message = "unknown field" },
        .{ .document = prefix ++ "\"decoys\":\"none\"}", .field = "decoys", .message = "expected an object or null" },
        .{ .document = prefix ++ "\"decoys\":{\"method\":\"reverse\"}}", .field = "decoys.method", .message = "expected enzyme-reverse, both-ends-reverse, or none" },
        .{ .document = prefix ++ "\"decoys\":{\"method\":1}}", .field = "decoys.method", .message = "expected enzyme-reverse, both-ends-reverse, or none" },
        .{ .document = prefix ++ "\"decoys\":{\"collisions\":\"drop\"}}", .field = "decoys.collisions", .message = "expected flag" },
        .{ .document = prefix ++ "\"decoys\":{\"seed\":1}}", .field = "decoys.seed", .message = "unknown field" },
        .{ .document = prefix ++ "\"ambiguity\":\"keep\"}", .field = "ambiguity", .message = "expected skip or reject" },
        .{ .document = prefix ++ "\"missed\":1,\"missed\":2}", .field = null, .message = null, .cause = error.DuplicateField },
        .{ .document = prefix ++ "\"identity\":\"IL\"}", .field = "identity", .message = "expected exact, il, or null" },
        .{ .document = prefix ++ "\"identity\":true}", .field = "identity", .message = "expected exact, il, or null" },
        .{ .document = "{\"schema\":\"zpx.definition.v2\",\"rule\":\"trypsin\",\"decoys\":{}}", .field = "decoys", .message = "unknown field" },
        .{ .document = "{\"schema\":\"zpx.definition.v2\",\"rule\":\"trypsin\",\"identity\":\"il\"}", .field = "identity", .message = "unknown field" },
        .{ .document = prefix ++ "\"fixed_mods\":{\"C\":57.021464}}", .field = "fixed_mods", .message = "unknown field" },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":\"formic-acid\",\"decoys\":{}}", .field = "decoys.method", .message = "needs a rule whose cleavage residues sit on one side" },
        .{ .document = prefix ++ "\"fixed\":[\"[+1]@I\"],\"identity\":\"il\"}", .field = "identity", .message = "il needs I and L to weigh the same after fixed modifications" },
    };
    for (cases) |case| {
        var detail: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidDefinitionFile, definition.parse(std.testing.allocator, case.document, &detail));
        if (case.field) |field| {
            try std.testing.expectEqualStrings(field, (detail.field orelse return error.MissingField).slice());
            try std.testing.expectEqualStrings(case.message.?, detail.message orelse return error.MissingMessage);
            try oracle.expectFieldPosition(case.document, &detail);
        } else {
            try std.testing.expectEqual(case.cause orelse return error.MissingCause, detail.cause orelse return error.MissingCause);
        }
    }

    var syntax: DocumentDiagnostic = .{};
    try std.testing.expectError(error.InvalidDefinitionFile, definition.parse(std.testing.allocator, "{\n  \"schema\": ,", &syntax));
    try std.testing.expectEqual(@as(u64, 2), syntax.position.?.line);
    try std.testing.expect(syntax.cause != null);
}

test "[failure] - [definition file]: a field error is located at its key or element in a definition or rule file, and a missing or cut key nowhere" {
    const rule =
        \\{"schema":"zpx.rule.v1","name":"located","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const Case = struct { document: []const u8, field: []const u8, at: ?[2]u64 };
    const definitions = [_]Case{
        .{ .document = "{\n  \"schema\": \"zpx.definition.v3\",\n  \"rule\": \"trypsin\",\n  \"missed\": 2,\n  \"lenght\": { \"min\": 7 }\n}", .field = "lenght", .at = .{ 5, 3 } },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"length\":{\"min\":5,\"max\":3}}", .field = "length.max", .at = .{ 1, 66 } },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"\\u006cenght\":1}", .field = "lenght", .at = .{ 1, 48 } },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":\n" ++ rule ++ "\n\"kind\":\"regex\"}}", .field = "rule.kind", .at = .{ 3, 1 } },
        .{ .document = "  []", .field = "$", .at = .{ 1, 3 } },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"variable\":[\"[Oxidation]@M\"]}", .field = "max_variable", .at = null },
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"" ++ "x" ** 129 ++ "\":1}", .field = "x" ** 128, .at = null },
    };
    for (definitions) |case| {
        var diagnostic: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidDefinitionFile, definition.parse(std.testing.allocator, case.document, &diagnostic));
        try std.testing.expectEqualStrings(case.field, diagnostic.field.?.slice());
        const at = diagnostic.position orelse {
            try std.testing.expect(case.at == null);
            continue;
        };
        try std.testing.expectEqual(case.at.?, [2]u64{ at.line, at.column });
    }
    const rule_files = [_]Case{
        .{ .document = rule ++ "\"kind\":\"context\",\"accept\":[{}],\"reject\":[{\"reject\":[]}]}", .field = "reject[0].reject", .at = .{ 1, rule.len + 43 } },
        .{ .document = rule ++ "\"kind\":\"context\",\n\"accept\":[\n  {\"before\":[\"K\", \"k\"]}]}", .field = "accept[0].before[1]", .at = .{ 3, 19 } },
        .{ .document = rule ++ "\"kind\":\"no_cleavage\",\"bad\\nfield\":true}", .field = "[\"bad\\nfield\"]", .at = .{ 1, rule.len + 22 } },
    };
    for (rule_files) |case| {
        var diagnostic: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidRuleFile, rules.compile(std.testing.allocator, case.document, &diagnostic));
        try std.testing.expectEqualStrings(case.field, diagnostic.field.?.slice());
        try std.testing.expectEqual(case.at.?, [2]u64{ diagnostic.position.?.line, diagnostic.position.?.column });
    }
}

test "[failure] - [definition]: the validator refuses a modification past the cap and names it" {
    var texts: [mods.MAX_DECLARATIONS + 1][16]u8 = undefined;
    var declarations: [mods.MAX_DECLARATIONS + 1]definition.Declaration = undefined;
    for (&texts, &declarations, 1..) |*text, *declaration, delta| {
        declaration.* = .{ .kind = .variable, .text = try std.fmt.bufPrint(text, "[+{d}]@M", .{delta}) };
    }
    var fault: definition.Fault = .{};
    try std.testing.expectError(error.TooManyModifications, definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &declarations, .max_variable = 1 }, &fault));
    try std.testing.expectEqualStrings("[+33]@M", fault.declaration.?);
    try std.testing.expectEqualStrings("too many modifications", fault.message);
}

test "[failure] - [definition]: the validator names the field of every refused setting" {
    const trypsin = try rules.resolve("trypsin");
    const oxidation = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const cases = [_]struct { fields: definition.Fields, err: definition.Error, parent: ?[]const u8 = null, key: []const u8, declaration: ?[]const u8 = null }{
        .{ .fields = .{ .rule = trypsin, .length = .{ .min = 0 } }, .err = error.InvalidLength, .parent = "length", .key = "min" },
        .{ .fields = .{ .rule = trypsin, .length = .{ .min = 5, .max = 4 } }, .err = error.InvalidLength, .parent = "length", .key = "max" },
        .{ .fields = .{ .rule = trypsin, .specificity = .none, .missed = 0 }, .err = error.MissedWithNonSpecific, .key = "missed" },
        .{ .fields = .{ .rule = trypsin, .mass = .{ .min = 2, .max = 1 } }, .err = error.InvertedMass, .parent = "mass", .key = "max" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[Oxidation]" }} }, .err = error.InvalidModification, .key = "fixed", .declaration = "[Oxidation]" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .variable, .text = "[NoSuchName]@K" }}, .max_variable = 1 }, .err = error.UnknownModification, .key = "variable", .declaration = "[NoSuchName]@K" },
        .{ .fields = .{ .rule = trypsin, .modifications = &oxidation }, .err = error.VariableWithoutLimit, .key = "max_variable" },
        .{ .fields = .{ .rule = trypsin, .max_variable = 1 }, .err = error.LimitWithoutVariable, .key = "max_variable" },
        .{ .fields = .{ .rule = trypsin, .modifications = &oxidation, .max_variable = 6 }, .err = error.InvalidVariableLimit, .key = "max_variable" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[-60]@G" }} }, .err = error.ResidueWithoutMass, .key = "fixed", .declaration = "[-60]@G" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[Carbamidomethyl]@W" }}, .strict_sites = true }, .err = error.OutsideUnimodSites, .key = "strict_sites", .declaration = "[Carbamidomethyl]@W" },
        .{ .fields = .{ .rule = try rules.resolve("formic-acid"), .decoys = .{} }, .err = error.RuleWithoutCleavageSide, .parent = "decoys", .key = "method" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[+1]@I" }}, .identity = .il }, .err = error.IlMassMismatch, .key = "identity" },
    };
    for (cases) |case| {
        var fault: definition.Fault = .{};
        try std.testing.expectError(case.err, definition.init(case.fields, &fault));
        try std.testing.expectEqualStrings(case.key, fault.key);
        if (case.parent) |parent| try std.testing.expectEqualStrings(parent, fault.parent.?) else try std.testing.expect(fault.parent == null);
        if (case.declaration) |text| try std.testing.expectEqualStrings(text, fault.declaration.?) else try std.testing.expect(fault.declaration == null);
        try std.testing.expect(fault.message.len > 0);
        try std.testing.expectError(case.err, definition.init(case.fields, null));
    }
}

test "[unit] - [definition]: accepts a decoy method of none and an exact identity, and an IL identity gives I and L one mass" {
    const trypsin = try rules.resolve("trypsin");
    _ = try definition.init(.{ .rule = try rules.resolve("formic-acid"), .decoys = .{ .method = .none } }, null);
    _ = try definition.init(.{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[+1]@I" }}, .identity = .exact }, null);
    const stated = try definition.init(.{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[+1]@I,L" }}, .decoys = .{}, .identity = .il }, null);
    try std.testing.expectEqual(stated.residue_masses.of('I'), stated.residue_masses.of('L'));
    try std.testing.expectEqual(mass.Residues.standard().of('I') + mass.PER_DALTON, stated.residue_masses.of('I'));
}

test "[unit] - [definition]: a job's defaults fill only what the definition leaves unstated" {
    const trypsin = try rules.resolve("trypsin");
    var open = try definition.init(.{ .rule = trypsin }, null);
    try std.testing.expect(open.decoys == null and open.identity == null);
    try open.fill(.{}, .il);
    try std.testing.expectEqual(definition.Decoys.Method.@"enzyme-reverse", open.decoys.?.method);
    try std.testing.expectEqual(@as(?@TypeOf(open.identity.?), .il), open.identity);
    var stated = try definition.init(.{ .rule = trypsin, .decoys = .{ .method = .none }, .identity = .exact }, null);
    try stated.fill(.{}, .il);
    try std.testing.expectEqual(definition.Decoys.Method.none, stated.decoys.?.method);
    try std.testing.expectEqual(@as(?@TypeOf(stated.identity.?), .exact), stated.identity);
    var unsided = try definition.init(.{ .rule = try rules.resolve("formic-acid") }, null);
    try std.testing.expectError(error.RuleWithoutCleavageSide, unsided.fill(.{}, .exact));
    try std.testing.expect(unsided.decoys == null and unsided.identity == null);
}

const DECLARATION_POOL = [_]definition.Declaration{
    .{ .kind = .variable, .text = "[Oxidation]@M" },
    .{ .kind = .variable, .text = "[Phospho]@S,T,Y^1" },
    .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
    .{ .kind = .fixed, .text = "[Acetyl]@Protein-N-term" },
    .{ .kind = .variable, .text = "[Oxidation]@M" },
    .{ .kind = .fixed, .text = "[Formyl]@K^1" },
    .{ .kind = .variable, .text = "[NoSuchName]@K" },
    .{ .kind = .fixed, .text = "[Oxidation]" },
    .{ .kind = .fixed, .text = "[-60]@G" },
    .{ .kind = .fixed, .text = "[Carbamidomethyl]@W" },
    .{ .kind = .fixed, .text = "[+1]@C" },
    .{ .kind = .fixed, .text = "[+1]@I" },
};

fn expectSameDefinition(made: *const definition.Definition, other: *const definition.Definition) !void {
    try std.testing.expectEqualStrings(made.rule.canonical_id, other.rule.canonical_id);
    try std.testing.expectEqual(made.specificity, other.specificity);
    try std.testing.expectEqual(made.missed, other.missed);
    try std.testing.expectEqual(made.length, other.length);
    try std.testing.expectEqual(made.initiator_met, other.initiator_met);
    try std.testing.expectEqual(made.ambiguity, other.ambiguity);
    try std.testing.expectEqual(made.mass, other.mass);
    try std.testing.expectEqual(made.residue_masses, other.residue_masses);
    try std.testing.expectEqual(made.modifications.max_variable, other.modifications.max_variable);
    try std.testing.expectEqual(made.modifications.strict_sites, other.modifications.strict_sites);
    var texts: [2][2 * mods.MAX_DECLARATIONS][]const u8 = undefined;
    for ([_]mods.Kind{ .fixed, .variable }) |kind| {
        const mine = made.modifications.declarationTexts(kind, &texts[0]);
        const theirs = other.modifications.declarationTexts(kind, &texts[1]);
        try std.testing.expectEqual(mine.len, theirs.len);
        for (mine, theirs) |a, b| try std.testing.expectEqualStrings(a, b);
    }
}

fn canonicalText(allocator: std.mem.Allocator, set: *const definition.Definition) ![]const u8 {
    var text: std.Io.Writer.Allocating = .init(allocator);
    try definition.write(set, &text.writer);
    return text.written();
}

const Placed = struct { kind: mods.Kind, index: usize };

fn declarationAt(declarations: []const definition.Declaration, wanted: ?[]const u8) ?Placed {
    const text = wanted orelse return null;
    for (declarations, 0..) |declaration, at| {
        if (declaration.text.ptr != text.ptr) continue;
        var index: usize = 0;
        for (declarations[0..at]) |earlier| index += @intFromBool(earlier.kind == declaration.kind);
        return .{ .kind = declaration.kind, .index = index };
    }
    return null;
}

test "[property] - [definition]: the canonical text writes every field, and reads back to an equal definition" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const full = try definition.init(.{
        .rule = try rules.resolve("trypsin"),
        .specificity = .semi,
        .missed = 2,
        .length = .{ .min = 7, .max = 50 },
        .initiator_met = true,
        .ambiguity = .reject,
        .mass = .{ .min = 500 * mass.PER_DALTON, .max = 4_999_999_999_999 },
        .modifications = &.{
            .{ .kind = .variable, .text = "[Oxidation]@M" },
            .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
            .{ .kind = .variable, .text = "[Phospho]@S,T,Y^1" },
        },
        .max_variable = 3,
        .strict_sites = true,
        .decoys = .{ .method = .none },
        .identity = .exact,
    }, null);
    try std.testing.expectEqualStrings(
        "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"specificity\":\"semi\",\"missed\":2,\"length\":{\"min\":7,\"max\":50},\"initiator_met\":true,\"ambiguity\":\"reject\"," ++
            "\"mass\":{\"min\":500.000000000,\"max\":4999.999999999},\"fixed\":[\"[Carbamidomethyl]@C\"],\"variable\":[\"[Oxidation]@M\",\"[Phospho]@S,T,Y^1\"],\"max_variable\":3,\"strict_sites\":true," ++
            "\"decoys\":{\"method\":\"none\",\"collisions\":\"flag\"},\"identity\":\"exact\"}",
        try canonicalText(allocator, &full),
    );
    const open = try definition.init(.{ .rule = try rules.resolve("trypsin"), .mass = .{ .min = 350 * mass.PER_DALTON } }, null);
    try std.testing.expect(std.mem.indexOf(u8, try canonicalText(allocator, &open), "\"mass\":{\"min\":350.000000000,\"max\":null},") != null);

    const pair = [_]definition.Declaration{ .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" }, .{ .kind = .fixed, .text = "[Acetyl]@Protein-N-term" } };
    const reversed = [_]definition.Declaration{ pair[1], pair[0] };
    const ordered = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &pair }, null);
    const flipped = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &reversed }, null);
    const ordered_text = try canonicalText(allocator, &ordered);
    const flipped_text = try canonicalText(allocator, &flipped);
    try std.testing.expect(std.mem.indexOf(u8, ordered_text, "\"fixed\":[\"[Carbamidomethyl]@C\",\"[Acetyl]@Protein-N-term\"]") != null);
    try std.testing.expect(std.mem.indexOf(u8, flipped_text, "\"fixed\":[\"[Acetyl]@Protein-N-term\",\"[Carbamidomethyl]@C\"]") != null);
    try std.testing.expect(!std.mem.eql(u8, ordered_text, flipped_text));

    const context = try definition.parse(allocator,
        \\{"schema":"zpx.definition.v3","missed":1,
        \\ "rule":{"schema":"zpx.rule.v1","name":"k-not-p","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
        \\         "accept":[{"before":["K"],"reject":[{"after":["P"]}]}],"reject":[{"before":["K","D"],"anchor":"start"}]}}
    , null);
    const flagged = try definition.init(.{ .rule = try rules.compileCustom("", "D", "P"), .missed = 1 }, null);
    for ([_]*const definition.Definition{ &context, &flagged }, [_][]const u8{ "k-not-p", "custom-before-D-restrict-P" }) |set, name| {
        const text = try canonicalText(allocator, set);
        const again = try definition.parse(allocator, text, null);
        try std.testing.expectEqualStrings(name, again.rule.canonical_id);
        try std.testing.expectEqualDeep(set.rule.rule, again.rule.rule);
        try std.testing.expectEqualStrings(text, try canonicalText(allocator, &again));
    }

    var line: std.Io.Writer.Allocating = .init(allocator);
    try definition.writeLine(&open, &line.writer);
    try std.testing.expect(line.written()[0] == '#' and line.written()[line.written().len - 1] == '\n');
    try std.testing.expectEqualStrings(try canonicalText(allocator, &open), line.written()[1 .. line.written().len - 1]);
}

test "[property] - [definition]: options, a file, and fields give the same definition or the same refusal, but for the longest peptide that only the options need" {
    var prng = std.Random.DefaultPrng.init(0xdef1);
    const random = prng.random();
    var refused: usize = 0;
    var unbounded: usize = 0;
    var accepted: usize = 0;
    for (0..1500) |_| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();

        const rarely = struct {
            fn draw(r: std.Random) bool {
                return r.uintLessThan(u8, 10) == 0;
            }
        }.draw;
        var declarations: std.ArrayList(definition.Declaration) = .empty;
        var has_variable = false;
        for (DECLARATION_POOL[0..4]) |declaration| {
            if (random.uintLessThan(u8, 3) != 0) continue;
            try declarations.append(allocator, declaration);
            has_variable = has_variable or declaration.kind == .variable;
        }
        if (rarely(random)) {
            const refused_one = DECLARATION_POOL[4 + random.uintLessThan(usize, DECLARATION_POOL.len - 4)];
            try declarations.append(allocator, refused_one);
            has_variable = has_variable or refused_one.kind == .variable;
        }
        const specificity = random.enumValue(digest.Specificity);
        const min_len: usize = if (rarely(random)) 0 else 1 + random.uintLessThan(usize, 3);
        const rule_name = if (rarely(random)) "formic-acid" else "trypsin";
        var fields = definition.Fields{
            .rule = try rules.resolve(rule_name),
            .specificity = specificity,
            .missed = if ((specificity == .none) == rarely(random)) random.uintLessThan(usize, 4) else null,
            .length = .{ .min = min_len, .max = if (random.boolean()) null else if (rarely(random)) 1 else @max(min_len, 1) + random.uintLessThan(usize, 5) },
            .initiator_met = random.boolean(),
            .ambiguity = random.enumValue(definition.Ambiguity),
            .modifications = declarations.items,
            .max_variable = if (has_variable != rarely(random)) random.uintLessThan(usize, if (rarely(random)) 7 else 6) else null,
            .strict_sites = random.uintLessThan(u8, 4) == 0,
        };
        if (random.boolean()) {
            const low = random.uintLessThan(u64, 4) * 500 * mass.PER_DALTON;
            fields.mass = .{ .min = low, .max = if (random.boolean()) null else if (rarely(random)) 250 * mass.PER_DALTON else low + random.uintLessThan(u64, 4) * 500 * mass.PER_DALTON };
        }

        var args: std.ArrayList([]const u8) = .empty;
        var json: std.Io.Writer.Allocating = .init(allocator);
        const file = &json.writer;
        try args.appendSlice(allocator, &.{ "--digest", rule_name, "--specificity", @tagName(fields.specificity), "--ambiguity", @tagName(fields.ambiguity) });
        try file.print("{{\"schema\":\"zpx.definition.v3\",\"rule\":\"{s}\",\"specificity\":\"{s}\",\"ambiguity\":\"{s}\",\"initiator_met\":{}", .{ rule_name, @tagName(fields.specificity), @tagName(fields.ambiguity), fields.initiator_met });
        if (fields.initiator_met) try args.append(allocator, "--initiator-met");
        if (fields.missed) |missed| {
            try args.appendSlice(allocator, &.{ "--missed", try std.fmt.allocPrint(allocator, "{d}", .{missed}) });
            try file.print(",\"missed\":{d}", .{missed});
        }
        const max = fields.length.max;
        try args.appendSlice(allocator, &.{ "--length", if (max) |m| try std.fmt.allocPrint(allocator, "{d}:{d}", .{ fields.length.min, m }) else try std.fmt.allocPrint(allocator, "{d}:", .{fields.length.min}) });
        try file.print(",\"length\":{{\"min\":{d}", .{fields.length.min});
        if (max) |m| try file.print(",\"max\":{d}", .{m});
        try file.writeAll("}");
        if (fields.mass) |window| {
            const open = window.max == null;
            try args.appendSlice(allocator, &.{ "--mass", if (open) try std.fmt.allocPrint(allocator, "{d}:", .{window.min / mass.PER_DALTON}) else try std.fmt.allocPrint(allocator, "{d}:{d}", .{ window.min / mass.PER_DALTON, window.max.? / mass.PER_DALTON }) });
            try file.print(",\"mass\":{{\"min\":{d}", .{window.min / mass.PER_DALTON});
            if (!open) try file.print(",\"max\":{d}", .{window.max.? / mass.PER_DALTON});
            try file.writeAll("}");
        }
        var ordered: std.ArrayList(definition.Declaration) = .empty;
        for ([_]mods.Kind{ .fixed, .variable }) |kind| {
            try file.print(",\"{s}\":[", .{@tagName(kind)});
            var listed: usize = 0;
            for (declarations.items) |declaration| {
                if (declaration.kind != kind) continue;
                try ordered.append(allocator, .{ .kind = declaration.kind, .text = try allocator.dupe(u8, declaration.text) });
                try args.appendSlice(allocator, &.{ if (kind == .fixed) "--fixed" else "--variable", declaration.text });
                try file.print("{s}\"{s}\"", .{ if (listed > 0) "," else "", declaration.text });
                listed += 1;
            }
            try file.writeAll("]");
        }
        fields.modifications = ordered.items;
        if (fields.max_variable) |limit| {
            try args.appendSlice(allocator, &.{ "--max-variable", try std.fmt.allocPrint(allocator, "{d}", .{limit}) });
            try file.print(",\"max_variable\":{d}", .{limit});
        }
        if (fields.strict_sites) try args.append(allocator, "--strict-sites");
        try file.print(",\"strict_sites\":{}", .{fields.strict_sites});
        const without_these = definition.init(fields, null);
        switch (random.uintLessThan(u8, 4)) {
            0 => {},
            1 => try file.writeAll(",\"decoys\":null"),
            else => {
                fields.decoys = .{ .method = random.enumValue(definition.Decoys.Method) };
                try file.print(",\"decoys\":{{\"method\":\"{s}\",\"collisions\":\"flag\"}}", .{@tagName(fields.decoys.?.method)});
            },
        }
        switch (random.uintLessThan(u8, 4)) {
            0 => {},
            1 => try file.writeAll(",\"identity\":null"),
            else => {
                fields.identity = random.enumValue(@TypeOf(fields.identity.?));
                try file.print(",\"identity\":\"{s}\"", .{@tagName(fields.identity.?)});
            },
        }
        try file.writeAll("}");

        var fault: definition.Fault = .{};
        const expected = definition.init(fields, &fault);
        errdefer std.debug.print("definition: {s}\n", .{json.written()});

        var cursor = cli.Args.init(args.items);
        var options = cli.SetOptions{};
        var failure: Failure = .{};
        try cli.parse(.{ .options = &cli.SetOptions.OPTIONS }, allocator, &cursor, &options, &failure);
        var from_options: ?definition.Definition = null;
        const request = options.finish(allocator, std.testing.io, &cli.SetOptions.OPTIONS, &cursor, &from_options, &failure);

        var diagnostic: DocumentDiagnostic = .{};
        const from_file = definition.parse(allocator, json.written(), &diagnostic);

        if (without_these) |made| if (made.specificity == .none and made.length.max == null) {
            try std.testing.expectError(error.NonSpecificWithoutMaximum, request);
            unbounded += 1;
        } else {
            const optioned = (try request).definition;
            try expectSameDefinition(&made, optioned);
            try std.testing.expect(optioned.decoys == null and optioned.identity == null);
            try std.testing.expectEqualStrings(try canonicalText(allocator, &made), try canonicalText(allocator, optioned));
        } else |err| try std.testing.expectError(err, request);
        if (expected) |made| {
            accepted += 1;
            const parsed = try from_file;
            try expectSameDefinition(&made, &parsed);
            try std.testing.expectEqual(made.decoys, parsed.decoys);
            try std.testing.expectEqual(made.identity, parsed.identity);
            const text = try canonicalText(allocator, &made);
            try std.testing.expectEqualStrings(text, try canonicalText(allocator, &parsed));
            const again = try definition.parse(allocator, text, null);
            try expectSameDefinition(&made, &again);
            try std.testing.expectEqual(made.decoys, again.decoys);
            try std.testing.expectEqual(made.identity, again.identity);
            try std.testing.expectEqualStrings(text, try canonicalText(allocator, &again));
            try std.testing.expect(std.mem.indexOfScalar(u8, text, '\n') == null);
        } else |err| {
            refused += 1;
            try std.testing.expectError(error.InvalidDefinitionFile, from_file);
            if (without_these) |_| {} else |shared| try std.testing.expectEqual(shared, err);
            var path_buffer: [64]u8 = undefined;
            const path = if (declarationAt(fields.modifications, fault.declaration)) |at|
                try std.fmt.bufPrint(&path_buffer, "{t}[{d}]", .{ at.kind, at.index })
            else if (fault.parent) |parent|
                try std.fmt.bufPrint(&path_buffer, "{s}.{s}", .{ parent, fault.key })
            else
                fault.key;
            try std.testing.expectEqualStrings(path, diagnostic.field.?.slice());
            try std.testing.expectEqualStrings(fault.message, diagnostic.message.?);
            try oracle.expectFieldPosition(json.written(), &diagnostic);
        }
    }
    std.testing.expect(refused > 100 and accepted > 100) catch |err| {
        std.debug.print("refused {d}, accepted {d}\n", .{ refused, accepted });
        return err;
    };
    try std.testing.expect(unbounded > 10);
}

test "[integration] - [digest]: a definition file reproduces the rows of the equivalent options" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const document =
        \\{"schema":"zpx.definition.v3","specificity":"semi","missed":1,"length":{"min":2,"max":5},
        \\ "rule":{"schema":"zpx.rule.v1","name":"after-k","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"K"}}
    ;
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "semi.json", .data = document });
    const definition_path = try directory.dir.realPathFileAlloc(std.testing.io, "semi.json", std.testing.allocator);
    defer std.testing.allocator.free(definition_path);

    var args = cli.Args.init(&.{ "tests/data/digest.fa", "--definition", definition_path });
    var command_buffer: [4096]u8 = undefined;
    var command_writer = std.Io.Writer.fixed(&command_buffer);
    var failure: Failure = .{};
    _ = try digest_command.run(std.testing.allocator, std.testing.io, &args, &command_writer, &failure);
    try std.testing.expectEqualStrings(@embedFile("golden/digest/semi.tsv"), command.rowsOf(command_writer.buffered()));
    try std.testing.expect(std.mem.startsWith(u8, command_writer.buffered(), "#{\"schema\":\"zpx.definition.v3\",\"rule\":{\"schema\":\"zpx.rule.v1\",\"name\":\"after-k\",\"kind\":\"pockets\","));

    var set = try definition.parse(std.testing.allocator, document, null);
    defer set.deinit();
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    failure = .{};
    _ = try digest.run(std.testing.allocator, std.testing.io, .{ .input = "tests/data/digest.fa", .definition = &set }, &writer, &failure);
    try std.testing.expectEqualStrings(command_writer.buffered(), writer.buffered());
}

test "[integration] - [digest]: preserves duplicate records and normalizes sequence lines" {
    var output_buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const set = try definition.init(.{ .rule = try rules.resolve("lys-c") }, null);
    const stats = try digestText(std.testing.allocator, VALID_FIXTURE, &set, .tsv, &writer);

    try std.testing.expectEqual(digest.Summary{ .records = 4, .residues = 19, .sites = 4, .occurrences = 7 }, stats);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
            "0\talpha\t0\t2\t0\tMK\n" ++
            "0\talpha\t2\t4\t0\tWK\n" ++
            "0\talpha\t4\t9\t0\tRPAAK\n" ++
            "2\tlowercase\t0\t3\t0\tAAK\n" ++
            "2\tlowercase\t3\t5\t0\tRP\n" ++
            "3\tlowercase\t0\t3\t0\tAAK\n" ++
            "3\tlowercase\t3\t5\t0\tRP\n",
        command.rowsOf(writer.buffered()),
    );
}

test "[integration] - [digest]: propagates failures in the definition line, header, rows, and count output" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline") }, null);
    var line_buffer: [512]u8 = undefined;
    var line_writer = std.Io.Writer.fixed(&line_buffer);
    try definition.writeLine(&set, &line_writer);
    const line = line_writer.buffered();
    const cases = [_]struct { format: digest.Format, capacity: usize }{
        .{ .format = .tsv, .capacity = 32 },
        .{ .format = .tsv, .capacity = line.len + 32 },
        .{ .format = .tsv, .capacity = line.len + 80 },
        .{ .format = .fasta, .capacity = 16 },
        .{ .format = .count, .capacity = 8 },
    };
    for (cases) |case| {
        var output_buffer: [1024]u8 = undefined;
        var writer = std.Io.Writer.fixed(output_buffer[0..case.capacity]);
        try std.testing.expectError(error.WriteFailed, digestText(std.testing.allocator, ">protein\nAAKRR\n", &set, case.format, &writer));
        var expected_buffer: [1024]u8 = undefined;
        const expected = switch (case.format) {
            .forms => unreachable,
            .count => "records=1\tresidues=5\tsites=2\toccurrences=3\n",
            .fasta => ">protein\nAAK\n>protein\nR\n>protein\nR\n",
            .tsv => try std.fmt.bufPrint(&expected_buffer, "{s}record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
                "0\tprotein\t0\t3\t0\tAAK\n" ++
                "0\tprotein\t3\t4\t0\tR\n" ++
                "0\tprotein\t4\t5\t0\tR\n", .{line}),
        };
        try std.testing.expect(writer.buffered().len <= case.capacity);
        try std.testing.expect(std.mem.startsWith(u8, expected, writer.buffered()));
    }
}

fn runDigestWithAllocator(allocator: std.mem.Allocator, format: digest.Format) !void {
    var output_buffer: [32768]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline"), .missed = 1, .length = .{ .min = 1, .max = 8 } }, null);
    _ = try digestText(allocator, ">protein description\nAAKRR\n>second\n" ++ "KR" ** 128 ++ "\n", &set, format, &writer);
}

test "[integration] - [digest]: releases reader and growing scratch on allocation failure" {
    for ([_]digest.Format{ .count, .tsv, .fasta }) |format| {
        try std.testing.checkAllAllocationFailures(
            std.testing.allocator,
            runDigestWithAllocator,
            .{format},
        );
    }
}

test "[integration] - [digest job]: peptidoforms leave out a span past 65,534 residues and refuse a longer --length maximum, while plain spans keep it" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const protein = try allocator.alloc(u8, 70_000);
    defer allocator.free(protein);
    @memset(protein, 'A');
    protein[66_000] = 'M';
    const exact = try allocator.alloc(u8, mods.MAX_PEPTIDE_LEN);
    defer allocator.free(exact);
    @memset(exact, 'A');
    exact[mods.MAX_PEPTIDE_LEN / 2] = 'M';
    const text = try std.mem.concat(allocator, u8, &.{ ">short\nMK\n>long\n", protein, "\n>exact\n", exact, "\n" });
    defer allocator.free(text);
    try directory.dir.writeFile(io, .{ .sub_path = "long.fa", .data = text });
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    const path = try std.fs.path.join(allocator, &.{ parent, "long.fa" });
    defer allocator.free(path);
    const variable = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const modified = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &variable, .max_variable = 1 }, null);
    var counted: [128]u8 = undefined;
    var counted_writer = std.Io.Writer.fixed(&counted);
    var failure: Failure = .{};
    _ = try digest.run(allocator, io, .{ .input = path, .definition = &modified, .format = .count }, &counted_writer, &failure);
    try std.testing.expectEqualStrings("records=3\tresidues=135536\tsites=0\toccurrences=2\tskipped=0\tpeptidoforms=4\tmodifiable=2\tmost_forms=2\n", counted_writer.buffered());
    const bounded = try definition.init(.{ .rule = try rules.resolve("trypsin"), .length = .{ .min = 1, .max = mods.MAX_PEPTIDE_LEN + 1 }, .modifications = &variable, .max_variable = 1 }, null);
    for ([_]digest.Format{ .forms, .count }) |format| {
        var discard: std.Io.Writer.Discarding = .init(&.{});
        try std.testing.expectError(error.LengthAboveLimit, digest.run(allocator, io, .{ .input = path, .definition = &bounded, .format = format }, &discard.writer, &failure));
    }
    const at_limit = try definition.init(.{ .rule = try rules.resolve("trypsin"), .length = .{ .min = 1, .max = mods.MAX_PEPTIDE_LEN }, .modifications = &variable, .max_variable = 1 }, null);
    var at_limit_counted: [128]u8 = undefined;
    var at_limit_writer = std.Io.Writer.fixed(&at_limit_counted);
    _ = try digest.run(allocator, io, .{ .input = path, .definition = &at_limit, .format = .count }, &at_limit_writer, &failure);
    try std.testing.expectEqualStrings("records=3\tresidues=135536\tsites=0\toccurrences=2\tskipped=0\tpeptidoforms=4\tmodifiable=2\tmost_forms=2\n", at_limit_writer.buffered());
    const plain = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    var buffer: [128]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    _ = try digest.run(allocator, io, .{ .input = path, .definition = &plain, .format = .count }, &writer, &failure);
    try std.testing.expectEqualStrings("records=3\tresidues=135536\tsites=0\toccurrences=3\n", writer.buffered());
}

test "[integration] - [digest job]: the input call writes the rows and counts that the reader call writes" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const plain = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1 }, null);
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    const counts = try digest.run(allocator, io, .{ .input = "tests/data/digest.fa", .definition = &plain }, &writer, &failure);
    var expected_buffer: [4096]u8 = undefined;
    var expected = std.Io.Writer.fixed(&expected_buffer);
    try std.testing.expectEqual(try digestText(allocator, VALID_FIXTURE, &plain, .tsv, &expected), counts);
    try std.testing.expectEqualStrings(expected.buffered(), writer.buffered());
}

test "[failure] - [digest job]: a missing input fails as InputOpenFailed, and a definition that needs forms is refused before it is opened" {
    const io = std.testing.io;
    const plain = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1 }, null);
    const variable = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const forms_only = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &variable, .max_variable = 1 }, null);
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    try std.testing.expectError(error.InputOpenFailed, digest.run(std.testing.allocator, io, .{ .input = "tests/data/no-such-input.fa", .definition = &plain }, &writer, &failure));
    try std.testing.expectEqualStrings("tests/data/no-such-input.fa", failure.path.?);
    try std.testing.expect(failure.cause != null);
    try std.testing.expectError(error.ModificationsNeedForms, digest.run(std.testing.allocator, io, .{ .input = "tests/data/no-such-input.fa", .definition = &forms_only }, &writer, &failure));
}

test "[failure] - [digest job]: a protein whose mass sum overflows names its record only under a mass window" {
    const heavy = [_]definition.Declaration{.{ .kind = .fixed, .text = "[+500000000]@W" }};
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &heavy, .mass = .{ .min = mass.PER_DALTON } }, null);
    var buffer: [512]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    try std.testing.expectError(error.ProteinTooHeavy, digest.run(std.testing.allocator, std.testing.io, .{ .input = "tests/data/mass-overflow.fa", .definition = &set }, &writer, &failure));
    try std.testing.expectEqualStrings("tests/data/mass-overflow.fa", failure.path.?);
    try std.testing.expectEqual(@as(?u64, 1), failure.record);

    const unweighed = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &heavy }, null);
    var counted: [128]u8 = undefined;
    var counted_writer = std.Io.Writer.fixed(&counted);
    _ = try digest.run(std.testing.allocator, std.testing.io, .{ .input = "tests/data/mass-overflow.fa", .definition = &unweighed, .format = .count }, &counted_writer, &failure);
    try std.testing.expectEqualStrings("records=2\tresidues=48\tsites=0\toccurrences=2\n", counted_writer.buffered());
}

test "[integration] - [digest]: propagates a read failure after a complete record" {
    for ([_]digest.Format{ .count, .tsv, .fasta }) |format| {
        var reader_buffer = ">first\nAK\n>second\nRR".*;
        var reader = std.Io.Reader.failing;
        reader.buffer = &reader_buffer;
        reader.end = reader_buffer.len;
        var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
        defer fasta_reader.deinit();

        var output_buffer: [1024]u8 = undefined;
        var writer = std.Io.Writer.fixed(&output_buffer);
        try std.testing.expectError(error.ReadFailed, digest.runReader(std.testing.allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline") }, null)), format, &writer));
        const expected = switch (format) {
            .forms => unreachable,
            .count => "",
            .fasta => ">first\nAK\n",
            .tsv => "record\tidentifier\tstart\tend\tmissed\tpeptide\n0\tfirst\t0\t2\t0\tAK\n",
        };
        try std.testing.expectEqualStrings(expected, command.rowsOf(writer.buffered()));
        try std.testing.expectEqual(fasta.Location{ .line = 4, .column = 3, .byte = null }, fasta_reader.failedAt().?);
    }
}

test "[integration] - [digest]: a malformed later record fails the run and writes no count line" {
    const cases = [_]struct { tail: []const u8, err: anyerror, valid_header: bool = false }{
        .{ .tail = ">\r\nKKKK\r\n", .err = error.EmptyIdentifier },
        .{ .tail = "> \t\r\nKKKK", .err = error.EmptyIdentifier },
        .{ .tail = ">bad\x00id\nAK\n", .err = error.InvalidIdentifierByte },
        .{ .tail = ">bad\x7fid\nAK\n", .err = error.InvalidIdentifierByte },
        .{ .tail = ">bad\nAC1\n", .err = error.InvalidSequenceByte, .valid_header = true },
        .{ .tail = ">bad\nAC D\n", .err = error.InvalidSequenceByte, .valid_header = true },
        .{ .tail = ">bad\nAC1\n", .err = error.InvalidSequenceByte, .valid_header = true },
    };
    for (cases) |case| {
        for ([_][]const u8{ "", ">empty\n" }) |separator| {
            for ([_]digest.Format{ .count, .tsv, .fasta }) |format| {
                var input: [128]u8 = undefined;
                const bytes = try std.fmt.bufPrint(&input, ">first\nAK\n{s}{s}", .{ separator, case.tail });

                var output_buffer: [1024]u8 = undefined;
                var writer = std.Io.Writer.fixed(&output_buffer);
                try std.testing.expectError(case.err, digestText(std.testing.allocator, bytes, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline") }, null)), format, &writer));
                const expected = if (separator.len == 0 and !case.valid_header) "" else switch (format) {
                    .forms => unreachable,
                    .count => "",
                    .fasta => ">first\nAK\n",
                    .tsv => "record\tidentifier\tstart\tend\tmissed\tpeptide\n0\tfirst\t0\t2\t0\tAK\n",
                };
                try std.testing.expectEqualStrings(expected, command.rowsOf(writer.buffered()));
            }
        }
    }
}

test "[integration] - [digest]: empty or filtered records emit no TSV header" {
    const cases = [_]struct { input: []const u8, records: usize, residues: usize }{
        .{ .input = "", .records = 0, .residues = 0 },
        .{ .input = " \t\r\n>empty\n", .records = 1, .residues = 0 },
        .{ .input = ">one\nak\r\n>empty", .records = 2, .residues = 2 },
    };
    for (cases) |case| {
        for ([_]digest.Format{ .count, .tsv, .fasta }) |format| {
            var output_buffer: [1024]u8 = undefined;
            var writer = std.Io.Writer.fixed(&output_buffer);
            const counts = try digestText(std.testing.allocator, case.input, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline"), .length = .{ .min = 3 } }, null)), format, &writer);
            try std.testing.expectEqual(digest.Summary{ .records = case.records, .residues = case.residues }, counts);
            var expected_buffer: [128]u8 = undefined;
            const expected = switch (format) {
                .forms => unreachable,
                .count => try std.fmt.bufPrint(
                    &expected_buffer,
                    "records={d}\tresidues={d}\tsites=0\toccurrences=0\n",
                    .{ case.records, case.residues },
                ),
                .fasta, .tsv => "",
            };
            try std.testing.expectEqualStrings(expected, writer.buffered());
        }
    }
}

test "[integration] - [digest]: the missed-cleavage limit sets how many peptides an unspecific rule counts" {
    const cases = [_]struct { missed: usize, peptides: usize }{
        .{ .missed = 0, .peptides = 0 },
        .{ .missed = 1, .peptides = 3 },
        .{ .missed = 2, .peptides = 5 },
        .{ .missed = std.math.maxInt(usize), .peptides = 5 },
    };
    for (cases) |case| {
        var buffer: [128]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        const counts = try digestText(std.testing.allocator, ">protein\nACDE\n", &(try definition.init(.{ .rule = try rules.resolve("unspecific-cleavage"), .missed = case.missed, .length = .{ .min = 2, .max = 3 } }, null)), .count, &writer);
        try std.testing.expectEqual(digest.Summary{
            .records = 1,
            .residues = 4,
            .sites = 3,
            .occurrences = case.peptides,
        }, counts);
    }
}

test "[property] - [spans]: prepare, sites, count, and cursor match the reference for every short sequence" {
    const profile = try rules.compileCustom("K", "", "");
    var sequence: [6]u8 = undefined;
    var expected_sites: [6]usize = undefined;
    var expected: [64]digest.Span = undefined;
    for ([_]digest.Specificity{ .full, .semi, .none }) |specificity| {
        for ([_]bool{ false, true }) |initiator_met| {
            for ([_]usize{ 0, 1, 2, std.math.maxInt(usize) }) |missed| {
                if (specificity == .none and missed != 0) continue;
                for ([_]struct { usize, ?usize }{ .{ 1, null }, .{ 1, 1 }, .{ 2, 3 }, .{ 3, 6 }, .{ 2, null }, .{ 4, 4 }, .{ 6, null } }) |window| {
                    const set = try definition.init(.{
                        .rule = profile,
                        .specificity = specificity,
                        .missed = if (specificity == .none) null else missed,
                        .length = .{ .min = window[0], .max = window[1] },
                        .initiator_met = initiator_met,
                    }, null);
                    var spans = digest.Spans.init(std.testing.allocator, &set, .all);
                    defer spans.deinit();
                    for (0..7) |length| {
                        var code: usize = 0;
                        while (code < std.math.pow(usize, 3, length)) : (code += 1) {
                            var rest = code;
                            for (sequence[0..length]) |*residue| {
                                residue.* = "AKM"[rest % 3];
                                rest /= 3;
                            }
                            const site_count = collectSites(sequence[0..length], &expected_sites);
                            try spans.prepare(sequence[0..length]);
                            try std.testing.expectEqualSlices(usize, expected_sites[0..site_count], spans.sites());
                            const initiator = initiator_met and length >= 2 and sequence[0] == 'M';
                            const count = scalarSpans(specificity, initiator, expected_sites[0..site_count], length, missed, window[0], window[1] orelse std.math.maxInt(usize), &expected);
                            try std.testing.expectEqual(count, spans.count());
                            var cursor = spans.cursor();
                            for (expected[0..count]) |span| {
                                try std.testing.expectEqual(span, cursor.next() orelse return error.MissingSpan);
                            }
                            try expectEnd(&cursor);
                        }
                    }
                }
            }
        }
    }
}

test "[unit] - [span API]: preparing a new protein replaces the sites and spans of the last" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1 }, null);
    var spans = digest.Spans.init(std.testing.allocator, &set, .all);
    defer spans.deinit();
    try spans.prepare("AAKAAKAAR");
    try std.testing.expectEqualSlices(usize, &.{ 3, 6 }, spans.sites());
    try spans.prepare("");
    try std.testing.expectEqual(@as(usize, 0), spans.count());
    var empty = spans.cursor();
    try expectEnd(&empty);
    try spans.prepare("PEPK");
    try std.testing.expectEqual(@as(usize, 0), spans.sites().len);
    try std.testing.expectEqual(@as(usize, 1), spans.count());
}

test "[failure] - [spans]: a protein over 2^32 - 1 residues is refused before it is read" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    var spans = digest.Spans.init(std.testing.allocator, &set, .all);
    defer spans.deinit();
    const residue = [_]u8{'A'};
    try std.testing.expectError(error.RecordTooLarge, spans.prepare(@as([*]const u8, &residue)[0 .. std.math.maxInt(u32) + 1]));
}

test "[edge] - [spans]: a protein whose residues and water weigh 2^64 - 1 nanodaltons passes, and one nanodalton more is refused" {
    const allocator = std.testing.allocator;
    var plain = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    defer plain.deinit();
    const count = 100;
    const largest = std.math.maxInt(mass.Mass) - mass.WATER;
    const rest = largest - plain.residue_masses.of('C');
    const per_a = rest / count;
    const remainder = rest % count;
    var sequence: [count + 1]u8 = @splat('A');
    sequence[count] = 'C';
    for ([_]u64{ 0, 1 }) |extra| {
        const a_delta = per_a - plain.residue_masses.of('A');
        const c_delta = remainder + extra;
        var declared_a: [48]u8 = undefined;
        var declared_c: [48]u8 = undefined;
        const a_text = try std.fmt.bufPrint(&declared_a, "[+{d}.{d:0>9}]@A", .{ a_delta / mass.PER_DALTON, a_delta % mass.PER_DALTON });
        const c_text = try std.fmt.bufPrint(&declared_c, "[+{d}.{d:0>9}]@C", .{ c_delta / mass.PER_DALTON, c_delta % mass.PER_DALTON });
        var set = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .mass = .{},
            .modifications = &.{ .{ .kind = .fixed, .text = a_text }, .{ .kind = .fixed, .text = c_text } },
        }, null);
        defer set.deinit();
        var spans = digest.Spans.init(allocator, &set, .all);
        defer spans.deinit();
        if (extra == 0) try spans.prepare(&sequence) else try std.testing.expectError(error.ProteinTooHeavy, spans.prepare(&sequence));
    }
}

test "[property] - [mass window]: spans and counts match the reference filtered by summed masses" {
    const profile = try rules.compileCustom("K", "", "");
    var prng = std.Random.DefaultPrng.init(0x3a55);
    const random = prng.random();
    var plan = mods.Plan{};
    try plan.add(.fixed, "[+57.021464]@C");
    const fixed = try plan.residueMasses();
    var sequence: [14]u8 = undefined;
    var sites: [14]usize = undefined;
    var reference: [128]digest.Span = undefined;
    var expected: [128]digest.Span = undefined;
    for (0..6000) |round| {
        const length = random.uintLessThan(usize, sequence.len + 1);
        const alphabet: []const u8 = if (round % 3 == 0) "GKMCWX" else "GKMCW";
        for (sequence[0..length]) |*residue| residue.* = alphabet[random.uintLessThan(usize, alphabet.len)];
        const site_count = collectSites(sequence[0..length], &sites);
        const residues = if (round % 2 == 0) fixed else mass.Residues.standard();
        const specificities = [_]digest.Specificity{ .full, .semi, .none };
        const specificity = specificities[(round / 3) % 3];
        const initiator_met = random.boolean();
        const missed_limits = [_]usize{ 0, 1, 2, std.math.maxInt(usize) };
        const missed = missed_limits[random.uintLessThan(usize, missed_limits.len)];
        const min_len = 1 + random.uintLessThan(usize, 3);
        const max_len = if (random.boolean()) std.math.maxInt(usize) else min_len + random.uintLessThan(usize, 8);
        const initiator = initiator_met and length >= 2 and sequence[0] == 'M';
        const reference_count = scalarSpans(specificity, initiator, sites[0..site_count], length, missed, min_len, max_len, &reference);

        const window = mass_window: {
            var bounds: [2]mass.Mass = undefined;
            for (&bounds) |*bound| {
                const start = random.uintLessThan(usize, length + 1);
                const end = start + random.uintLessThan(usize, length - start + 1);
                const nudge: mass.Mass = random.uintLessThan(mass.Mass, 3);
                bound.* = switch (random.uintLessThan(u8, 6)) {
                    0 => 0,
                    1 => std.math.maxInt(mass.Mass),
                    2 => mass.WATER - 1,
                    else => (summedMass(residues, sequence[start..end]) orelse 1_000_000_000_000) + nudge -| 1,
                };
            }
            const low = @min(bounds[0], bounds[1]);
            break :mass_window mass.Window{ .min = if (low == std.math.maxInt(mass.Mass)) 0 else low, .max = @max(bounds[0], bounds[1]) };
        };
        var count: usize = 0;
        var skipped: usize = 0;
        for (reference[0..reference_count]) |span| {
            const peptide = summedMass(residues, sequence[span.start..span.end]) orelse {
                skipped += 1;
                continue;
            };
            if (!(window.min <= peptide and (window.max == null or peptide <= window.max.?))) continue;
            expected[count] = span;
            count += 1;
        }

        var set = try definition.init(.{
            .rule = profile,
            .specificity = specificity,
            .missed = if (specificity == .none) null else missed,
            .length = .{ .min = min_len, .max = max_len },
            .initiator_met = initiator_met,
            .mass = window,
        }, null);
        set.residue_masses = residues;
        var spans = digest.Spans.init(std.testing.allocator, &set, .all);
        defer spans.deinit();
        try spans.prepare(sequence[0..length]);
        try std.testing.expectEqual(skipped, spans.skipped());
        std.testing.expectEqual(count, spans.count()) catch |err| {
            std.debug.print("{s} {s} missed {d} length {d}:{d} mass {d}:{d}\n", .{ sequence[0..length], @tagName(specificity), missed, min_len, max_len, window.min, window.max.? });
            return err;
        };
        var cursor = spans.cursor();
        for (expected[0..count]) |span| {
            const got = cursor.next() orelse return error.MissingSpan;
            try std.testing.expectEqual(span, got);
            try std.testing.expectEqual(summedMass(residues, sequence[span.start..span.end]).?, spans.peptideMass(got));
        }
        try expectEnd(&cursor);

        if (specificity == .none) {
            var siteless = digest.Spans.init(std.testing.allocator, &set, .bounding);
            defer siteless.deinit();
            try siteless.prepare(sequence[0..length]);
            try std.testing.expectEqual(skipped, siteless.skipped());
            try std.testing.expectEqual(count, siteless.count());
            var spans_cursor = siteless.cursor();
            for (expected[0..count]) |span| {
                const got = spans_cursor.next() orelse return error.MissingSpan;
                try std.testing.expectEqual(span.start, got.start);
                try std.testing.expectEqual(span.end, got.end);
                try std.testing.expectEqual(@as(usize, 0), got.missed);
            }
            try std.testing.expect(spans_cursor.next() == null);
            var visited: [128]digest.Span = undefined;
            var collector = SpanCollector{ .spans = visited[0..count], .residues = residues, .sequence = sequence[0..length] };
            try siteless.forEach(&collector);
            try collector.expectSpans(expected[0..count]);
        }
    }
}

const SpanCollector = struct {
    spans: []digest.Span,
    residues: mass.Residues,
    sequence: []const u8,
    len: usize = 0,

    pub fn span(self: *SpanCollector, start: usize, end: usize, peptide_mass: mass.Mass) !void {
        if (self.len == self.spans.len) return error.ExtraSpan;
        try std.testing.expectEqual(summedMass(self.residues, self.sequence[start..end]).?, peptide_mass);
        self.spans[self.len] = .{ .start = start, .end = end, .missed = 0 };
        self.len += 1;
    }

    fn expectSpans(self: *SpanCollector, expected: []const digest.Span) !void {
        try std.testing.expectEqual(expected.len, self.len);
        std.mem.sort(digest.Span, self.spans[0..self.len], {}, spanLessThan);
        for (expected, self.spans[0..self.len]) |want, got| {
            try std.testing.expectEqual(want.start, got.start);
            try std.testing.expectEqual(want.end, got.end);
        }
    }
};

fn summedMass(residues: mass.Residues, peptide: []const u8) ?mass.Mass {
    var sum = mass.WATER;
    for (peptide) |residue| {
        const residue_mass = residues.of(residue);
        if (residue_mass == 0) return null;
        sum += residue_mass;
    }
    return sum;
}

test "[failure] - [mass window]: refuses proteins too heavy to sum exactly, and holds nothing below water" {
    const profile = try rules.resolve("trypsin");
    var heavy = try definition.init(.{ .rule = profile, .mass = .{} }, null);
    heavy.residue_masses.masses['G' - 'A'] = std.math.maxInt(mass.Mass) / 2;
    var too_heavy = digest.Spans.init(std.testing.allocator, &heavy, .all);
    defer too_heavy.deinit();
    try too_heavy.prepare("GK");
    try std.testing.expectError(error.ProteinTooHeavy, too_heavy.prepare("GGK"));
    const unbounded = try definition.init(.{ .rule = profile, .mass = .{} }, null);
    var open = digest.Spans.init(std.testing.allocator, &unbounded, .all);
    defer open.deinit();
    try open.prepare("PEPTIDEKXAK");
    try std.testing.expectEqual(@as(usize, 1), open.count());
    const below_water = try definition.init(.{ .rule = profile, .mass = .{ .max = mass.WATER - 1 } }, null);
    var empty = digest.Spans.init(std.testing.allocator, &below_water, .all);
    defer empty.deinit();
    try empty.prepare("PEPTIDEK");
    try std.testing.expectEqual(@as(usize, 0), empty.count());
}

fn filterRowsByMass(tsv: []const u8, window: mass.Window, residues: mass.Residues, out: *std.Io.Writer, skipped: *usize) !usize {
    var lines = std.mem.splitScalar(u8, command.rowsOf(tsv), '\n');
    try out.print("{s}\n", .{lines.next().?});
    var rows: usize = 0;
    skipped.* = 0;
    while (lines.next()) |line| {
        if (line.len == 0) continue;
        const peptide = line[std.mem.lastIndexOfScalar(u8, line, '\t').? + 1 ..];
        const peptide_mass = summedMass(residues, peptide) orelse {
            skipped.* += 1;
            continue;
        };
        if (!(window.min <= peptide_mass and (window.max == null or peptide_mass <= window.max.?))) continue;
        try out.print("{s}\n", .{line});
        rows += 1;
    }
    return rows;
}

test "[integration] - [mass window]: rows are the unfiltered rows whose summed mass is in the window" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "proteins.fa",
        .data = ">one\nMCKWGKPCAKXGGRCAKMK\n>two\nGGGGKGXKCCWK\n>three\nX\n>four\nMWWCWGK\n",
    });
    const fasta_path = try directory.dir.realPathFileAlloc(std.testing.io, "proteins.fa", std.testing.allocator);
    defer std.testing.allocator.free(fasta_path);

    const cut = try rules.compileCustom("K", "", "");
    const unfiltered_set = try definition.init(.{ .rule = cut, .specificity = .semi, .missed = 1, .length = .{ .min = 2, .max = 9 }, .initiator_met = true }, null);
    var unfiltered_buffer: [16384]u8 = undefined;
    var unfiltered_writer = std.Io.Writer.fixed(&unfiltered_buffer);
    var failure: Failure = .{};
    _ = try digest.run(std.testing.allocator, std.testing.io, .{ .input = fasta_path, .definition = &unfiltered_set }, &unfiltered_writer, &failure);

    const cases = [_]struct { mass: mass.Window, fixed: ?[]const u8 }{
        .{ .mass = .{ .min = 400_000_000_000, .max = 800_000_000_000 }, .fixed = null },
        .{ .mass = .{ .min = 400_000_000_000, .max = 800_000_000_000 }, .fixed = "[+57.021464]@C" },
        .{ .mass = .{}, .fixed = null },
        .{ .mass = .{ .min = 700_500_000_000 }, .fixed = "[+57.021464]@C" },
    };
    for (cases) |case| {
        var modifications: [1]definition.Declaration = undefined;
        const declared: []const definition.Declaration = if (case.fixed) |text| blk: {
            modifications[0] = .{ .kind = .fixed, .text = text };
            break :blk modifications[0..1];
        } else &.{};
        const set = try definition.init(.{ .rule = cut, .specificity = .semi, .missed = 1, .length = .{ .min = 2, .max = 9 }, .initiator_met = true, .mass = case.mass, .modifications = declared }, null);

        var expected_buffer: [16384]u8 = undefined;
        var expected_writer = std.Io.Writer.fixed(&expected_buffer);
        var skipped: usize = 0;
        const rows = try filterRowsByMass(unfiltered_writer.buffered(), case.mass, set.residue_masses, &expected_writer, &skipped);
        try std.testing.expect(rows > 0);
        try std.testing.expect(skipped > 0);

        var buffer: [16384]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        const counts = try digest.run(std.testing.allocator, std.testing.io, .{ .input = fasta_path, .definition = &set }, &writer, &failure);
        try std.testing.expectEqualStrings(expected_writer.buffered(), command.rowsOf(writer.buffered()));
        try std.testing.expectEqual(rows, counts.occurrences);

        var count_buffer: [128]u8 = undefined;
        var count_writer = std.Io.Writer.fixed(&count_buffer);
        const count_only = try digest.run(std.testing.allocator, std.testing.io, .{ .input = fasta_path, .definition = &set, .format = .count }, &count_writer, &failure);
        try std.testing.expectEqual(rows, count_only.occurrences);
        try std.testing.expectEqual(skipped, count_only.skipped);
        try std.testing.expectEqual(skipped, counts.skipped);
        var line_buffer: [160]u8 = undefined;
        const line = try std.fmt.bufPrint(&line_buffer, "records=4\tresidues={d}\tsites={d}\toccurrences={d}\tskipped={d}\n", .{ count_only.residues, count_only.sites, rows, skipped });
        try std.testing.expectEqualStrings(line, count_writer.buffered());
    }
}

test "[integration] - [mass window]: a definition file with masses matches the options and explains them" {
    const document =
        \\{"schema":"zpx.definition.v3","rule":"trypsin","missed":2,"mass":{"min":200,"max":900.25},"fixed":["[+57.021464]@C"]}
    ;
    var from_file_buffer: [4096]u8 = undefined;
    var from_file = std.Io.Writer.fixed(&from_file_buffer);
    var file_set = try definition.parse(std.testing.allocator, document, null);
    defer file_set.deinit();
    var failure: Failure = .{};
    _ = try digest.run(std.testing.allocator, std.testing.io, .{ .input = "tests/data/digest.fa", .definition = &file_set }, &from_file, &failure);

    var from_options_buffer: [4096]u8 = undefined;
    var from_options = std.Io.Writer.fixed(&from_options_buffer);
    const fixed = [_]definition.Declaration{.{ .kind = .fixed, .text = "[+57.021464]@C" }};
    const option_set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 2, .mass = .{ .min = 200 * mass.PER_DALTON, .max = 900_250_000_000 }, .modifications = &fixed }, null);
    _ = try digest.run(std.testing.allocator, std.testing.io, .{ .input = "tests/data/digest.fa", .definition = &option_set }, &from_options, &failure);
    try std.testing.expectEqualStrings(from_options.buffered(), from_file.buffered());

    var explain_buffer: [4096]u8 = undefined;
    var explain = std.Io.Writer.fixed(&explain_buffer);
    try rules.writeExplanation(&explain, file_set.rule, &file_set);
    try std.testing.expect(std.mem.indexOf(u8, explain.buffered(), "  mass: 200.000000000:900.250000000\n  fixed: [+57.021464]@C\n") != null);
}

test "[property] - [mass spans]: spans, counts, and forEach match the reference on long proteins with small residue masses" {
    const profile = try rules.compileCustom("FGHIJ", "", "");
    var residues = mass.Residues{ .masses = @splat(0) };
    for ("ACDMFGHI", 0..) |letter, index| residues.masses[letter - 'A'] = 1 + index % 4;
    var prng = std.Random.DefaultPrng.init(0x6a11);
    const random = prng.random();
    var sequence: [60]u8 = undefined;
    var sites: [60]usize = undefined;
    var reference: [2048]digest.Span = undefined;
    var expected: [2048]digest.Span = undefined;
    var expected_mass: [2048]mass.Mass = undefined;
    var found: [2048]digest.Span = undefined;
    const specificities = [_]digest.Specificity{ .full, .semi, .none };
    const missed_limits = [_]usize{ 0, 1, 2, std.math.maxInt(usize) };
    for (0..4000) |round| {
        const length = 1 + random.uintLessThan(usize, sequence.len);
        const with_unknown = round % 4 == 0;
        const density = 1 + random.uintLessThan(usize, 8);
        const initiator_met = random.boolean();
        var site_count: usize = 0;
        for (sequence[0..length], 1..) |*residue, bond| {
            const cut = bond < length and random.uintLessThan(usize, density) == 0;
            const letters = if (with_unknown and random.uintLessThan(u8, 12) == 0) (if (cut) "J" else "X") else if (cut) "FGHI" else if (bond == 1 and initiator_met) "M" else "ACDM";
            residue.* = letters[random.uintLessThan(usize, letters.len)];
            if (!cut) continue;
            sites[site_count] = bond;
            site_count += 1;
        }
        const specificity = specificities[round % 3];
        const missed = missed_limits[random.uintLessThan(usize, missed_limits.len)];
        const min_len = 1 + random.uintLessThan(usize, 4);
        const max_len = if (random.uintLessThan(u8, 3) == 0) std.math.maxInt(usize) else min_len + random.uintLessThan(usize, 20);
        var total: u64 = 0;
        for (sequence[0..length]) |residue| total += residues.of(residue);
        const low: u64 = if (random.uintLessThan(u8, 4) == 0) 0 else random.uintLessThan(u64, total + 2);
        const high: ?u64 = switch (random.uintLessThan(u8, 4)) {
            0 => null,
            1 => low,
            else => low + random.uintLessThan(u64, 12),
        };

        const initiator = initiator_met and length >= 2 and sequence[0] == 'M';
        const reference_count = scalarSpans(specificity, initiator, sites[0..site_count], length, missed, min_len, max_len, &reference);
        var count: usize = 0;
        var skipped: usize = 0;
        for (reference[0..reference_count]) |span| {
            const peptide_mass = summedMass(residues, sequence[span.start..span.end]) orelse {
                skipped += 1;
                continue;
            };
            const span_mass = peptide_mass - mass.WATER;
            if (span_mass < low or span_mass > high orelse span_mass) continue;
            expected[count] = span;
            expected_mass[count] = peptide_mass;
            count += 1;
        }

        var set = try definition.init(.{
            .rule = profile,
            .specificity = specificity,
            .missed = if (specificity == .none) null else missed,
            .length = .{ .min = min_len, .max = max_len },
            .initiator_met = initiator_met,
            .mass = .{ .min = low + mass.WATER, .max = if (high) |value| value + mass.WATER else null },
        }, null);
        set.residue_masses = residues;
        var spans = digest.Spans.init(std.testing.allocator, &set, .all);
        defer spans.deinit();
        try spans.prepare(sequence[0..length]);
        try std.testing.expectEqual(count, spans.count());
        try std.testing.expectEqual(skipped, spans.skipped());
        var cursor = spans.cursor();
        for (expected[0..count], expected_mass[0..count]) |span, peptide_mass| {
            const got = cursor.next() orelse return error.MissingSpan;
            std.testing.expectEqual(span, got) catch |err| {
                std.debug.print("round {d}: {s} {s} missed {d} length {d}:{d} mass {d}:{?d}\n", .{ round, sequence[0..length], @tagName(specificity), missed, min_len, max_len, low, high });
                return err;
            };
            try std.testing.expectEqual(peptide_mass, spans.peptideMass(got));
        }
        try expectEnd(&cursor);
        var collector = SpanCollector{ .spans = found[0..count], .residues = residues, .sequence = sequence[0..length] };
        try spans.forEach(&collector);
        try collector.expectSpans(expected[0..count]);
    }
}

test "[property] - [definition file]: counts past 2^63 - 1 are written as 2^63 - 1, which reads back and selects the same spans" {
    const allocator = std.testing.allocator;
    const huge = std.math.maxInt(usize);
    const cases = [_]struct { length: definition.Length, written: []const u8 }{
        .{ .length = .{ .min = 1, .max = huge }, .written = "\"length\":{\"min\":1,\"max\":9223372036854775807}" },
        .{ .length = .{ .min = 1 << 63, .max = huge }, .written = "\"length\":{\"min\":9223372036854775807,\"max\":9223372036854775807}" },
        .{ .length = .{ .min = 2, .max = null }, .written = "\"length\":{\"min\":2,\"max\":null}" },
    };
    for (cases) |case| {
        const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = huge, .length = case.length }, null);
        var text: std.Io.Writer.Allocating = .init(allocator);
        defer text.deinit();
        try definition.write(&set, &text.writer);
        try std.testing.expect(std.mem.indexOf(u8, text.written(), "\"missed\":9223372036854775807,") != null);
        try std.testing.expect(std.mem.indexOf(u8, text.written(), case.written) != null);
        var parsed = try definition.parse(allocator, text.written(), null);
        defer parsed.deinit();
        var again: std.Io.Writer.Allocating = .init(allocator);
        defer again.deinit();
        try definition.write(&parsed, &again.writer);
        try std.testing.expectEqualStrings(text.written(), again.written());
        const sequence = "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVK";
        var expected = digest.Spans.init(allocator, &set, .all);
        defer expected.deinit();
        var actual = digest.Spans.init(allocator, &parsed, .all);
        defer actual.deinit();
        try expected.prepare(sequence);
        try actual.prepare(sequence);
        var want = expected.cursor();
        var got = actual.cursor();
        while (want.next()) |window| try std.testing.expectEqual(window, got.next().?);
        try expectEnd(&got);
    }
}

test "[property] - [digest]: an identifier of any length changes nothing in a row but itself, in every format" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const settings = [_][]const u8{ "--digest", "trypsin", "--missed", "1", "--variable", "[Oxidation]@M", "--max-variable", "2" };
    for ([_][]const u8{ "tsv", "fasta", "forms" }) |format| {
        var short: ?[]u8 = null;
        defer if (short) |text| allocator.free(text);
        for ([_]usize{ 3, 200, 240, 250, 256, 300, 5000, 70_000 }) |len| {
            const name = try allocator.alloc(u8, len);
            defer allocator.free(name);
            @memset(name, '#');
            const text = try std.fmt.allocPrint(allocator, ">{s} described\nMAMKWVTFMSLLFLFSSMYSRGK\n>{s}\nMKMR\n", .{ name, name });
            defer allocator.free(text);
            try directory.dir.writeFile(std.testing.io, .{ .sub_path = "in.fa", .data = text });
            const path = try directory.dir.realPathFileAlloc(std.testing.io, "in.fa", allocator);
            defer allocator.free(path);
            const plain = !std.mem.eql(u8, format, "forms");
            const args = try std.mem.concat(allocator, []const u8, &.{ &.{ "digest", path }, settings[0..if (plain) 4 else settings.len], &.{ "--format", format } });
            defer allocator.free(args);
            const stdout_buffer = try allocator.alloc(u8, 4 << 20);
            defer allocator.free(stdout_buffer);
            var stderr_buffer: [256]u8 = undefined;
            errdefer std.debug.print("{s}, identifier of {d}\n", .{ format, len });
            const result = try command.run(args, stdout_buffer, &stderr_buffer);
            try std.testing.expectEqualStrings("", result.stderr);
            const same = try std.mem.replaceOwned(u8, allocator, result.stdout, name, "NAME");
            if (short) |expected| {
                defer allocator.free(same);
                try std.testing.expectEqualStrings(expected, same);
            } else {
                try std.testing.expect(std.mem.count(u8, same, "NAME") >= 6);
                short = same;
            }
        }
    }
}

test "[fuzz] - [definition file]: any document parses to a set whose text reads back and whose spans keep its bounds, or is refused" {
    try fuzz.run(fuzzDefinition, &.{
        &.{ @embedFile("data/digest-definition.json"), "MAKRPKDDPEKGGR" },
        &.{ "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"mass\":{\"min\":300},\"fixed\":[\"[+57.021464]@C\"],\"decoys\":{\"method\":\"enzyme-reverse\",\"collisions\":\"flag\"},\"identity\":\"il\"}", "MCKCR" },
        &.{ "{\"schema\":\"zpx.definition.v2\",\"rule\":\"trypsin\",\"variable\":[\"[Oxidation]@M\"],\"max_variable\":1}", "MCKMR" },
    });
}

const MAX_FUZZ_SEQUENCE = 160;

fn fuzzDefinition(_: void, smith: *std.testing.Smith) !void {
    const allocator = std.testing.allocator;
    var document: [fuzz.MAX_PART]u8 = undefined;
    const bytes = document[0..smith.slice(&document)];
    var diagnostic: DocumentDiagnostic = .{};
    var parsed = definition.parse(allocator, bytes, &diagnostic) catch |err| switch (err) {
        error.OutOfMemory => return err,
        error.InvalidDefinitionFile => {
            try std.testing.expect(diagnostic.cause != null or diagnostic.message != null);
            try oracle.expectFieldPosition(bytes, &diagnostic);
            return;
        },
    };
    defer parsed.deinit();
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    try definition.write(&parsed, &text.writer);
    var again = try definition.parse(allocator, text.written(), null);
    defer again.deinit();
    var retext: std.Io.Writer.Allocating = .init(allocator);
    defer retext.deinit();
    try definition.write(&again, &retext.writer);
    try std.testing.expectEqualStrings(text.written(), retext.written());
    var letters: [MAX_FUZZ_SEQUENCE]u8 = undefined;
    const sequence = fuzz.letters(smith, &letters);
    var spans = digest.Spans.init(allocator, &parsed, .all);
    defer spans.deinit();
    try spans.prepare(sequence);
    var cursor = spans.cursor();
    while (cursor.next()) |window| {
        const len = window.end - window.start;
        try std.testing.expect(window.start < window.end and window.end <= sequence.len);
        try std.testing.expect(len >= parsed.length.min and len <= parsed.length.max orelse len);
    }
}

const DETERMINISM_COUNT = 4;

fn determinismDefinition(index: usize, ambiguity: definition.Ambiguity) !definition.Definition {
    const trypsin = try rules.resolve("trypsin");
    return switch (index) {
        0 => definition.init(.{ .rule = trypsin, .ambiguity = ambiguity }, null),
        1 => definition.init(.{ .rule = try rules.compileCustom("K", "", ""), .specificity = .semi, .missed = 1, .length = .{ .min = 2, .max = 9 }, .initiator_met = true, .ambiguity = ambiguity }, null),
        2 => definition.init(.{ .rule = trypsin, .missed = 2, .mass = .{ .min = 300 * mass.PER_DALTON, .max = 1500 * mass.PER_DALTON }, .modifications = &.{.{ .kind = .fixed, .text = "[+57.021464]@C" }}, .ambiguity = ambiguity }, null),
        3 => definition.init(.{ .rule = try rules.resolve("asp-n"), .specificity = .none, .length = .{ .min = 1, .max = 4 }, .ambiguity = ambiguity }, null),
        else => unreachable,
    };
}

fn randomProteins(allocator: std.mem.Allocator, random: std.Random, count: usize) ![]const [2][]const u8 {
    const proteins = try allocator.alloc([2][]const u8, count);
    for (proteins, 0..) |*protein, index| {
        const sequence = try allocator.alloc(u8, random.uintAtMost(usize, 70));
        for (sequence) |*letter| letter.* = "ACDEGKKMNPRRSTWXYU"[random.uintLessThan(usize, 18)];
        protein.* = .{ try std.fmt.allocPrint(allocator, "p{d} protein {d}", .{ index, random.int(u8) }), sequence };
    }
    return proteins;
}

const Layout = enum { wrapped, crlf, lowercase, unwrapped, ragged };

fn writeLayout(allocator: std.mem.Allocator, random: std.Random, proteins: []const [2][]const u8, layout: Layout) ![]const u8 {
    var text: std.ArrayList(u8) = .empty;
    const newline: []const u8 = if (layout == .crlf) "\r\n" else "\n";
    for (proteins) |protein| {
        try text.print(allocator, ">{s}{s}", .{ protein[0], newline });
        var rest = protein[1];
        while (rest.len > 0) {
            const width = switch (layout) {
                .unwrapped => rest.len,
                .ragged => 1 + random.uintLessThan(usize, 80),
                else => 60,
            };
            const line = rest[0..@min(width, rest.len)];
            rest = rest[line.len..];
            if (layout == .ragged and random.uintLessThan(u8, 4) == 0) try text.appendSlice(allocator, " \t");
            for (line) |letter| try text.append(allocator, if (layout == .lowercase) std.ascii.toLower(letter) else letter);
            if (layout == .ragged and random.uintLessThan(u8, 4) == 0) try text.append(allocator, ' ');
            try text.appendSlice(allocator, newline);
            if (layout == .ragged and random.uintLessThan(u8, 6) == 0) try text.appendSlice(allocator, newline);
        }
    }
    return text.items;
}

fn digestFile(allocator: std.mem.Allocator, directory: std.Io.Dir, name: []const u8, data: []const u8, set: *const definition.Definition, format: digest.Format) ![]const u8 {
    try directory.writeFile(std.testing.io, .{ .sub_path = name, .data = data });
    const path = try directory.realPathFileAlloc(std.testing.io, name, allocator);
    var output: std.Io.Writer.Allocating = .init(allocator);
    var failure: Failure = .{};
    _ = try digest.run(allocator, std.testing.io, .{ .input = path, .definition = set, .format = format }, &output.writer, &failure);
    return output.written();
}

fn mergeShards(allocator: std.mem.Allocator, format: digest.Format, outputs: []const []const u8, records: []const usize) ![]const u8 {
    var merged: std.ArrayList(u8) = .empty;
    if (format == .fasta) {
        for (outputs) |output| try merged.appendSlice(allocator, output);
    } else if (format == .tsv) {
        var offset: usize = 0;
        for (outputs, records) |output, count| {
            const first = merged.items.len == 0;
            var lines = std.mem.splitScalar(u8, output, '\n');
            var head: usize = 0;
            while (lines.next()) |line| {
                if (line.len == 0) continue;
                if (head < 2) {
                    head += 1;
                    if (first) try merged.print(allocator, "{s}\n", .{line});
                    continue;
                }
                const tab = std.mem.indexOfScalar(u8, line, '\t').?;
                try merged.print(allocator, "{d}{s}\n", .{ offset + try std.fmt.parseInt(usize, line[0..tab], 10), line[tab..] });
            }
            offset += count;
        }
    } else {
        var keys: [8][]const u8 = undefined;
        var sums: [8]u64 = @splat(0);
        var key_count: usize = 0;
        for (outputs) |output| {
            var fields = std.mem.tokenizeAny(u8, output, "\t\n");
            var index: usize = 0;
            while (fields.next()) |field| : (index += 1) {
                const equals = std.mem.indexOfScalar(u8, field, '=').?;
                keys[index] = field[0..equals];
                sums[index] += try std.fmt.parseInt(u64, field[equals + 1 ..], 10);
            }
            key_count = index;
        }
        for (keys[0..key_count], sums[0..key_count], 0..) |key, sum, index| {
            try merged.print(allocator, "{s}{s}={d}", .{ if (index == 0) "" else "\t", key, sum });
        }
        try merged.append(allocator, '\n');
    }
    return merged.items;
}

test "[property] - [digest]: shards of an input, merged, give the rows and counts of the whole input" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var prng = std.Random.DefaultPrng.init(0x5a4d);
    const random = prng.random();
    for (0..40) |trial| {
        defer _ = arena.reset(.retain_capacity);
        const allocator = arena.allocator();
        const proteins = try randomProteins(allocator, random, random.uintAtMost(usize, 24));
        const whole = try writeLayout(allocator, random, proteins, .wrapped);
        var cuts: [6]usize = .{ 0, 0, 0, 0, 0, proteins.len };
        const shard_count = 1 + random.uintLessThan(usize, 5);
        for (cuts[1..shard_count]) |*cut| cut.* = random.uintAtMost(usize, proteins.len);
        cuts[shard_count] = proteins.len;
        std.mem.sort(usize, cuts[0 .. shard_count + 1], {}, std.sort.asc(usize));
        const set = try determinismDefinition(trial % DETERMINISM_COUNT, .skip);
        for ([_]digest.Format{ .tsv, .fasta, .count }) |format| {
            var outputs: [5][]const u8 = undefined;
            var records: [5]usize = undefined;
            for (0..shard_count) |shard| {
                const part = proteins[cuts[shard]..cuts[shard + 1]];
                const name = try std.fmt.allocPrint(allocator, "shard{d}.fa", .{shard});
                outputs[shard] = try digestFile(allocator, directory.dir, name, try writeLayout(allocator, random, part, .wrapped), &set, format);
                records[shard] = part.len;
            }
            const expected = try digestFile(allocator, directory.dir, "whole.fa", whole, &set, format);
            try std.testing.expectEqualStrings(expected, try mergeShards(allocator, format, outputs[0..shard_count], records[0..shard_count]));
        }
    }
}

test "[property] - [digest]: CRLF, lowercase, unwrapped, and ragged layouts give the output of the wrapped input" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var prng = std.Random.DefaultPrng.init(0x1a70);
    const random = prng.random();
    for (0..40) |trial| {
        defer _ = arena.reset(.retain_capacity);
        const allocator = arena.allocator();
        const proteins = try randomProteins(allocator, random, random.uintAtMost(usize, 24));
        const set = try determinismDefinition(trial % DETERMINISM_COUNT, .skip);
        for ([_]digest.Format{ .tsv, .fasta, .count }) |format| {
            const expected = try digestFile(allocator, directory.dir, "wrapped.fa", try writeLayout(allocator, random, proteins, .wrapped), &set, format);
            for ([_]Layout{ .crlf, .lowercase, .unwrapped, .ragged }) |layout| {
                const text = try writeLayout(allocator, random, proteins, layout);
                try std.testing.expectEqualStrings(expected, try digestFile(allocator, directory.dir, "variant.fa", text, &set, format));
            }
        }
    }
}

test "[property] - [digest]: under reject, records holding ambiguity codes give no rows and are counted" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var prng = std.Random.DefaultPrng.init(0xa3b2);
    const random = prng.random();
    for (0..40) |trial| {
        defer _ = arena.reset(.retain_capacity);
        const allocator = arena.allocator();
        const proteins = try randomProteins(allocator, random, random.uintAtMost(usize, 24));
        const emptied = try allocator.alloc([2][]const u8, proteins.len);
        var rejected: usize = 0;
        for (proteins, emptied) |protein, *copy| {
            const holds = std.mem.indexOfAny(u8, protein[1], "BJXZ") != null;
            rejected += @intFromBool(holds);
            copy.* = .{ protein[0], if (holds) "" else protein[1] };
        }
        const set = try determinismDefinition(trial % DETERMINISM_COUNT, .skip);
        const rejecting = try determinismDefinition(trial % DETERMINISM_COUNT, .reject);
        const text = try writeLayout(allocator, random, proteins, .wrapped);
        const reference = try writeLayout(allocator, random, emptied, .wrapped);
        for ([_]digest.Format{ .tsv, .fasta }) |format| {
            try std.testing.expectEqualStrings(
                command.rowsOf(try digestFile(allocator, directory.dir, "emptied.fa", reference, &set, format)),
                command.rowsOf(try digestFile(allocator, directory.dir, "all.fa", text, &rejecting, format)),
            );
        }
        const count = try digestFile(allocator, directory.dir, "all.fa", text, &rejecting, .count);
        var expected: [24]u8 = undefined;
        try std.testing.expect(std.mem.endsWith(u8, count, try std.fmt.bufPrint(&expected, "\trejected={d}\n", .{rejected})));
    }
}

test "[cli] - [digest]: rejects malformed command options with usage status" {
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
            .message = "zpx: --variable [Oxidation]@W^1: settings error: declared twice; one declaration lists every site, as in [Phospho]@S,T,Y [settings.repeated-modification]\n",
        },
    };

    for (cases) |case| {
        try command.expectUsageRefusal(case.args, case.message);
    }
}
test "[cli] - [digest]: counts a custom --cut-after rule, and refuses a lowercase residue in it" {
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
    const custom_result = try command.run(custom_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, custom_result.exit_code);
    try std.testing.expectEqualStrings("records=4\tresidues=19\tsites=4\toccurrences=7\n", custom_result.stdout);
    try std.testing.expectEqualStrings("", custom_result.stderr);

    const invalid_args = [_][]const u8{
        "digest",
        "tests/data/digest.fa",
        "--cut-after",
        "k",
    };
    const invalid_result = try command.run(invalid_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, invalid_result.exit_code);
    try std.testing.expectEqualStrings("zpx: --cut-after k: settings error: 'k' is no residue; residues are A to Z [settings.residues]\n", invalid_result.stderr);
}
test "[edge] - [definition file]: accepts a document up to the byte limit and refuses one byte more" {
    const document =
        \\{"schema":"zpx.definition.v3","rule":"trypsin"}
    ;
    const limit = definition.MAX_BYTES;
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
        const result = try command.run(&.{ "digest", input_path, "--definition", definition_path, "--format", "count" }, &stdout_buffer, &stderr_buffer);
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
test "[failure] - [mass window]: rejects malformed mass and modification options" {
    var failure: Failure = .{};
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
        try std.testing.expectError(case.err, digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, &failure));
        try std.testing.expectEqualStrings("", writer.buffered());
    }
    var args = cli.Args.init(&.{ "--explain", "--digest", "trypsin", "--mass", "1:" });
    var buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try std.testing.expectError(error.SettingsWithExplain, rules_command.run(std.testing.allocator, std.testing.io, &args, &writer, &failure));
    try std.testing.expectEqualStrings("", writer.buffered());
}
test "[failure] - [digest]: a definition file given with a rule or a setting option is refused, and writes nothing" {
    var failure: Failure = .{};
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
        try std.testing.expectError(error.ConflictingDefinition, digest_command.run(std.testing.allocator, std.testing.io, &conflict_args, &conflict_writer, &failure));
        try std.testing.expectEqualStrings("", conflict_writer.buffered());
    }
    var space_output: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer space_output.deinit();
    var space_args = cli.Args.init(&.{ "tests/data/digest.fa", "--definition", definition_path, "--missed", "1" });
    try std.testing.expectError(error.ConflictingDefinition, space_command.run(std.testing.allocator, std.testing.io, &space_args, "/nonexistent/zpx-scratch-parent", &space_output.writer, &failure));
    try std.testing.expectEqualStrings("", space_output.written());
}
