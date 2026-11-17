//! Tests the digest command across input, cleavage, and output.

const std = @import("std");

const cli = @import("cli");
const fasta = @import("fasta");
const fuzz = @import("fuzz");
const DocumentDiagnostic = @import("document").Diagnostic;
const digest = @import("digest");
const digest_command = @import("digest_command");
const command = @import("command");
const compare = @import("compare");
const definition = @import("definition");
const cleavage = @import("cleavage");
const mods = @import("mods");
const ResidueSet = @import("residue").Set;
const rules_command = @import("rules_command");
const rules_job = @import("rules_job");
const rules = @import("rules");
const mass = @import("mass");

/// `output` from its column header on: without the line above it that records the set
/// definition, which TSV and forms output start with.
fn rowsOf(output: []const u8) []const u8 {
    if (output.len == 0 or output[0] != '#') return output;
    return output[std.mem.indexOfScalar(u8, output, '\n').? + 1 ..];
}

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

fn expectSitePrefixes(resolved: rules.Profile, sequence: []const u8) !void {
    var optimized: [128]usize = undefined;
    var expected: [128]usize = undefined;
    for (0..sequence.len + 1) |length| {
        errdefer std.debug.print("profile={s}, length={d}, sequence={s}\n", .{
            resolved.canonical_id, length, sequence[0..length],
        });
        const optimized_count = cleavage.findSites(resolved.rule, sequence[0..length], &optimized);
        const expected_count = scalarSites(resolved, sequence[0..length], &expected);
        try std.testing.expectEqualSlices(usize, expected[0..expected_count], optimized[0..optimized_count]);
    }
}

fn scalarResidueSites(
    direction: rules.Direction,
    cut: []const u8,
    restrict: []const u8,
    sequence: []const u8,
    out: []usize,
) usize {
    var count: usize = 0;
    switch (direction) {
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

fn expectResiduePrefixes(
    resolved: rules.Profile,
    direction: rules.Direction,
    cut: []const u8,
    restrict: []const u8,
    sequence: []const u8,
) !void {
    var optimized: [128]usize = undefined;
    var expected: [128]usize = undefined;
    for (0..sequence.len + 1) |length| {
        const prefix = sequence[0..length];
        const optimized_count = cleavage.findSites(resolved.rule, prefix, &optimized);
        const expected_count = scalarResidueSites(direction, cut, restrict, prefix, &expected);
        try std.testing.expectEqualSlices(
            usize,
            expected[0..expected_count],
            optimized[0..optimized_count],
        );
    }
}

fn scalarFormicSites(sequence: []const u8, out: []usize) usize {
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

fn scalarProlineEndopeptidaseSites(sequence: []const u8, out: []usize) usize {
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

fn expectContextPrefixes(
    resolved: rules.Profile,
    sequence: []const u8,
    scalar: *const fn ([]const u8, []usize) usize,
) !void {
    var optimized: [128]usize = undefined;
    var expected: [128]usize = undefined;
    for (0..sequence.len + 1) |length| {
        const prefix = sequence[0..length];
        const optimized_count = cleavage.findSites(resolved.rule, prefix, &optimized);
        const expected_count = scalar(prefix, &expected);
        try std.testing.expectEqualSlices(
            usize,
            expected[0..expected_count],
            optimized[0..optimized_count],
        );
    }
}

// Non-specific spans ignore the missed-cleavage limit; `missed` still reports their internal sites.
// The initiator start adds bond 1 as a start boundary only: it ends no span and is never missed.
fn scalarSpans(
    specificity: cleavage.Specificity,
    initiator: bool,
    sites: []const usize,
    sequence_len: usize,
    missed: usize,
    min_len: usize,
    max_len: usize,
    out: []cleavage.Window,
) usize {
    if (sequence_len == 0 or min_len == 0 or min_len > max_len) return 0;

    var count: usize = 0;
    for (0..sequence_len) |start| {
        const start_bounded = start == 0 or std.mem.indexOfScalar(usize, sites, start) != null or (initiator and start == 1);
        for (start + 1..sequence_len + 1) |end| {
            const end_bounded = end == sequence_len or std.mem.indexOfScalar(usize, sites, end) != null;
            const accepted = switch (specificity) {
                .full => start_bounded and end_bounded,
                .semi => start_bounded or end_bounded,
                .none => true,
            };
            if (!accepted) continue;
            var internal: usize = 0;
            for (sites) |site| {
                if (site > start and site < end) internal += 1;
            }
            if (specificity != .none and internal > missed) continue;
            if (end - start < min_len or end - start > max_len) continue;
            out[count] = .{ .start = start, .end = end, .missed = internal };
            count += 1;
        }
    }
    return count;
}

fn containsSpan(spans: []const cleavage.Window, start: usize, end: usize) bool {
    for (spans) |span| {
        if (span.start == start and span.end == end) return true;
    }
    return false;
}

fn spanLessThan(_: void, left: cleavage.Window, right: cleavage.Window) bool {
    return left.start < right.start or (left.start == right.start and left.end < right.end);
}

// --- Digest output and window enumeration ---

test "[integration] - [digest]: emits ordered coordinates and borrowed peptides" {
    var reader = std.Io.Reader.fixed(">protein description\nAAKRR\n");
    var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
    defer fasta_reader.deinit();

    var output_buffer: [512]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const stats = try digest.runReader(std.testing.allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline"), .missed = 1, .length = .{ .min = 1, .max = 5 } }, null)), .tsv, &writer);

    try std.testing.expectEqual(digest.Counts{ .records = 1, .residues = 5, .sites = 2, .occurrences = 5 }, stats);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
            "0\tprotein\t0\t3\t0\tAAK\n" ++
            "0\tprotein\t0\t4\t1\tAAKR\n" ++
            "0\tprotein\t3\t4\t0\tR\n" ++
            "0\tprotein\t3\t5\t1\tRR\n" ++
            "0\tprotein\t4\t5\t0\tR\n",
        rowsOf(writer.buffered()),
    );
    // The line above the header is the definition's canonical text, every default written out.
    try std.testing.expect(std.mem.startsWith(u8, writer.buffered(), "#{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin-no-proline\",\"specificity\":\"full\",\"missed\":1,\"length\":{\"min\":1,\"max\":5},\"initiator_met\":false,\"ambiguity\":\"skip\",\"mass\":null,\"fixed\":[],\"variable\":[],\"max_variable\":null,\"strict_sites\":false,\"decoys\":null,\"identity\":null}\nrecord\t"));
}

test "[failure] - [digest]: span output refuses modifications it cannot write, and applies fixed ones" {
    const variable = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const fixed = [_]definition.Declaration{.{ .kind = .fixed, .text = "[Carbamidomethyl]@C" }};
    // ACK weighs 320.15 Da, and 377.17 Da with carbamidomethyl on C.
    const heavy = mass.Window{ .min = 350 * mass.PER_DALTON };
    const cases = [_]struct { modifications: []const definition.Declaration, max_variable: ?usize = null, mass: ?mass.Window, format: digest.Format, result: anyerror!usize }{
        .{ .modifications = &variable, .max_variable = 1, .mass = heavy, .format = .tsv, .result = error.ModificationsNeedForms },
        .{ .modifications = &variable, .max_variable = 1, .mass = heavy, .format = .fasta, .result = error.ModificationsNeedForms },
        .{ .modifications = &fixed, .mass = null, .format = .tsv, .result = error.FixedModsWithoutMass },
        // The window's residue table comes from the modifications, so ACK passes only as modified.
        .{ .modifications = &fixed, .mass = heavy, .format = .tsv, .result = 1 },
        .{ .modifications = &fixed, .mass = heavy, .format = .count, .result = 1 },
    };
    for (cases) |case| {
        var source = std.Io.Reader.fixed(">protein\nACK\n");
        var reader = fasta.Reader.init(std.testing.allocator, &source, 0, .strict);
        defer reader.deinit();
        var buffer: [1024]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        const set = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .length = .{ .max = 10 },
            .mass = case.mass,
            .modifications = case.modifications,
            .max_variable = case.max_variable,
        }, null);
        const found = digest.runReader(std.testing.allocator, &reader, &set, case.format, &writer);
        if (case.result) |occurrences| {
            try std.testing.expectEqual(occurrences, (try found).occurrences);
        } else |err| try std.testing.expectError(err, found);
    }
}

test "[integration] - [digest]: count mode matches occurrence totals without row output" {
    var reader = std.Io.Reader.fixed(">protein\nAAKRR\n>empty\n");
    var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
    defer fasta_reader.deinit();

    var output_buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const stats = try digest.runReader(std.testing.allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline"), .missed = 1, .length = .{ .min = 2, .max = 4 } }, null)), .count, &writer);

    try std.testing.expectEqual(digest.Counts{ .records = 2, .residues = 5, .sites = 2, .occurrences = 3 }, stats);
    try std.testing.expectEqualStrings(
        "records=2\tresidues=5\tsites=2\toccurrences=3\n",
        writer.buffered(),
    );
}

test "[integration] - [no-cleavage]: emits records without allocating site scratch" {
    for ([_]digest.Format{ .count, .tsv, .fasta }) |format| {
        var input = std.Io.Reader.fixed(">protein\nAKRP\n");
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        var buffer: [1024]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        const counts = try digest.runReader(std.testing.failing_allocator, &reader, &(try definition.init(.{ .rule = try rules.resolve("no-cleavage") }, null)), format, &writer);
        try std.testing.expectEqual(digest.Counts{ .records = 1, .residues = 4, .occurrences = 1 }, counts);
        const expected = switch (format) {
            .forms => unreachable,
            .count => "records=1\tresidues=4\tsites=0\toccurrences=1\n",
            .tsv => "record\tidentifier\tstart\tend\tmissed\tpeptide\n0\tprotein\t0\t4\t0\tAKRP\n",
            .fasta => ">protein\nAKRP\n",
        };
        try std.testing.expectEqualStrings(expected, rowsOf(writer.buffered()));
        // Only a table with a header carries the definition line.
        try std.testing.expectEqual(format == .tsv, writer.buffered()[0] == '#');
    }
}

test "[property] - [windows]: every short site layout matches independent spans" {
    var sites: [8]usize = undefined;
    var expected: [64]cleavage.Window = undefined;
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
            var boundaries: [10]usize = undefined;
            boundaries[0] = 0;
            @memcpy(boundaries[1..][0..site_count], internal_sites);
            boundaries[site_count + 1] = length;
            for ([_]bool{ false, true }) |initiator| for ([_]usize{ 0, 1, 2, 6, 7, 8, std.math.maxInt(usize) }) |missed| {
                for (1..10) |min_len| {
                    for (min_len..10) |max_len| {
                        // The initiator start adds bond 1 as a start boundary; without it the
                        // windows' own reference applies.
                        const count = if (initiator)
                            scalarSpans(.full, true, internal_sites, length, missed, min_len, max_len, &expected)
                        else
                            scalarSpans(.full, false, internal_sites, length, missed, min_len, max_len, &expected);
                        if (initiator) {
                            var cursor = try cleavage.InitiatorWindowCursor.init(internal_sites, length, missed, min_len, max_len);
                            for (expected[0..count]) |window| {
                                try std.testing.expectEqual(window, cursor.next() orelse return error.MissingWindow);
                            }
                            try std.testing.expect(cursor.next() == null);
                            try std.testing.expect(cursor.next() == null);
                        } else {
                            var cursor = try cleavage.WindowCursor.init(internal_sites, length, missed, min_len, max_len);
                            for (expected[0..count]) |window| {
                                try std.testing.expectEqual(window, cursor.next() orelse return error.MissingWindow);
                            }
                            try std.testing.expect(cursor.next() == null);
                            try std.testing.expect(cursor.next() == null);
                        }
                        try std.testing.expectEqual(count, try cleavage.countBoundaryWindows(
                            boundaries[0 .. site_count + 2],
                            missed,
                            min_len,
                            max_len,
                            initiator,
                        ));
                    }
                }
            };
        }
    }
}

test "[property] - [windows]: semi and non-specific oracles match independent constructions" {
    var sites: [8]usize = undefined;
    var full: [36]cleavage.Window = undefined;
    var semi: [36]cleavage.Window = undefined;
    var none: [36]cleavage.Window = undefined;
    var constructed: [36]cleavage.Window = undefined;
    var filtered: [36]cleavage.Window = undefined;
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
                // Sage builds semi spans as every prefix and suffix of the full spans, then filters
                // by length; this independent construction must equal the one-bounded-end definition.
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
                std.mem.sort(cleavage.Window, constructed[0..constructed_count], {}, spanLessThan);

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

test "[property] - [spans]: span cursor and count match the reference for every specificity" {
    var sites: [8]usize = undefined;
    var expected: [36]cleavage.Window = undefined;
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
            for ([_]cleavage.Specificity{ .full, .semi, .none }) |specificity| {
                for ([_]bool{ false, true }) |initiator| {
                    for ([_]usize{ 0, 1, 2, std.math.maxInt(usize) }) |missed| {
                        for (1..10) |min_len| {
                            for ([_]usize{ min_len, min_len + 1, min_len + 3, 9, std.math.maxInt(usize) }) |max_len| {
                                if (max_len < min_len) continue;
                                const count = scalarSpans(specificity, initiator, internal_sites, length, missed, min_len, max_len, &expected);
                                const options = cleavage.SpanOptions{
                                    .specificity = specificity,
                                    .missed = missed,
                                    .min_len = min_len,
                                    .max_len = max_len,
                                    .initiator_start = initiator,
                                };
                                var cursor = try cleavage.SpanCursor.init(internal_sites, length, options);
                                for (expected[0..count]) |span| {
                                    try std.testing.expectEqual(span, cursor.next() orelse return error.MissingSpan);
                                }
                                try std.testing.expect(cursor.next() == null);
                                try std.testing.expect(cursor.next() == null);
                                try std.testing.expectEqual(count, try cleavage.countSpans(internal_sites, length, options));
                            }
                        }
                    }
                }
            }
        }
    }
}

test "[integration] - [digest]: specificity and initiator rows match the reviewed goldens" {
    // Each output starts with its definition: a flag rule as an inline rule object under a name
    // made from its residues, and every other setting written out.
    const after_k = "{\"schema\":\"zpx.rule.v1\",\"name\":\"custom-after-K\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\",\"restrict\":\"\"}";
    const rest = "\"ambiguity\":\"skip\",\"mass\":null,\"fixed\":[],\"variable\":[],\"max_variable\":null,\"strict_sites\":false,\"decoys\":null,\"identity\":null}\nrecord\t";
    const cases = [_]struct { args: []const []const u8, golden: []const u8, definition: []const u8 }{
        .{
            .args = &.{ "tests/data/digest.fa", "--cut-after", "K", "--specificity", "semi", "--missed", "1", "--length", "2:5" },
            .golden = @embedFile("golden/digest/semi.tsv"),
            .definition = "#{\"schema\":\"zpx.definition.v3\",\"rule\":" ++ after_k ++ ",\"specificity\":\"semi\",\"missed\":1,\"length\":{\"min\":2,\"max\":5},\"initiator_met\":false," ++ rest,
        },
        .{
            .args = &.{ "tests/data/digest.fa", "--cut-after", "K", "--specificity", "none", "--length", "3:4" },
            .golden = @embedFile("golden/digest/none.tsv"),
            // Non-specific spans take no missed cleavages, so the text states none.
            .definition = "#{\"schema\":\"zpx.definition.v3\",\"rule\":" ++ after_k ++ ",\"specificity\":\"none\",\"missed\":null,\"length\":{\"min\":3,\"max\":4},\"initiator_met\":false," ++ rest,
        },
        .{
            .args = &.{ "tests/data/digest.fa", "--cut-after", "K", "--missed", "1", "--initiator-met" },
            .golden = @embedFile("golden/digest/initiator.tsv"),
            .definition = "#{\"schema\":\"zpx.definition.v3\",\"rule\":" ++ after_k ++ ",\"specificity\":\"full\",\"missed\":1,\"length\":{\"min\":1,\"max\":null},\"initiator_met\":true," ++ rest,
        },
    };
    for (cases) |case| {
        var row_args = cli.Args.init(case.args);
        var row_buffer: [4096]u8 = undefined;
        var row_writer = std.Io.Writer.fixed(&row_buffer);
        const rows = try digest_command.run(std.testing.allocator, std.testing.io, &row_args, &row_writer, null);
        try std.testing.expectEqualStrings(case.golden, rowsOf(row_writer.buffered()));
        try std.testing.expect(std.mem.startsWith(u8, row_writer.buffered(), case.definition));

        var count_arg_values: [16][]const u8 = undefined;
        @memcpy(count_arg_values[0..case.args.len], case.args);
        count_arg_values[case.args.len] = "--format";
        count_arg_values[case.args.len + 1] = "count";
        var count_args = cli.Args.init(count_arg_values[0 .. case.args.len + 2]);
        var count_buffer: [128]u8 = undefined;
        var count_writer = std.Io.Writer.fixed(&count_buffer);
        const counts = try digest_command.run(std.testing.allocator, std.testing.io, &count_args, &count_writer, null);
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
    try std.testing.expectEqual(cleavage.Specificity.full, minimal.specificity);
    try std.testing.expectEqual(@as(usize, 0), minimal.missed);
    try std.testing.expectEqual(@as(usize, 1), minimal.length.min);
    try std.testing.expectEqual(@as(usize, std.math.maxInt(usize)), minimal.length.max);
    try std.testing.expect(!minimal.initiator_met);
    try std.testing.expectEqual(definition.Ambiguity.skip, minimal.ambiguity);
    try std.testing.expect(minimal.owned_rule == null);
    try std.testing.expect(minimal.decoys == null and minimal.identity == null);

    var complete = try definition.parse(std.testing.allocator, @embedFile("data/digest-definition.json"), null);
    defer complete.deinit();
    try std.testing.expectEqualStrings("trypsin", complete.rule.canonical_id);
    try std.testing.expectEqual(cleavage.Specificity.semi, complete.specificity);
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
    try std.testing.expectEqual(cleavage.Specificity.none, inline_rule.specificity);
    try std.testing.expectEqual(@as(usize, 3), inline_rule.length.min);
    try std.testing.expectEqual(@as(usize, std.math.maxInt(usize)), inline_rule.length.max);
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
    try std.testing.expectEqual(@as(mass.Mass, 4_999_999_999_999), window.max);
    // Fixed modifications on residues give the residue masses the window weighs by.
    const standard = mass.Residues.standard();
    const residues = masses.residues();
    try std.testing.expectEqual(standard.of('C') + 57_021_464_000, residues.of('C'));
    try std.testing.expectEqual(standard.of('S') - 500_000_000, residues.of('S'));
    try std.testing.expectEqual(standard.of('T') - 500_000_000, residues.of('T'));
    try std.testing.expectEqual(standard.of('K'), residues.of('K'));

    var open = try definition.parse(std.testing.allocator,
        \\{"schema":"zpx.definition.v3","rule":"trypsin","mass":{"max":null}}
    , null);
    defer open.deinit();
    try std.testing.expectEqual(mass.Window{}, open.mass.?);

    // The peptide-level decoys and the identity policy: stated, stated by their defaults, and
    // null, which states nothing, as an absent field does.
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
    const cases = [_]struct { document: []const u8, field: ?[]const u8, message: ?[]const u8 }{
        .{ .document = "[]", .field = "$", .message = "expected an object" },
        .{ .document = "{}", .field = "schema", .message = "required field" },
        .{ .document = "{\"schema\":\"zpx.rule.v1\"}", .field = "schema", .message = schema_message },
        .{ .document = "{\"schema\":3}", .field = "schema", .message = schema_message },
        .{ .document = "{\"schema\":\"zpx.definition.v4\",\"rule\":\"trypsin\"}", .field = "schema", .message = schema_message },
        // Version 1 is named, so its reader knows what happened to the file.
        .{ .document = "{\"schema\":\"zpx.definition.v1\",\"rule\":\"trypsin\"}", .field = "schema", .message = "zpx.definition.v1 is no longer read; write zpx.definition.v3" },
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
        .{ .document = prefix ++ "\"decoys\":{\"method\":\"reverse\"}}", .field = "decoys.method", .message = "expected enzyme-reverse or none" },
        .{ .document = prefix ++ "\"decoys\":{\"method\":1}}", .field = "decoys.method", .message = "expected enzyme-reverse or none" },
        .{ .document = prefix ++ "\"decoys\":{\"collisions\":\"drop\"}}", .field = "decoys.collisions", .message = "expected flag" },
        .{ .document = prefix ++ "\"decoys\":{\"seed\":1}}", .field = "decoys.seed", .message = "unknown field" },
        .{ .document = prefix ++ "\"identity\":\"IL\"}", .field = "identity", .message = "expected exact, il, or null" },
        .{ .document = prefix ++ "\"identity\":true}", .field = "identity", .message = "expected exact, il, or null" },
        // The fields of version 3 are unknown to version 2.
        .{ .document = "{\"schema\":\"zpx.definition.v2\",\"rule\":\"trypsin\",\"decoys\":{}}", .field = "decoys", .message = "unknown field" },
        .{ .document = "{\"schema\":\"zpx.definition.v2\",\"rule\":\"trypsin\",\"identity\":\"il\"}", .field = "identity", .message = "unknown field" },
        .{ .document = prefix ++ "\"fixed_mods\":{\"C\":57.021464}}", .field = "fixed_mods", .message = "unknown field" },
        // The whole definition is checked: decoys against the rule, identity against the modifications.
        .{ .document = "{\"schema\":\"zpx.definition.v3\",\"rule\":\"formic-acid\",\"decoys\":{}}", .field = "decoys.method", .message = "needs a rule whose cleavage residues sit on one side" },
        .{ .document = prefix ++ "\"fixed\":[\"[+1]@I\"],\"identity\":\"il\"}", .field = "identity", .message = "il needs I and L to weigh the same after fixed modifications" },
    };
    for (cases) |case| {
        var detail: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidDefinitionFile, definition.parse(std.testing.allocator, case.document, &detail));
        if (case.field) |field| {
            try std.testing.expectEqualStrings(field, detail.field() orelse return error.MissingField);
            try std.testing.expectEqualStrings(case.message.?, detail.message orelse return error.MissingMessage);
        } else {
            try std.testing.expect(detail.cause != null);
        }
    }

    var syntax: DocumentDiagnostic = .{};
    try std.testing.expectError(error.InvalidDefinitionFile, definition.parse(std.testing.allocator, "{\n  \"schema\": ,", &syntax));
    try std.testing.expectEqual(@as(u64, 2), syntax.line);
    try std.testing.expect(syntax.cause != null);
}

test "[failure] - [definition]: the validator names the field of every refused setting" {
    const trypsin = try rules.resolve("trypsin");
    const oxidation = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const cases = [_]struct { fields: definition.Fields, err: definition.Error, parent: ?[]const u8 = null, key: []const u8, declaration: ?[]const u8 = null }{
        .{ .fields = .{ .rule = trypsin, .length = .{ .min = 0 } }, .err = error.InvalidLength, .parent = "length", .key = "min" },
        .{ .fields = .{ .rule = trypsin, .length = .{ .min = 5, .max = 4 } }, .err = error.InvalidLength, .parent = "length", .key = "max" },
        .{ .fields = .{ .rule = trypsin, .specificity = .none, .missed = 0 }, .err = error.MissedWithNonSpecific, .key = "missed" },
        .{ .fields = .{ .rule = trypsin, .mass = .{ .min = 2, .max = 1 } }, .err = error.InvalidMass, .parent = "mass", .key = "max" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[Oxidation]" }} }, .err = error.InvalidModification, .key = "fixed", .declaration = "[Oxidation]" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .variable, .text = "[NoSuchName]@K" }}, .max_variable = 1 }, .err = error.UnknownModification, .key = "variable", .declaration = "[NoSuchName]@K" },
        .{ .fields = .{ .rule = trypsin, .modifications = &oxidation }, .err = error.VariableWithoutLimit, .key = "max_variable" },
        .{ .fields = .{ .rule = trypsin, .max_variable = 1 }, .err = error.LimitWithoutVariable, .key = "max_variable" },
        .{ .fields = .{ .rule = trypsin, .modifications = &oxidation, .max_variable = 6 }, .err = error.InvalidVariableLimit, .key = "max_variable" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[-60]@G" }} }, .err = error.ResidueWithoutMass, .key = "fixed", .declaration = "[-60]@G" },
        .{ .fields = .{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[Carbamidomethyl]@W" }}, .strict_sites = true }, .err = error.OutsideUnimodSites, .key = "strict_sites", .declaration = "[Carbamidomethyl]@W" },
        // Generated decoys need a rule that cuts on one side; formic acid cuts on both sides of D.
        .{ .fields = .{ .rule = try rules.resolve("formic-acid"), .decoys = .{} }, .err = error.RuleWithoutCleavageSide, .parent = "decoys", .key = "method" },
        // I = L needs I and L to weigh the same; a fixed modification on I alone separates them.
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
    // What the two cross-field checks refuse is accepted as soon as the definition states otherwise.
    _ = try definition.init(.{ .rule = try rules.resolve("formic-acid"), .decoys = .{ .method = .none } }, null);
    _ = try definition.init(.{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[+1]@I" }}, .identity = .exact }, null);
    const stated = try definition.init(.{ .rule = trypsin, .modifications = &.{.{ .kind = .fixed, .text = "[+1]@I,L" }}, .decoys = .{}, .identity = .il }, null);
    try std.testing.expectEqual(stated.residues().of('I'), stated.residues().of('L'));
    try std.testing.expectEqual(mass.Residues.standard().of('I') + mass.PER_DALTON, stated.residues().of('I'));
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
    // A default the set does not admit is refused, and nothing changes.
    var unsided = try definition.init(.{ .rule = try rules.resolve("formic-acid") }, null);
    try std.testing.expectError(error.RuleWithoutCleavageSide, unsided.fill(.{}, .exact));
    try std.testing.expect(unsided.decoys == null and unsided.identity == null);
}

/// Declarations a random definition draws from: four that go together, then ones the validator
/// refuses, the first of them by repeating one of the four.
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

/// Fails unless the two definitions have the same digestion settings and modifications.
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

/// The canonical text of `set`, owned by `allocator`.
fn canonicalText(allocator: std.mem.Allocator, set: *const definition.Definition) ![]const u8 {
    var text: std.Io.Writer.Allocating = .init(allocator);
    try definition.write(set, &text.writer);
    return text.written();
}

test "[unit] - [definition]: the canonical text writes every field, and reads back to an equal definition" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    // Every field stated, with the values a file would give.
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
    // An open window keeps its minimum and writes null for no maximum.
    const open = try definition.init(.{ .rule = try rules.resolve("trypsin"), .mass = .{ .min = 350 * mass.PER_DALTON } }, null);
    try std.testing.expect(std.mem.indexOf(u8, try canonicalText(allocator, &open), "\"mass\":{\"min\":350.000000000,\"max\":null},") != null);

    // A rule that is no catalog profile is written whole: a flag rule under a name made from
    // its residues, a rule file's under its own. Each text reads back to the same rule and
    // writes the same text again.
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

    // The line above a header is `#`, the text, and a newline.
    var line: std.Io.Writer.Allocating = .init(allocator);
    try definition.writeLine(&open, &line.writer);
    try std.testing.expect(line.written()[0] == '#' and line.written()[line.written().len - 1] == '\n');
    try std.testing.expectEqualStrings(try canonicalText(allocator, &open), line.written()[1 .. line.written().len - 1]);
}

test "[property] - [definition]: options, a file, and fields give the same definition or the same refusal" {
    var prng = std.Random.DefaultPrng.init(0xdef1);
    const random = prng.random();
    var refused: usize = 0;
    var accepted: usize = 0;
    for (0..3000) |_| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const allocator = arena.allocator();

        // Each setting is usually one the validator accepts and now and then one it refuses, so
        // both outcomes are common and a refusal usually has one cause.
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
        const specificity = random.enumValue(cleavage.Specificity);
        const min_len: usize = if (rarely(random)) 0 else 1 + random.uintLessThan(usize, 3);
        // Formic acid cuts on both sides of D, so it takes no generated decoys.
        const rule_name = if (rarely(random)) "formic-acid" else "trypsin";
        var fields = definition.Fields{
            .rule = try rules.resolve(rule_name),
            .specificity = specificity,
            .missed = if ((specificity == .none) == rarely(random)) random.uintLessThan(usize, 4) else null,
            .length = .{ .min = min_len, .max = if (random.boolean()) std.math.maxInt(usize) else if (rarely(random)) 1 else @max(min_len, 1) + random.uintLessThan(usize, 5) },
            .initiator_met = random.boolean(),
            .ambiguity = random.enumValue(definition.Ambiguity),
            .modifications = declarations.items,
            .max_variable = if (has_variable != rarely(random)) random.uintLessThan(usize, if (rarely(random)) 7 else 6) else null,
            .strict_sites = random.uintLessThan(u8, 4) == 0,
        };
        if (random.boolean()) {
            const low = random.uintLessThan(u64, 4) * 500 * mass.PER_DALTON;
            fields.mass = .{ .min = low, .max = if (random.boolean()) std.math.maxInt(mass.Mass) else if (rarely(random)) 250 * mass.PER_DALTON else low + random.uintLessThan(u64, 4) * 500 * mass.PER_DALTON };
        }

        // The same values as command-line options and as a definition file.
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
        const unbounded = fields.length.max == std.math.maxInt(usize);
        try args.appendSlice(allocator, &.{ "--length", if (unbounded) try std.fmt.allocPrint(allocator, "{d}:", .{fields.length.min}) else try std.fmt.allocPrint(allocator, "{d}:{d}", .{ fields.length.min, fields.length.max }) });
        try file.print(",\"length\":{{\"min\":{d}", .{fields.length.min});
        if (!unbounded) try file.print(",\"max\":{d}", .{fields.length.max});
        try file.writeAll("}");
        if (fields.mass) |window| {
            const open = window.max == std.math.maxInt(mass.Mass);
            try args.appendSlice(allocator, &.{ "--mass", if (open) try std.fmt.allocPrint(allocator, "{d}:", .{window.min / mass.PER_DALTON}) else try std.fmt.allocPrint(allocator, "{d}:{d}", .{ window.min / mass.PER_DALTON, window.max / mass.PER_DALTON }) });
            try file.print(",\"mass\":{{\"min\":{d}", .{window.min / mass.PER_DALTON});
            if (!open) try file.print(",\"max\":{d}", .{window.max / mass.PER_DALTON});
            try file.writeAll("}");
        }
        // A file lists the fixed modifications before the variable ones, so the fields do too.
        var ordered: std.ArrayList(definition.Declaration) = .empty;
        for ([_]mods.Kind{ .fixed, .variable }) |kind| {
            try file.print(",\"{s}\":[", .{@tagName(kind)});
            var listed: usize = 0;
            for (declarations.items) |declaration| {
                if (declaration.kind != kind) continue;
                try ordered.append(allocator, declaration);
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
        // The shared options state no decoys and no identity policy; a file may state either,
        // by its values or as null.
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
        // A failing trial is named by its file.
        errdefer std.debug.print("definition: {s}\n", .{json.written()});

        var cursor = cli.Args.init(args.items);
        var options = command.SetOptions{};
        while (cursor.next()) |arg| try options.take(arg, &cursor, null);
        var from_options: ?definition.Definition = null;
        const request = options.finish(allocator, std.testing.io, &from_options, .set, null);

        var diagnostic: DocumentDiagnostic = .{};
        const from_file = definition.parse(allocator, json.written(), &diagnostic);

        if (without_these) |made| {
            const optioned = (try request).definition;
            try expectSameDefinition(&made, optioned);
            try std.testing.expect(optioned.decoys == null and optioned.identity == null);
            // Equal definitions give equal text.
            try std.testing.expectEqualStrings(try canonicalText(allocator, &made), try canonicalText(allocator, optioned));
        } else |err| try std.testing.expectError(err, request);
        if (expected) |made| {
            accepted += 1;
            const parsed = try from_file;
            try expectSameDefinition(&made, &parsed);
            try std.testing.expectEqual(made.decoys, parsed.decoys);
            try std.testing.expectEqual(made.identity, parsed.identity);
            // The canonical text reads back to an equal definition, which writes the same text.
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
            // A setting the options share is refused by them with the same error.
            if (without_these) |_| {} else |shared| try std.testing.expectEqual(shared, err);
            var path_buffer: [64]u8 = undefined;
            const path = if (fault.parent) |parent| try std.fmt.bufPrint(&path_buffer, "{s}.{s}", .{ parent, fault.key }) else fault.key;
            try std.testing.expectEqualStrings(path, diagnostic.field().?);
            try std.testing.expectEqualStrings(fault.message, diagnostic.message.?);
        }
    }
    // Both outcomes are common.
    std.testing.expect(refused > 500 and accepted > 500) catch |err| {
        std.debug.print("refused {d}, accepted {d}\n", .{ refused, accepted });
        return err;
    };
}

test "[integration] - [digest]: a definition file reproduces the rows of the equivalent options" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "semi.json",
        .data =
        \\{"schema":"zpx.definition.v3","specificity":"semi","missed":1,"length":{"min":2,"max":5},
        \\ "rule":{"schema":"zpx.rule.v1","name":"after-k","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"K"}}
        ,
    });
    const definition_path = try directory.dir.realPathFileAlloc(std.testing.io, "semi.json", std.testing.allocator);
    defer std.testing.allocator.free(definition_path);

    var args = cli.Args.init(&.{ "tests/data/digest.fa", "--definition", definition_path });
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    _ = try digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, null);
    try std.testing.expectEqualStrings(@embedFile("golden/digest/semi.tsv"), rowsOf(writer.buffered()));
    // The rule file's rule is written under its own name.
    try std.testing.expect(std.mem.startsWith(u8, writer.buffered(), "#{\"schema\":\"zpx.definition.v3\",\"rule\":{\"schema\":\"zpx.rule.v1\",\"name\":\"after-k\",\"kind\":\"pockets\","));

    for ([_][]const []const u8{
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--digest", "trypsin" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--missed", "1" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--specificity", "full" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--initiator-met" },
        &.{ "tests/data/digest.fa", "--definition", definition_path, "--cut-after", "K" },
    }) |conflict| {
        var conflict_args = cli.Args.init(conflict);
        var conflict_writer = std.Io.Writer.fixed(&buffer);
        try std.testing.expectError(error.ConflictingDefinition, digest_command.run(std.testing.allocator, std.testing.io, &conflict_args, &conflict_writer, null));
        try std.testing.expectEqualStrings("", conflict_writer.buffered());
    }
}

test "[unit] - [windows]: emits the expected window order with length filtering" {
    const sites = [_]usize{ 3, 6, 9 };
    var cursor = try cleavage.WindowCursor.init(&sites, 12, 2, 3, 9);
    const expected = [_]cleavage.Window{
        .{ .start = 0, .end = 3, .missed = 0 },
        .{ .start = 0, .end = 6, .missed = 1 },
        .{ .start = 0, .end = 9, .missed = 2 },
        .{ .start = 3, .end = 6, .missed = 0 },
        .{ .start = 3, .end = 9, .missed = 1 },
        .{ .start = 3, .end = 12, .missed = 2 },
        .{ .start = 6, .end = 9, .missed = 0 },
        .{ .start = 6, .end = 12, .missed = 1 },
        .{ .start = 9, .end = 12, .missed = 0 },
    };
    for (expected) |window| {
        try std.testing.expectEqual(window, cursor.next() orelse return error.MissingWindow);
    }
    try std.testing.expect(cursor.next() == null);
    try std.testing.expectEqual(expected.len, try cleavage.countBoundaryWindows(&.{ 0, 3, 6, 9, 12 }, 2, 3, 9, false));
}

test "[failure] - [windows]: rejects zero and inverted length filters" {
    const cases = [_]struct { min: usize, max: usize }{
        .{ .min = 0, .max = 1 },
        .{ .min = 2, .max = 1 },
    };
    for (cases) |case| {
        try std.testing.expectError(error.InvalidLength, cleavage.WindowCursor.init(&.{}, 1, 0, case.min, case.max));
        try std.testing.expectError(error.InvalidLength, cleavage.countBoundaryWindows(&.{ 0, 1 }, 0, case.min, case.max, false));
    }
}

test "[edge] - [windows]: preserves spans near the coordinate limit" {
    const limit = std.math.maxInt(usize);
    const sites = [_]usize{ limit - 3, limit - 1 };
    const cases = [_]struct {
        min: usize,
        max: usize,
        expected: []const cleavage.Window,
    }{
        .{ .min = 2, .max = 2, .expected = &.{.{ .start = limit - 3, .end = limit - 1, .missed = 0 }} },
        .{ .min = limit, .max = limit, .expected = &.{.{ .start = 0, .end = limit, .missed = 2 }} },
        .{ .min = limit - 2, .max = limit - 1, .expected = &.{.{ .start = 0, .end = limit - 1, .missed = 1 }} },
    };
    for (cases) |case| {
        var cursor = try cleavage.WindowCursor.init(&sites, limit, limit, case.min, case.max);
        for (case.expected) |expected| {
            try std.testing.expectEqual(expected, cursor.next() orelse return error.MissingWindow);
        }
        try std.testing.expect(cursor.next() == null);
        try std.testing.expect(cursor.next() == null);
        try std.testing.expectEqual(case.expected.len, try cleavage.countBoundaryWindows(&.{ 0, sites[0], sites[1], limit }, limit, case.min, case.max, false));
    }
}

// --- FASTA and output failure paths ---

test "[integration] - [digest]: preserves duplicate records and normalizes sequence lines" {
    var reader = std.Io.Reader.fixed(VALID_FIXTURE);
    var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
    defer fasta_reader.deinit();

    var output_buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const stats = try digest.runReader(std.testing.allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve("lys-c") }, null)), .tsv, &writer);

    try std.testing.expectEqual(digest.Counts{ .records = 4, .residues = 19, .sites = 4, .occurrences = 7 }, stats);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tstart\tend\tmissed\tpeptide\n" ++
            "0\talpha\t0\t2\t0\tMK\n" ++
            "0\talpha\t2\t4\t0\tWK\n" ++
            "0\talpha\t4\t9\t0\tRPAAK\n" ++
            "2\tlowercase\t0\t3\t0\tAAK\n" ++
            "2\tlowercase\t3\t5\t0\tRP\n" ++
            "3\tlowercase\t0\t3\t0\tAAK\n" ++
            "3\tlowercase\t3\t5\t0\tRP\n",
        rowsOf(writer.buffered()),
    );
}

test "[integration] - [digest]: emits one FASTA record per accepted occurrence" {
    var reader = std.Io.Reader.fixed(">protein description\nAAKRR\n");
    var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
    defer fasta_reader.deinit();

    var output_buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    const stats = try digest.runReader(std.testing.allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline"), .missed = 1, .length = .{ .min = 1, .max = 5 } }, null)), .fasta, &writer);

    try std.testing.expectEqual(digest.Counts{ .records = 1, .residues = 5, .sites = 2, .occurrences = 5 }, stats);
    try std.testing.expectEqualStrings(
        ">protein\nAAK\n" ++
            ">protein\nAAKR\n" ++
            ">protein\nR\n" ++
            ">protein\nRR\n" ++
            ">protein\nR\n",
        writer.buffered(),
    );
}

test "[integration] - [digest]: propagates failures in the definition line, header, rows, and count output" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline") }, null);
    var line_buffer: [512]u8 = undefined;
    var line_writer = std.Io.Writer.fixed(&line_buffer);
    try definition.writeLine(&set, &line_writer);
    const line = line_writer.buffered();
    // A writer that fills inside the definition line, the header, or the rows.
    const cases = [_]struct { format: digest.Format, capacity: usize }{
        .{ .format = .tsv, .capacity = 32 },
        .{ .format = .tsv, .capacity = line.len + 32 },
        .{ .format = .tsv, .capacity = line.len + 80 },
        .{ .format = .fasta, .capacity = 16 },
        .{ .format = .count, .capacity = 8 },
    };
    for (cases) |case| {
        var reader = std.Io.Reader.fixed(">protein\nAAKRR\n");
        var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
        defer fasta_reader.deinit();

        var output_buffer: [1024]u8 = undefined;
        var writer = std.Io.Writer.fixed(output_buffer[0..case.capacity]);
        try std.testing.expectError(error.WriteFailed, digest.runReader(std.testing.allocator, &fasta_reader, &set, case.format, &writer));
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
        // Partial output is for the caller to discard, but it is never more than a prefix.
        try std.testing.expect(writer.buffered().len <= case.capacity);
        try std.testing.expect(std.mem.startsWith(u8, expected, writer.buffered()));
    }
}

fn runDigestWithAllocator(allocator: std.mem.Allocator, format: digest.Format) !void {
    var reader = std.Io.Reader.fixed(">protein description\nAAKRR\n>second\n" ++ "KR" ** 128 ++ "\n");
    var fasta_reader = fasta.Reader.init(allocator, &reader, 0, .strict);
    defer fasta_reader.deinit();

    var output_buffer: [32768]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    _ = try digest.runReader(allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline"), .missed = 1, .length = .{ .min = 1, .max = 8 } }, null)), format, &writer);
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

test "[failure] - [digest command]: a protein whose mass sum overflows names its record" {
    // A fixed modification of 10^9 Da on W makes the second protein weigh more than 2^64 nDa.
    var args = cli.Args.init(&.{ "tests/data/mass-overflow.fa", "--digest", "trypsin", "--fixed", "[+1000000000]@W", "--mass", "1:" });
    var buffer: [512]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var diagnostic: command.Diagnostic = .{};
    try std.testing.expectError(error.InputTooLarge, digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, &diagnostic));
    try std.testing.expectEqualStrings("tests/data/mass-overflow.fa", diagnostic.source.?);
    try std.testing.expectEqual(@as(?usize, 1), diagnostic.record);
}

fn runCustomFileWithAllocator(
    allocator: std.mem.Allocator,
    input_path: []const u8,
    rule_path: []const u8,
    format: []const u8,
    sites: usize,
) !void {
    const inspection = std.mem.eql(u8, format, "explain");
    var args = cli.Args.init(if (inspection)
        &.{ "--explain", "--rule-file", rule_path }
    else
        &.{ input_path, "--rule-file", rule_path, "--format", format });
    var output_buffer: [2048]u8 = undefined;
    var writer = std.Io.Writer.fixed(&output_buffer);
    var diagnostic: command.Diagnostic = .{};
    if (inspection) {
        try rules_command.run(allocator, std.testing.io, &args, &writer, &diagnostic);
    } else {
        const counts = try digest_command.run(allocator, std.testing.io, &args, &writer, &diagnostic);
        try std.testing.expectEqual(digest.Counts{
            .records = 3,
            .residues = 11,
            .sites = sites,
            .occurrences = sites + 2,
        }, counts);
    }
    try std.testing.expect(writer.buffered().len != 0);
}

test "[integration] - [custom rule file]: preserves allocation errors and frees command state" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "input.fa",
        .data = ">protein\nAKPAKAA\n>empty\n>second\nMRKP\n",
    });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = "" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);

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
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = case.document });
        for ([_][]const u8{ "count", "tsv", "fasta", "explain" }) |format| {
            try std.testing.checkAllAllocationFailures(
                std.testing.allocator,
                runCustomFileWithAllocator,
                .{ input_path, rule_path, format, case.sites },
            );
        }
    }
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
        try std.testing.expectEqualStrings(expected, rowsOf(writer.buffered()));
        try std.testing.expectEqual(fasta.Location{ .line = 4, .column = 3, .byte = null }, fasta_reader.failure().?);
    }
}

test "[integration] - [digest]: rejects malformed later records without a success count" {
    const cases = [_]struct { tail: []const u8, err: anyerror, valid_header: bool = false }{
        .{ .tail = ">\r\nKKKK\r\n", .err = error.EmptyIdentifier },
        .{ .tail = "> \t\r\nKKKK", .err = error.EmptyIdentifier },
        .{ .tail = ">bad\x00id\nAK\n", .err = error.InvalidIdentifierByte },
        .{ .tail = ">bad\x7fid\nAK\n", .err = error.InvalidIdentifierByte },
        .{ .tail = ">bad\nAC*\n", .err = error.InvalidSequenceByte, .valid_header = true },
        .{ .tail = ">bad\nAC D\n", .err = error.InvalidSequenceByte, .valid_header = true },
        .{ .tail = ">bad\nAC1\n", .err = error.InvalidSequenceByte, .valid_header = true },
    };
    for (cases) |case| {
        for ([_][]const u8{ "", ">empty\n" }) |separator| {
            for ([_]digest.Format{ .count, .tsv, .fasta }) |format| {
                var input: [128]u8 = undefined;
                const bytes = try std.fmt.bufPrint(&input, ">first\nAK\n{s}{s}", .{ separator, case.tail });
                var reader = std.Io.Reader.fixed(bytes);
                var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
                defer fasta_reader.deinit();

                var output_buffer: [1024]u8 = undefined;
                var writer = std.Io.Writer.fixed(&output_buffer);
                try std.testing.expectError(case.err, digest.runReader(std.testing.allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline") }, null)), format, &writer));
                const expected = if (separator.len == 0 and !case.valid_header) "" else switch (format) {
                    .forms => unreachable,
                    .count => "",
                    .fasta => ">first\nAK\n",
                    .tsv => "record\tidentifier\tstart\tend\tmissed\tpeptide\n0\tfirst\t0\t2\t0\tAK\n",
                };
                try std.testing.expectEqualStrings(expected, rowsOf(writer.buffered()));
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
            var reader = std.Io.Reader.fixed(case.input);
            var fasta_reader = fasta.Reader.init(std.testing.allocator, &reader, 0, .strict);
            defer fasta_reader.deinit();
            var output_buffer: [1024]u8 = undefined;
            var writer = std.Io.Writer.fixed(&output_buffer);
            const counts = try digest.runReader(std.testing.allocator, &fasta_reader, &(try definition.init(.{ .rule = try rules.resolve("trypsin-no-proline"), .length = .{ .min = 3 } }, null)), format, &writer);
            try std.testing.expectEqual(digest.Counts{ .records = case.records, .residues = case.residues }, counts);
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

// --- Profile and custom rule behavior ---

test "[integration] - [digest profiles]: preserves semantic rule differences" {
    const cases = [_]struct { name: []const u8, sequence: []const u8, sites: []const usize }{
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
        var sites: [32]usize = undefined;
        const profile = try rules.resolve(case.name);
        const count = cleavage.findSites(profile.rule, case.sequence, &sites);
        try std.testing.expectEqualSlices(usize, case.sites, sites[0..count]);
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
        const resolved = try rules.resolve(name);
        for (sequences) |sequence| try expectSitePrefixes(resolved, sequence);

        for ([_]usize{ 30, 31, 32, 62, 63, 64 }) |cut_index| {
            for ([_][]const u8{ "AKA", "ARA", "AXA", "AKP", "ARP", "AXP", "WKP", "MRP" }) |context| {
                var sequence: [96]u8 = @splat('A');
                @memcpy(sequence[cut_index - 1 ..][0..context.len], context);
                try expectSitePrefixes(resolved, &sequence);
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
            digest.Counts{ .records = 3, .residues = 23, .sites = case.sites, .occurrences = case.peptides },
            stats,
        );
    }
}

test "[integration] - [digest profiles]: executes promoted source rules" {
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
        .{ .name = "granzyme-b", .sequence = "IEPDA", .sites = &.{4} },
        .{ .name = "caspase-1", .sequence = "FAHDAA", .sites = &.{4} },
        .{ .name = "caspase-2", .sequence = "DVADAA", .sites = &.{4} },
        .{ .name = "caspase-3", .sequence = "DMQDAA", .sites = &.{4} },
        .{ .name = "caspase-4", .sequence = "LEVDAA", .sites = &.{4} },
        .{ .name = "caspase-5", .sequence = "LEHDA", .sites = &.{4} },
        .{ .name = "caspase-6", .sequence = "VEHDAA", .sites = &.{4} },
        .{ .name = "caspase-7", .sequence = "DEVDAA", .sites = &.{4} },
        .{ .name = "caspase-8", .sequence = "IETDA", .sites = &.{4} },
        .{ .name = "caspase-9", .sequence = "LEHDA", .sites = &.{4} },
        .{ .name = "caspase-10", .sequence = "IEADA", .sites = &.{4} },
        .{ .name = "hydroxylamine", .sequence = "ANGAA", .sites = &.{2} },
        .{ .name = "lysarginase", .sequence = "AKAA", .sites = &.{1} },
        .{ .name = "lys-n-before-k", .sequence = "AKA", .sites = &.{1} },
        .{ .name = "neutrophil-elastase-after-av", .sequence = "AVAA", .sites = &.{ 1, 2, 3 } },
        .{ .name = "ntcb-before-c", .sequence = "AACA", .sites = &.{2} },
        .{ .name = "pepsin-ph2-start-anchored", .sequence = "AALQ", .sites = &.{2} },
        .{ .name = "pepsin-1-3", .sequence = "AAAFLA", .sites = &.{ 3, 4 } },
        .{ .name = "proline-endopeptidase-classic", .sequence = "AKPA", .sites = &.{3} },
        .{ .name = "proline-endopeptidase", .sequence = "APAA", .sites = &.{} },
        .{ .name = "proline-endopeptidase-with-hkr", .sequence = "APAA", .sites = &.{2} },
        .{ .name = "proline-endopeptidase", .sequence = "KPPA", .sites = &.{} },
        .{ .name = "proline-endopeptidase-with-hkr", .sequence = "KPPA", .sites = &.{ 2, 3 } },
        .{ .name = "proteinase-k-after-aefiltvwy", .sequence = "AKFQ", .sites = &.{ 1, 3 } },
        .{ .name = "staphylococcal-peptidase-after-non-e", .sequence = "AEEA", .sites = &.{2} },
        .{ .name = "thermolysin", .sequence = "AAFA", .sites = &.{ 1, 2, 3 } },
        .{ .name = "thrombin", .sequence = "GRG", .sites = &.{2} },
        .{ .name = "trypsin-low", .sequence = "AKRA", .sites = &.{ 2, 3 } },
        .{ .name = "trypsin-low", .sequence = "WKP", .sites = &.{} },
        .{ .name = "unspecific-cleavage", .sequence = "ABCD", .sites = &.{ 1, 2, 3 } },
        .{ .name = "no-cleavage", .sequence = "AKRPA", .sites = &.{} },
    };

    for (cases) |case| {
        const profile = try rules.resolve(case.name);
        var sites: [32]usize = undefined;
        const count = cleavage.findSites(profile.rule, case.sequence, &sites);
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
        .{ .name = "caspase-8", .positive = "IETDA", .site = 4, .negative = &.{"IETEA"} },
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
        const count = cleavage.findSites(profile.rule, case.positive, &sites);
        try std.testing.expectEqualSlices(usize, &.{case.site}, sites[0..count]);
        for (case.negative) |sequence| {
            try std.testing.expectEqual(@as(usize, 0), cleavage.findSites(profile.rule, sequence, &sites));
        }
        // Each positive fixture is the shortest context needed for its one cut.
        for (0..case.positive.len) |length| {
            try std.testing.expectEqual(@as(usize, 0), cleavage.findSites(profile.rule, case.positive[0..length], &sites));
        }
        for (1..case.positive.len) |start| {
            try std.testing.expectEqual(@as(usize, 0), cleavage.findSites(profile.rule, case.positive[start..], &sites));
        }
    }
}

test "[integration] - [caspase-8]: blocks the source rule excluded following residues" {
    const profile = try rules.resolve("caspase-8");
    for ("IL") |first| {
        var sequence = "IETDA".*;
        sequence[0] = first;
        for ('A'..'Z' + 1) |residue| {
            sequence[4] = @intCast(residue);
            var sites: [5]usize = undefined;
            const found = cleavage.findSites(profile.rule, &sequence, &sites);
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
    const found = cleavage.findSites(compiled, sequence, &actual);
    try std.testing.expectEqualSlices(usize, expected[0..count], actual[0..found]);
}

test "[integration] - [custom rule file]: generated contexts match independent predicates" {
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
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
        errdefer std.debug.print("seed={d}, iteration={d}, rule={s}\n", .{ std.testing.random_seed, iteration, document });
        var owned = try rules.file.compile(std.testing.allocator, document, null);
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
        var owned = try rules.file.compile(std.testing.allocator, case.document, null);
        defer owned.deinit();
        var sites: [16]usize = undefined;
        const count = cleavage.findSites(owned.rule, case.sequence, &sites);
        try std.testing.expectEqualSlices(usize, case.sites, sites[0..count]);
    }
}

test "[integration] - [custom rule file]: fixed contexts execute through the digest kernel" {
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
    var owned = try rules.file.compile(std.testing.allocator, document, null);
    defer owned.deinit();

    const profile = owned.profile();
    var sites: [16]usize = undefined;
    const count = cleavage.findSites(profile.rule, "DMQDA", &sites);
    try std.testing.expectEqualSlices(usize, &.{4}, sites[0..count]);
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
        var owned = try rules.file.compile(std.testing.allocator, document, null);
        defer owned.deinit();
        var sites: [3]usize = undefined;
        const count = cleavage.findSites(owned.rule, "WKP", &sites);
        try std.testing.expectEqualSlices(usize, case.wkp_sites, sites[0..count]);
        try std.testing.expectEqual(@as(usize, 0), cleavage.findSites(owned.rule, "AKP", &sites));
        const ordinary_count = cleavage.findSites(owned.rule, "AKA", &sites);
        try std.testing.expectEqualSlices(usize, &.{2}, sites[0..ordinary_count]);
    }
}

test "[integration] - [profile inspection]: emits only rule source fields" {
    var catalog_buffer: [32768]u8 = undefined;
    var catalog = std.Io.Writer.fixed(&catalog_buffer);
    try rules_job.writeCatalog(&catalog);
    var profiles = std.mem.splitScalar(u8, catalog.buffered(), '\n');
    _ = profiles.next();

    while (profiles.next()) |row| {
        if (row.len == 0) continue;
        const name = row[0 .. std.mem.indexOfScalar(u8, row, '\t') orelse return error.TestUnexpectedResult];
        var buffer: [8192]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        try rules_job.writeExplanation(&writer, try rules.resolve(name), null);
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
            const end = std.mem.indexOf(u8, line, ": ") orelse return error.TestUnexpectedResult;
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
    var owned = try rules.file.compile(std.testing.allocator, &document, null);
    defer owned.deinit();
    @memset(&document, 0xdd);

    var sites: [8]usize = undefined;
    const count = cleavage.findSites(owned.rule, "AKADKA", &sites);
    try std.testing.expectEqualSlices(usize, &.{2}, sites[0..count]);
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try rules_job.writeExplanation(&writer, owned.profile(), null);
    try std.testing.expect(std.mem.startsWith(u8, writer.buffered(), "profile: owned\nrule:\n  kind: context\n"));
}

test "[unit] - [definition file]: an explanation writes every setting once, modifications and strict sites included" {
    var args = cli.Args.init(&.{ "--explain", "--definition", "tests/data/digest-definition-strict.json" });
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try rules_command.run(std.testing.allocator, std.testing.io, &args, &writer, null);
    try std.testing.expect(std.mem.endsWith(u8, writer.buffered(), "  variable: [Oxidation]@M\n  max_variable: 1\n  strict_sites: true\n"));
    // The definition's own settings replace the lines about settings chosen per run.
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, writer.buffered(), "specificity:"));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, writer.buffered(), "missed:"));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, writer.buffered(), "length:"));
}

test "[failure] - [custom rule file]: refuses a catalog profile's name, and a comparison of two rules with one name" {
    for ([_][]const u8{ "trypsin", "custom" }) |name| {
        const document = try std.fmt.allocPrint(std.testing.allocator,
            \\{{"schema":"zpx.rule.v1","name":"{s}","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"K"}}
        , .{name});
        defer std.testing.allocator.free(document);
        var diagnostic: DocumentDiagnostic = .{};
        try std.testing.expectError(error.InvalidRuleFile, rules.file.compile(std.testing.allocator, document, &diagnostic));
        try std.testing.expectEqualStrings("name", diagnostic.field().?);
    }
    var source = std.Io.Reader.fixed(">p\nAAKAARAAKPAA\n");
    var reader = fasta.Reader.init(std.testing.allocator, &source, 0, .strict);
    defer reader.deinit();
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const trypsin = try rules.resolve("trypsin");
    try std.testing.expectError(error.SameRuleNames, compare.compareReader(std.testing.allocator, &reader, trypsin, trypsin, .tsv, &writer));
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
        var owned = rules.file.compile(std.testing.allocator, document, null) catch |err| {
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
        try std.testing.expectError(error.InvalidRuleFile, rules.file.compile(std.testing.allocator, document, &diagnostic));
        try std.testing.expectEqualStrings(case.field, diagnostic.field().?);
        try std.testing.expectEqualStrings(case.message, diagnostic.message.?);
        try std.testing.expectEqual(case.truncated, diagnostic.field_truncated);
        try std.testing.expect(diagnostic.cause == null);
        try std.testing.expectError(error.InvalidRuleFile, rules.file.compile(std.testing.allocator, document, null));
    }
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
        var owned = rules.file.compile(std.testing.allocator, writer.buffered(), &diagnostic) catch |err| {
            if (case.valid) return err;
            try std.testing.expectEqual(error.InvalidRuleFile, err);
            try std.testing.expect(diagnostic.field() != null);
            try std.testing.expect(diagnostic.message != null);
            continue;
        };
        defer owned.deinit();
        try std.testing.expect(case.valid);
        try std.testing.expectEqual(case.alternatives, owned.rule.context.alternatives.len);
        try std.testing.expectEqualStrings(name[0..case.name_bytes], owned.label);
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

// --- Catalog rule oracles ---

test "[property] - [rule catalog]: source variants share internal cuts on literal residues" {
    const pairs = [_][2][]const u8{
        .{ "trypsin-no-proline", "trypsin-simple" },
        .{ "lys-c", "lys-c-followed-by-residue" },
        .{ "iodosobenzoate", "iodosobenzoate-followed-by-residue" },
    };
    for (pairs) |pair| {
        const left = try rules.resolve(pair[0]);
        const right = try rules.resolve(pair[1]);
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
                const left_count = cleavage.findSites(left.rule, sequence[0..length], &left_sites);
                const right_count = cleavage.findSites(right.rule, sequence[0..length], &right_sites);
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
            try expectResiduePrefixes(resolved, case.direction, case.cut, case.restrict, sequence);
        }
    }
}

test "[integration] - [rule catalog]: fixed context and no-cleavage rules preserve boundaries" {
    const formic = try rules.resolve("formic-acid");
    const proline = try rules.resolve("proline-endopeptidase");
    const no_cleavage = try rules.resolve("no-cleavage");
    try expectContextPrefixes(formic, "ADBXXDPA", scalarFormicSites);
    try expectContextPrefixes(proline, "AKPAPHRXAP", scalarProlineEndopeptidaseSites);

    var sites: [64]usize = undefined;
    for (0..6) |length| {
        const sequence = "AKRPA"[0..@min(length, 5)];
        const count = cleavage.findSites(no_cleavage.rule, sequence, &sites);
        try std.testing.expectEqual(@as(usize, 0), count);
    }

    var count = cleavage.findSites(formic.rule, "ADBXXDPA", &sites);
    try std.testing.expectEqualSlices(usize, &.{ 2, 3, 4, 5 }, sites[0..count]);

    count = cleavage.findSites(proline.rule, "AKPAPHRXAP", &sites);
    try std.testing.expectEqualSlices(usize, &.{ 3, 8 }, sites[0..count]);

    count = cleavage.findSites(no_cleavage.rule, "AKRPA", &sites);
    try std.testing.expectEqual(@as(usize, 0), count);
}

test "[integration] - [unspecific-cleavage]: retains the command missed-cleavage limit" {
    const cases = [_]struct { missed: usize, peptides: usize }{
        .{ .missed = 0, .peptides = 0 },
        .{ .missed = 1, .peptides = 3 },
        .{ .missed = 2, .peptides = 5 },
        .{ .missed = std.math.maxInt(usize), .peptides = 5 },
    };
    for (cases) |case| {
        var input = std.Io.Reader.fixed(">protein\nACDE\n");
        var reader = fasta.Reader.init(std.testing.allocator, &input, 0, .strict);
        defer reader.deinit();
        var buffer: [128]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        const counts = try digest.runReader(std.testing.allocator, &reader, &(try definition.init(.{ .rule = try rules.resolve("unspecific-cleavage"), .missed = case.missed, .length = .{ .min = 2, .max = 3 } }, null)), .count, &writer);
        try std.testing.expectEqual(digest.Counts{
            .records = 1,
            .residues = 4,
            .sites = 3,
            .occurrences = case.peptides,
        }, counts);
    }
}

test "[unit] - [trypsin rules]: positive branches and exception precedence are distinct" {
    const plain = try rules.resolve("trypsin");
    const exceptions = try rules.resolve("trypsin-with-exceptions");
    const cases = [_]struct {
        sequence: []const u8,
        plain_sites: []const usize,
        exception_sites: []const usize,
    }{
        .{ .sequence = "WKP", .plain_sites = &.{2}, .exception_sites = &.{2} },
        .{ .sequence = "MRP", .plain_sites = &.{2}, .exception_sites = &.{2} },
        .{ .sequence = "CKD", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "DKD", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "CKH", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "CKY", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "CRK", .plain_sites = &.{2}, .exception_sites = &.{} },
        .{ .sequence = "RRH", .plain_sites = &.{ 1, 2 }, .exception_sites = &.{1} },
        .{ .sequence = "RRR", .plain_sites = &.{ 1, 2 }, .exception_sites = &.{1} },
        .{ .sequence = "AAKR", .plain_sites = &.{3}, .exception_sites = &.{3} },
    };
    for (cases) |case| {
        var plain_sites: [8]usize = undefined;
        var exception_sites: [8]usize = undefined;
        const plain_count = cleavage.findSites(plain.rule, case.sequence, &plain_sites);
        const exception_count = cleavage.findSites(exceptions.rule, case.sequence, &exception_sites);
        try std.testing.expectEqualSlices(usize, case.plain_sites, plain_sites[0..plain_count]);
        try std.testing.expectEqualSlices(usize, case.exception_sites, exception_sites[0..exception_count]);
    }
}

test "[integration] - [custom rule]: compiles after and before residue programs" {
    const after = try rules.compileCustom("KR", "", "P");
    var after_sites: [16]usize = undefined;
    const after_count = cleavage.findSites(after.rule, "AKPRAKR", &after_sites);
    try std.testing.expectEqualSlices(usize, &.{ 4, 6 }, after_sites[0..after_count]);

    const before = try rules.compileCustom("", "DP", "P");
    var before_sites: [16]usize = undefined;
    const before_count = cleavage.findSites(before.rule, "ADPA", &before_sites);
    try std.testing.expectEqualSlices(usize, &.{1}, before_sites[0..before_count]);
    try std.testing.expectEqualStrings("custom", before.canonical_id);
}

/// Sites by the rule's definition, one bond at a time, sharing no code with the kernels.
fn oracleSites(rule: rules.Rule, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var bond: usize = 1;
    while (bond < sequence.len) : (bond += 1) {
        const site = switch (rule) {
            .no_cleavage => false,
            .pockets => |pockets| switch (pockets.direction) {
                .after => setHas(pockets.cut, sequence[bond - 1]) and !setHas(pockets.restrict, sequence[bond]),
                .before => setHas(pockets.cut, sequence[bond]) and !setHas(pockets.restrict, sequence[bond]),
            },
            .context => |context| oracleContext(context, sequence, bond),
        };
        if (site) {
            out[count] = bond;
            count += 1;
        }
    }
    return count;
}

fn oracleContext(rule: rules.ContextRule, sequence: []const u8, bond: usize) bool {
    for (rule.reject) |pattern| {
        if (oraclePattern(pattern, sequence, bond)) return false;
    }
    alternatives: for (rule.alternatives) |alternative| {
        if (!oraclePattern(alternative.match, sequence, bond)) continue;
        for (alternative.reject) |pattern| {
            if (oraclePattern(pattern, sequence, bond)) continue :alternatives;
        }
        return true;
    }
    return false;
}

fn oraclePattern(pattern: rules.Pattern, sequence: []const u8, bond: usize) bool {
    if (pattern.before.len > bond or pattern.after.len > sequence.len - bond) return false;
    if (pattern.anchor == .start and pattern.before.len != bond) return false;
    for (pattern.before, 0..) |set, distance| {
        if (!setHas(set, sequence[bond - 1 - distance])) return false;
    }
    for (pattern.after, 0..) |set, distance| {
        if (!setHas(set, sequence[bond + distance])) return false;
    }
    return true;
}

fn setHas(set: ResidueSet, byte: u8) bool {
    if (byte < 'A' or byte > 'Z') return false;
    return (set.bits >> @intCast(byte - 64)) & 1 == 1;
}

/// The letters a rule mentions, so random sequences can be dense in them.
fn ruleLetters(rule: rules.Rule, letters: *[26]u8) []const u8 {
    var seen = ResidueSet{};
    rule.forEachSet(&seen, struct {
        fn add(into: *ResidueSet, from: ResidueSet) void {
            into.bits |= from.bits;
        }
    }.add);
    var len: usize = 0;
    for ('A'..'Z' + 1) |letter| {
        if (setHas(seen, @intCast(letter))) {
            letters[len] = @intCast(letter);
            len += 1;
        }
    }
    return letters[0..len];
}

test "[property] - [every profile]: sites match the definition on random sequences" {
    var prng = std.Random.DefaultPrng.init(0xe2e2);
    const random = prng.random();
    var checked: usize = 0;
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
                // Mostly the letters the rule mentions, sometimes any letter.
                byte.* = if (round % 3 != 0 and mentioned.len > 0 and random.uintLessThan(usize, 8) != 0)
                    mentioned[random.uintLessThan(usize, mentioned.len)]
                else
                    'A' + random.uintLessThan(u8, 26);
            }
            const want = oracleSites(profile.rule, sequence[0..len], &expected);
            const got = cleavage.findSites(profile.rule, sequence[0..len], &actual);
            std.testing.expectEqualSlices(usize, expected[0..want], actual[0..got]) catch |err| {
                std.debug.print("profile {s}, sequence {s}\n", .{ name, sequence[0..len] });
                return err;
            };
        }
        checked += 1;
    }
    try std.testing.expectEqual(@as(usize, 73), checked);
}

test "[property] - [span API]: prepare, sites, count, and cursor match the reference for every sequence" {
    // After K on every sequence over A, K, and M up to length 6: every site layout, with and without a leading M.
    const profile = try rules.compileCustom("K", "", "");
    var sequence: [6]u8 = undefined;
    var expected_sites: [6]usize = undefined;
    var expected: [64]cleavage.Window = undefined;
    for (0..7) |length| {
        var code: usize = 0;
        while (code < std.math.pow(usize, 3, length)) : (code += 1) {
            var rest = code;
            for (sequence[0..length]) |*residue| {
                residue.* = "AKM"[rest % 3];
                rest /= 3;
            }
            var site_count: usize = 0;
            for (1..@max(length, 1)) |bond| {
                if (sequence[bond - 1] == 'K') {
                    expected_sites[site_count] = bond;
                    site_count += 1;
                }
            }
            for ([_]cleavage.Specificity{ .full, .semi, .none }) |specificity| {
                for ([_]bool{ false, true }) |initiator_met| {
                    for ([_]usize{ 0, 1, 2 }) |missed| {
                        for ([_][2]usize{ .{ 1, std.math.maxInt(usize) }, .{ 1, 1 }, .{ 2, 3 }, .{ 3, 6 } }) |window| {
                            // Non-specific spans take no missed cleavages.
                            const set = try definition.init(.{
                                .rule = profile,
                                .specificity = specificity,
                                .missed = if (specificity == .none) null else missed,
                                .length = .{ .min = window[0], .max = window[1] },
                                .initiator_met = initiator_met,
                            }, null);
                            var spans = digest.Spans.init(std.testing.allocator, &set, .all);
                            defer spans.deinit();
                            try spans.prepare(sequence[0..length]);
                            try std.testing.expectEqualSlices(usize, expected_sites[0..site_count], spans.sites());
                            const initiator = cleavage.initiatorStart(initiator_met, sequence[0..length]);
                            const count = scalarSpans(specificity, initiator, expected_sites[0..site_count], length, missed, window[0], window[1], &expected);
                            try std.testing.expectEqual(count, try spans.count());
                            var cursor = try spans.cursor();
                            for (expected[0..count]) |span| {
                                try std.testing.expectEqual(span, cursor.next() orelse return error.MissingSpan);
                            }
                            try std.testing.expect(cursor.next() == null);
                        }
                    }
                }
            }
        }
    }
}

test "[unit] - [span API]: one engine reuses one buffer across proteins" {
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1 }, null);
    var spans = digest.Spans.init(std.testing.allocator, &set, .all);
    defer spans.deinit();
    try spans.prepare("AAKAAKAAR");
    try std.testing.expectEqualSlices(usize, &.{ 3, 6 }, spans.sites());
    try spans.prepare("");
    try std.testing.expectEqual(@as(usize, 0), try spans.count());
    var empty = try spans.cursor();
    try std.testing.expect(empty.next() == null);
    try spans.prepare("PEPK");
    try std.testing.expectEqual(@as(usize, 0), spans.sites().len);
    try std.testing.expectEqual(@as(usize, 1), try spans.count());
}

test "[property] - [mass window]: spans and counts match the reference filtered by summed masses" {
    // After K, over residues that include M (the initiator), X (no mass), and C (fixed modification).
    const profile = try rules.compileCustom("K", "", "");
    var prng = std.Random.DefaultPrng.init(0x3a55);
    const random = prng.random();
    const fixed = try residuesWith("[+57.021464]@C");
    var sequence: [14]u8 = undefined;
    var sites: [14]usize = undefined;
    var reference: [128]cleavage.Window = undefined;
    var expected: [128]cleavage.Window = undefined;
    for (0..6000) |round| {
        const length = random.uintLessThan(usize, sequence.len + 1);
        // Mostly residues with masses; X in about one sequence in three.
        const alphabet: []const u8 = if (round % 3 == 0) "GKMCWX" else "GKMCW";
        for (sequence[0..length]) |*residue| residue.* = alphabet[random.uintLessThan(usize, alphabet.len)];
        var site_count: usize = 0;
        for (1..@max(length, 1)) |bond| {
            if (sequence[bond - 1] == 'K') {
                sites[site_count] = bond;
                site_count += 1;
            }
        }
        const residues = if (round % 2 == 0) fixed else mass.Residues.standard();
        const specificities = [_]cleavage.Specificity{ .full, .semi, .none };
        const specificity = specificities[(round / 3) % 3];
        const initiator_met = random.boolean();
        const missed_limits = [_]usize{ 0, 1, 2, std.math.maxInt(usize) };
        const missed = missed_limits[random.uintLessThan(usize, missed_limits.len)];
        const min_len = 1 + random.uintLessThan(usize, 3);
        const max_len = if (random.boolean()) std.math.maxInt(usize) else min_len + random.uintLessThan(usize, 8);
        const initiator = cleavage.initiatorStart(initiator_met, sequence[0..length]);
        const reference_count = scalarSpans(specificity, initiator, sites[0..site_count], length, missed, min_len, max_len, &reference);

        // Bounds at, just beside, and between the masses of the sequence's own spans hit every edge.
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
            // `maxInt` means no upper bound; as a lower bound it is out of range.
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
            if (peptide < window.min or peptide > window.max) continue;
            expected[count] = span;
            count += 1;
        }

        // The residue table is the test's own, to cover tables no modifications give.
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
        try std.testing.expectEqual(skipped, try spans.skipped());
        std.testing.expectEqual(count, try spans.count()) catch |err| {
            std.debug.print("{s} {s} missed {d} length {d}:{d} mass {d}:{d}\n", .{ sequence[0..length], @tagName(specificity), missed, min_len, max_len, window.min, window.max });
            return err;
        };
        var cursor = try spans.cursor();
        for (expected[0..count]) |span| {
            const got = cursor.next() orelse return error.MissingSpan;
            try std.testing.expectEqual(span, got);
            try std.testing.expectEqual(summedMass(residues, sequence[span.start..span.end]).?, spans.peptideMass(got));
        }
        try std.testing.expect(cursor.next() == null);

        // Without sites, a non-specific set gives the same spans and counts, no missed cleavages.
        if (specificity == .none) {
            var siteless = digest.Spans.init(std.testing.allocator, &set, .bounding);
            defer siteless.deinit();
            try siteless.prepare(sequence[0..length]);
            try std.testing.expectEqual(skipped, try siteless.skipped());
            try std.testing.expectEqual(count, try siteless.count());
            var spans_cursor = try siteless.cursor();
            for (expected[0..count]) |span| {
                const got = spans_cursor.next() orelse return error.MissingSpan;
                try std.testing.expectEqual(span.start, got.start);
                try std.testing.expectEqual(span.end, got.end);
                try std.testing.expectEqual(@as(usize, 0), got.missed);
            }
            try std.testing.expect(spans_cursor.next() == null);
            var ends = try siteless.massEndCursor();
            var at: usize = 0;
            while (ends.next()) |starts| at += starts.last + 1 - starts.first;
            try std.testing.expectEqual(count, at);
        }
    }
}

// The peptide's mass summed residue by residue, or null when a residue has none.
/// Residue masses with one fixed modification declaration applied.
fn residuesWith(declaration: []const u8) !mass.Residues {
    var plan = mods.Plan{};
    try plan.add(.fixed, declaration);
    return plan.residues();
}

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
    // A protein heavier than 2^64 nDa, from a residue near the limit, which no modification gives.
    var heavy = try definition.init(.{ .rule = profile, .mass = .{} }, null);
    heavy.residue_masses.masses['G' - 'A'] = std.math.maxInt(mass.Mass) / 2;
    var too_heavy = digest.Spans.init(std.testing.allocator, &heavy, .all);
    defer too_heavy.deinit();
    try too_heavy.prepare("GK");
    try std.testing.expectError(error.InputTooLarge, too_heavy.prepare("GGK"));
    // No upper bound, and a window below water that holds nothing.
    const unbounded = try definition.init(.{ .rule = profile, .mass = .{} }, null);
    var open = digest.Spans.init(std.testing.allocator, &unbounded, .all);
    defer open.deinit();
    try open.prepare("PEPTIDEKXAK");
    try std.testing.expectEqual(@as(usize, 1), try open.count());
    const below_water = try definition.init(.{ .rule = profile, .mass = .{ .max = mass.WATER - 1 } }, null);
    var empty = digest.Spans.init(std.testing.allocator, &below_water, .all);
    defer empty.deinit();
    try empty.prepare("PEPTIDEK");
    try std.testing.expectEqual(@as(usize, 0), try empty.count());
}

// The rows of `tsv` whose peptide's summed mass is in `window`, header included; counts the
// rows whose peptide has no mass in `skipped`.
fn filterRowsByMass(tsv: []const u8, window: mass.Window, residues: mass.Residues, out: *std.Io.Writer, skipped: *usize) !usize {
    var lines = std.mem.splitScalar(u8, rowsOf(tsv), '\n');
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
        if (peptide_mass < window.min or peptide_mass > window.max) continue;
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

    const base_args = [_][]const u8{ fasta_path, "--cut-after", "K", "--specificity", "semi", "--missed", "1", "--length", "2:9", "--initiator-met" };
    var unfiltered_buffer: [16384]u8 = undefined;
    var unfiltered_writer = std.Io.Writer.fixed(&unfiltered_buffer);
    var unfiltered_args = cli.Args.init(&base_args);
    _ = try digest_command.run(std.testing.allocator, std.testing.io, &unfiltered_args, &unfiltered_writer, null);

    const fixed = try residuesWith("[+57.021464]@C");
    const cases = [_]struct { mass: []const u8, fixed: ?[]const u8, window: mass.Window, residues: mass.Residues = .standard() }{
        .{ .mass = "400:800", .fixed = null, .window = .{ .min = 400_000_000_000, .max = 800_000_000_000 } },
        .{ .mass = "400:800", .fixed = "[+57.021464]@C", .window = .{ .min = 400_000_000_000, .max = 800_000_000_000 }, .residues = fixed },
        .{ .mass = "0:", .fixed = null, .window = .{} },
        .{ .mass = "700.5:", .fixed = "[+57.021464]@C", .window = .{ .min = 700_500_000_000 }, .residues = fixed },
    };
    for (cases) |case| {
        var expected_buffer: [16384]u8 = undefined;
        var expected_writer = std.Io.Writer.fixed(&expected_buffer);
        var skipped: usize = 0;
        const rows = try filterRowsByMass(unfiltered_writer.buffered(), case.window, case.residues, &expected_writer, &skipped);
        try std.testing.expect(rows > 0);
        try std.testing.expect(skipped > 0);

        var arg_values: [16][]const u8 = undefined;
        @memcpy(arg_values[0..base_args.len], &base_args);
        var len = base_args.len;
        arg_values[len] = "--mass";
        arg_values[len + 1] = case.mass;
        len += 2;
        if (case.fixed) |declaration| {
            arg_values[len] = "--fixed";
            arg_values[len + 1] = declaration;
            len += 2;
        }
        var buffer: [16384]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        var args = cli.Args.init(arg_values[0..len]);
        const counts = try digest_command.run(std.testing.allocator, std.testing.io, &args, &writer, null);
        try std.testing.expectEqualStrings(expected_writer.buffered(), rowsOf(writer.buffered()));
        try std.testing.expectEqual(rows, counts.occurrences);

        arg_values[len] = "--format";
        arg_values[len + 1] = "count";
        var count_args = cli.Args.init(arg_values[0 .. len + 2]);
        var count_buffer: [128]u8 = undefined;
        var count_writer = std.Io.Writer.fixed(&count_buffer);
        const count_only = try digest_command.run(std.testing.allocator, std.testing.io, &count_args, &count_writer, null);
        try std.testing.expectEqual(rows, count_only.occurrences);
        try std.testing.expectEqual(skipped, count_only.skipped);
        try std.testing.expectEqual(skipped, counts.skipped);
        var line_buffer: [160]u8 = undefined;
        const line = try std.fmt.bufPrint(&line_buffer, "records=4\tresidues={d}\tsites={d}\toccurrences={d}\tskipped={d}\n", .{ count_only.residues, count_only.sites, rows, skipped });
        try std.testing.expectEqualStrings(line, count_writer.buffered());
    }
}

test "[integration] - [mass window]: a definition file with masses matches the options and explains them" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "mass.json",
        .data =
        \\{"schema":"zpx.definition.v3","rule":"trypsin","missed":2,"mass":{"min":200,"max":900.25},"fixed":["[+57.021464]@C"]}
        ,
    });
    const definition_path = try directory.dir.realPathFileAlloc(std.testing.io, "mass.json", std.testing.allocator);
    defer std.testing.allocator.free(definition_path);

    var from_file_buffer: [4096]u8 = undefined;
    var from_file = std.Io.Writer.fixed(&from_file_buffer);
    var file_args = cli.Args.init(&.{ "tests/data/digest.fa", "--definition", definition_path });
    _ = try digest_command.run(std.testing.allocator, std.testing.io, &file_args, &from_file, null);

    var from_options_buffer: [4096]u8 = undefined;
    var from_options = std.Io.Writer.fixed(&from_options_buffer);
    var option_args = cli.Args.init(&.{ "tests/data/digest.fa", "--digest", "trypsin", "--missed", "2", "--mass", "200:900.25", "--fixed", "[+57.021464]@C" });
    _ = try digest_command.run(std.testing.allocator, std.testing.io, &option_args, &from_options, null);
    try std.testing.expectEqualStrings(from_options.buffered(), from_file.buffered());

    var explain_buffer: [4096]u8 = undefined;
    var explain = std.Io.Writer.fixed(&explain_buffer);
    var explain_args = cli.Args.init(&.{ "--explain", "--definition", definition_path });
    try rules_command.run(std.testing.allocator, std.testing.io, &explain_args, &explain, null);
    try std.testing.expect(std.mem.indexOf(u8, explain.buffered(), "  mass: 200.000000000:900.250000000\n  fixed: [+57.021464]@C\n") != null);

    var conflict_args = cli.Args.init(&.{ "tests/data/digest.fa", "--definition", definition_path, "--mass", "1:2" });
    var conflict = std.Io.Writer.fixed(&explain_buffer);
    try std.testing.expectError(error.ConflictingDefinition, digest_command.run(std.testing.allocator, std.testing.io, &conflict_args, &conflict, null));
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
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "5:1" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "500" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", ":500" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1.0000000001:" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "18446744073.709551615:" }, .err = error.InvalidMass },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--mass", "2:" }, .err = error.RepeatedOption },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--fixed", "[1]@C" }, .err = error.UnknownModification },
        .{ .args = &.{ "tests/data/digest.fa", "--digest", "trypsin", "--mass", "1:", "--fixed", "[+1]@C,C" }, .err = error.InvalidModification },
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
    // A rule explanation takes no mass window.
    var args = cli.Args.init(&.{ "--explain", "--digest", "trypsin", "--mass", "1:" });
    var buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try std.testing.expectError(error.SettingsWithExplain, rules_command.run(std.testing.allocator, std.testing.io, &args, &writer, null));
    try std.testing.expectEqualStrings("", writer.buffered());
}

test "[property] - [mass spans]: every mass kernel matches the reference on long proteins with equal masses" {
    // Small random residue masses make equal sums common; mass 0 marks a residue without one.
    var prng = std.Random.DefaultPrng.init(0x6a11);
    const random = prng.random();
    var masses: [61]u64 = undefined;
    var running: [62]u64 = undefined;
    var unknown: [61]usize = undefined;
    var boundaries: [62]usize = undefined;
    var reference: [2048]cleavage.Window = undefined;
    var expected: [2048]cleavage.Window = undefined;
    const specificities = [_]cleavage.Specificity{ .full, .semi, .none };
    const missed_limits = [_]usize{ 0, 1, 2, std.math.maxInt(usize) };
    for (0..20000) |round| {
        const length = 1 + random.uintLessThan(usize, 60);
        const with_unknown = round % 4 == 0;
        var unknown_count: usize = 0;
        running[0] = 0;
        for (masses[0..length], 0..) |*residue, position| {
            residue.* = if (with_unknown and random.uintLessThan(u8, 12) == 0) 0 else 1 + random.uintLessThan(u64, 4);
            if (residue.* == 0) {
                unknown[unknown_count] = position;
                unknown_count += 1;
            }
            running[position + 1] = running[position] + residue.*;
        }
        // Sites from dense to sparse.
        const density = 1 + random.uintLessThan(usize, 8);
        var site_count: usize = 0;
        boundaries[0] = 0;
        for (1..length) |bond| {
            if (random.uintLessThan(usize, density) == 0) {
                site_count += 1;
                boundaries[site_count] = bond;
            }
        }
        boundaries[site_count + 1] = length;
        const sites = boundaries[1 .. site_count + 1];
        const protein = boundaries[0 .. site_count + 2];

        const specificity = specificities[round % 3];
        const initiator = random.boolean();
        const missed = missed_limits[random.uintLessThan(usize, missed_limits.len)];
        const min_len = 1 + random.uintLessThan(usize, 4);
        const max_len = if (random.uintLessThan(u8, 3) == 0) std.math.maxInt(usize) else min_len + random.uintLessThan(usize, 20);
        const total = running[length];
        const low: u64 = if (random.uintLessThan(u8, 4) == 0) 0 else random.uintLessThan(u64, total + 2);
        const high: u64 = switch (random.uintLessThan(u8, 4)) {
            0 => std.math.maxInt(u64),
            1 => low,
            else => low + random.uintLessThan(u64, 12),
        };
        const bounds = cleavage.MassBounds{ .running = running[0 .. length + 1], .unknown = unknown[0..unknown_count], .min = low, .max = high };
        const options = cleavage.SpanOptions{ .specificity = specificity, .missed = missed, .min_len = min_len, .max_len = max_len, .initiator_start = initiator, .mass = bounds };

        const reference_count = scalarSpans(specificity, initiator, sites, length, missed, min_len, max_len, &reference);
        var count: usize = 0;
        for (reference[0..reference_count]) |span| {
            if (std.mem.indexOfScalar(u64, masses[span.start..span.end], 0) != null) continue;
            const span_mass = running[span.end] - running[span.start];
            if (span_mass < low or span_mass > high) continue;
            expected[count] = span;
            count += 1;
        }

        var cursor = try cleavage.MassSpanCursor.init(protein, options);
        for (expected[0..count]) |span| {
            const got = cursor.next() orelse return error.MissingSpan;
            std.testing.expectEqual(span, got) catch |err| {
                std.debug.print("round {d}: {s} initiator {} missed {d} length {d}:{d} mass {d}:{d} residues {d} sites {any} masses {any}\n", .{ round, @tagName(specificity), initiator, missed, min_len, max_len, low, high, length, sites, masses[0..length] });
                return err;
            };
        }
        try std.testing.expect(cursor.next() == null);
        try std.testing.expect(cursor.next() == null);
        try std.testing.expectEqual(count, try cleavage.countMassSpans(protein, options));
        // Semi-specific spans from the sites: the same spans, in another order.
        if (specificity == .semi) {
            var by_site: [4096]cleavage.Window = undefined;
            var found: usize = 0;
            var runs = try cleavage.MassSiteCursor.init(protein, options);
            while (runs.next()) |run| {
                for (run.first..run.last + 1) |other| {
                    if (found == count) return error.ExtraSpan;
                    by_site[found] = if (run.by_start) .{ .start = run.anchor, .end = other, .missed = 0 } else .{ .start = other, .end = run.anchor, .missed = 0 };
                    found += 1;
                }
            }
            try std.testing.expectEqual(count, found);
            std.mem.sort(cleavage.Window, by_site[0..found], {}, struct {
                fn lessThan(_: void, a: cleavage.Window, b: cleavage.Window) bool {
                    return a.start < b.start or (a.start == b.start and a.end < b.end);
                }
            }.lessThan);
            for (expected[0..count], by_site[0..found]) |want, got| {
                std.testing.expectEqual(want.start, got.start) catch |err| {
                    std.debug.print("round {d}: initiator {} missed {d} length {d}:{d} mass {d}:{d} sites {any}\n", .{ round, initiator, missed, min_len, max_len, low, high, sites });
                    return err;
                };
                try std.testing.expectEqual(want.end, got.end);
            }
        }
        // Non-specific spans end by end: the same spans, ordered by end.
        if (specificity == .none) {
            var by_end: [4096]cleavage.Window = undefined;
            var found: usize = 0;
            var ends = try cleavage.MassEndCursor.init(protein, options);
            while (ends.next()) |starts| {
                for (starts.first..starts.last + 1) |start| {
                    if (found == count) return error.ExtraSpan;
                    by_end[found] = .{ .start = start, .end = starts.end, .missed = 0 };
                    found += 1;
                }
            }
            try std.testing.expectEqual(count, found);
            std.mem.sort(cleavage.Window, by_end[0..found], {}, struct {
                fn lessThan(_: void, a: cleavage.Window, b: cleavage.Window) bool {
                    return a.start < b.start or (a.start == b.start and a.end < b.end);
                }
            }.lessThan);
            for (expected[0..count], by_end[0..found]) |want, got| {
                try std.testing.expectEqual(want.start, got.start);
                try std.testing.expectEqual(want.end, got.end);
            }
        }
        if (specificity == .full) {
            var windows = try cleavage.MassWindowCursor.init(protein, missed, min_len, max_len, initiator, bounds);
            for (expected[0..count]) |span| try std.testing.expectEqual(span, windows.next() orelse return error.MissingSpan);
            try std.testing.expect(windows.next() == null);
            try std.testing.expectEqual(count, try cleavage.countMassWindows(protein, missed, min_len, max_len, initiator, bounds));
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
        // Often a close relative: neighbors in the catalog are frequently dialects of one enzyme.
        const offset = if (round % 2 == 0) 1 else random.uintLessThan(usize, ids.len);
        const first = rules.resolve(ids[first_index]) catch continue;
        const second = rules.resolve(ids[(first_index + offset) % ids.len]) catch continue;
        // A rule compared with itself is refused: every bond would name one rule.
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
            const a = oracleSites(first.rule, sequence[0..length], &first_sites);
            const b = oracleSites(second.rule, sequence[0..length], &second_sites);
            for (1..@max(length, 1)) |bond| {
                const in_first = std.mem.indexOfScalar(usize, first_sites[0..a], bond) != null;
                const in_second = std.mem.indexOfScalar(usize, second_sites[0..b], bond) != null;
                if (in_first == in_second) continue;
                if (in_first) first_only += 1 else second_only += 1;
                if (first_only + second_only == 1) try expected.writeAll("record\tidentifier\tbond\tcut_by\tcontext\n");
                // Four residues on each side, as the contract states.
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
        const counts = try compare.compareReader(std.testing.allocator, &reader, first, second, .tsv, &rows);
        std.testing.expectEqualStrings(expected.buffered(), rows.buffered()) catch |err| {
            std.debug.print("{s} against {s}\n", .{ first.canonical_id, second.canonical_id });
            return err;
        };
        try std.testing.expectEqual(first_only, counts.first_only);
        try std.testing.expectEqual(second_only, counts.second_only);
        compared += @intFromBool(first_only + second_only > 0);
    }
    // Most pairs differ somewhere on these sequences, so the rows are exercised.
    try std.testing.expect(compared > 200);
}

test "[fuzz] - [custom rule file]: any document compiles to a rule that cuts as defined, or is refused with a reason" {
    try fuzz.run(fuzzRuleFile, &.{
        &.{ @embedFile("data/digest-rule-pockets.json"), "AKRPKDDPEK" },
        &.{ @embedFile("data/digest-rule-context.json"), "KPRDPKAKKR" },
        &.{ @embedFile("data/digest-rule-no-cleavage.json"), "ACDK" },
    });
}

test "[fuzz] - [definition file]: any document parses to a set whose text reads back and whose spans keep its bounds, or is refused" {
    try fuzz.run(fuzzDefinition, &.{
        &.{ @embedFile("data/digest-definition.json"), "MAKRPKDDPEKGGR" },
        &.{ "{\"schema\":\"zpx.definition.v3\",\"rule\":\"trypsin\",\"mass\":{\"min\":300},\"fixed\":[\"[+57.021464]@C\"],\"decoys\":{\"method\":\"enzyme-reverse\",\"collisions\":\"flag\"},\"identity\":\"il\"}", "MCKCR" },
        &.{ "{\"schema\":\"zpx.definition.v2\",\"rule\":\"trypsin\",\"variable\":[\"[Oxidation]@M\"],\"max_variable\":1}", "MCKMR" },
    });
}

/// The longest residue sequence a fuzz target digests.
const MAX_FUZZ_SEQUENCE = 160;

/// A residue sequence from the fuzzer's bytes, every byte a letter.
fn fuzzSequence(smith: *std.testing.Smith, out: *[MAX_FUZZ_SEQUENCE]u8) []const u8 {
    const sequence = out[0..smith.slice(out)];
    for (sequence) |*byte| byte.* = 'A' + byte.* % 26;
    return sequence;
}

fn fuzzRuleFile(_: void, smith: *std.testing.Smith) !void {
    var document: [fuzz.MAX_PART]u8 = undefined;
    const bytes = document[0..smith.slice(&document)];
    var diagnostic: DocumentDiagnostic = .{};
    var owned = rules.file.compile(std.testing.allocator, bytes, &diagnostic) catch |err| switch (err) {
        error.OutOfMemory => return err,
        else => {
            try std.testing.expect(diagnostic.cause != null or diagnostic.message != null);
            return;
        },
    };
    defer owned.deinit();
    var letters: [MAX_FUZZ_SEQUENCE]u8 = undefined;
    const sequence = fuzzSequence(smith, &letters);
    var expected: [MAX_FUZZ_SEQUENCE]usize = undefined;
    var actual: [MAX_FUZZ_SEQUENCE]usize = undefined;
    const rule = owned.profile().rule;
    const want = oracleSites(rule, sequence, &expected);
    try std.testing.expectEqualSlices(usize, expected[0..want], actual[0..cleavage.findSites(rule, sequence, &actual)]);
}

fn fuzzDefinition(_: void, smith: *std.testing.Smith) !void {
    const allocator = std.testing.allocator;
    var document: [fuzz.MAX_PART]u8 = undefined;
    const bytes = document[0..smith.slice(&document)];
    var diagnostic: DocumentDiagnostic = .{};
    var parsed = definition.parse(allocator, bytes, &diagnostic) catch |err| switch (err) {
        error.OutOfMemory => return err,
        error.InvalidDefinitionFile => {
            try std.testing.expect(diagnostic.cause != null or diagnostic.message != null);
            return;
        },
    };
    defer parsed.deinit();
    // Whatever was accepted has a canonical text that reads back and writes itself again.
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
    const sequence = fuzzSequence(smith, &letters);
    var spans = digest.Spans.init(allocator, &parsed, .all);
    defer spans.deinit();
    try spans.prepare(sequence);
    var cursor = try spans.cursor();
    while (cursor.next()) |window| {
        const len = window.end - window.start;
        try std.testing.expect(window.start < window.end and window.end <= sequence.len);
        try std.testing.expect(len >= parsed.length.min and len <= parsed.length.max);
    }
}

/// Digest settings the determinism properties run under: residue and context rules, every
/// specificity, missed cleavages, length and mass windows, the initiator, and a fixed
/// modification.
const DETERMINISM_SETTINGS = [_][]const []const u8{
    &.{ "--digest", "trypsin" },
    &.{ "--cut-after", "K", "--specificity", "semi", "--missed", "1", "--length", "2:9", "--initiator-met" },
    &.{ "--digest", "trypsin", "--missed", "2", "--mass", "300:1500", "--fixed", "[+57.021464]@C" },
    &.{ "--digest", "asp-n", "--specificity", "none", "--length", "1:4" },
};

/// Random protein records: identifiers, descriptions, and sequences over residues, rare
/// letters, and ambiguity codes, some empty.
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

/// `proteins` as FASTA in one layout: lines of 60 residues, CRLF line ends, lowercase
/// residues, one line per sequence, or lines of random widths with blank lines and spaces.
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

/// Runs `zpx digest` on the file `name` in `directory` with `settings` and `format`.
fn digestFile(allocator: std.mem.Allocator, directory: std.Io.Dir, name: []const u8, data: []const u8, settings: []const []const u8, format: []const u8) ![]const u8 {
    try directory.writeFile(std.testing.io, .{ .sub_path = name, .data = data });
    const path = try directory.realPathFileAlloc(std.testing.io, name, allocator);
    var values: [16][]const u8 = undefined;
    values[0] = path;
    @memcpy(values[1..][0..settings.len], settings);
    values[settings.len + 1] = "--format";
    values[settings.len + 2] = format;
    var output: std.Io.Writer.Allocating = .init(allocator);
    var args = cli.Args.init(values[0 .. settings.len + 3]);
    _ = try digest_command.run(allocator, std.testing.io, &args, &output.writer, null);
    return output.written();
}

/// Merges the outputs of consecutive shards as one pass over their concatenation writes them:
/// TSV rows with their record numbers moved past the earlier shards' records, under one header;
/// FASTA records in order; counts summed.
fn mergeShards(allocator: std.mem.Allocator, format: []const u8, outputs: []const []const u8, records: []const usize) ![]const u8 {
    var merged: std.ArrayList(u8) = .empty;
    if (std.mem.eql(u8, format, "fasta")) {
        for (outputs) |output| try merged.appendSlice(allocator, output);
    } else if (std.mem.eql(u8, format, "tsv")) {
        var offset: usize = 0;
        for (outputs, records) |output, count| {
            // Every shard starts with the same definition line and header; the first's are kept.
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
        // Cut the records into one to five shards, some empty.
        var cuts: [6]usize = .{ 0, 0, 0, 0, 0, proteins.len };
        const shard_count = 1 + random.uintLessThan(usize, 5);
        for (cuts[1..shard_count]) |*cut| cut.* = random.uintAtMost(usize, proteins.len);
        cuts[shard_count] = proteins.len;
        std.mem.sort(usize, cuts[0 .. shard_count + 1], {}, std.sort.asc(usize));
        const settings = DETERMINISM_SETTINGS[trial % DETERMINISM_SETTINGS.len];
        for ([_][]const u8{ "tsv", "fasta", "count" }) |format| {
            var outputs: [5][]const u8 = undefined;
            var records: [5]usize = undefined;
            for (0..shard_count) |shard| {
                const part = proteins[cuts[shard]..cuts[shard + 1]];
                const name = try std.fmt.allocPrint(allocator, "shard{d}.fa", .{shard});
                outputs[shard] = try digestFile(allocator, directory.dir, name, try writeLayout(allocator, random, part, .wrapped), settings, format);
                records[shard] = part.len;
            }
            const expected = try digestFile(allocator, directory.dir, "whole.fa", whole, settings, format);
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
        const settings = DETERMINISM_SETTINGS[trial % DETERMINISM_SETTINGS.len];
        for ([_][]const u8{ "tsv", "fasta", "count" }) |format| {
            const expected = try digestFile(allocator, directory.dir, "wrapped.fa", try writeLayout(allocator, random, proteins, .wrapped), settings, format);
            for ([_]Layout{ .crlf, .lowercase, .unwrapped, .ragged }) |layout| {
                const text = try writeLayout(allocator, random, proteins, layout);
                try std.testing.expectEqualStrings(expected, try digestFile(allocator, directory.dir, "variant.fa", text, settings, format));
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
        // The same records, with each one holding an ambiguity code emptied instead.
        const emptied = try allocator.alloc([2][]const u8, proteins.len);
        var rejected: usize = 0;
        for (proteins, emptied) |protein, *copy| {
            const holds = std.mem.indexOfAny(u8, protein[1], definition.AMBIGUITY_CODES) != null;
            rejected += @intFromBool(holds);
            copy.* = .{ protein[0], if (holds) "" else protein[1] };
        }
        const settings = DETERMINISM_SETTINGS[trial % DETERMINISM_SETTINGS.len];
        var rejecting: [16][]const u8 = undefined;
        @memcpy(rejecting[0..settings.len], settings);
        rejecting[settings.len] = "--ambiguity";
        rejecting[settings.len + 1] = "reject";
        const text = try writeLayout(allocator, random, proteins, .wrapped);
        const reference = try writeLayout(allocator, random, emptied, .wrapped);
        for ([_][]const u8{ "tsv", "fasta" }) |format| {
            // The two definitions differ in their ambiguity policy, so in their first line.
            try std.testing.expectEqualStrings(
                rowsOf(try digestFile(allocator, directory.dir, "emptied.fa", reference, settings, format)),
                rowsOf(try digestFile(allocator, directory.dir, "all.fa", text, rejecting[0 .. settings.len + 2], format)),
            );
        }
        const count = try digestFile(allocator, directory.dir, "all.fa", text, rejecting[0 .. settings.len + 2], "count");
        var expected: [24]u8 = undefined;
        try std.testing.expect(std.mem.endsWith(u8, count, try std.fmt.bufPrint(&expected, "\trejected={d}\n", .{rejected})));
    }
}
