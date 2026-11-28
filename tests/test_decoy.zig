//! Tests the decoy transforms against plain oracles, and the decoy job and command end to end.

const std = @import("std");

const cli = @import("main").cli;
const digest = @import("zpx").digest;
const command = @import("main").command;
const decoy = @import("zpx").decoy;
const decoy_command = @import("main").decoy_command;
const definition = @import("zpx").definition;
const mass = @import("zpx").mass;
const Failure = @import("zpx").failure.Failure;
const fasta = @import("zpx").fasta;
const overlap = @import("zpx").overlap;
const rules = @import("zpx").rules;
const spill = @import("zpx").spill;

const FIXTURE_PATH = "tests/data/decoy.fa";

fn oracleReverse(out: []u8, sequence: []const u8, keep_initiator: bool) void {
    const kept: usize = if (keep_initiator and sequence.len > 0 and sequence[0] == 'M') 1 else 0;
    for (0..sequence.len) |i| out[i] = if (i < kept) sequence[i] else sequence[sequence.len - 1 - (i - kept)];
}

fn oracleReverseSwitch(out: []u8, sequence: []const u8, cut: []const u8, side: rules.Direction) void {
    const n = sequence.len;
    for (0..n) |i| out[i] = sequence[n - 1 - i];
    const isCut = struct {
        fn f(set: []const u8, byte: u8) bool {
            return std.mem.indexOfScalar(u8, set, byte) != null;
        }
    }.f;
    var i: usize = 0;
    while (i < n) {
        if (!isCut(cut, out[i])) {
            i += 1;
            continue;
        }
        var end = i;
        while (end < n and isCut(cut, out[end])) end += 1;
        switch (side) {
            .after => if (i > 0) {
                const moved = out[i - 1];
                std.mem.copyForwards(u8, out[i - 1 .. end - 1], out[i..end]);
                out[end - 1] = moved;
            },
            .before => if (end < n) {
                const moved = out[end];
                std.mem.copyBackwards(u8, out[i + 1 .. end + 1], out[i..end]);
                out[i] = moved;
                end += 1;
            },
        }
        i = end;
    }
}

fn oraclePseudoReverse(out: []u8, sequence: []const u8, sites: []const usize, side: rules.Direction) void {
    const n = sequence.len;
    var fixed: [1024]bool = @splat(false);
    for (sites) |site| fixed[if (side == .after) site - 1 else site] = true;
    var segment_start: usize = 0;
    var bounds: [1025]usize = undefined;
    bounds[0] = 0;
    @memcpy(bounds[1 .. sites.len + 1], sites);
    bounds[sites.len + 1] = n;
    for (bounds[1 .. sites.len + 2]) |segment_end| {
        var free: [1024]usize = undefined;
        var count: usize = 0;
        for (segment_start..segment_end) |position| {
            if (fixed[position]) {
                out[position] = sequence[position];
            } else {
                free[count] = position;
                count += 1;
            }
        }
        for (0..count) |k| out[free[k]] = sequence[free[count - 1 - k]];
        segment_start = segment_end;
    }
}

fn siteOracle(sequence: []const u8, cut: []const u8, side: rules.Direction, out: []usize) usize {
    var count: usize = 0;
    if (sequence.len < 2) return 0;
    for (1..sequence.len) |bond| {
        const byte = if (side == .after) sequence[bond - 1] else sequence[bond];
        if (std.mem.indexOfScalar(u8, cut, byte) != null) {
            out[count] = bond;
            count += 1;
        }
    }
    return count;
}

fn sortedCopy(buffer: []u8, bytes: []const u8) []u8 {
    @memcpy(buffer[0..bytes.len], bytes);
    std.mem.sort(u8, buffer[0..bytes.len], {}, std.sort.asc(u8));
    return buffer[0..bytes.len];
}

// --- Tests ---

fn findSites(finder: rules.SiteFinder, sequence: []const u8, out: []usize) usize {
    var found: std.ArrayList(usize) = .empty;
    defer found.deinit(std.testing.allocator);
    const boundaries = finder.boundaries(std.testing.allocator, &found, sequence) catch @panic("out of memory");
    const sites = boundaries[1 .. boundaries.len - 1];
    @memcpy(out[0..sites.len], sites);
    return sites.len;
}

test "[property] - [decoy transforms]: every rule-free and residue-set method equals its oracle on every short sequence" {
    const alphabet = "AKRDM";
    const max_len = 7;
    var sequence: [max_len]u8 = undefined;
    var got: [max_len]u8 = undefined;
    var want: [max_len]u8 = undefined;
    var sites: [max_len]usize = undefined;
    var boundaries: [max_len + 2]usize = undefined;
    const cases = [_]struct { cut: []const u8, side: rules.Direction }{
        .{ .cut = "KR", .side = .after },
        .{ .cut = "D", .side = .before },
        .{ .cut = "DK", .side = .before },
        .{ .cut = "M", .side = .after },
    };
    for (0..max_len + 1) |len| {
        var index: [max_len]usize = @splat(0);
        while (true) {
            for (0..len) |i| sequence[i] = alphabet[index[i]];
            const s = sequence[0..len];
            for ([_]bool{ false, true }) |keep| {
                decoy.reverse(&got, s, keep);
                oracleReverse(&want, s, keep);
                try std.testing.expectEqualStrings(want[0..len], got[0..len]);
            }
            for (cases) |case| {
                const table = decoy.Cut.init(fasta.Set.init(case.cut));
                decoy.reverseSwitch(&got, s, &table, case.side);
                oracleReverseSwitch(&want, s, case.cut, case.side);
                try std.testing.expectEqualStrings(want[0..len], got[0..len]);

                const count = siteOracle(s, case.cut, case.side, &sites);
                boundaries[0] = 0;
                @memcpy(boundaries[1 .. count + 1], sites[0..count]);
                boundaries[count + 1] = len;
                decoy.pseudoReverse(&got, s, boundaries[0 .. count + 2], case.side);
                oraclePseudoReverse(&want, s, sites[0..count], case.side);
                try std.testing.expectEqualStrings(want[0..len], got[0..len]);
            }
            var digit: usize = 0;
            while (digit < len) : (digit += 1) {
                index[digit] += 1;
                if (index[digit] < alphabet.len) break;
                index[digit] = 0;
            }
            if (digit == len) break;
        }
    }
}

test "[property] - [decoy transforms]: random proteins keep length and composition, and the reverses undo themselves" {
    var generator = decoy.Generator.init(2026);
    var sequence: [600]u8 = undefined;
    var decoy_bytes: [600]u8 = undefined;
    var again: [600]u8 = undefined;
    var sorted_a: [600]u8 = undefined;
    var sorted_b: [600]u8 = undefined;
    var found: std.ArrayList(usize) = .empty;
    defer found.deinit(std.testing.allocator);
    const trypsin = try rules.resolve("trypsin");
    const table = decoy.Cut.init(fasta.Set.init("KR"));
    for (0..3000) |_| {
        const len: usize = @intCast(generator.below(sequence.len + 1));
        for (sequence[0..len]) |*byte| byte.* = fasta.LETTERS[@intCast(generator.below(26))];
        if (len > 0 and generator.below(2) == 0) sequence[0] = 'M';
        const s = sequence[0..len];

        for ([_]bool{ false, true }) |keep| {
            decoy.reverse(&decoy_bytes, s, keep);
            decoy.reverse(&again, decoy_bytes[0..len], keep);
            if (!keep or (len > 0 and s[0] == 'M')) try std.testing.expectEqualStrings(s, again[0..len]);
        }

        const boundaries = try rules.SiteFinder.init(trypsin.rule).boundaries(std.testing.allocator, &found, s);
        decoy.pseudoReverse(&decoy_bytes, s, boundaries, .after);
        decoy.pseudoReverse(&again, decoy_bytes[0..len], boundaries, .after);
        try std.testing.expectEqualStrings(s, again[0..len]);
        for (boundaries[1 .. boundaries.len - 1]) |site| try std.testing.expectEqual(s[site - 1], decoy_bytes[site - 1]);

        decoy.reverseSwitch(&decoy_bytes, s, &table, .after);
        try std.testing.expectEqualStrings(sortedCopy(&sorted_a, s), sortedCopy(&sorted_b, decoy_bytes[0..len]));

        for ([_]bool{ false, true }) |keep| {
            const seed = decoy.contentSeed(5, &.{ "id", s });
            decoy.shuffle(&decoy_bytes, s, keep, seed);
            decoy.shuffle(&again, s, keep, seed);
            try std.testing.expectEqualStrings(decoy_bytes[0..len], again[0..len]);
            try std.testing.expectEqualStrings(sortedCopy(&sorted_a, s), sortedCopy(&sorted_b, decoy_bytes[0..len]));
            if (keep and len > 0 and s[0] == 'M') try std.testing.expectEqual(@as(u8, 'M'), decoy_bytes[0]);
        }
    }
}

test "[property] - [decoy transforms]: long random proteins equal the oracles on the 32-at-a-time paths" {
    var generator = decoy.Generator.init(77);
    var sequence: [900]u8 = undefined;
    var got: [900 + decoy.ROOM]u8 = undefined;
    var want: [900]u8 = undefined;
    var sites: [900]usize = undefined;
    var boundaries: [902]usize = undefined;
    const cases = [_]struct { cut: []const u8, side: rules.Direction }{
        .{ .cut = "KR", .side = .after },
        .{ .cut = "D", .side = .before },
        .{ .cut = "DK", .side = .before },
        .{ .cut = "ACDEFGHIK", .side = .after },
        .{ .cut = "ACDEFGHIK", .side = .before },
    };
    const alphabets = [_][]const u8{ "AKRD", "ACDEFGHIKLMNPQRSTVWY", "KKKKA", "DDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDA" };
    for (0..4000) |_| {
        const len: usize = @intCast(generator.below(sequence.len + 1));
        const alphabet = alphabets[@intCast(generator.below(alphabets.len))];
        for (sequence[0..len]) |*byte| byte.* = alphabet[@intCast(generator.below(alphabet.len))];
        const s = sequence[0..len];
        for (cases) |case| {
            const cut = decoy.Cut.init(fasta.Set.init(case.cut));
            decoy.reverseSwitch(&got, s, &cut, case.side);
            oracleReverseSwitch(&want, s, case.cut, case.side);
            try std.testing.expectEqualStrings(want[0..len], got[0..len]);

            const count = siteOracle(s, case.cut, case.side, &sites);
            boundaries[0] = 0;
            @memcpy(boundaries[1 .. count + 1], sites[0..count]);
            boundaries[count + 1] = len;
            decoy.pseudoReverse(&got, s, boundaries[0 .. count + 2], case.side);
            oraclePseudoReverse(&want, s, sites[0..count], case.side);
            try std.testing.expectEqualStrings(want[0..len], got[0..len]);
        }
    }
}

test "[property] - [decoy transforms]: a shuffle reaches every permutation of a short protein evenly" {
    var seen: [24]usize = @splat(0);
    var out: [4]u8 = undefined;
    for (0..24_000) |draw| {
        decoy.shuffle(&out, "ACDE", false, decoy.contentSeed(draw, &.{"ACDE"}));
        var code: usize = 0;
        for (0..4) |i| {
            var smaller: usize = 0;
            for (i + 1..4) |j| smaller += @intFromBool(out[j] < out[i]);
            code = code * (4 - i) + smaller;
        }
        seen[code] += 1;
    }
    for (seen) |count| try std.testing.expect(count > 700 and count < 1300);
}

test "[unit] - [decoy rules]: cleavage sides come from residue sets and the narrower side of contexts" {
    const Expect = struct { name: []const u8, side: rules.Direction, residues: []const u8 };
    for ([_]Expect{
        .{ .name = "trypsin", .side = .after, .residues = "KR" },
        .{ .name = "trypsin-no-proline", .side = .after, .residues = "KR" },
        .{ .name = "lys-c", .side = .after, .residues = "K" },
        .{ .name = "asp-n", .side = .before, .residues = "BDX" },
        .{ .name = "asp-n-before-d", .side = .before, .residues = "D" },
        .{ .name = "lys-n-before-k", .side = .before, .residues = "K" },
        .{ .name = "no-cleavage", .side = .after, .residues = "" },
    }) |expected| {
        const found = decoy.cleavageOf((try rules.resolve(expected.name)).rule).?;
        try std.testing.expectEqual(expected.side, found.side);
        try std.testing.expect(found.residues.eql(fasta.Set.init(expected.residues)));
    }

    for ([_]Expect{
        .{ .name = "chymotrypsin-high", .side = .after, .residues = "FWY" },
        .{ .name = "thermolysin", .side = .before, .residues = "AFILMV" },
        .{ .name = "lysarginase", .side = .before, .residues = "KR" },
        .{ .name = "caspase-3", .side = .after, .residues = "D" },
    }) |expected| {
        const found = decoy.cleavageOf((try rules.resolve(expected.name)).rule).?;
        try std.testing.expectEqual(expected.side, found.side);
        try std.testing.expect(found.residues.eql(fasta.Set.init(expected.residues)));
    }

    var without_side: std.ArrayList([]const u8) = .empty;
    defer without_side.deinit(std.testing.allocator);
    for (rules.catalogIds()) |name| {
        const profile = rules.resolve(name) catch continue;
        if (decoy.cleavageOf(profile.rule) == null) try without_side.append(std.testing.allocator, name);
    }
    const expected_without = [_][]const u8{ "hydroxylamine", "pepsin-ph2", "pepsin-ph2-start-anchored", "pepsin-1-3", "formic-acid" };
    try std.testing.expectEqual(expected_without.len, without_side.items.len);
    for (expected_without, without_side.items) |want, got| try std.testing.expectEqualStrings(want, got);
}

const NaiveSet = struct {
    items: std.ArrayList([]const u8) = .empty,

    fn deinit(self: *NaiveSet, allocator: std.mem.Allocator) void {
        for (self.items.items) |item| allocator.free(item);
        self.items.deinit(allocator);
    }

    fn add(self: *NaiveSet, allocator: std.mem.Allocator, bytes: []const u8, il: bool) !void {
        const copy = try allocator.dupe(u8, bytes);
        if (il) for (copy) |*byte| {
            if (byte.* == 'I') byte.* = 'L';
        };
        try self.items.append(allocator, copy);
    }

    fn finish(self: *NaiveSet, allocator: std.mem.Allocator) void {
        std.mem.sort([]const u8, self.items.items, {}, struct {
            fn lessThan(_: void, a: []const u8, b: []const u8) bool {
                return std.mem.order(u8, a, b) == .lt;
            }
        }.lessThan);
        var kept: usize = 0;
        for (self.items.items) |item| {
            if (kept > 0 and std.mem.eql(u8, self.items.items[kept - 1], item)) {
                allocator.free(item);
                continue;
            }
            self.items.items[kept] = item;
            kept += 1;
        }
        self.items.shrinkRetainingCapacity(kept);
    }

    fn has(self: *const NaiveSet, bytes: []const u8) bool {
        for (self.items.items) |item| {
            if (std.mem.eql(u8, item, bytes)) return true;
        }
        return false;
    }

    fn shared(self: *const NaiveSet, other: *const NaiveSet) usize {
        var count: usize = 0;
        for (self.items.items) |item| count += @intFromBool(other.has(item));
        return count;
    }
};

test "[property] - [decoy overlap]: every count, ratio, and distance equals a naive recount" {
    const allocator = std.testing.allocator;
    var generator = decoy.Generator.init(31);
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-low"), .missed = 1, .length = .{ .min = 2, .max = 12 } }, null);
    var spilled: usize = 0;
    for (0..25) |round| {
        var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer spill_area.deinit();
        var analysis = overlap.Analysis.init(allocator, &set, &spill_area, .{ .duplicates = true });
        defer analysis.deinit();
        if (round % 2 == 1) {
            analysis.peptides.budget = 24 << 10;
            analysis.duplicates.?.names.budget = 24 << 10;
            analysis.duplicates.?.sequences.budget = 24 << 10;
        }
        var naive: [4]NaiveSet = .{ .{}, .{}, .{}, .{} };
        var naive_il: [4]NaiveSet = .{ .{}, .{}, .{}, .{} };
        var once: [4]NaiveSet = .{ .{}, .{}, .{}, .{} };
        var twice: [4]NaiveSet = .{ .{}, .{}, .{}, .{} };
        var occurrences: [4]usize = @splat(0);
        var names: NaiveSet = .{};
        var sequences: NaiveSet = .{};
        defer for ([_]*[4]NaiveSet{ &naive, &naive_il, &once, &twice }) |group| {
            for (group) |*item| item.deinit(allocator);
        };
        defer names.deinit(allocator);
        defer sequences.deinit(allocator);
        var name_count: usize = 0;
        var spans = digest.Spans.init(allocator, &set, .all);
        defer spans.deinit();
        const records: usize = @intCast(if (round % 2 == 1) 150 + generator.below(50) else generator.below(30));
        for (0..records) |_| {
            var sequence: [40]u8 = undefined;
            const len: usize = @intCast(generator.below(sequence.len));
            for (sequence[0..len]) |*byte| byte.* = "AKRILGX"[@intCast(generator.below(7))];
            const group: fasta.Role = @enumFromInt(generator.below(4));
            var name: [3]u8 = .{ 'P', 'A' + @as(u8, @intCast(generator.below(4))), 'A' + @as(u8, @intCast(generator.below(4))) };
            try analysis.add(group, "", &name, sequence[0..len]);
            try names.add(allocator, &name, false);
            try sequences.add(allocator, sequence[0..len], false);
            name_count += 1;
            try spans.prepare(sequence[0..len]);
            var cursor = spans.cursor();
            var in_record: NaiveSet = .{};
            defer in_record.deinit(allocator);
            const role = @intFromEnum(group);
            while (cursor.next()) |window| {
                const peptide = sequence[window.start..window.end];
                try naive[role].add(allocator, peptide, false);
                try naive_il[role].add(allocator, peptide, true);
                occurrences[role] += 1;
                if (in_record.has(peptide)) continue;
                try in_record.add(allocator, peptide, false);
                if (!once[role].has(peptide)) {
                    try once[role].add(allocator, peptide, false);
                } else if (!twice[role].has(peptide)) {
                    try twice[role].add(allocator, peptide, false);
                }
            }
        }
        const found = try analysis.finish();
        const duplicates = try analysis.duplicateCounts();
        spilled += @intFromBool(analysis.peptides.top != null);

        var target_side: NaiveSet = .{};
        defer target_side.deinit(allocator);
        var target_side_il: NaiveSet = .{};
        defer target_side_il.deinit(allocator);
        var known_il: NaiveSet = .{};
        defer known_il.deinit(allocator);
        for (0..3) |group| {
            for (naive[group].items.items) |item| try target_side.add(allocator, item, false);
            for (naive_il[group].items.items) |item| try target_side_il.add(allocator, item, false);
            if (group < 2) for (naive_il[group].items.items) |item| try known_il.add(allocator, item, false);
        }
        for (&naive) |*item| item.finish(allocator);
        for (&naive_il) |*item| item.finish(allocator);
        target_side.finish(allocator);
        target_side_il.finish(allocator);
        known_il.finish(allocator);
        names.finish(allocator);
        sequences.finish(allocator);

        const by_role = [_][4]usize{
            .{ found.occurrences.target, found.occurrences.contaminant, found.occurrences.entrapment, found.occurrences.decoy },
            .{ found.distinct.target, found.distinct.contaminant, found.distinct.entrapment, found.distinct.decoy },
            .{ found.shared.target, found.shared.contaminant, found.shared.entrapment, found.shared.decoy },
            .{ found.unique.target, found.unique.contaminant, found.unique.entrapment, found.unique.decoy },
        };
        for (0..4) |role| {
            try std.testing.expectEqual(occurrences[role], by_role[0][role]);
            try std.testing.expectEqual(naive[role].items.items.len, by_role[1][role]);
            try std.testing.expectEqual(twice[role].items.items.len, by_role[2][role]);
            try std.testing.expectEqual(naive[role].items.items.len - twice[role].items.items.len, by_role[3][role]);
        }
        try std.testing.expectEqual(target_side.items.items.len, found.target_side);
        try std.testing.expectEqual(naive[3].items.items.len, found.decoys);
        try std.testing.expectEqual(target_side.shared(&naive[3]), found.collisions_exact);
        try std.testing.expectEqual(target_side_il.shared(&naive_il[3]), found.collisions_il);
        const ratio = if (target_side.items.items.len == 0) 0 else @as(f64, @floatFromInt(naive[3].items.items.len)) / @as(f64, @floatFromInt(target_side.items.items.len));
        try std.testing.expectApproxEqAbs(ratio, found.distinct_ratio.value, 1e-12);

        var tvd: f64 = 0;
        if (target_side.items.items.len > 0 and naive[3].items.items.len > 0) {
            for (0..13) |len| {
                var in_a: f64 = 0;
                var in_b: f64 = 0;
                for (target_side.items.items) |item| in_a += @floatFromInt(@intFromBool(item.len == len));
                for (naive[3].items.items) |item| in_b += @floatFromInt(@intFromBool(item.len == len));
                tvd += @abs(in_a / @as(f64, @floatFromInt(target_side.items.items.len)) - in_b / @as(f64, @floatFromInt(naive[3].items.items.len)));
            }
        }
        try std.testing.expectApproxEqAbs(tvd / 2, found.length_distance.value, 1e-12);

        if (naive[2].items.items.len > 0 or found.entrapment_known_il != null) {
            const shared = naive_il[2].shared(&known_il);
            try std.testing.expectEqual(shared, found.entrapment_known_il.?);
            const r = if (known_il.items.items.len == 0) 0 else @as(f64, @floatFromInt(naive_il[2].items.items.len - shared)) / @as(f64, @floatFromInt(known_il.items.items.len));
            try std.testing.expectApproxEqAbs(r, found.entrapment_ratio.?.value, 1e-12);
        }
        try std.testing.expectEqual(name_count - names.items.items.len, duplicates.identifiers);
        try std.testing.expectEqual(name_count - sequences.items.items.len, duplicates.sequences);
    }
    try std.testing.expect(spilled > 0);
}

test "[edge] - [decoy overlap]: a group under I = L larger than the peptide table counts as with room for it" {
    const allocator = std.testing.allocator;
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin-low"), .specificity = .none, .length = .{ .min = 6, .max = 14 } }, null);
    var generator = decoy.Generator.init(77);
    var sequences: [6][120]u8 = undefined;
    for (&sequences) |*sequence| {
        for (sequence) |*byte| byte.* = "IL"[@intCast(generator.below(2))];
    }
    var results: [2]overlap.Peptides = undefined;
    for (&results, [_]usize{ overlap.Analysis.PEPTIDE_TABLE_BYTES, 24 << 10 }) |*result, budget| {
        var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer spill_area.deinit();
        var analysis = overlap.Analysis.init(allocator, &set, &spill_area, .{});
        defer analysis.deinit();
        analysis.peptides.budget = budget;
        for (sequences, 0..) |sequence, index| {
            const role: fasta.Role = switch (index % 3) {
                0 => .target,
                1 => .decoy,
                else => .contaminant,
            };
            try analysis.add(role, "", "p", &sequence);
        }
        result.* = try analysis.finish();
        if (budget != overlap.Analysis.PEPTIDE_TABLE_BYTES) try std.testing.expect(analysis.peptides.splits > 0);
    }
    try std.testing.expectEqualDeep(results[0], results[1]);
    try std.testing.expect(results[0].collisions_il > 0);
}

const JobRun = struct {
    counts: decoy.Counts,
    output: []const u8,
};

fn runJob(input: []const u8, settings: decoy.Options, order: decoy.Order, buffer: []u8) !JobRun {
    return runRole(input, .target, settings, order, buffer);
}

fn runRole(input: []const u8, role: fasta.Role, settings: decoy.Options, order: decoy.Order, buffer: []u8) !JobRun {
    var failure: Failure = .{};
    return runFailing(input, role, settings, order, buffer, &failure);
}

fn runFailing(input: []const u8, role: fasta.Role, settings: decoy.Options, order: decoy.Order, buffer: []u8, failure: *Failure) !JobRun {
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(io, .{ .sub_path = "input.fa", .data = input });
    var path: [std.fs.max_path_bytes]u8 = undefined;
    const job_inputs = try fasta.Inputs.init(&.{.{ .path = path[0..try directory.dir.realPathFile(io, "input.fa", &path)], .role = role }});
    var scratch = spill.Scratch.init(std.testing.allocator, io, .memory);
    defer scratch.deinit();
    var writer = std.Io.Writer.fixed(buffer);
    const summary = try decoy.run(std.testing.allocator, io, .{ .inputs = &job_inputs, .settings = settings, .order = order, .scratch = &scratch }, .{ .data = &writer }, failure);
    return .{ .counts = summary.counts, .output = writer.buffered() };
}

test "[integration] - [decoy job]: writes each pass in record order with normalized records" {
    const input = ">P1 first\nmkr\nAA\n>P2\n\n>P3\tthird  one\nDAK\n";
    var buffer: [512]u8 = undefined;

    const both = try runJob(input, .{}, .interleaved, &buffer);
    try std.testing.expectEqualStrings(">P1 first\nMKRAA\n>rev_P1 first\nAARKM\n>P2\n\n>rev_P2\n\n>P3 third  one\nDAK\n>rev_P3 third  one\nKAD\n", both.output);
    try std.testing.expectEqual(decoy.RoleCounts{ .records = 3, .residues = 8, .decoys = 3 }, both.counts.read.get(.target));
    try std.testing.expectEqual(@as(usize, 0), both.counts.tagged);

    const targets = try runJob(input, .{}, .@"targets-first", &buffer);
    try std.testing.expectEqualStrings(">P1 first\nMKRAA\n>P2\n\n>P3 third  one\nDAK\n>rev_P1 first\nAARKM\n>rev_P2\n\n>rev_P3 third  one\nKAD\n", targets.output);
    try std.testing.expectEqual(both.counts, targets.counts);

    const decoys = try runJob(input, .{ .tag = "DECOY_", .method = .{ .reverse = .{ .keep_initiator = true } } }, .@"decoys-only", &buffer);
    try std.testing.expectEqualStrings(">DECOY_P1 first\nMAARK\n>DECOY_P2\n\n>DECOY_P3 third  one\nKAD\n", decoys.output);
}

test "[integration] - [decoy job]: stops at tagged records unless told to pass them" {
    const input = ">P1\nAK\n>rev_P0 kept\nKA\n>P2\nCD\n";
    var buffer: [512]u8 = undefined;
    var failure: Failure = .{};
    try std.testing.expectError(error.TaggedInput, runFailing(input, .target, .{}, .interleaved, &buffer, &failure));
    try std.testing.expect(failure.path != null);
    try std.testing.expectEqual(@as(?u64, 1), failure.record);
    try std.testing.expectEqualStrings("rev_", failure.value.?);

    const passed = try runJob(input, .{ .tagged = .pass }, .interleaved, &buffer);
    try std.testing.expectEqualStrings(">P1\nAK\n>rev_P1\nKA\n>rev_P0 kept\nKA\n>P2\nCD\n>rev_P2\nDC\n", passed.output);
    try std.testing.expectEqual(decoy.RoleCounts{ .records = 3, .residues = 6, .decoys = 2 }, passed.counts.read.get(.target));
    try std.testing.expectEqual(@as(usize, 1), passed.counts.tagged);

    const only = try runJob(input, .{ .tagged = .pass }, .@"decoys-only", &buffer);
    try std.testing.expectEqualStrings(">rev_P1\nKA\n>rev_P2\nDC\n", only.output);
}

test "[regression] - [decoy job]: stops at a record carrying a common decoy tag other than its own" {
    var buffer: [512]u8 = undefined;
    for ([_][2][]const u8{ .{ ">P1\nAK\n>DECOY_P2\nKA\n", "DECOY_" }, .{ ">P1\nAK\n>P2_REVERSED\nKA\n", "_REVERSED" } }) |case| {
        var failure: Failure = .{};
        try std.testing.expectError(error.TaggedInput, runFailing(case[0], .target, .{}, .interleaved, &buffer, &failure));
        try std.testing.expectEqual(@as(?u64, 1), failure.record);
        try std.testing.expectEqualStrings(case[1], failure.value.?);
    }

    const passed = try runJob(">P1\nAK\n>DECOY_P2\nKA\n", .{ .tagged = .pass }, .interleaved, &buffer);
    try std.testing.expectEqualStrings(">P1\nAK\n>rev_P1\nKA\n>DECOY_P2\nKA\n", passed.output);
    try std.testing.expectEqual(@as(usize, 1), passed.counts.tagged);
}

test "[integration] - [decoy job]: shuffled decoys depend on each record's content, not its position" {
    const forward = ">A\nMKWVTFISLLFLFSSAYS\n>B\nPEPTIDEKAAAR\n";
    const backward = ">B\nPEPTIDEKAAAR\n>A\nMKWVTFISLLFLFSSAYS\n";
    var first_buffer: [256]u8 = undefined;
    var second_buffer: [256]u8 = undefined;
    const options: decoy.Options = .{ .method = .{ .shuffle = .{ .seed = 11 } } };
    const first = try runJob(forward, options, .@"decoys-only", &first_buffer);
    const second = try runJob(backward, options, .@"decoys-only", &second_buffer);
    const split = std.mem.indexOf(u8, first.output, ">rev_B").?;
    try std.testing.expectEqualStrings(first.output[0..split], second.output[second.output.len - split ..]);
    try std.testing.expectEqualStrings(first.output[split..], second.output[0 .. second.output.len - split]);

    var other_buffer: [256]u8 = undefined;
    const other = try runJob(forward, .{ .method = .{ .shuffle = .{ .seed = 12 } } }, .@"decoys-only", &other_buffer);
    try std.testing.expect(!std.mem.eql(u8, first.output, other.output));
}

test "[integration] - [decoy job]: roles decide decoys and where records are counted" {
    const input = ">C1 keratin\nAKR\n>rev_D0\nKA\n";
    var buffer: [512]u8 = undefined;

    const contaminants = try runRole(input, .contaminant, .{ .tagged = .pass }, .interleaved, &buffer);
    try std.testing.expectEqualStrings(">C1 keratin\nAKR\n>rev_C1 keratin\nRKA\n>rev_D0\nKA\n", contaminants.output);
    try std.testing.expectEqual(decoy.RoleCounts{ .records = 2, .residues = 5, .decoys = 1 }, contaminants.counts.read.get(.contaminant));

    const bare = try runRole(input, .contaminant, .{ .tagged = .pass, .contaminant_decoys = false }, .interleaved, &buffer);
    try std.testing.expectEqualStrings(">C1 keratin\nAKR\n>rev_D0\nKA\n", bare.output);
    try std.testing.expectEqual(@as(usize, 0), bare.counts.read.get(.contaminant).decoys);

    const entrapment = try runRole(input, .entrapment, .{ .tagged = .pass }, .@"decoys-only", &buffer);
    try std.testing.expectEqualStrings(">rev_C1 keratin\nRKA\n", entrapment.output);
    try std.testing.expectEqual(decoy.RoleCounts{ .records = 2, .residues = 5, .decoys = 1 }, entrapment.counts.read.get(.entrapment));

    const decoys = try runRole(input, .decoy, .{}, .interleaved, &buffer);
    try std.testing.expectEqualStrings(">rev_C1 keratin\nAKR\n>rev_D0\nKA\n", decoys.output);
    try std.testing.expectEqual(decoy.RoleCounts{ .records = 2, .residues = 5, .decoys = 2 }, decoys.counts.read.get(.decoy));
}

test "[failure] - [decoy job]: refuses more inputs or copies than the report holds, and a method and entrapment that disagree but not ones that agree" {
    const allocator = std.testing.allocator;
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    const input = fasta.Input{ .path = "tests/data/decoy.fa", .role = .target };
    const many = [_]fasta.Input{input} ** (fasta.MAX_INPUTS + 1);
    try std.testing.expectError(error.TooManyInputs, fasta.Inputs.init(&many));
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    const one = try fasta.Inputs.init(&.{input});
    const trypsin = try rules.resolve("trypsin");
    for ([_]u8{ 0, decoy.MAX_ENTRAPMENT_COPIES + 1 }) |copies| {
        const options: decoy.Options = .{ .entrapment = .{ .copies = copies, .rule = trypsin } };
        try std.testing.expectError(error.InvalidEntrapmentCopies, decoy.run(allocator, std.testing.io, .{ .inputs = &one, .settings = options, .scratch = &spill_area }, .{ .data = &writer }, &failure));
    }
    const conflicting = [_]decoy.Options{
        .{ .method = .{ .shuffle = .{ .seed = 1 } }, .entrapment = .{ .copies = 1, .rule = trypsin, .seed = 2 } },
        .{ .method = .{ .@"pseudo-reverse" = try rules.resolve("lys-c") }, .entrapment = .{ .copies = 1, .rule = trypsin } },
    };
    for (conflicting) |options| {
        try std.testing.expectError(error.ConflictingDecoySettings, decoy.run(allocator, std.testing.io, .{ .inputs = &one, .settings = options, .scratch = &spill_area }, .{ .data = &writer }, &failure));
    }
    const agreeing = [_]decoy.Options{
        .{ .method = .{ .shuffle = .{ .seed = 2 } }, .entrapment = .{ .copies = 1, .rule = trypsin, .seed = 2 } },
        .{ .method = .{ .@"pseudo-reverse" = trypsin }, .entrapment = .{ .copies = 1, .rule = trypsin } },
    };
    for (agreeing) |options| {
        var discard: std.Io.Writer.Discarding = .init(&.{});
        _ = try decoy.run(allocator, std.testing.io, .{ .inputs = &one, .settings = options, .scratch = &spill_area }, .{ .data = &discard.writer }, &failure);
    }
    const stdin = fasta.Input{ .path = "-", .role = .target };
    try std.testing.expectError(error.RepeatedStandardInput, decoy.run(allocator, std.testing.io, .{ .inputs = &(try fasta.Inputs.init(&.{ stdin, stdin })), .settings = .{}, .scratch = &spill_area }, .{ .data = &writer }, &failure));
}

test "[failure] - [decoy job]: a scratch parent that cannot be opened is named with the system's cause" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    for (0..400) |index| try text.writer.print(">P{d}\n{s}\n", .{ index, "MAEGKLPR" ** 64 });
    try directory.dir.writeFile(io, .{ .sub_path = "large.fa", .data = text.written() });
    const path = try directory.dir.realPathFileAlloc(io, "large.fa", allocator);
    defer allocator.free(path);
    const job_inputs = try fasta.Inputs.init(&.{.{ .path = path, .role = .target }});
    var scratch = spill.Scratch.init(allocator, io, .{ .disk = "/nonexistent/zpx-scratch-parent" });
    defer scratch.deinit();
    var discard: std.Io.Writer.Discarding = .init(&.{});
    var failure: Failure = .{};
    const options: decoy.Options = .{ .entrapment = .{ .copies = 1, .rule = try rules.resolve("trypsin") } };
    try std.testing.expectError(error.ScratchFailed, decoy.run(allocator, io, .{ .inputs = &job_inputs, .settings = options, .scratch = &scratch }, .{ .data = &discard.writer }, &failure));
    try std.testing.expectEqualStrings("/nonexistent/zpx-scratch-parent", failure.path.?);
    try std.testing.expectEqual(error.FileNotFound, failure.cause.?);
}

test "[edge] - [decoy job]: entrapment names keep their copy numbers with the longest tags" {
    const allocator = std.testing.allocator;
    const options: decoy.Options = .{
        .tag = "t" ** decoy.MAX_TAG_LEN,
        .entrapment = .{ .copies = decoy.MAX_ENTRAPMENT_COPIES, .tag = "e" ** decoy.MAX_TAG_LEN, .rule = try rules.resolve("trypsin") },
    };
    var output: std.Io.Writer.Allocating = .init(allocator);
    defer output.deinit();
    var failure: Failure = .{};
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    _ = try decoy.run(allocator, std.testing.io, .{ .inputs = &(try fasta.Inputs.init(&.{.{ .path = "tests/data/decoy.fa", .role = .target }})), .settings = options, .scratch = &scratch }, .{ .data = &output.writer }, &failure);
    var names: std.ArrayList([]const u8) = .empty;
    defer names.deinit(allocator);
    var lines = std.mem.splitScalar(u8, output.written(), '\n');
    while (lines.next()) |line| {
        if (line.len > 0 and line[0] == '>') try names.append(allocator, line[1..]);
    }
    std.sort.pdq([]const u8, names.items, {}, struct {
        fn lessThan(_: void, a: []const u8, b: []const u8) bool {
            return std.mem.order(u8, a, b) == .lt;
        }
    }.lessThan);
    for (names.items[1..], names.items[0 .. names.items.len - 1]) |name, previous| try std.testing.expect(!std.mem.eql(u8, name, previous));
    const last = "t" ** decoy.MAX_TAG_LEN ++ "e" ** decoy.MAX_TAG_LEN ++ "16_";
    var found = false;
    for (names.items) |name| found = found or std.mem.startsWith(u8, name, last);
    try std.testing.expect(found);
}

test "[unit] - [decoy job]: rejects unusable tags, naming each, and rules without one cleavage side" {
    var buffer: [64]u8 = undefined;
    const trypsin = try rules.resolve("trypsin");
    for ([_][]const u8{ "", "rev ", "a\tb", "x\x01" }) |tag| {
        var failure: Failure = .{};
        try std.testing.expectError(error.InvalidTag, runFailing(">P1\nAK\n", .target, .{ .tag = tag }, .interleaved, &buffer, &failure));
        try std.testing.expectEqualStrings(tag, failure.value.?);
        failure = .{};
        try std.testing.expectError(error.InvalidTag, runFailing(">P1\nAK\n", .target, .{ .entrapment = .{ .copies = 1, .rule = trypsin, .tag = tag } }, .interleaved, &buffer, &failure));
        try std.testing.expectEqualStrings(tag, failure.value.?);
    }
    try std.testing.expectError(error.RuleWithoutCleavageSide, runJob(">P1\nAK\n", .{ .method = .{ .@"pseudo-reverse" = try rules.resolve("formic-acid") } }, .interleaved, &buffer));
}

fn runCommand(args: []const []const u8, buffer: []u8, failure: *Failure) ![]const u8 {
    var cursor = cli.Args.init(args);
    var writer = std.Io.Writer.fixed(buffer);
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(parent);
    try decoy_command.run(std.testing.allocator, std.testing.io, &cursor, parent, &writer, failure);
    return writer.buffered();
}

test "[integration] - [decoy command]: every method and order matches its reviewed golden" {
    const cases = [_]struct { args: []const []const u8, golden: []const u8 }{
        .{ .args = &.{FIXTURE_PATH}, .golden = @embedFile("golden/decoy/reverse.fa") },
        .{ .args = &.{ FIXTURE_PATH, "--keep-initiator", "--order", "targets-first" }, .golden = @embedFile("golden/decoy/reverse-initiator-targets-first.fa") },
        .{ .args = &.{ FIXTURE_PATH, "--method", "reverse-switch", "--digest", "trypsin", "--order", "decoys-only" }, .golden = @embedFile("golden/decoy/reverse-switch-trypsin.fa") },
        .{ .args = &.{ FIXTURE_PATH, "--method", "reverse-switch", "--cut-before", "D", "--order", "decoys-only" }, .golden = @embedFile("golden/decoy/reverse-switch-asp-n.fa") },
        .{ .args = &.{ FIXTURE_PATH, "--method", "pseudo-reverse", "--digest", "trypsin", "--order", "decoys-only" }, .golden = @embedFile("golden/decoy/pseudo-reverse-trypsin.fa") },
        .{ .args = &.{ FIXTURE_PATH, "--method", "pseudo-reverse", "--digest", "asp-n-before-d", "--order", "decoys-only" }, .golden = @embedFile("golden/decoy/pseudo-reverse-asp-n.fa") },
        .{ .args = &.{ FIXTURE_PATH, "--method", "shuffle", "--seed", "7", "--tag", "shuf_", "--order", "decoys-only" }, .golden = @embedFile("golden/decoy/shuffle-seed-7.fa") },
        .{ .args = &.{ FIXTURE_PATH, "--digest", "trypsin", "--entrapment-copies", "2", "--seed", "5" }, .golden = @embedFile("golden/decoy/entrapment-trypsin-2.fa") },
        .{ .args = &.{ FIXTURE_PATH, "--contaminants", "tests/data/decoy-contaminants.fa", "--entrapment", "tests/data/decoy-entrapment.fa", "--decoy-input", "tests/data/decoy-decoys.fa", "--contaminant-decoys", "no", "--order", "targets-first" }, .golden = @embedFile("golden/decoy/roles-targets-first.fa") },
    };
    for (cases) |case| {
        var buffer: [4096]u8 = undefined;
        var failure: Failure = .{};
        const output = try runCommand(case.args, &buffer, &failure);
        try std.testing.expectEqualStrings(case.golden, output);
    }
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
        try std.testing.expectError(case.err, runCommand(case.args, &buffer, &failure));
    }
}

test "[integration] - [decoy command]: the peptide section counts every role's peptides" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "report.json", .data = "" });
    const report_path = try directory.dir.realPathFileAlloc(std.testing.io, "report.json", std.testing.allocator);
    defer std.testing.allocator.free(report_path);
    var buffer: [8192]u8 = undefined;
    var failure: Failure = .{};
    _ = try runCommand(&.{ FIXTURE_PATH, "--contaminants", "tests/data/decoy-contaminants.fa", "--digest", "trypsin-low", "--entrapment-copies", "1", "--overlap", "tests/data/decoy-overlap.json", "--report", report_path }, &buffer, &failure);
    var report_buffer: [8192]u8 = undefined;
    const report = try directory.dir.readFile(std.testing.io, "report.json", &report_buffer);
    const expected =
        \\  "peptides": {
        \\    "occurrences": {
        \\      "target": 25,
        \\      "contaminant": 3,
        \\      "entrapment": 25,
        \\      "decoy": 56
        \\    },
        \\    "distinct": {
        \\      "target": 25,
        \\      "contaminant": 3,
        \\      "entrapment": 25,
        \\      "decoy": 54
        \\    },
        \\    "shared": {
        \\      "target": 0,
        \\      "contaminant": 0,
        \\      "entrapment": 0,
        \\      "decoy": 2
        \\    },
        \\    "unique": {
        \\      "target": 25,
        \\      "contaminant": 3,
        \\      "entrapment": 25,
        \\      "decoy": 52
        \\    },
        \\    "target_side": 50,
        \\    "decoys": 54,
        \\    "collisions_exact": 0,
        \\    "collisions_il": 0,
        \\    "distinct_ratio": 1.080000,
        \\    "length_distance": 0.213333,
        \\    "entrapment_known_il": 3,
        \\    "entrapment_ratio": 0.785714
        \\  },
        \\  "duplicates": {
        \\    "identifiers": 0,
        \\    "sequences": 6
        \\  }
        \\}
        \\
    ;
    try std.testing.expect(std.mem.endsWith(u8, report, expected));
    try std.testing.expect(std.mem.indexOf(u8, report, "\"overlap\": \"tests/data/decoy-overlap.json\"") != null);
    try std.testing.expect(std.mem.startsWith(u8, report, "{\n  \"schema\": \"zpx.decoy-report.v4\",\n  \"definition\": {\n    \"schema\": \"zpx.definition.v3\",\n    \"rule\": \"trypsin-low\",\n    \"specificity\": \"full\",\n    \"missed\": 1,\n    \"length\": {\n      \"min\": 3,\n      \"max\": 30\n    },\n"));
}

test "[integration] - [decoy command]: writes the report next to the records" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "report.json", .data = "" });
    const report_path = try directory.dir.realPathFileAlloc(std.testing.io, "report.json", std.testing.allocator);
    defer std.testing.allocator.free(report_path);

    var buffer: [4096]u8 = undefined;
    var failure: Failure = .{};
    _ = try runCommand(&.{ FIXTURE_PATH, "--method", "shuffle", "--report", report_path }, &buffer, &failure);
    var report_buffer: [1024]u8 = undefined;
    const report = try directory.dir.readFile(std.testing.io, "report.json", &report_buffer);
    try std.testing.expect(std.mem.indexOf(u8, report, "\"method\": \"shuffle\",\n    \"rule\": null,\n    \"seed\": 0,") != null);
    try std.testing.expect(std.mem.indexOf(u8, report, "\"target\": {\n      \"records\": 5,\n      \"residues\": 115,\n      \"decoys\": 5\n    },") != null);
}

fn writeSplitTargets(allocator: std.mem.Allocator, directory: std.Io.Dir) ![3][:0]u8 {
    const first = ">p1 first\nMKWKRPAAKDEFK\n>p2\nAAKRPGGKLMR\n";
    const second = ">p3\nGGKLMRSTVWK\n>p4 last\nMKWKRPAAKDEFK\n";
    try directory.writeFile(std.testing.io, .{ .sub_path = "first.fa", .data = first });
    try directory.writeFile(std.testing.io, .{ .sub_path = "second.fa", .data = second });
    try directory.writeFile(std.testing.io, .{ .sub_path = "both.fa", .data = first ++ second });
    var paths: [3][:0]u8 = undefined;
    for (&paths, [_][]const u8{ "first.fa", "second.fa", "both.fa" }) |*path, name| path.* = try directory.realPathFileAlloc(std.testing.io, name, allocator);
    return paths;
}

test "[integration] - [decoy command]: two target inputs give what their concatenation gives, each listed in the report" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const paths = try writeSplitTargets(allocator, directory.dir);
    defer for (paths) |path| allocator.free(path);
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "split.json", .data = "" });
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "whole.json", .data = "" });
    const split_report = try directory.dir.realPathFileAlloc(std.testing.io, "split.json", allocator);
    defer allocator.free(split_report);
    const whole_report = try directory.dir.realPathFileAlloc(std.testing.io, "whole.json", allocator);
    defer allocator.free(whole_report);

    var split_buffer: [4096]u8 = undefined;
    var whole_buffer: [4096]u8 = undefined;
    var failure: Failure = .{};
    const split = try runCommand(&.{ paths[0], paths[1], "--overlap", "tests/data/decoy-overlap.json", "--report", split_report }, &split_buffer, &failure);
    const whole = try runCommand(&.{ paths[2], "--overlap", "tests/data/decoy-overlap.json", "--report", whole_report }, &whole_buffer, &failure);
    try std.testing.expectEqualStrings(whole, split);

    var split_text: [8192]u8 = undefined;
    var whole_text: [8192]u8 = undefined;
    const split_json = try directory.dir.readFile(std.testing.io, "split.json", &split_text);
    const whole_json = try directory.dir.readFile(std.testing.io, "whole.json", &whole_text);
    try std.testing.expectEqual(@as(usize, 2), std.mem.count(u8, split_json, "\"role\": \"target\""));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, whole_json, "\"role\": \"target\""));
    const split_roles = std.mem.indexOf(u8, split_json, "\"roles\"").?;
    const whole_roles = std.mem.indexOf(u8, whole_json, "\"roles\"").?;
    try std.testing.expectEqualStrings(whole_json[whole_roles..], split_json[split_roles..]);
}
