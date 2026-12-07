//! Tests the decoy transforms against plain oracles, and the decoy job (`decoy.run`) end to end; one
//! run of `zpx decoy` checks the goldens of the job.

const std = @import("std");

const cli = @import("main").cli;
const digest = @import("zpx").digest;
const decoy = @import("zpx").decoy;
const decoy_command = @import("main").decoy_command;
const definition = @import("zpx").definition;
const Failure = @import("zpx").failure.Failure;
const fasta = @import("zpx").fasta;
const streams = @import("zpx").streams;
const overlap = @import("zpx").overlap;
const rules = @import("zpx").rules;
const spill = @import("zpx").spill;
const command = @import("command");

const FIXTURE_PATH = "tests/data/decoy.fa";

fn oracleReverse(out: []u8, sequence: []const u8, keep_initiator: bool) void {
    const kept: usize = if (keep_initiator and sequence.len > 0 and sequence[0] == 'M') 1 else 0;
    for (0..sequence.len) |i| out[i] = if (i < kept) sequence[i] else sequence[sequence.len - 1 - (i - kept)];
}

fn oracleReverseSwitch(out: []u8, sequence: []const u8, cut: []const u8, side: rules.Direction) void {
    const n = sequence.len;
    for (0..n) |i| out[i] = sequence[n - 1 - i];
    var is_cut: [256]bool = @splat(false);
    for (cut) |byte| is_cut[byte] = true;
    var i: usize = 0;
    while (i < n) {
        if (!is_cut[out[i]]) {
            i += 1;
            continue;
        }
        var end = i;
        while (end < n and is_cut[out[end]]) end += 1;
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
    var is_cut: [256]bool = @splat(false);
    for (cut) |byte| is_cut[byte] = true;
    for (1..sequence.len) |bond| {
        const byte = if (side == .after) sequence[bond - 1] else sequence[bond];
        if (is_cut[byte]) {
            out[count] = bond;
            count += 1;
        }
    }
    return count;
}

fn composition(bytes: []const u8) [256]usize {
    var counts: [256]usize = @splat(0);
    for (bytes) |byte| counts[byte] += 1;
    return counts;
}

fn checkCut(sequence: []const u8, cut: []const u8, side: rules.Direction, got: []u8, want: []u8, sites: []usize, boundaries: []usize) !void {
    const table = decoy.Cut.init(fasta.Set.init(cut));
    decoy.reverseSwitch(got, sequence, &table, side);
    oracleReverseSwitch(want, sequence, cut, side);
    try std.testing.expectEqualStrings(want[0..sequence.len], got[0..sequence.len]);

    const count = siteOracle(sequence, cut, side, sites);
    boundaries[0] = 0;
    @memcpy(boundaries[1 .. count + 1], sites[0..count]);
    boundaries[count + 1] = sequence.len;
    decoy.pseudoReverse(got, sequence, boundaries[0 .. count + 2], side);
    oraclePseudoReverse(want, sequence, sites[0..count], side);
    try std.testing.expectEqualStrings(want[0..sequence.len], got[0..sequence.len]);
}

// --- Tests ---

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
            for (cases) |case| try checkCut(s, case.cut, case.side, &got, &want, &sites, &boundaries);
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

test "[property] - [decoy transforms]: random proteins keep composition and cut-site residues, reversals undo themselves, and shuffles repeat for a seed" {
    var generator = decoy.Generator.init(2026);
    var sequence: [600]u8 = undefined;
    var decoy_bytes: [600]u8 = undefined;
    var again: [600]u8 = undefined;
    var found: std.ArrayList(usize) = .empty;
    defer found.deinit(std.testing.allocator);
    const trypsin = try rules.resolve("trypsin");
    const table = decoy.Cut.init(fasta.Set.init("KR"));
    for (0..3000) |_| {
        const len: usize = @intCast(generator.below(sequence.len + 1));
        for (sequence[0..len]) |*byte| byte.* = fasta.LETTERS[@intCast(generator.below(26))];
        if (len > 0 and generator.below(2) == 0) sequence[0] = 'M';
        const s = sequence[0..len];
        const composed = composition(s);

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
        try std.testing.expectEqualSlices(usize, &composed, &composition(decoy_bytes[0..len]));

        for ([_]bool{ false, true }) |keep| {
            const seed = decoy.contentSeed(5, &.{ "id", s });
            decoy.shuffle(&decoy_bytes, s, keep, seed);
            decoy.shuffle(&again, s, keep, seed);
            try std.testing.expectEqualStrings(decoy_bytes[0..len], again[0..len]);
            try std.testing.expectEqualSlices(usize, &composed, &composition(decoy_bytes[0..len]));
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
        for (cases) |case| try checkCut(s, case.cut, case.side, &got, &want, &sites, &boundaries);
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

test "[property] - [peptide decoys]: position maps cover every index once, and decoys reverse everything but the kept ends" {
    const last = [_]usize{ 3, 2, 1, 0, 4 };
    for (last, 0..) |want, index| try std.testing.expectEqual(want, decoy.peptideReverse(.last, index, 5));
    const first = [_]usize{ 0, 4, 3, 2, 1 };
    for (first, 0..) |want, index| try std.testing.expectEqual(want, decoy.peptideReverse(.first, index, 5));
    const both = [_]usize{ 0, 3, 2, 1, 4 };
    for (both, 0..) |want, index| try std.testing.expectEqual(want, decoy.peptideReverse(.both, index, 5));
    var prng = std.Random.DefaultPrng.init(0x7e9e);
    const random = prng.random();
    var peptide: [80]u8 = undefined;
    var out: [80]u8 = undefined;
    var expected: [80]u8 = undefined;
    for (1..peptide.len + 1) |len| {
        for (peptide[0..len]) |*residue| residue.* = 'A' + random.uintLessThan(u8, 26);
        for ([_]decoy.Kept{ .last, .first, .both }) |kept| {
            decoy.peptideDecoy(out[0..len], peptide[0..len], kept);
            var seen: [80]bool = @splat(false);
            for (0..len) |index| {
                const to = decoy.peptideReverse(kept, index, len);
                try std.testing.expect(to < len and !seen[to]);
                seen[to] = true;
            }
            @memcpy(expected[0..len], peptide[0..len]);
            const lo: usize = if (kept == .last) 0 else 1;
            const hi: usize = if (kept == .first) len else len - 1;
            if (lo < hi) std.mem.reverse(u8, expected[lo..hi]);
            try std.testing.expectEqualStrings(expected[0..len], out[0..len]);
        }
    }
}

test "[unit] - [random]: bounded draws are the high word of the product, redrawn below the threshold" {
    for ([_]u64{ 1, 2, 3, 7, 26, 1000, (1 << 63) + 1, std.math.maxInt(u64) }) |bound| {
        var generator = decoy.Generator.init(bound);
        var reference = generator;
        for (0..2000) |_| {
            const threshold = (0 -% bound) % bound;
            const expected = while (true) {
                const product = @as(u128, reference.next()) * bound;
                if (@as(u64, @truncate(product)) >= threshold) break @as(u64, @intCast(product >> 64));
            };
            try std.testing.expectEqual(expected, generator.below(bound));
        }
    }
}

test "[unit] - [random]: content seeds differ with the seed, a moved part boundary, or an empty part" {
    try std.testing.expect(decoy.contentSeed(7, &.{ "P1", "MKV" }) != decoy.contentSeed(7, &.{ "P1M", "KV" }));
    try std.testing.expect(decoy.contentSeed(7, &.{ "P1", "MKV" }) != decoy.contentSeed(8, &.{ "P1", "MKV" }));
    try std.testing.expect(decoy.contentSeed(7, &.{ "A", "" }) != decoy.contentSeed(7, &.{"A"}));
}

test "[unit] - [decoy rules]: named rules give their cleavage side and residues, and only five rules have none" {
    const Expect = struct { name: []const u8, side: rules.Direction, residues: []const u8 };
    for ([_]Expect{
        .{ .name = "trypsin", .side = .after, .residues = "KR" },
        .{ .name = "trypsin-no-proline", .side = .after, .residues = "KR" },
        .{ .name = "lys-c", .side = .after, .residues = "K" },
        .{ .name = "asp-n", .side = .before, .residues = "BDX" },
        .{ .name = "asp-n-before-d", .side = .before, .residues = "D" },
        .{ .name = "lys-n-before-k", .side = .before, .residues = "K" },
        .{ .name = "no-cleavage", .side = .after, .residues = "" },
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
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const sets = arena.allocator();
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
            try names.add(sets, &name, false);
            try sequences.add(sets, sequence[0..len], false);
            name_count += 1;
            try spans.prepare(sequence[0..len]);
            var cursor = spans.cursor();
            var in_record: NaiveSet = .{};
            const role = @intFromEnum(group);
            while (cursor.next()) |window| {
                const peptide = sequence[window.start..window.end];
                try naive[role].add(sets, peptide, false);
                try naive_il[role].add(sets, peptide, true);
                occurrences[role] += 1;
                if (in_record.has(peptide)) continue;
                try in_record.add(sets, peptide, false);
                if (!once[role].has(peptide)) {
                    try once[role].add(sets, peptide, false);
                } else if (!twice[role].has(peptide)) {
                    try twice[role].add(sets, peptide, false);
                }
            }
        }
        const found = try analysis.finish();
        const duplicates = try analysis.finishDuplicates();
        spilled += @intFromBool(analysis.peptides.top != null);

        var target_side: NaiveSet = .{};
        var target_side_il: NaiveSet = .{};
        var known_il: NaiveSet = .{};
        for (0..3) |group| {
            for (naive[group].items.items) |item| try target_side.add(sets, item, false);
            for (naive_il[group].items.items) |item| try target_side_il.add(sets, item, false);
            if (group < 2) for (naive_il[group].items.items) |item| try known_il.add(sets, item, false);
        }
        for (&naive) |*item| item.finish(sets);
        for (&naive_il) |*item| item.finish(sets);
        target_side.finish(sets);
        target_side_il.finish(sets);
        known_il.finish(sets);
        names.finish(sets);
        sequences.finish(sets);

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
        if (target_side.items.items.len == 0) {
            try std.testing.expect(found.distinct_ratio == null);
        } else {
            const ratio = @as(f64, @floatFromInt(naive[3].items.items.len)) / @as(f64, @floatFromInt(target_side.items.items.len));
            try std.testing.expectApproxEqAbs(ratio, found.distinct_ratio.?.value, 1e-12);
        }

        if (target_side.items.items.len == 0 or naive[3].items.items.len == 0) {
            try std.testing.expect(found.length_distance == null);
        } else {
            var tvd: f64 = 0;
            for (0..13) |len| {
                var in_a: f64 = 0;
                var in_b: f64 = 0;
                for (target_side.items.items) |item| in_a += @floatFromInt(@intFromBool(item.len == len));
                for (naive[3].items.items) |item| in_b += @floatFromInt(@intFromBool(item.len == len));
                tvd += @abs(in_a / @as(f64, @floatFromInt(target_side.items.items.len)) - in_b / @as(f64, @floatFromInt(naive[3].items.items.len)));
            }
            try std.testing.expectApproxEqAbs(tvd / 2, found.length_distance.?.value, 1e-12);
        }

        if (naive[2].items.items.len > 0 or found.entrapment_known_il != null) {
            const shared = naive_il[2].shared(&known_il);
            try std.testing.expectEqual(shared, found.entrapment_known_il.?);
            if (known_il.items.items.len == 0) {
                try std.testing.expect(found.entrapment_ratio == null);
            } else {
                const r = @as(f64, @floatFromInt(naive_il[2].items.items.len - shared)) / @as(f64, @floatFromInt(known_il.items.items.len));
                try std.testing.expectApproxEqAbs(r, found.entrapment_ratio.?.value, 1e-12);
            }
        } else {
            try std.testing.expect(found.entrapment_known_il == null);
            try std.testing.expect(found.entrapment_ratio == null);
        }
        try std.testing.expectEqual(name_count - names.items.items.len, duplicates.identifiers);
        try std.testing.expectEqual(name_count - sequences.items.items.len, duplicates.sequences);
    }
    try std.testing.expect(spilled > 0);
}

test "[edge] - [decoy overlap]: a peptide table that spills under a small budget gives the same counts with I = L folded" {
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

test "[edge] - [decoy overlap]: an ambiguity reject leaves a record's peptides out of the occurrences and keeps the record in duplicates" {
    const allocator = std.testing.allocator;
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 0, .ambiguity = .reject }, null);
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    var analysis = overlap.Analysis.init(allocator, &set, &spill_area, .{ .duplicates = true });
    defer analysis.deinit();
    try analysis.add(.target, "", "P1", "AKAAK");
    try analysis.add(.target, "", "P2", "AKXAK");
    try analysis.add(.target, "", "P2", "AKXAK");
    const found = try analysis.finish();
    try std.testing.expectEqual(@as(u64, 2), found.occurrences.target);
    try std.testing.expectEqual(@as(u64, 2), found.distinct.target);
    const duplicates = try analysis.finishDuplicates();
    try std.testing.expectEqual(@as(u64, 1), duplicates.identifiers);
    try std.testing.expectEqual(@as(u64, 1), duplicates.sequences);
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
    var path: [std.fs.max_path_bytes]u8 = undefined;
    return runFailing(input, role, settings, order, buffer, &path, &failure);
}

fn runFailing(input: []const u8, role: fasta.Role, settings: decoy.Options, order: decoy.Order, buffer: []u8, path: []u8, failure: *Failure) !JobRun {
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(io, .{ .sub_path = "input.fa", .data = input });
    const job_inputs = try streams.Inputs.init(&.{.{ .path = path[0..try directory.dir.realPathFile(io, "input.fa", path)], .role = role }});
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
    const refused = [_][2][]const u8{
        .{ input, "rev_" },
        .{ ">P1\nAK\n>DECOY_P2\nKA\n", "DECOY_" },
        .{ ">P1\nAK\n>P2_REVERSED\nKA\n", "_REVERSED" },
    };
    for (refused) |case| {
        var failure: Failure = .{};
        var path: [std.fs.max_path_bytes]u8 = undefined;
        try std.testing.expectError(error.TaggedInput, runFailing(case[0], .target, .{}, .interleaved, &buffer, &path, &failure));
        try std.testing.expect(std.mem.endsWith(u8, failure.path.?, "/input.fa"));
        try std.testing.expectEqual(@as(?u64, 1), failure.record);
        try std.testing.expectEqualStrings(case[1], failure.value.?);
    }

    const passed = try runJob(input, .{ .tagged = .pass }, .interleaved, &buffer);
    try std.testing.expectEqualStrings(">P1\nAK\n>rev_P1\nKA\n>rev_P0 kept\nKA\n>P2\nCD\n>rev_P2\nDC\n", passed.output);
    try std.testing.expectEqual(decoy.RoleCounts{ .records = 3, .residues = 6, .decoys = 2 }, passed.counts.read.get(.target));
    try std.testing.expectEqual(@as(usize, 1), passed.counts.tagged);

    const only = try runJob(input, .{ .tagged = .pass }, .@"decoys-only", &buffer);
    try std.testing.expectEqualStrings(">rev_P1\nKA\n>rev_P2\nDC\n", only.output);

    const decoy_passed = try runJob(refused[1][0], .{ .tagged = .pass }, .interleaved, &buffer);
    try std.testing.expectEqualStrings(">P1\nAK\n>rev_P1\nKA\n>DECOY_P2\nKA\n", decoy_passed.output);
    try std.testing.expectEqual(@as(usize, 1), decoy_passed.counts.tagged);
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

    const contaminant_entrapment = try runRole(input, .contaminant, .{ .tagged = .pass, .entrapment = .{ .copies = 1, .rule = try rules.resolve("trypsin") } }, .interleaved, &buffer);
    try std.testing.expectEqualStrings(contaminants.output, contaminant_entrapment.output);
    try std.testing.expect(std.mem.indexOf(u8, contaminant_entrapment.output, "entrap_") == null);
}

test "[edge] - [decoy job]: a rule with no cleavage sites reverses each record whole for every method that takes one" {
    var buffer: [512]u8 = undefined;
    const no_cleavage = try rules.resolve("no-cleavage");
    const methods = [_]decoy.Method{
        .{ .reverse = .{} },
        .{ .@"reverse-switch" = no_cleavage },
        .{ .@"pseudo-reverse" = no_cleavage },
    };
    for (methods) |method| {
        const reversed = try runJob(">P1\nMKWVTFISLLK\n", .{ .method = method }, .@"decoys-only", &buffer);
        try std.testing.expectEqualStrings(">rev_P1\nKLLSIFTVWKM\n", reversed.output);
    }
}

test "[failure] - [decoy job]: refuses entrapment copies of zero and of more than MAX_ENTRAPMENT_COPIES" {
    const allocator = std.testing.allocator;
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    const input = streams.Input{ .path = FIXTURE_PATH, .role = .target };
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    const one = try streams.Inputs.init(&.{input});
    const trypsin = try rules.resolve("trypsin");
    for ([_]u8{ 0, decoy.MAX_ENTRAPMENT_COPIES + 1 }) |copies| {
        const options: decoy.Options = .{ .entrapment = .{ .copies = copies, .rule = trypsin } };
        try std.testing.expectError(error.InvalidEntrapmentCopies, decoy.run(allocator, std.testing.io, .{ .inputs = &one, .settings = options, .scratch = &spill_area }, .{ .data = &writer }, &failure));
    }
}

test "[failure] - [decoy job]: refuses a method and entrapment that disagree, and accepts ones that agree" {
    const allocator = std.testing.allocator;
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    const input = streams.Input{ .path = FIXTURE_PATH, .role = .target };
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    const one = try streams.Inputs.init(&.{input});
    const trypsin = try rules.resolve("trypsin");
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
}

test "[failure] - [decoy job]: refuses standard input given twice" {
    const allocator = std.testing.allocator;
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: Failure = .{};
    var spill_area = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer spill_area.deinit();
    const stdin = streams.Input{ .path = "-", .role = .target };
    try std.testing.expectError(error.RepeatedStandardInput, decoy.run(allocator, std.testing.io, .{ .inputs = &(try streams.Inputs.init(&.{ stdin, stdin })), .settings = .{}, .scratch = &spill_area }, .{ .data = &writer }, &failure));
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
    const job_inputs = try streams.Inputs.init(&.{.{ .path = path, .role = .target }});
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
    _ = try decoy.run(allocator, std.testing.io, .{ .inputs = &(try streams.Inputs.init(&.{.{ .path = FIXTURE_PATH, .role = .target }})), .settings = options, .scratch = &scratch }, .{ .data = &output.writer }, &failure);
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
    const last = "t" ** decoy.MAX_TAG_LEN ++ "e" ** decoy.MAX_TAG_LEN ++ std.fmt.comptimePrint("{d}_", .{decoy.MAX_ENTRAPMENT_COPIES});
    var found = false;
    for (names.items) |name| found = found or std.mem.startsWith(u8, name, last);
    try std.testing.expect(found);
}

test "[edge] - [decoy job]: accepts a tag of exactly MAX_TAG_LEN bytes" {
    var buffer: [128]u8 = undefined;
    const accepted = try runJob(">P1\nAK\n", .{ .tag = "t" ** decoy.MAX_TAG_LEN }, .@"decoys-only", &buffer);
    try std.testing.expectEqualStrings(">" ++ "t" ** decoy.MAX_TAG_LEN ++ "P1\nKA\n", accepted.output);
}

test "[failure] - [decoy job]: rejects each unusable tag by name, and a rule without one cleavage side" {
    var buffer: [64]u8 = undefined;
    const trypsin = try rules.resolve("trypsin");
    var path: [std.fs.max_path_bytes]u8 = undefined;
    for ([_][]const u8{ "", "rev ", "a\tb", "x\x01", "x" ** (decoy.MAX_TAG_LEN + 1) }) |tag| {
        var failure: Failure = .{};
        try std.testing.expectError(error.InvalidTag, runFailing(">P1\nAK\n", .target, .{ .tag = tag }, .interleaved, &buffer, &path, &failure));
        try std.testing.expectEqualStrings(tag, failure.value.?);
        failure = .{};
        try std.testing.expectError(error.InvalidTag, runFailing(">P1\nAK\n", .target, .{ .entrapment = .{ .copies = 1, .rule = trypsin, .tag = tag } }, .interleaved, &buffer, &path, &failure));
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

test "[cli] - [decoy command]: every method and order matches its golden" {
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

    var library_buffer: [4096]u8 = undefined;
    const library = try runJob(@embedFile("data/decoy.fa"), .{}, .interleaved, &library_buffer);
    try std.testing.expectEqualStrings(@embedFile("golden/decoy/reverse.fa"), library.output);
}

test "[cli] - [decoy command]: a named pipe read in two passes gives the golden of its file" {
    const cases = [_]struct { args: []const []const u8, golden: []const u8 }{
        .{ .args = &.{ "--keep-initiator", "--order", "targets-first" }, .golden = @embedFile("golden/decoy/reverse-initiator-targets-first.fa") },
        .{ .args = &.{ "--digest", "trypsin", "--entrapment-copies", "2", "--seed", "5" }, .golden = @embedFile("golden/decoy/entrapment-trypsin-2.fa") },
        .{ .args = &.{ "--contaminants", "tests/data/decoy-contaminants.fa", "--entrapment", "tests/data/decoy-entrapment.fa", "--decoy-input", "tests/data/decoy-decoys.fa", "--contaminant-decoys", "no", "--order", "targets-first" }, .golden = @embedFile("golden/decoy/roles-targets-first.fa") },
    };
    for (cases) |case| {
        const input = try command.pipe(@embedFile("data/decoy.fa"));
        defer input.close();
        var args: [16][]const u8 = undefined;
        args[0] = input.path();
        @memcpy(args[1..][0..case.args.len], case.args);
        var buffer: [4096]u8 = undefined;
        var failure: Failure = .{};
        const output = try runCommand(args[0 .. 1 + case.args.len], &buffer, &failure);
        try std.testing.expectEqualStrings(case.golden, output);
    }
}

test "[cli] - [decoy command]: a malformed record in a named pipe read in two passes is reported under the pipe's path" {
    for ([_][]const []const u8{ &.{ "--order", "targets-first" }, &.{ "--digest", "trypsin", "--entrapment-copies", "1" } }) |options| {
        const input = try command.pipe(">good\nMKAAR\n>bad\nMK1AA\n");
        defer input.close();
        var args: [8][]const u8 = undefined;
        args[0] = "tests/data/decoy.fa";
        args[1] = input.path();
        @memcpy(args[2..][0..options.len], options);
        var buffer: [4096]u8 = undefined;
        var failure: Failure = .{};
        try std.testing.expectError(error.InvalidSequenceByte, runCommand(args[0 .. 2 + options.len], &buffer, &failure));
        try std.testing.expectEqualStrings(input.path(), failure.path.?);
        try std.testing.expectEqual(4, failure.position.?.line);
    }
}

fn runFiles(inputs: []const streams.Input, settings: decoy.Options, peptides_of: ?*const definition.Definition, overlap_path: ?[]const u8, report: ?*std.Io.Writer, data: *std.Io.Writer) !decoy.Summary {
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const job_inputs = try streams.Inputs.init(inputs);
    var failure: Failure = .{};
    return decoy.run(std.testing.allocator, std.testing.io, .{ .inputs = &job_inputs, .settings = settings, .overlap = peptides_of, .overlap_path = overlap_path, .scratch = &scratch }, .{ .data = data, .report = report }, &failure);
}

test "[integration] - [decoy job]: the peptide section counts every role's peptides" {
    var set = try definition.parse(std.testing.allocator, @embedFile("data/decoy-overlap.json"), null);
    defer set.deinit();
    var data: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer data.deinit();
    var report_out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer report_out.deinit();
    _ = try runFiles(&.{
        .{ .path = FIXTURE_PATH, .role = .target },
        .{ .path = "tests/data/decoy-contaminants.fa", .role = .contaminant },
    }, .{ .entrapment = .{ .copies = 1, .rule = try rules.resolve("trypsin-low") } }, &set, "tests/data/decoy-overlap.json", &report_out.writer, &data.writer);
    const report = report_out.written();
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

test "[integration] - [decoy job]: the report names the shuffle method, the entrapment settings, and every role's counts" {
    var data: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer data.deinit();
    var report_out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer report_out.deinit();
    _ = try runFiles(&.{.{ .path = FIXTURE_PATH, .role = .target }}, .{ .method = .{ .shuffle = .{} } }, null, null, &report_out.writer, &data.writer);
    const report = report_out.written();
    try std.testing.expect(std.mem.indexOf(u8, report, "\"method\": \"shuffle\",\n    \"rule\": null,\n    \"seed\": 0,") != null);
    try std.testing.expect(std.mem.indexOf(u8, report, "\"target\": {\n      \"records\": 5,\n      \"residues\": 115,\n      \"decoys\": 5\n    },") != null);

    var entrapment_data: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer entrapment_data.deinit();
    var entrapment_report: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer entrapment_report.deinit();
    _ = try runFiles(&.{.{ .path = FIXTURE_PATH, .role = .target }}, .{ .entrapment = .{ .copies = 1, .rule = try rules.resolve("trypsin") } }, null, null, &entrapment_report.writer, &entrapment_data.writer);
    const entrapped = entrapment_report.written();
    try std.testing.expect(std.mem.indexOf(u8, entrapped, "    \"rule\": \"trypsin\",\n    \"seed\": 0,\n") != null);
    const from = std.mem.indexOf(u8, entrapped, "    \"entrapment_copies\"").?;
    try std.testing.expectEqualStrings(
        \\    "entrapment_copies": 1,
        \\    "entrapment_tag": "entrap_",
        \\    "overlap": null
        \\  },
        \\  "roles": {
        \\    "target": {
        \\      "records": 5,
        \\      "residues": 115,
        \\      "decoys": 5
        \\    },
        \\    "contaminant": {
        \\      "records": 0,
        \\      "residues": 0,
        \\      "decoys": 0
        \\    },
        \\    "entrapment": {
        \\      "records": 0,
        \\      "residues": 0,
        \\      "decoys": 0
        \\    },
        \\    "generated_entrapment": {
        \\      "records": 5,
        \\      "residues": 115,
        \\      "decoys": 5
        \\    },
        \\    "decoy": {
        \\      "records": 0,
        \\      "residues": 0,
        \\      "decoys": 0
        \\    }
        \\  },
        \\  "tagged_records": 0,
        \\  "entrapment": {
        \\    "pieces": 17,
        \\    "pieces_reshuffled": 1,
        \\    "pieces_kept": 1
        \\  },
        \\  "peptides": null,
        \\  "duplicates": null
        \\}
        \\
    , entrapped[from..]);
}

test "[edge] - [decoy job]: a tag that is not UTF-8 is written into the report as a JSON string of byte escapes" {
    var data: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer data.deinit();
    var report_out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer report_out.deinit();
    _ = try runFiles(&.{.{ .path = FIXTURE_PATH, .role = .target }}, .{ .tag = "\xff" }, null, null, &report_out.writer, &data.writer);
    try std.testing.expect(std.mem.indexOf(u8, report_out.written(), "    \"tag\": \"\\\\xff\",\n") != null);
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

test "[integration] - [decoy job]: two target inputs give what their concatenation gives, each listed in the report" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const paths = try writeSplitTargets(allocator, directory.dir);
    defer for (paths) |path| allocator.free(path);
    var set = try definition.parse(allocator, @embedFile("data/decoy-overlap.json"), null);
    defer set.deinit();

    var split_data: std.Io.Writer.Allocating = .init(allocator);
    defer split_data.deinit();
    var split_report: std.Io.Writer.Allocating = .init(allocator);
    defer split_report.deinit();
    _ = try runFiles(&.{ .{ .path = paths[0], .role = .target }, .{ .path = paths[1], .role = .target } }, .{}, &set, "tests/data/decoy-overlap.json", &split_report.writer, &split_data.writer);
    var whole_data: std.Io.Writer.Allocating = .init(allocator);
    defer whole_data.deinit();
    var whole_report: std.Io.Writer.Allocating = .init(allocator);
    defer whole_report.deinit();
    _ = try runFiles(&.{.{ .path = paths[2], .role = .target }}, .{}, &set, "tests/data/decoy-overlap.json", &whole_report.writer, &whole_data.writer);
    try std.testing.expectEqualStrings(whole_data.written(), split_data.written());

    const split_json = split_report.written();
    const whole_json = whole_report.written();
    try std.testing.expectEqual(@as(usize, 2), std.mem.count(u8, split_json, "\"role\": \"target\""));
    try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, whole_json, "\"role\": \"target\""));
    const split_roles = std.mem.indexOf(u8, split_json, "\"roles\"").?;
    const whole_roles = std.mem.indexOf(u8, whole_json, "\"roles\"").?;
    try std.testing.expectEqualStrings(whole_json[whole_roles..], split_json[split_roles..]);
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
            const result = try command.run(args[0 .. refusal.len + 4], &stdout_buffer, &stderr_buffer);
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
        const result = try command.run(&.{ "decoy", input, "--report", report }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
    }
    const text = try directory.dir.readFileAlloc(std.testing.io, "report.json", allocator, .limited(64));
    defer allocator.free(text);
    try std.testing.expectEqualStrings("kept\n", text);
    try command.expectNames(&directory.dir, &.{ "tagged.fa", "report.json" });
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
        const result = try command.run(&.{ "decoy", FIXTURE_PATH, "--report", report }, &stdout_buffer, &stderr_buffer);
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
    var failure: Failure = .{};
    try decoy_command.run(allocator, io, &cursor, dir, &records.writer, &failure);
    const report = try directory.dir.readFileAlloc(io, "report.json", allocator, .limited(1 << 20));
    defer allocator.free(report);

    const document = try std.Io.Dir.cwd().readFileAlloc(io, overlap_path, allocator, .limited(1 << 20));
    defer allocator.free(document);
    var set = try definition.parse(allocator, document, null);
    defer set.deinit();
    const inputs = try streams.Inputs.init(&.{.{ .path = FIXTURE_PATH, .role = .target }});
    var scratch = spill.Scratch.init(allocator, io, .memory);
    defer scratch.deinit();
    var expected_records: std.Io.Writer.Allocating = .init(allocator);
    defer expected_records.deinit();
    var expected_report: std.Io.Writer.Allocating = .init(allocator);
    defer expected_report.deinit();
    failure = .{};
    _ = try decoy.run(allocator, io, .{
        .inputs = &inputs,
        .settings = .{ .method = .{ .shuffle = .{ .seed = 7 } } },
        .overlap = &set,
        .overlap_path = overlap_path,
        .scratch = &scratch,
    }, .{ .data = &expected_records.writer, .report = &expected_report.writer }, &failure);
    try std.testing.expectEqualStrings(expected_records.written(), records.written());
    try std.testing.expectEqualStrings(expected_report.written(), report);
}
test "[unit] - [decoy]: the command's defaults are the library's" {
    var owned: ?rules.OwnedRule = null;
    defer if (owned) |*rule| rule.deinit();
    var failure: Failure = .{};
    var plain_args = cli.Args.init(&.{"tests/data/decoy.fa"});
    const plain = (try decoy_command.parse(std.testing.allocator, std.testing.io, &plain_args, &owned, &failure)).options;
    const defaults = decoy.Options{};
    try std.testing.expectEqual(std.meta.activeTag(defaults.method), std.meta.activeTag(plain.method));
    try std.testing.expectEqual(defaults.method.keepsInitiator(), plain.method.keepsInitiator());
    try std.testing.expectEqualStrings(defaults.tag, plain.tag);
    try std.testing.expectEqual(defaults.tagged, plain.tagged);
    try std.testing.expectEqual(defaults.contaminant_decoys, plain.contaminant_decoys);
    try std.testing.expectEqual(null, plain.entrapment);
    var entrapment_args = cli.Args.init(&.{ "tests/data/decoy.fa", "--entrapment-copies", "1", "--digest", "trypsin" });
    const entrapment = (try decoy_command.parse(std.testing.allocator, std.testing.io, &entrapment_args, &owned, &failure)).options.entrapment.?;
    const library = decoy.Entrapment{ .copies = 1, .rule = entrapment.rule };
    try std.testing.expectEqualStrings(library.tag, entrapment.tag);
    try std.testing.expectEqual(library.seed, entrapment.seed);
    try std.testing.expectEqualStrings("trypsin", entrapment.rule.canonical_id);
}
test "[cli] - [decoy]: reports usage errors and tagged input with its record" {
    const usage_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--method", "pseudo-reverse" }, .message = "zpx: usage error: --method pseudo-reverse needs a rule [usage.missing-rule]\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--tag", "rev " }, .message = "zpx: --tag \"rev \": settings error: a tag is 1 to 64 bytes, with no space or control byte [settings.tag]\n" },
    };
    for (usage_cases) |case| {
        try command.expectUsageRefusal(case.args, case.message);
    }

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">P1\nAK\n>rev_P1\nKA\n" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const result = try command.run(&.{ "decoy", input_path }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.failure, result.exit_code);
    var expected_buffer: [512]u8 = undefined;
    const expected = try std.fmt.bufPrint(&expected_buffer, "zpx: {s}: input error: record 2 (rev_P1) already carries the decoy tag rev_ [input.decoy-tag]\n  hint: pass --tagged pass, or give its decoys with --decoy-input\n", .{input_path});
    try std.testing.expectEqualStrings(expected, result.stderr);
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
        if (case.err == error.InvalidChoice) try std.testing.expectEqualStrings(case.args[1], failure.option.?);
    }
}
