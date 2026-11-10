//! Named pseudo-random generators, fully specified so a random decoy never changes with a library.
//!
//! Seeds come from content: the caller's seed mixed with a record's identifier and residues, so a
//! result does not depend on input order or on how the input was split.

const std = @import("std");

/// A seed from content. Starting from `h = mix(seed)`, each part folds in its length by
/// `h = mix(h ^ len)`, then its bytes as little-endian 64-bit words, the last one zero-padded,
/// each by `h = mix(h ^ word)`.
pub fn contentSeed(seed: u64, parts: []const []const u8) u64 {
    var h = mix(seed);
    for (parts) |part| {
        h = mix(h ^ part.len);
        var i: usize = 0;
        while (i + 8 <= part.len) : (i += 8) h = mix(h ^ std.mem.readInt(u64, part[i..][0..8], .little));
        if (i < part.len) {
            var tail: [8]u8 = @splat(0);
            @memcpy(tail[0 .. part.len - i], part[i..]);
            h = mix(h ^ std.mem.readInt(u64, &tail, .little));
        }
    }
    return h;
}

/// xoshiro256** 1.0 (Blackman and Vigna 2018).
pub const Generator = struct {
    s0: u64,
    s1: u64,
    s2: u64,
    s3: u64,

    /// Fills the state with the first four SplitMix64 outputs from state `seed`.
    pub fn init(seed: u64) Generator {
        var words: [4]u64 = undefined;
        for (&words, 0..) |*word, k| {
            word.* = mix(seed +% GOLDEN_GAMMA *% k);
            // Each word in a general register: computed side by side in one vector register, the
            // state stays there through the caller's loop, and moving words in and out of it
            // doubles the cost of every draw.
            std.mem.doNotOptimizeAway(word.*);
        }
        return .{ .s0 = words[0], .s1 = words[1], .s2 = words[2], .s3 = words[3] };
    }

    pub fn next(self: *Generator) u64 {
        const result = std.math.rotl(u64, self.s1 *% 5, 7) *% 9;
        const t = self.s1 << 17;
        self.s2 ^= self.s0;
        self.s3 ^= self.s1;
        self.s1 ^= self.s2;
        self.s0 ^= self.s3;
        self.s2 ^= t;
        self.s3 = std.math.rotl(u64, self.s3, 45);
        return result;
    }

    /// Uniform in `[0, bound)`, `bound > 0`, by Lemire's multiply-shift with rejection
    /// (Lemire 2019): the high word of `next() * bound`, drawn again while the low word is below
    /// `2^64 mod bound`.
    pub fn below(self: *Generator, bound: u64) u64 {
        std.debug.assert(bound > 0);
        var product = @as(u128, self.next()) * bound;
        var low: u64 = @truncate(product);
        if (low < bound) {
            const threshold = (0 -% bound) % bound;
            while (low < threshold) {
                product = @as(u128, self.next()) * bound;
                low = @truncate(product);
            }
        }
        return @intCast(product >> 64);
    }
};

/// The seed of attempt `attempt` at piece `piece` of a generated protein whose seed is
/// `protein_seed`: `mix(mix(protein_seed ^ piece) ^ attempt)`, so each piece and each attempt
/// draws on its own, whatever the other pieces drew.
pub fn pieceSeed(protein_seed: u64, piece: u64, attempt: u64) u64 {
    return mix(mix(protein_seed ^ piece) ^ attempt);
}

const GOLDEN_GAMMA: u64 = 0x9e3779b97f4a7c15;

/// SplitMix64's output function (Steele, Lea, Flood 2014) applied to `value + GOLDEN_GAMMA`:
/// the first SplitMix64 output from state `value`.
fn mix(value: u64) u64 {
    var z = value +% GOLDEN_GAMMA;
    z = (z ^ (z >> 30)) *% 0xbf58476d1ce4e5b9;
    z = (z ^ (z >> 27)) *% 0x94d049bb133111eb;
    return z ^ (z >> 31);
}

// --- Tests ---

test "[unit] - [random]: SplitMix64 and xoshiro256** equal their reference outputs" {
    // SplitMix64 from state 0, from the reference implementation.
    try std.testing.expectEqual(@as(u64, 0xe220a8397b1dcdaf), mix(0));
    try std.testing.expectEqual(@as(u64, 0x6e789e6aa1b965f4), mix(GOLDEN_GAMMA));
    try std.testing.expectEqual(@as(u64, 0x06c45d188009454f), mix(GOLDEN_GAMMA *% 2));

    // xoshiro256** from state {1, 2, 3, 4}, from the reference implementation.
    var generator = Generator{ .s0 = 1, .s1 = 2, .s2 = 3, .s3 = 4 };
    try std.testing.expectEqual(@as(u64, 11520), generator.next());
    try std.testing.expectEqual(@as(u64, 0), generator.next());
    try std.testing.expectEqual(@as(u64, 1509978240), generator.next());
    try std.testing.expectEqual(@as(u64, 1215971899390074240), generator.next());

    const seeded = Generator.init(0);
    try std.testing.expectEqual(Generator{ .s0 = 0xe220a8397b1dcdaf, .s1 = 0x6e789e6aa1b965f4, .s2 = 0x06c45d188009454f, .s3 = 0xf88bb8a8724c81ec }, seeded);
}

test "[unit] - [random]: bounded draws are the high word of the product, redrawn below the threshold" {
    for ([_]u64{ 1, 2, 3, 7, 26, 1000, (1 << 63) + 1, std.math.maxInt(u64) }) |bound| {
        var generator = Generator.init(bound);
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

test "[unit] - [random]: content seeds read each part's length and padded words" {
    // The specification written out for one short and one nine-byte part.
    var h = mix(7);
    h = mix(h ^ 2);
    h = mix(h ^ std.mem.readInt(u64, "P1\x00\x00\x00\x00\x00\x00", .little));
    h = mix(h ^ 9);
    h = mix(h ^ std.mem.readInt(u64, "MKVLAAGI", .little));
    h = mix(h ^ std.mem.readInt(u64, "L\x00\x00\x00\x00\x00\x00\x00", .little));
    try std.testing.expectEqual(h, contentSeed(7, &.{ "P1", "MKVLAAGIL" }));

    // The lengths keep part boundaries apart.
    try std.testing.expect(contentSeed(7, &.{ "P1", "MKV" }) != contentSeed(7, &.{ "P1M", "KV" }));
    try std.testing.expect(contentSeed(7, &.{ "P1", "MKV" }) != contentSeed(8, &.{ "P1", "MKV" }));
    try std.testing.expect(contentSeed(7, &.{ "A", "" }) != contentSeed(7, &.{"A"}));
}
