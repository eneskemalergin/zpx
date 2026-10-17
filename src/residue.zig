//! Residues: the A-Z alphabet and sets of residues.
//!
//! Every letter is literal: an ambiguity code (B, J, X, Z) matches only itself and is never expanded.

const std = @import("std");

/// The letters a normalized protein holds.
pub const letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";

/// A set of bytes, one bit each; rules use it for residues.
pub const Set = struct {
    words: [4]u64 = .{ 0, 0, 0, 0 },

    /// Builds a membership set from byte values.
    pub fn init(bytes: []const u8) Set {
        var result: Set = .{};
        for (bytes) |byte| {
            result.words[byte >> 6] |= @as(u64, 1) << @intCast(byte & 63);
        }
        return result;
    }

    /// Reports whether `byte` belongs to the set.
    pub inline fn contains(self: *const Set, byte: u8) bool {
        return self.words[byte >> 6] & (@as(u64, 1) << @intCast(byte & 63)) != 0;
    }

    /// Reports whether both sets contain the same bytes.
    pub inline fn eql(self: Set, other: Set) bool {
        return self.words[0] == other.words[0] and
            self.words[1] == other.words[1] and
            self.words[2] == other.words[2] and
            self.words[3] == other.words[3];
    }

    /// Reports whether no byte is present in the set.
    pub inline fn isEmpty(self: Set) bool {
        return self.words[0] == 0 and self.words[1] == 0 and
            self.words[2] == 0 and self.words[3] == 0;
    }

    /// Returns this set with every byte in `excluded` removed.
    pub fn without(self: Set, excluded: Set) Set {
        return .{ .words = .{
            self.words[0] & ~excluded.words[0],
            self.words[1] & ~excluded.words[1],
            self.words[2] & ~excluded.words[2],
            self.words[3] & ~excluded.words[3],
        } };
    }
};

/// Every letter.
pub const all = Set.init(letters);

/// `letter` with I read as L: the two weigh the same, so no mass tells them apart.
pub inline fn foldLetter(letter: u8) u8 {
    return if (letter == 'I') 'L' else letter;
}

/// Eight residues of a word, in either byte order, each folded as `foldLetter` folds it.
/// Residues are below 0x80, so the zero-byte test is exact.
pub inline fn foldWord(word: u64) u64 {
    const ones: u64 = 0x0101010101010101;
    const low7 = 0x7f * ones;
    const differ = word ^ ('I' * ones);
    const nonzero = ((differ & low7) + low7) | differ;
    const is_i = ~nonzero & (0x80 * ones);
    return word ^ ((is_i >> 7) * ('I' ^ 'L'));
}

test "[property] - [residue]: a word folds as its letters do" {
    var prng = std.Random.DefaultPrng.init(0xf01d);
    const random = prng.random();
    for (0..2000) |_| {
        var bytes: [8]u8 = undefined;
        for (&bytes) |*byte| byte.* = if (random.boolean()) "IL"[random.uintLessThan(usize, 2)] else random.uintLessThan(u8, 0x80);
        var folded: [8]u8 = undefined;
        for (&folded, bytes) |*out, byte| out.* = foldLetter(byte);
        try std.testing.expectEqual(std.mem.readInt(u64, &folded, .big), foldWord(std.mem.readInt(u64, &bytes, .big)));
    }
}

test "[unit] - [residue]: the alphabet is the 26 uppercase letters" {
    for (0..256) |value| {
        const byte: u8 = @intCast(value);
        try std.testing.expectEqual(byte >= 'A' and byte <= 'Z', all.contains(byte));
    }
    try std.testing.expect(all.without(Set.init(letters)).isEmpty());
    try std.testing.expect(!Set.init("A").eql(Set.init("B")));
}
