//! Residues: the A-Z alphabet, sets of residues, and I read as L.
//!
//! Every letter is literal: an ambiguity code (B, J, X, Z) matches only itself and is never expanded.

const std = @import("std");

/// The letters a normalized protein holds.
pub const LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";

/// A set of residues: one bit per letter, A to Z.
pub const Set = struct {
    /// Letter `L` is bit `L & 63`: 'A' is bit 1 and 'Z' bit 26, so a lookup shifts by the letter
    /// itself, the shift count masked by the instruction, with no subtraction in the way.
    bits: u64 = 0,

    /// The set of `letters`, each A to Z; untrusted text is checked first
    /// (`rules.validateResidues`). Any other byte is a defect of the caller and panics.
    pub fn init(letters: []const u8) Set {
        var result: Set = .{};
        for (letters) |letter| {
            if (letter < 'A' or letter > 'Z') @panic("a residue set holds letters A to Z only");
            result.bits |= @as(u64, 1) << @as(u6, @truncate(letter));
        }
        return result;
    }

    /// Whether `byte` is a letter in the set; false for every other byte.
    pub inline fn contains(self: Set, byte: u8) bool {
        return byte >> 6 == 1 and self.containsLetter(byte);
    }

    /// Whether `letter`, A to Z, is in the set, without the range check `contains` makes: for the
    /// letters of a normalized sequence in hot loops. Any other byte gives a meaningless answer,
    /// never an invalid shift.
    pub inline fn containsLetter(self: Set, letter: u8) bool {
        return (self.bits >> @as(u6, @truncate(letter))) & 1 != 0;
    }

    pub inline fn eql(self: Set, other: Set) bool {
        return self.bits == other.bits;
    }

    pub inline fn isEmpty(self: Set) bool {
        return self.bits == 0;
    }

    /// How many letters the set holds.
    pub inline fn count(self: Set) u32 {
        return @popCount(self.bits);
    }

    /// The letters of the set in alphabetical order, written to `out`.
    pub fn members(self: Set, out: *[26]u8) []const u8 {
        var len: usize = 0;
        var rest = self.bits;
        while (rest != 0) : (rest &= rest - 1) {
            out[len] = @as(u8, 64) + @as(u8, @intCast(@ctz(rest)));
            len += 1;
        }
        return out[0..len];
    }

    /// This set with every letter of `other` added.
    pub fn with(self: Set, other: Set) Set {
        return .{ .bits = self.bits | other.bits };
    }

    /// This set with every letter of `excluded` removed.
    pub fn without(self: Set, excluded: Set) Set {
        return .{ .bits = self.bits & ~excluded.bits };
    }
};

/// Every letter.
pub const ALL = Set.init(LETTERS);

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

// --- Tests ---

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
        try std.testing.expectEqual(byte >= 'A' and byte <= 'Z', ALL.contains(byte));
    }
    try std.testing.expect(ALL.without(Set.init(LETTERS)).isEmpty());
    try std.testing.expect(!Set.init("A").eql(Set.init("B")));
    try std.testing.expectEqual(@as(u32, 26), ALL.count());
    try std.testing.expect(Set.init("KR").with(Set.init("P")).eql(Set.init("PKR")));
    try std.testing.expectEqual(@as(u32, 1), Set.init("AAA").count());
}
