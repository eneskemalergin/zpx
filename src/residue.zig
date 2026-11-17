//! Residues: the A-Z alphabet, sets of residues, and I read as L.
//!
//! Every letter is literal: an ambiguity code (B, J, X, Z) matches only itself and is never expanded.

const std = @import("std");

pub const LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";

pub const Set = struct {
    bits: u64 = 0,

    pub fn init(letters: []const u8) Set {
        var result: Set = .{};
        for (letters) |letter| {
            if (letter < 'A' or letter > 'Z') @panic("a residue set holds letters A to Z only");
            result.bits |= @as(u64, 1) << @as(u6, @truncate(letter));
        }
        return result;
    }

    pub inline fn contains(self: Set, byte: u8) bool {
        return byte >> 6 == 1 and self.containsLetter(byte);
    }

    pub inline fn containsLetter(self: Set, letter: u8) bool {
        return (self.bits >> @as(u6, @truncate(letter))) & 1 != 0;
    }

    pub inline fn eql(self: Set, other: Set) bool {
        return self.bits == other.bits;
    }

    pub inline fn isEmpty(self: Set) bool {
        return self.bits == 0;
    }

    pub inline fn count(self: Set) u32 {
        return @popCount(self.bits);
    }

    pub fn members(self: Set, out: *[26]u8) []const u8 {
        var len: usize = 0;
        var rest = self.bits;
        while (rest != 0) : (rest &= rest - 1) {
            out[len] = @as(u8, 64) + @as(u8, @intCast(@ctz(rest)));
            len += 1;
        }
        return out[0..len];
    }

    pub fn with(self: Set, other: Set) Set {
        return .{ .bits = self.bits | other.bits };
    }

    pub fn without(self: Set, excluded: Set) Set {
        return .{ .bits = self.bits & ~excluded.bits };
    }
};

pub const ALL = Set.init(LETTERS);

pub inline fn foldLetter(letter: u8) u8 {
    return if (letter == 'I') 'L' else letter;
}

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
        try std.testing.expectEqual(byte >= 'A' and byte <= 'Z', ALL.contains(byte));
    }
    try std.testing.expect(ALL.without(Set.init(LETTERS)).isEmpty());
    try std.testing.expect(!Set.init("A").eql(Set.init("B")));
    try std.testing.expectEqual(@as(u32, 26), ALL.count());
    try std.testing.expect(Set.init("KR").with(Set.init("P")).eql(Set.init("PKR")));
    try std.testing.expectEqual(@as(u32, 1), Set.init("AAA").count());
}
