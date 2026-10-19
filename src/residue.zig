//! Residues: the A-Z alphabet, sets of residues, I read as L, and the byte orders peptides sort
//! by.
//!
//! Every letter is literal: an ambiguity code (B, J, X, Z) matches only itself and is never expanded.

const std = @import("std");

/// The letters a normalized protein holds.
pub const LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";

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

/// Byte order of two residue strings, I read as L; eight residues at a time.
pub fn orderFolded(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = foldWord(std.mem.readInt(u64, a[at..][0..8], .big));
        const y = foldWord(std.mem.readInt(u64, b[at..][0..8], .big));
        if (x != y) return std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        const x = foldLetter(a[at]);
        const y = foldLetter(b[at]);
        if (x != y) return std.math.order(x, y);
    }
    return std.math.order(a.len, b.len);
}

/// Byte order of two strings, eight bytes at a time.
pub fn orderBytes(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = std.mem.readInt(u64, a[at..][0..8], .big);
        const y = std.mem.readInt(u64, b[at..][0..8], .big);
        if (x != y) return std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        if (a[at] != b[at]) return std.math.order(a[at], b[at]);
    }
    return std.math.order(a.len, b.len);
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
}

test "[unit] - [residue]: byte order compares by words and by bytes alike" {
    const cases = [_][2][]const u8{
        .{ "", "" },                 .{ "A", "" },                 .{ "PEPTIDEK", "PEPTIDEK" },
        .{ "PEPTIDEK", "PEPTIDER" }, .{ "PEPTIDEKA", "PEPTIDEK" }, .{ "AAAAAAAAAAAB", "AAAAAAAAAAAA" },
        .{ "Z", "AAAAAAAAA" },
    };
    for (cases) |case| {
        try std.testing.expectEqual(std.mem.order(u8, case[0], case[1]), orderBytes(case[0], case[1]));
        try std.testing.expectEqual(std.mem.order(u8, case[1], case[0]), orderBytes(case[1], case[0]));
    }
}

test "[unit] - [residue]: folded order reads I as L, by words and by bytes alike" {
    const cases = [_][2][]const u8{
        .{ "PEPTIDEK", "PEPTLDEK" }, .{ "IIIIIIIIIK", "LLLLLLLLLK" }, .{ "IIIIIIIIIA", "LLLLLLLLLK" },
        .{ "AIK", "ALK" },           .{ "MIKE", "MLKF" },             .{ "ILILILILILIL", "LLLLLLLLLLLM" },
        .{ "", "I" },                .{ "HIJKLMNOP", "HJJKLMNOP" },
    };
    for (cases) |case| {
        var fa: [16]u8 = undefined;
        var fb: [16]u8 = undefined;
        for (case[0], 0..) |letter, at| fa[at] = foldLetter(letter);
        for (case[1], 0..) |letter, at| fb[at] = foldLetter(letter);
        const want = std.mem.order(u8, fa[0..case[0].len], fb[0..case[1].len]);
        try std.testing.expectEqual(want, orderFolded(case[0], case[1]));
        try std.testing.expectEqual(want.invert(), orderFolded(case[1], case[0]));
    }
}
