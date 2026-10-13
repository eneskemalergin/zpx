//! Residues: the A-Z alphabet, its ambiguity codes, and sets of residues.
//!
//! Every letter is literal: an ambiguity code matches only itself and is never expanded.

const std = @import("std");

/// The letters a normalized protein holds.
pub const letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";

/// Ambiguity codes: B (D or N), J (I or L), X (any), Z (E or Q). They have no single mass.
pub const ambiguous_letters = "BJXZ";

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

/// The ambiguity codes.
pub const ambiguous = Set.init(ambiguous_letters);

test "[unit] - [residue]: the alphabet is the 26 uppercase letters and holds every ambiguity code" {
    for (0..256) |value| {
        const byte: u8 = @intCast(value);
        try std.testing.expectEqual(byte >= 'A' and byte <= 'Z', all.contains(byte));
        try std.testing.expectEqual(std.mem.indexOfScalar(u8, ambiguous_letters, byte) != null, ambiguous.contains(byte));
    }
    try std.testing.expect(all.without(ambiguous).without(Set.init("ACDEFGHIKLMNOPQRSTUVWY")).isEmpty());
    try std.testing.expect(!Set.init("A").eql(Set.init("B")));
}
