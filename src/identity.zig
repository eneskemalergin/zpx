//! Peptide identity: the policies that decide when two peptides are one, and the key whose byte
//! order is the peptides' canonical order under both, which every sorted peptide stream uses.
//! Peptides are compared by their residues, never by hashes.

const std = @import("std");

const residue = @import("residue");

/// How two peptides compare. Both policies order peptides by their bytes with I read as L.
pub const Policy = enum {
    /// Equal bytes. Peptides equal under I = L are neighbors, ordered by their bytes, so one sorted
    /// stream answers exact and I = L questions.
    exact,
    /// Equal after mapping I to L, which mass cannot tell apart.
    il,
};

/// The most bytes `writeKey` writes for a peptide of `len` residues.
pub fn keyBytes(len: usize) usize {
    return len + 1 + (len + 7) / 8;
}

/// Writes the key of `peptide` to the start of `out`, which holds at least
/// `keyBytes(peptide.len)` bytes, and returns it: the residues with I written as L, a zero byte,
/// then one bit per I or L in order (0 for I, 1 for L), packed from the high bit and padded with
/// zero bits. Byte order on keys is the canonical order of peptides, by residues with I read as L
/// and then as written; `comparedLen` says how much of a key each policy compares.
pub fn writeKey(out: []u8, peptide: []const u8) []const u8 {
    var bits = KeyBits{ .out = out, .at = peptide.len + 1 };
    // Eight residues at a time, visiting only the I and L among them.
    var at: usize = 0;
    while (at + 8 <= peptide.len) : (at += 8) {
        const folded = residue.foldWord(std.mem.readInt(u64, peptide[at..][0..8], .little));
        std.mem.writeInt(u64, out[at..][0..8], folded, .little);
        const differ = folded ^ (@as(u64, 'L') * 0x0101010101010101);
        const low7: u64 = 0x7f7f7f7f7f7f7f7f;
        var leucines = ~(((differ & low7) +% low7) | differ) & 0x8080808080808080;
        while (leucines != 0) : (leucines &= leucines - 1) bits.push(peptide[at + @ctz(leucines) / 8] == 'L');
    }
    for (peptide[at..], out[at..peptide.len]) |letter, *folded| {
        folded.* = residue.foldLetter(letter);
        if (folded.* == 'L') bits.push(letter == 'L');
    }
    out[peptide.len] = 0;
    return out[0..bits.finish()];
}

/// The I/L bits of a key, packed from the high bit as they come.
const KeyBits = struct {
    out: []u8,
    at: usize,
    bits: u8 = 0,
    bit: u8 = 0x80,

    fn push(self: *KeyBits, leucine: bool) void {
        if (leucine) self.bits |= self.bit;
        self.bit >>= 1;
        if (self.bit == 0) {
            self.out[self.at] = self.bits;
            self.at += 1;
            self.bits = 0;
            self.bit = 0x80;
        }
    }

    /// Writes the last partial byte and returns the key's length.
    fn finish(self: *KeyBits) usize {
        if (self.bit != 0x80) {
            self.out[self.at] = self.bits;
            self.at += 1;
        }
        return self.at;
    }
};

/// How many leading bytes of a key decide equality under `policy`: under `il` the folded
/// residues and their zero byte, under `exact` the whole key.
pub fn comparedLen(key: []const u8, policy: Policy) usize {
    if (policy == .exact) return key.len;
    // The first zero byte, eight bytes at a time.
    var at: usize = 0;
    while (at + 8 <= key.len) : (at += 8) {
        const word = std.mem.readInt(u64, key[at..][0..8], .little);
        const low7: u64 = 0x7f7f7f7f7f7f7f7f;
        const zeros = ~(((word & low7) +% low7) | word) & 0x8080808080808080;
        if (zeros != 0) return at + @ctz(zeros) / 8 + 1;
    }
    while (key[at] != 0) at += 1;
    return at + 1;
}

/// Byte order of two residue strings, I read as L; eight residues at a time.
pub fn orderFolded(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = residue.foldWord(std.mem.readInt(u64, a[at..][0..8], .big));
        const y = residue.foldWord(std.mem.readInt(u64, b[at..][0..8], .big));
        if (x != y) return std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        const x = residue.foldLetter(a[at]);
        const y = residue.foldLetter(b[at]);
        if (x != y) return std.math.order(x, y);
    }
    return std.math.order(a.len, b.len);
}

/// `orderFolded`, and between strings equal under it, `orderBytes`: equal peptides and their I/L
/// variants side by side. One pass, eight residues at a time: equal words need no folding, and
/// the first difference that folding removes decides between variants.
pub fn orderFoldedThenBytes(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var variant: std.math.Order = .eq;
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = std.mem.readInt(u64, a[at..][0..8], .big);
        const y = std.mem.readInt(u64, b[at..][0..8], .big);
        if (x == y) continue;
        const fx = residue.foldWord(x);
        const fy = residue.foldWord(y);
        if (fx != fy) return std.math.order(fx, fy);
        if (variant == .eq) variant = std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        if (a[at] == b[at]) continue;
        const fx = residue.foldLetter(a[at]);
        const fy = residue.foldLetter(b[at]);
        if (fx != fy) return std.math.order(fx, fy);
        if (variant == .eq) variant = std.math.order(a[at], b[at]);
    }
    if (a.len != b.len) return std.math.order(a.len, b.len);
    return variant;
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

test "[property] - [identity]: key order is the canonical order, and each policy's compared bytes decide its equality" {
    var prng = std.Random.DefaultPrng.init(0x1d3);
    const random = prng.random();
    var peptides: [300][12]u8 = undefined;
    var lens: [300]usize = undefined;
    var keys: [300][keyBytes(12)]u8 = undefined;
    var key_lens: [300]usize = undefined;
    for (&peptides, &lens, &keys, &key_lens) |*peptide, *len, *key, *key_len| {
        // Rich in I and L, with letters on both sides of them, so folded ties and short prefixes occur.
        len.* = random.uintAtMost(usize, 12);
        for (peptide[0..len.*]) |*letter| letter.* = "IILLAKY"[random.uintLessThan(usize, 7)];
        key_len.* = writeKey(key, peptide[0..len.*]).len;
    }
    for (0..peptides.len) |i| {
        const a = peptides[i][0..lens[i]];
        const a_key = keys[i][0..key_lens[i]];
        for (0..peptides.len) |j| {
            const b = peptides[j][0..lens[j]];
            const b_key = keys[j][0..key_lens[j]];
            const folded = orderFolded(a, b);
            const canonical = if (folded != .eq) folded else orderBytes(a, b);
            try std.testing.expectEqual(canonical, std.mem.order(u8, a_key, b_key));
            const il_len = comparedLen(a_key, .il);
            try std.testing.expectEqual(folded == .eq, il_len == comparedLen(b_key, .il) and std.mem.eql(u8, a_key[0..il_len], b_key[0..il_len]));
            try std.testing.expectEqual(std.mem.eql(u8, a, b), std.mem.eql(u8, a_key[0..comparedLen(a_key, .exact)], b_key[0..comparedLen(b_key, .exact)]));
        }
    }
}

test "[unit] - [identity]: byte order compares by words and by bytes alike" {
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

test "[unit] - [identity]: folded order reads I as L, by words and by bytes alike" {
    const cases = [_][2][]const u8{
        .{ "PEPTIDEK", "PEPTLDEK" }, .{ "IIIIIIIIIK", "LLLLLLLLLK" }, .{ "IIIIIIIIIA", "LLLLLLLLLK" },
        .{ "AIK", "ALK" },           .{ "MIKE", "MLKF" },             .{ "ILILILILILIL", "LLLLLLLLLLLM" },
        .{ "", "I" },                .{ "HIJKLMNOP", "HJJKLMNOP" },
    };
    for (cases) |case| {
        var fa: [16]u8 = undefined;
        var fb: [16]u8 = undefined;
        for (case[0], 0..) |letter, at| fa[at] = residue.foldLetter(letter);
        for (case[1], 0..) |letter, at| fb[at] = residue.foldLetter(letter);
        const want = std.mem.order(u8, fa[0..case[0].len], fb[0..case[1].len]);
        try std.testing.expectEqual(want, orderFolded(case[0], case[1]));
        try std.testing.expectEqual(want.invert(), orderFolded(case[1], case[0]));
    }
}

test "[property] - [identity]: the one-pass order is the folded order, then the byte order" {
    var prng = std.Random.DefaultPrng.init(0x11b7);
    const random = prng.random();
    var a: [24]u8 = undefined;
    var b: [24]u8 = undefined;
    for (0..20_000) |_| {
        const a_len = random.uintAtMost(usize, a.len);
        const b_len = random.uintAtMost(usize, b.len);
        // Few letters, I and L among them, and b mostly a copy of a, so prefixes and variants meet.
        for (a[0..a_len]) |*letter| letter.* = "ILKA"[random.uintLessThan(usize, 4)];
        for (b[0..b_len], 0..) |*letter, at| {
            letter.* = if (at < a_len and random.uintLessThan(u8, 8) != 0) a[at] else "ILKA"[random.uintLessThan(usize, 4)];
        }
        const folded = orderFolded(a[0..a_len], b[0..b_len]);
        const expected = if (folded != .eq) folded else orderBytes(a[0..a_len], b[0..b_len]);
        try std.testing.expectEqual(expected, orderFoldedThenBytes(a[0..a_len], b[0..b_len]));
    }
}
