//! Decoy transforms: pure functions from a target protein (with its cleavage sites, a cut table,
//! or a generator) to a decoy of the same length and composition.
//!
//! Each writes `out[0..sequence.len]`, which must not overlap `sequence`.

const std = @import("std");

const random = @import("random");
const residue = @import("residue");
const rules = @import("rules");

/// The side of the bond a rule's cleavage residue sits on: `after` for rules that cut after
/// their residue (trypsin), so it ends a peptide; `before` for rules that cut before it (Asp-N).
pub const Side = rules.Direction;

/// A byte-indexed membership table of cleavage residues.
pub const CutTable = [256]bool;

pub fn cutTable(set: residue.Set) CutTable {
    var table: CutTable = @splat(false);
    for (&table, 0..) |*slot, byte| slot.* = set.contains(@intCast(byte));
    return table;
}

/// The protein read backwards; with `keep_initiator`, a leading M stays first.
pub fn reverse(out: []u8, sequence: []const u8, keep_initiator: bool) void {
    const kept = initiatorKept(sequence, keep_initiator);
    if (kept == 1) out[0] = 'M';
    reverseInto(out[kept..sequence.len], sequence[kept..]);
}

/// A Fisher-Yates shuffle of the protein with `random.Generator.init(seed)`: from the last position
/// down to the second, position `i` swaps with position `below(i + 1)`. With `keep_initiator`, a
/// leading M stays first and the rest is shuffled.
pub fn shuffle(out: []u8, sequence: []const u8, keep_initiator: bool, seed: u64) void {
    var generator = random.Generator.init(seed);
    @memcpy(out[0..sequence.len], sequence);
    const items = out[initiatorKept(sequence, keep_initiator)..sequence.len];
    var i = items.len;
    while (i > 1) {
        i -= 1;
        std.mem.swap(u8, &items[i], &items[generator.below(i + 1)]);
    }
}

/// The protein reversed, then each run of cleavage residues moved past the one residue next to it
/// on its rule's side (Wright and Choudhary 2016, extended to rules that cut before): for `after`,
/// past the residue before the run; for `before`, past the residue after it. A run at the protein
/// end it would move past stays, so the decoy's cleavage residues again end (or start) peptides.
pub fn reverseSwitch(out: []u8, sequence: []const u8, cut: *const CutTable, side: Side) void {
    const n = sequence.len;
    reverseInto(out[0..n], sequence);
    switch (side) {
        .after => {
            // Skip a leading run; from then on each cleavage residue swaps with the residue
            // carried along before it, which moves a whole run as a block.
            var i: usize = 0;
            while (i < n and cut[out[i]]) i += 1;
            i += 1;
            while (i < n) : (i += 1) {
                if (cut[out[i]]) std.mem.swap(u8, &out[i], &out[i - 1]);
            }
        },
        .before => {
            var i = n;
            while (i > 0 and cut[out[i - 1]]) i -= 1;
            if (i < 2) return;
            i -= 1;
            while (i > 0) {
                i -= 1;
                if (cut[out[i]]) std.mem.swap(u8, &out[i], &out[i + 1]);
            }
        },
    }
}

/// Each segment between cleavage sites reversed except the residue at its site, so every
/// cleavage residue stays where it was ("pseudo-reverse"). For `after`, a segment keeps its last
/// residue unless it ends the protein; for `before`, its first unless it starts the protein.
/// `boundaries` is 0, the sites in increasing order, then `sequence.len`.
pub fn pseudoReverse(out: []u8, sequence: []const u8, boundaries: []const usize, side: Side) void {
    std.debug.assert(boundaries.len >= 2 and boundaries[0] == 0 and boundaries[boundaries.len - 1] == sequence.len);
    for (boundaries[0 .. boundaries.len - 1], boundaries[1..]) |start, end| {
        var first = start;
        var last = end;
        switch (side) {
            .after => if (end < sequence.len) {
                last -= 1;
                out[last] = sequence[last];
            },
            .before => if (start > 0) {
                out[start] = sequence[start];
                first += 1;
            },
        }
        reverseInto(out[first..last], sequence[first..last]);
    }
}

fn initiatorKept(sequence: []const u8, keep_initiator: bool) usize {
    return @intFromBool(keep_initiator and sequence.len > 0 and sequence[0] == 'M');
}

const Chunk = @Vector(32, u8);
const reversed_lanes: @Vector(32, i32) = blk: {
    var lanes: [32]i32 = undefined;
    for (&lanes, 0..) |*lane, i| lane.* = 31 - i;
    break :blk lanes;
};

/// `out` is `source` backwards, 32 bytes at a time.
fn reverseInto(out: []u8, source: []const u8) void {
    std.debug.assert(out.len == source.len);
    const n = source.len;
    var i: usize = 0;
    while (i + 32 <= n) : (i += 32) {
        const chunk: Chunk = source[n - i - 32 ..][0..32].*;
        out[i..][0..32].* = @shuffle(u8, chunk, undefined, reversed_lanes);
    }
    while (i < n) : (i += 1) out[i] = source[n - 1 - i];
}

// --- Tests ---

test "[unit] - [transform]: reverse keeps the initiator only when asked and present" {
    var out: [8]u8 = undefined;
    reverse(&out, "MKWVTFIS", false);
    try std.testing.expectEqualStrings("SIFTVWKM", &out);
    reverse(&out, "MKWVTFIS", true);
    try std.testing.expectEqualStrings("MSIFTVWK", &out);
    reverse(&out, "AKWVTFIS", true);
    try std.testing.expectEqualStrings("SIFTVWKA", &out);
    reverse(out[0..0], "", true);
}

test "[unit] - [transform]: reverse-switch moves cleavage residues to their rule's side" {
    var out: [10]u8 = undefined;
    const kr = cutTable(residue.Set.init("KR"));
    // Reversed: KEDDRCCKAA. The leading K has nothing before it; R and K swap back by one.
    reverseSwitch(&out, "AAKCCRDDEK", &kr, .after);
    try std.testing.expectEqualStrings("KEDRDCKCAA", &out);

    const d = cutTable(residue.Set.init("D"));
    // Reversed: GEEDCAAD. The trailing D has nothing after it; the other D swaps forward by one.
    reverseSwitch(out[0..8], "DAACDEEG", &d, .before);
    try std.testing.expectEqualStrings("GEECDAAD", out[0..8]);
}

test "[unit] - [transform]: pseudo-reverse keeps each site's residue and reverses protein-end segments whole" {
    var out: [12]u8 = undefined;
    pseudoReverse(&out, "PEPTIDEKAAAR", &.{ 0, 8, 12 }, .after);
    try std.testing.expectEqualStrings("EDITPEPKRAAA", &out);
    pseudoReverse(&out, "DPEPTIDEDAAA", &.{ 0, 8, 12 }, .before);
    try std.testing.expectEqualStrings("EDITPEPDDAAA", &out);
}

test "[unit] - [transform]: shuffle draws Fisher-Yates swaps from the end" {
    var out: [5]u8 = undefined;
    shuffle(&out, "ACDEF", false, 3);
    var reference = random.Generator.init(3);
    var expected = "ACDEF".*;
    for ([_]usize{ 4, 3, 2, 1 }) |i| std.mem.swap(u8, &expected[i], &expected[reference.below(i + 1)]);
    try std.testing.expectEqualStrings(&expected, &out);
}
