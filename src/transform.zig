//! Decoy transforms: pure functions from a target protein (with its cleavage sites, a cut table,
//! or a generator) to a decoy of the same length and composition.
//!
//! Each writes `out[0..sequence.len]`, which must not overlap `sequence`. With `ROOM` bytes or
//! more past that in `out`, some transforms work 32 bytes at a time and leave those bytes unspecified.

const std = @import("std");

const random = @import("random");
const residue = @import("residue");
const rules = @import("rules");

pub const Cleavage = struct {
    side: rules.Direction,
    residues: residue.Set,
};

pub fn cleavageOf(rule: rules.Rule) ?Cleavage {
    return switch (rule) {
        .pockets => |pocket_rule| .{ .side = pocket_rule.direction, .residues = pocket_rule.cut },
        .no_cleavage => .{ .side = .after, .residues = .{} },
        .context => |context| {
            var side: ?rules.Direction = null;
            for (context.alternatives) |alternative| {
                const before = nearestWidth(alternative.match.before);
                const after = nearestWidth(alternative.match.after);
                if (before == after) continue;
                const this_side: rules.Direction = if (before < after) .after else .before;
                if (side != null and side.? != this_side) return null;
                side = this_side;
            }
            const chosen = side orelse return null;
            var residues: residue.Set = .{};
            for (context.alternatives) |alternative| {
                const sets = if (chosen == .after) alternative.match.before else alternative.match.after;
                if (sets.len == 0) return null;
                residues = residues.with(sets[0]);
            }
            return .{ .side = chosen, .residues = residues };
        },
    };
}

pub const ROOM = 32;

pub const Cut = struct {
    table: [256]bool,
    letters: [max_letters]u8,
    letter_count: u8,
    vector: bool,

    const max_letters = 8;

    pub fn init(set: residue.Set) Cut {
        var cut: Cut = .{ .table = @splat(false), .letters = @splat(0), .letter_count = 0, .vector = true };
        for (&cut.table, 0..) |*slot, byte| {
            slot.* = set.contains(@intCast(byte));
            if (!slot.*) continue;
            if (cut.letter_count == max_letters) {
                cut.vector = false;
                continue;
            }
            cut.letters[cut.letter_count] = @intCast(byte);
            cut.letter_count += 1;
        }
        return cut;
    }

    inline fn mask(self: *const Cut, chunk: *const [32]u8) u32 {
        const bytes: Chunk = chunk.*;
        var hits: @Vector(32, u1) = @splat(0);
        for (self.letters[0..self.letter_count]) |letter| {
            hits |= @as(@Vector(32, u1), @bitCast(bytes == @as(Chunk, @splat(letter))));
        }
        return @bitCast(hits);
    }
};

pub fn reverse(out: []u8, sequence: []const u8, keep_initiator: bool) void {
    const kept = initiatorKept(sequence, keep_initiator);
    if (kept == 1) out[0] = 'M';
    reverseInto(out[kept..sequence.len], sequence[kept..]);
}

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

pub fn reverseSwitch(out: []u8, sequence: []const u8, cut: *const Cut, side: rules.Direction) void {
    const n = sequence.len;
    reverseInto(out[0..n], sequence);
    // A swap at position p changes only p and its neighbor on the side already passed, so which
    // later positions hold cleavage residues can be read 32 at a time before swapping.
    switch (side) {
        .after => {
            var i: usize = 0;
            while (i < n and cut.table[out[i]]) i += 1;
            i += 1;
            if (cut.vector) {
                while (i + 32 <= n) : (i += 32) {
                    var bits = cut.mask(out[i..][0..32]);
                    while (bits != 0) : (bits &= bits - 1) {
                        const p = i + @ctz(bits);
                        std.mem.swap(u8, &out[p], &out[p - 1]);
                    }
                }
            }
            while (i < n) : (i += 1) {
                if (cut.table[out[i]]) std.mem.swap(u8, &out[i], &out[i - 1]);
            }
        },
        .before => {
            var i = n;
            while (i > 0 and cut.table[out[i - 1]]) i -= 1;
            if (i < 2) return;
            i -= 1;
            if (cut.vector) {
                while (i >= 32) {
                    i -= 32;
                    var bits = cut.mask(out[i..][0..32]);
                    while (bits != 0) {
                        const top: u5 = @intCast(31 - @clz(bits));
                        bits ^= @as(u32, 1) << top;
                        const p = i + top;
                        std.mem.swap(u8, &out[p], &out[p + 1]);
                    }
                }
            }
            while (i > 0) {
                i -= 1;
                if (cut.table[out[i]]) std.mem.swap(u8, &out[i], &out[i + 1]);
            }
        },
    }
}

pub fn pseudoReverse(out: []u8, sequence: []const u8, boundaries: []const usize, side: rules.Direction) void {
    std.debug.assert(boundaries.len >= 2 and boundaries[0] == 0 and boundaries[boundaries.len - 1] == sequence.len);
    const has_room = out.len >= sequence.len + ROOM;
    for (boundaries[0 .. boundaries.len - 1], boundaries[1..]) |start, end| {
        const first = if (side == .before and start > 0) start + 1 else start;
        const last = if (side == .after and end < sequence.len) end - 1 else end;
        if (has_room and last - first <= 32 and last >= 32) {
            // One reversed 32-byte load ending at `last`; the bytes past the range are written
            // again by later segments or fall in the room.
            const chunk: Chunk = sequence[last - 32 ..][0..32].*;
            out[first..][0..32].* = @shuffle(u8, chunk, undefined, REVERSED_LANES);
        } else {
            reverseInto(out[first..last], sequence[first..last]);
        }
        if (last < end) out[last] = sequence[last];
        if (first > start) out[start] = sequence[start];
    }
}

pub const Classes = struct {
    of: [256]u8,

    const fixed: u8 = 0xff;

    pub fn init(rule: rules.Rule) Classes {
        const Signatures = struct {
            of: [26]u128 = @splat(0),
            bit: u8 = 0,
            exact: bool = true,

            fn add(self: *@This(), members: residue.Set) void {
                if (self.bit == 128) {
                    self.exact = false;
                    return;
                }
                for (0..26) |letter| {
                    if (members.contains(@intCast('A' + letter))) self.of[letter] |= @as(u128, 1) << @intCast(self.bit);
                }
                self.bit += 1;
            }
        };
        var collected: Signatures = .{};
        rule.forEachSet(&collected, Signatures.add);
        const signatures = collected.of;
        const exact = collected.exact;
        var classes: Classes = .{ .of = @splat(fixed) };
        var count: u8 = 0;
        for (0..26) |letter| {
            const class = if (!exact) null else for (0..letter) |earlier| {
                if (signatures[earlier] == signatures[letter]) break classes.of['A' + earlier];
            } else null;
            classes.of['A' + letter] = class orelse blk: {
                count += 1;
                break :blk count - 1;
            };
        }
        return classes;
    }
};

pub fn shuffleWithinClasses(piece: []u8, classes: *const Classes, seed: u64, positions: []u32) void {
    var present: u32 = 0;
    for (piece) |byte| {
        const class = classes.of[byte];
        if (class != Classes.fixed) present |= @as(u32, 1) << @intCast(class);
    }
    var generator = random.Generator.init(seed);
    var rest = present;
    while (rest != 0) : (rest &= rest - 1) {
        const class: u8 = @ctz(rest);
        var len: usize = 0;
        for (piece, 0..) |byte, position| {
            positions[len] = @intCast(position);
            len += @intFromBool(classes.of[byte] == class);
        }
        const group = positions[0..len];
        var i = group.len;
        while (i > 1) {
            i -= 1;
            const j = generator.below(i + 1);
            std.mem.swap(u8, &piece[group[i]], &piece[group[j]]);
        }
    }
}

fn nearestWidth(sets: []const residue.Set) usize {
    if (sets.len == 0) return residue.LETTERS.len + 1;
    var width: usize = 0;
    for (residue.LETTERS) |letter| width += @intFromBool(sets[0].contains(letter));
    return width;
}

fn initiatorKept(sequence: []const u8, keep_initiator: bool) usize {
    return @intFromBool(keep_initiator and sequence.len > 0 and sequence[0] == 'M');
}

const Chunk = @Vector(32, u8);
const REVERSED_LANES: @Vector(32, i32) = blk: {
    var lanes: [32]i32 = undefined;
    for (&lanes, 0..) |*lane, i| lane.* = 31 - i;
    break :blk lanes;
};

fn reverseInto(out: []u8, source: []const u8) void {
    std.debug.assert(out.len == source.len);
    const n = source.len;
    var i: usize = 0;
    while (i + 32 <= n) : (i += 32) {
        const chunk: Chunk = source[n - i - 32 ..][0..32].*;
        out[i..][0..32].* = @shuffle(u8, chunk, undefined, REVERSED_LANES);
    }
    while (i < n) : (i += 1) out[i] = source[n - 1 - i];
}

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
    const kr = Cut.init(residue.Set.init("KR"));
    reverseSwitch(&out, "AAKCCRDDEK", &kr, .after);
    try std.testing.expectEqualStrings("KEDRDCKCAA", &out);

    const d = Cut.init(residue.Set.init("D"));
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
