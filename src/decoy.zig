//! Decoys: the generators and transforms a decoy is made with, and the `zpx decoy` job.
//!
//! - Seeded generators: named pseudo-random generators, fully specified so a random decoy never
//!   changes with a library. Seeds come from content: the caller's seed mixed with a record's
//!   identifier and residues, so a result does not depend on input order or on how the input was
//!   split.
//! - Transforms: pure functions from a target protein (with its cleavage sites, a cut table, or a
//!   generator) to a decoy of the same length and composition. Each writes `out[0..sequence.len]`,
//!   which must not overlap `sequence`; with `ROOM` bytes or more past that in `out`, some work 32
//!   bytes at a time and leave those bytes unspecified. The peptide-level decoy of the search space
//!   is one permutation: the residues reversed but those `Kept` names, which stay in place: the
//!   cleavage-side one under `enzyme-reverse` (the last for a rule that cuts after a residue, the
//!   first for one that cuts before) and both ends under `both-ends-reverse`. `peptideReverse`
//!   gives the position a residue takes in the decoy, and is its own inverse.
//! - The decoy job: writes target and decoy protein records, one protein at a time, by one named
//!   method, with contaminant, entrapment, and decoy inputs, entrapment proteins made of shuffled
//!   peptides, and the JSON report. `run` writes the records to the data writer, then the report,
//!   given a report writer, and returns the report's counts as a `Summary`. With a set definition
//!   it counts the peptide and duplicates sections; the definition's path, when it was read from
//!   a file, is the one the report's settings name.

const std = @import("std");

const fasta = @import("fasta.zig");
const streams = @import("streams.zig");
const overlap = @import("overlap.zig");
const rules = @import("rules.zig");
const spill = @import("spill.zig");
const Definition = @import("definition.zig").Definition;
const Failure = @import("failure.zig").Failure;
const ReportText = @import("failure.zig").ReportText;

// --- Seeded generators ---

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

pub const Generator = struct {
    s0: u64,
    s1: u64,
    s2: u64,
    s3: u64,

    pub fn init(seed: u64) Generator {
        var words: [4]u64 = undefined;
        for (&words, 0..) |*word, k| {
            word.* = mix(seed +% GOLDEN_GAMMA *% k);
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

fn pieceSeed(protein_seed: u64, piece: u64, attempt: u64) u64 {
    return mix(mix(protein_seed ^ piece) ^ attempt);
}

const GOLDEN_GAMMA: u64 = 0x9e3779b97f4a7c15;

fn mix(value: u64) u64 {
    var z = value +% GOLDEN_GAMMA;
    z = (z ^ (z >> 30)) *% 0xbf58476d1ce4e5b9;
    z = (z ^ (z >> 27)) *% 0x94d049bb133111eb;
    return z ^ (z >> 31);
}

// --- Transforms ---

pub const Cleavage = struct {
    side: rules.Direction,
    residues: fasta.Set,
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
            var residues: fasta.Set = .{};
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
    letters: [MAX_LETTERS]u8,
    letter_count: u8,
    vector: bool,

    const MAX_LETTERS = 8;

    pub fn init(set: fasta.Set) Cut {
        var cut: Cut = .{ .table = @splat(false), .letters = @splat(0), .letter_count = 0, .vector = true };
        for (&cut.table, 0..) |*slot, byte| {
            slot.* = set.contains(@intCast(byte));
            if (!slot.*) continue;
            if (cut.letter_count == MAX_LETTERS) {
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
    var generator = Generator.init(seed);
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
            const chunk: Chunk = sequence[last - 32 ..][0..32].*;
            out[first..][0..32].* = @shuffle(u8, chunk, undefined, REVERSED_LANES);
        } else {
            reverseInto(out[first..last], sequence[first..last]);
        }
        if (last < end) out[last] = sequence[last];
        if (first > start) out[start] = sequence[start];
    }
}

const Classes = struct {
    of: [256]u8,

    const FIXED: u8 = 0xff;

    fn init(rule: rules.Rule) Classes {
        const Refinement = struct {
            of: [26]u8 = @splat(0),

            fn refine(self: *@This(), members: fasta.Set) void {
                var keys: [26]u8 = undefined;
                for (&keys, self.of, 0..) |*key, class, letter| key.* = class * 2 + @intFromBool(members.contains(@intCast('A' + letter)));
                var next: [26]u8 = undefined;
                for (&next, 0..) |*class, letter| {
                    class.* = for (0..letter) |earlier| {
                        if (keys[earlier] == keys[letter]) break next[earlier];
                    } else @intCast(letter);
                }
                self.of = next;
            }
        };
        var refinement: Refinement = .{};
        rule.forEachSet(&refinement, Refinement.refine);
        var classes: Classes = .{ .of = @splat(FIXED) };
        for (refinement.of, 0..) |class, letter| classes.of['A' + letter] = class;
        return classes;
    }
};

fn shuffleWithinClasses(piece: []u8, classes: *const Classes, seed: u64, positions: []u32) void {
    var present: u32 = 0;
    for (piece) |byte| {
        const class = classes.of[byte];
        if (class != Classes.FIXED) present |= @as(u32, 1) << @intCast(class);
    }
    var generator = Generator.init(seed);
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

fn nearestWidth(sets: []const fasta.Set) usize {
    if (sets.len == 0) return fasta.LETTERS.len + 1;
    var width: usize = 0;
    for (fasta.LETTERS) |letter| width += @intFromBool(sets[0].contains(letter));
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
    while (i + 8 <= n) : (i += 8) {
        std.mem.writeInt(u64, out[i..][0..8], @byteSwap(std.mem.readInt(u64, source[n - i - 8 ..][0..8], .little)), .little);
    }
    while (i < n) : (i += 1) out[i] = source[n - 1 - i];
}

pub const Kept = enum {
    first,
    last,
    both,

    pub fn cleavage(side: rules.Direction) Kept {
        return if (side == .after) .last else .first;
    }
};

pub fn peptideReverse(kept: Kept, index: usize, len: usize) usize {
    return switch (kept) {
        .last => if (index + 1 == len) index else len - 2 - index,
        .first => if (index == 0) 0 else len - index,
        .both => if (index == 0 or index + 1 == len) index else len - 1 - index,
    };
}

pub fn peptideDecoy(out: []u8, peptide: []const u8, kept: Kept) void {
    const len = peptide.len;
    switch (kept) {
        .last => {
            reverseInto(out[0 .. len - 1], peptide[0 .. len - 1]);
            out[len - 1] = peptide[len - 1];
        },
        .first => {
            out[0] = peptide[0];
            reverseInto(out[1..len], peptide[1..]);
        },
        .both => {
            out[0] = peptide[0];
            if (len == 1) return;
            out[len - 1] = peptide[len - 1];
            reverseInto(out[1 .. len - 1], peptide[1 .. len - 1]);
        },
    }
}

// --- The decoy job ---

pub const Method = union(enum) {
    reverse: struct { keep_initiator: bool = false },
    @"reverse-switch": rules.Profile,
    @"pseudo-reverse": rules.Profile,
    shuffle: struct { seed: u64 = 0, keep_initiator: bool = false },

    fn rule(self: Method) ?rules.Profile {
        return switch (self) {
            .@"reverse-switch", .@"pseudo-reverse" => |profile| profile,
            else => null,
        };
    }

    fn seed(self: Method) ?u64 {
        return switch (self) {
            .shuffle => |settings| settings.seed,
            else => null,
        };
    }

    pub fn keepsInitiator(self: Method) bool {
        return switch (self) {
            .reverse => |settings| settings.keep_initiator,
            .shuffle => |settings| settings.keep_initiator,
            else => false,
        };
    }
};

pub const Entrapment = struct {
    copies: u8,
    tag: []const u8 = "entrap_",
    rule: rules.Profile,
    seed: u64 = 0,
};

pub const Order = enum {
    interleaved,
    @"targets-first",
    @"decoys-only",
};

pub const Tagged = enum {
    fail,
    pass,
};

pub const Options = struct {
    method: Method = .{ .reverse = .{} },
    tag: []const u8 = "rev_",
    tagged: Tagged = .fail,
    contaminant_decoys: bool = true,
    entrapment: ?Entrapment = null,

    fn rule(self: Options) ?rules.Profile {
        return self.method.rule() orelse if (self.entrapment) |entrapment| entrapment.rule else null;
    }

    fn seed(self: Options) ?u64 {
        return self.method.seed() orelse if (self.entrapment) |entrapment| entrapment.seed else null;
    }
};

pub const MAX_ENTRAPMENT_COPIES = 16;
pub const ENTRAPMENT_FILTER_BYTES = Entrapper.BLOOM_MAX_BITS / 8;

pub const RoleCounts = struct {
    records: u64 = 0,
    residues: u64 = 0,
    decoys: u64 = 0,
};

pub const EntrapmentCounts = struct {
    pieces: u64 = 0,
    pieces_reshuffled: u64 = 0,
    pieces_kept: u64 = 0,
};

pub const Counts = struct {
    read: std.enums.EnumArray(fasta.Role, RoleCounts) = .initFill(.{}),
    generated_entrapment: RoleCounts = .{},
    tagged: u64 = 0,
    entrapment: EntrapmentCounts = .{},

    fn of(self: *Counts, role: fasta.Role, provenance: fasta.Provenance) *RoleCounts {
        return switch (provenance) {
            .read => self.read.getPtr(role),
            .generated => blk: {
                std.debug.assert(role == .entrapment);
                break :blk &self.generated_entrapment;
            },
        };
    }

    fn add(self: *Counts, role: fasta.Role, provenance: fasta.Provenance, residues: usize) error{CounterOverflow}!void {
        const counts = self.of(role, provenance);
        counts.records += 1;
        counts.residues = std.math.add(u64, counts.residues, residues) catch return error.CounterOverflow;
    }
};

const Pass = enum {
    interleaved,
    targets,
    decoys,
};

const Decoyer = struct {
    allocator: std.mem.Allocator,
    options: Options,
    cleavage: Cleavage = .{ .side = .after, .residues = .{} },
    cut: Cut = .init(.{}),
    finder: rules.SiteFinder = .init(.no_cleavage),
    out: std.ArrayList(u8) = .empty,
    boundaries: std.ArrayList(usize) = .empty,

    fn init(allocator: std.mem.Allocator, options: Options) error{RuleWithoutCleavageSide}!Decoyer {
        var self = Decoyer{ .allocator = allocator, .options = options };
        if (options.method.rule()) |profile| {
            self.cleavage = cleavageOf(profile.rule) orelse return error.RuleWithoutCleavageSide;
            self.cut = .init(self.cleavage.residues);
            self.finder = .init(profile.rule);
        }
        return self;
    }

    fn deinit(self: *Decoyer) void {
        self.out.deinit(self.allocator);
        self.boundaries.deinit(self.allocator);
    }

    fn apply(self: *Decoyer, record: fasta.Record) ![]const u8 {
        const sequence = record.sequence;
        try self.out.resize(self.allocator, std.math.add(usize, sequence.len, ROOM) catch return error.RecordTooLarge);
        const out = self.out.items;
        switch (self.options.method) {
            .reverse => |settings| reverse(out, sequence, settings.keep_initiator),
            .@"reverse-switch" => reverseSwitch(out, sequence, &self.cut, self.cleavage.side),
            .@"pseudo-reverse" => pseudoReverse(out, sequence, try self.finder.boundaries(self.allocator, &self.boundaries, sequence), self.cleavage.side),
            .shuffle => |settings| shuffle(out, sequence, settings.keep_initiator, contentSeed(settings.seed, &.{ record.identifier, sequence })),
        }
        return out[0..sequence.len];
    }
};

const Entrapper = struct {
    allocator: std.mem.Allocator,
    scratch: *spill.Scratch,
    finder: rules.SiteFinder,
    classes: Classes,
    seed: u64,
    copies: u8,
    counts: EntrapmentCounts = .{},
    fives: []u64,
    bloom: []u64,
    bloom_mask: usize,
    pieces: spill.Sorter,
    sorted_pieces: ?spill.Sorted = null,
    candidates: spill.Sorter,
    finals: spill.Sorter,
    proteins: ?spill.Spool = null,
    retried: ?spill.Sorted = null,
    reader: ?spill.SpoolReader = null,
    retried_reader: ?spill.Reader = null,
    read_buffer: []u8 = &.{},
    next_retried: ?[POSITION_LEN + 1 + 8]u8 = null,
    stage: enum { target_side, targets, writing } = .target_side,
    boundaries: std.ArrayList(usize) = .empty,
    positions: std.ArrayList(u32) = .empty,
    out: std.ArrayList(u8) = .empty,
    folded: std.ArrayList(u8) = .empty,
    attempt: std.ArrayList(u8) = .empty,
    drawn: std.ArrayList(u8) = .empty,
    pending: std.ArrayList(Pending) = .empty,

    const CHECKED_LEN = 5;
    const ATTEMPTS = 20;

    const POSITION_LEN = 11;
    const KEPT: u8 = 0xff;
    const FIVES = 26 * 26 * 26 * 26 * 26;
    const BLOOM_MAX_BITS = 1 << 27;
    const BLOOM_MIN_BITS = 1 << 19;
    const BLOCK_WORDS = 8;
    const BLOOM_PROBES = 6;
    const SPOOL_BUFFER_BYTES = 128 << 10;
    const SORT_BYTES = 8 << 20;

    const Pending = struct { k: u32, start: u32, end: u32, hash: u64, five: bool };

    fn bloomBits(bytes: u64) usize {
        const wanted = std.math.ceilPowerOfTwo(u64, @max(bytes, 1) *| 2) catch BLOOM_MAX_BITS;
        return @intCast(std.math.clamp(wanted, BLOOM_MIN_BITS, BLOOM_MAX_BITS));
    }

    fn init(allocator: std.mem.Allocator, rule: rules.Rule, seed: u64, copies: u8, scratch: *spill.Scratch, bloom_bits: usize) error{OutOfMemory}!Entrapper {
        std.debug.assert(std.math.isPowerOfTwo(bloom_bits) and bloom_bits >= 512);
        const fives = try allocator.alloc(u64, (FIVES + 63) / 64);
        errdefer allocator.free(fives);
        @memset(fives, 0);
        const bloom = try allocator.alloc(u64, bloom_bits / 64);
        @memset(bloom, 0);
        return .{
            .allocator = allocator,
            .scratch = scratch,
            .finder = .init(rule),
            .classes = .init(rule),
            .seed = seed,
            .copies = copies,
            .fives = fives,
            .bloom = bloom,
            .bloom_mask = bloom_bits / 512 - 1,
            .pieces = sorter(allocator, scratch),
            .candidates = sorter(allocator, scratch),
            .finals = sorter(allocator, scratch),
        };
    }

    fn sorter(allocator: std.mem.Allocator, scratch: *spill.Scratch) spill.Sorter {
        var made = spill.Sorter.init(allocator, scratch);
        made.capacity = SORT_BYTES;
        return made;
    }

    fn deinit(self: *Entrapper) void {
        if (self.reader) |*reader| reader.deinit();
        if (self.retried_reader) |*reader| reader.deinit();
        if (self.retried) |*retried| retried.deinit();
        if (self.sorted_pieces) |*pieces| pieces.deinit();
        if (self.proteins) |*proteins| proteins.deinit();
        self.pieces.deinit();
        self.candidates.deinit();
        self.finals.deinit();
        self.allocator.free(self.fives);
        self.allocator.free(self.bloom);
        self.allocator.free(self.read_buffer);
        self.boundaries.deinit(self.allocator);
        self.positions.deinit(self.allocator);
        self.out.deinit(self.allocator);
        self.folded.deinit(self.allocator);
        self.attempt.deinit(self.allocator);
        self.drawn.deinit(self.allocator);
        self.pending.deinit(self.allocator);
    }

    fn addTargetSide(self: *Entrapper, sequence: []const u8) !void {
        if (self.stage != .target_side) return error.TargetSideAfterEntrapment;
        const piece_ends = try self.findPieceEnds(sequence);
        const folded = fasta.foldInto(try self.prepare(sequence.len), sequence);
        self.pending.clearRetainingCapacity();
        var start: usize = 0;
        for (piece_ends, 0..) |end, k| {
            defer start = end;
            if (end - start < CHECKED_LEN) continue;
            const piece = folded[start..end];
            const five = if (piece.len == CHECKED_LEN) fiveNumber(piece) else null;
            const hash = if (five) |number| number else std.hash.Wyhash.hash(0, piece);
            if (five) |number| @prefetch(&self.fives[number / 64], .{ .rw = .write }) else @prefetch(&self.bloom[self.blockOf(hash)], .{ .rw = .write });
            try self.pending.append(self.allocator, .{ .k = @intCast(k), .start = @intCast(start), .end = @intCast(end), .hash = hash, .five = five != null });
            if (five == null) try self.pieces.add(&.{piece}, &.{});
        }
        for (self.pending.items) |piece| {
            if (piece.five) setBit(self.fives, @intCast(piece.hash)) else self.bloomAdd(piece.hash);
        }
    }

    fn addTarget(self: *Entrapper, record: fasta.Record) !void {
        switch (self.stage) {
            .target_side => try self.startTargets(),
            .targets => {},
            .writing => return error.TargetAfterFinish,
        }
        const sequence = record.sequence;
        const piece_ends = try self.findPieceEnds(sequence);
        const folded_buffer = try self.prepare(sequence.len);
        const out = self.out.items[0..sequence.len];
        for (1..@as(usize, self.copies) + 1) |copy| {
            const protein_seed = self.proteinSeed(record, @intCast(copy));
            @memcpy(out, sequence);
            var start: usize = 0;
            for (piece_ends, 0..) |end, k| {
                defer start = end;
                self.counts.pieces += 1;
                self.draw(out[start..end], protein_seed, k, 1);
            }
            const folded = fasta.foldInto(folded_buffer, out);
            self.pending.clearRetainingCapacity();
            start = 0;
            for (piece_ends, 0..) |end, k| {
                defer start = end;
                if (end - start < CHECKED_LEN) continue;
                const piece = folded[start..end];
                const five = if (piece.len == CHECKED_LEN) fiveNumber(piece) else null;
                const hash = if (five) |number| number else std.hash.Wyhash.hash(0, piece);
                if (five) |number| @prefetch(&self.fives[number / 64], .{}) else @prefetch(&self.bloom[self.blockOf(hash)], .{});
                try self.pending.append(self.allocator, .{ .k = @intCast(k), .start = @intCast(start), .end = @intCast(end), .hash = hash, .five = five != null });
            }
            for (self.pending.items) |found| {
                const piece = out[found.start..found.end];
                const target = sequence[found.start..found.end];
                if (found.five) {
                    if (hasBit(self.fives, @intCast(found.hash))) self.settleFive(piece, target, protein_seed, found.k);
                } else if (self.bloomHas(found.hash)) {
                    const position = positionOf(record, @intCast(copy), found.k);
                    try self.drawAttempts(target, folded[found.start..found.end], protein_seed, position, found);
                }
            }
            _ = try self.proteins.?.add(&.{out}, &.{});
        }
    }

    fn startTargets(self: *Entrapper) !void {
        self.stage = .targets;
        self.sorted_pieces = try self.pieces.finish();
        self.proteins = try .init(self.allocator, self.scratch, SPOOL_BUFFER_BYTES);
    }

    fn settleFive(self: *Entrapper, piece: []u8, target: []const u8, protein_seed: u64, k: usize) void {
        self.counts.pieces_reshuffled += 1;
        for (2..ATTEMPTS + 1) |attempt| {
            self.redraw(piece, target, protein_seed, k, @intCast(attempt));
            var folded: [CHECKED_LEN]u8 = undefined;
            if (!hasBit(self.fives, fiveNumber(fold(&folded, piece)).?)) return;
        }
        @memcpy(piece, target);
        self.counts.pieces_kept += 1;
    }

    fn drawAttempts(self: *Entrapper, target: []const u8, first: []const u8, protein_seed: u64, position: [POSITION_LEN]u8, found: Pending) !void {
        const len = target.len;
        try self.drawn.resize(self.allocator, len);
        _ = fold(self.drawn.items[0..len], target);
        try self.attempt.resize(self.allocator, 2 * len);
        const piece = self.attempt.items[0..len];
        var place: [8]u8 = undefined;
        std.mem.writeInt(u32, place[0..4], found.start, .big);
        std.mem.writeInt(u32, place[4..8], found.end - found.start, .big);
        var settled: u8 = KEPT;
        attempt: for (1..ATTEMPTS + 1) |attempt| {
            const folded = if (attempt == 1) first else blk: {
                self.redraw(piece, target, protein_seed, found.k, @intCast(attempt));
                break :blk fold(self.attempt.items[len..][0..len], piece);
            };
            var earlier: usize = 0;
            while (earlier < self.drawn.items.len) : (earlier += len) {
                if (std.mem.eql(u8, self.drawn.items[earlier..][0..len], folded)) continue :attempt;
            }
            if (attempt > 1 and !self.bloomHas(std.hash.Wyhash.hash(0, folded))) {
                settled = @intCast(attempt);
                break;
            }
            const attempt_byte = [_]u8{@intCast(attempt)};
            try self.candidates.add(&.{folded}, &.{ &position, &attempt_byte, &place });
            try self.drawn.appendSlice(self.allocator, folded);
        }
        try self.finals.add(&.{ &position, &[_]u8{settled} }, &.{&place});
    }

    fn finish(self: *Entrapper) !void {
        if (self.stage == .writing) return;
        if (self.stage == .target_side) try self.startTargets();
        self.stage = .writing;
        try self.proteins.?.finish();
        {
            var pieces = self.sorted_pieces.?;
            self.sorted_pieces = null;
            defer pieces.deinit();
            var candidates = try self.candidates.finish();
            defer candidates.deinit();
            var targets = try pieces.reader();
            defer targets.deinit();
            var current = try targets.next();
            var drawn = try candidates.reader();
            defer drawn.deinit();
            while (try drawn.next()) |candidate| {
                const collides = while (current) |piece| {
                    switch (std.mem.order(u8, piece.key, candidate.key)) {
                        .lt => current = try targets.next(),
                        .eq => break true,
                        .gt => break false,
                    }
                } else false;
                if (!collides) try self.finals.add(&.{candidate.value[0 .. POSITION_LEN + 1]}, &.{candidate.value[POSITION_LEN + 1 ..]});
            }
        }
        self.retried = try self.finals.finish();
        try self.openPass();
        while (self.next_retried) |found| {
            const final = found[POSITION_LEN];
            if (final != 1) self.counts.pieces_reshuffled += 1;
            if (final == KEPT) self.counts.pieces_kept += 1;
            try self.advanceRetried(found[0..POSITION_LEN]);
        }
    }

    fn begin(self: *Entrapper) !void {
        try self.finish();
        try self.openPass();
    }

    fn openPass(self: *Entrapper) !void {
        if (self.reader) |*reader| reader.deinit();
        self.reader = null;
        if (self.retried_reader) |*reader| reader.deinit();
        self.retried_reader = null;
        if (self.read_buffer.len == 0) self.read_buffer = try self.allocator.alloc(u8, SPOOL_BUFFER_BYTES);
        self.reader = try self.proteins.?.reader(0, self.read_buffer);
        self.retried_reader = try self.retried.?.reader();
        try self.advanceRetried(null);
    }

    fn make(self: *Entrapper, record: fasta.Record, copy: u8) ![]const u8 {
        const reader = if (self.reader) |*found| found else return error.EntrapmentBeforeBegin;
        const sequence = record.sequence;
        const spooled = (try reader.next()) orelse return error.EntrapmentOutOfOrder;
        if (spooled.key.len != sequence.len) return error.EntrapmentOutOfOrder;
        const protein = positionOf(record, copy, 0);
        const patched = if (self.next_retried) |found| std.mem.eql(u8, found[0 .. POSITION_LEN - 4], protein[0 .. POSITION_LEN - 4]) else false;
        if (!patched) return spooled.key;
        _ = try self.prepare(sequence.len);
        const out = self.out.items[0..sequence.len];
        @memcpy(out, spooled.key);
        var protein_seed: ?u64 = null;
        while (self.next_retried) |found| {
            if (!std.mem.eql(u8, found[0 .. POSITION_LEN - 4], protein[0 .. POSITION_LEN - 4])) break;
            const final = found[POSITION_LEN];
            const start = std.mem.readInt(u32, found[POSITION_LEN + 1 ..][0..4], .big);
            const len = std.mem.readInt(u32, found[POSITION_LEN + 5 ..][0..4], .big);
            const piece = out[start..][0..len];
            const target = sequence[start..][0..len];
            if (final == KEPT) {
                @memcpy(piece, target);
            } else if (final != 1) {
                const seed = protein_seed orelse self.proteinSeed(record, copy);
                protein_seed = seed;
                self.redraw(piece, target, seed, std.mem.readInt(u32, found[7..11], .big), final);
            }
            try self.advanceRetried(found[0..POSITION_LEN]);
        }
        return out;
    }

    fn advanceRetried(self: *Entrapper, used: ?*const [POSITION_LEN]u8) !void {
        self.next_retried = null;
        while (try self.retried_reader.?.next()) |record| {
            if (used) |position| if (std.mem.eql(u8, record.key[0..POSITION_LEN], position)) continue;
            var found: [POSITION_LEN + 1 + 8]u8 = undefined;
            @memcpy(found[0 .. POSITION_LEN + 1], record.key[0 .. POSITION_LEN + 1]);
            @memcpy(found[POSITION_LEN + 1 ..], record.value[0..8]);
            self.next_retried = found;
            return;
        }
    }

    fn proteinSeed(self: *const Entrapper, record: fasta.Record, copy: u8) u64 {
        const copy_part = [_]u8{copy};
        return contentSeed(self.seed, &.{ "entrapment", &copy_part, record.identifier, record.sequence });
    }

    fn redraw(self: *Entrapper, piece: []u8, target: []const u8, protein_seed: u64, k: usize, attempt: u8) void {
        @memcpy(piece, target);
        self.draw(piece, protein_seed, k, attempt);
    }

    fn draw(self: *Entrapper, piece: []u8, protein_seed: u64, k: usize, attempt: u8) void {
        shuffleWithinClasses(piece, &self.classes, pieceSeed(protein_seed, k, attempt), self.positions.items);
    }

    fn prepare(self: *Entrapper, len: usize) ![]u8 {
        if (len > std.math.maxInt(u32)) return error.RecordTooLarge;
        try self.out.resize(self.allocator, len);
        try self.positions.resize(self.allocator, len);
        try self.folded.resize(self.allocator, len);
        return self.folded.items;
    }

    fn findPieceEnds(self: *Entrapper, sequence: []const u8) ![]const usize {
        const boundaries = try self.finder.boundaries(self.allocator, &self.boundaries, sequence);
        return if (sequence.len == 0) boundaries[0..0] else boundaries[1..];
    }

    fn positionOf(record: fasta.Record, copy: u8, k: usize) [POSITION_LEN]u8 {
        var position: [POSITION_LEN]u8 = undefined;
        std.mem.writeInt(u16, position[0..2], record.input, .big);
        std.mem.writeInt(u32, position[2..6], record.number, .big);
        position[6] = copy;
        std.mem.writeInt(u32, position[7..11], @intCast(k), .big);
        return position;
    }

    fn fold(out: []u8, piece: []const u8) []u8 {
        for (out, piece) |*into, letter| into.* = fasta.foldLetter(letter);
        return out;
    }

    fn fiveNumber(piece: []const u8) ?u32 {
        var number: u32 = 0;
        for (piece[0..CHECKED_LEN]) |byte| {
            const letter = byte -% 'A';
            if (letter >= 26) return null;
            number = number * 26 + letter;
        }
        return number;
    }

    fn setBit(bits: []u64, number: u32) void {
        bits[number / 64] |= @as(u64, 1) << @intCast(number % 64);
    }

    fn hasBit(bits: []const u64, number: u32) bool {
        return bits[number / 64] & (@as(u64, 1) << @intCast(number % 64)) != 0;
    }

    fn blockOf(self: *const Entrapper, hash: u64) usize {
        return (@as(usize, @intCast(hash >> 40)) & self.bloom_mask) * BLOCK_WORDS;
    }

    fn bloomAdd(self: *Entrapper, hash: u64) void {
        const block = self.bloom[self.blockOf(hash)..][0..BLOCK_WORDS];
        var spread = hash *% 0x9e3779b97f4a7c15;
        for (0..BLOOM_PROBES) |_| {
            const bit: u9 = @truncate(spread);
            block[bit / 64] |= @as(u64, 1) << @intCast(bit % 64);
            spread >>= 9;
        }
    }

    fn bloomHas(self: *const Entrapper, hash: u64) bool {
        const block = self.bloom[self.blockOf(hash)..][0..BLOCK_WORDS];
        var spread = hash *% 0x9e3779b97f4a7c15;
        for (0..BLOOM_PROBES) |_| {
            const bit: u9 = @truncate(spread);
            if (block[bit / 64] & (@as(u64, 1) << @intCast(bit % 64)) == 0) return false;
            spread >>= 9;
        }
        return true;
    }
};

fn targetSideBytes(io: std.Io, list: *const streams.Inputs, spooled: ?*const spill.Log) u64 {
    var total: u64 = 0;
    for (list.items()) |input| {
        if (input.role == .decoy) continue;
        if (spooled) |log| {
            if (std.mem.eql(u8, input.path, "-")) {
                total +|= log.len;
                continue;
            }
        }
        const file = std.Io.Dir.cwd().openFile(io, input.path, .{}) catch return std.math.maxInt(u64);
        defer file.close(io);
        const stat = file.stat(io) catch return std.math.maxInt(u64);
        total +|= stat.size;
    }
    return total;
}

pub const MAX_TAG_LEN = 64;

pub fn checkTag(tag: []const u8) error{InvalidTag}!void {
    if (tag.len == 0 or tag.len > MAX_TAG_LEN) return error.InvalidTag;
    for (tag) |byte| {
        if (byte <= 0x20 or byte == 0x7f) return error.InvalidTag;
    }
}

pub const Tag = struct {
    text: []const u8,
    position: enum { prefix, suffix } = .prefix,

    pub fn matches(tag: Tag, identifier: []const u8) bool {
        return switch (tag.position) {
            .prefix => std.mem.startsWith(u8, identifier, tag.text),
            .suffix => std.mem.endsWith(u8, identifier, tag.text),
        };
    }
};

pub const COMMON_TAGS = [_]Tag{
    .{ .text = "rev_" },
    .{ .text = "REV_" },
    .{ .text = "DECOY_" },
    .{ .text = "decoy_" },
    .{ .text = "XXX_" },
    .{ .text = "##" },
    .{ .text = "shuffled_" },
    .{ .text = "random_" },
    .{ .text = "_REVERSED", .position = .suffix },
    .{ .text = "-REVERSED", .position = .suffix },
    .{ .text = "_reversed", .position = .suffix },
    .{ .text = "_DECOY", .position = .suffix },
    .{ .text = "_decoy", .position = .suffix },
    .{ .text = "_shuffled", .position = .suffix },
    .{ .text = "_random", .position = .suffix },
};

const COMMON_BY_BYTE = blk: {
    var starting: [256]u16 = @splat(0);
    var ending: [256]u16 = @splat(0);
    for (COMMON_TAGS, 0..) |common, index| switch (common.position) {
        .prefix => starting[common.text[0]] |= 1 << index,
        .suffix => ending[common.text[common.text.len - 1]] |= 1 << index,
    };
    break :blk .{ starting, ending };
};

fn matchingTag(tag: []const u8, identifier: []const u8) ?[]const u8 {
    if (std.mem.startsWith(u8, identifier, tag)) return tag;
    if (identifier.len == 0) return null;
    var candidates = COMMON_BY_BYTE[0][identifier[0]] | COMMON_BY_BYTE[1][identifier[identifier.len - 1]];
    while (candidates != 0) : (candidates &= candidates - 1) {
        const common = COMMON_TAGS[@ctz(candidates)];
        if (common.matches(identifier)) return common.text;
    }
    return null;
}

const TaggedRecord = struct {
    record: u32 = 0,
    tag: []const u8 = "",
};

const Sink = struct {
    writer: *std.Io.Writer,
    counts: *Counts,
    analysis: ?*overlap.Analysis = null,

    fn analyze(self: Sink, role: fasta.Role, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
        if (self.analysis) |analysis| try analysis.add(role, prefix, identifier, sequence);
    }
};

fn writeReader(
    decoyer: *Decoyer,
    entrapper: ?*Entrapper,
    reader: *fasta.Reader,
    role: fasta.Role,
    pass: Pass,
    output: Sink,
    failed: ?*TaggedRecord,
) !void {
    std.debug.assert(role != .decoy);
    const options = decoyer.options;
    const writer = output.writer;
    const counts = output.counts;
    const counting = pass != .targets;
    const decoyed = role != .contaminant or options.contaminant_decoys;
    while (try reader.next()) |record| {
        if (counting) try counts.add(role, .read, record.sequence.len);
        if (matchingTag(options.tag, record.identifier)) |found| {
            if (options.tagged == .fail) {
                if (failed) |slot| slot.* = .{ .record = record.number, .tag = found };
                return error.TaggedInput;
            }
            if (counting) {
                counts.tagged += 1;
                try output.analyze(.decoy, "", record.identifier, record.sequence);
            }
            if (pass != .decoys) try fasta.writeRecord(writer, &.{record.identifier}, record.description, record.sequence);
            continue;
        }
        if (pass != .decoys) try fasta.writeRecord(writer, &.{record.identifier}, record.description, record.sequence);
        if (counting) try output.analyze(role, "", record.identifier, record.sequence);
        if (counting and decoyed) {
            const decoy = try decoyer.apply(record);
            try fasta.writeRecord(writer, &.{ options.tag, record.identifier }, record.description, decoy);
            try output.analyze(.decoy, options.tag, record.identifier, decoy);
            counts.of(role, .read).decoys += 1;
        }
        if (role == .target) {
            if (entrapper) |generator| try writeEntrapment(decoyer, generator, record, pass, output);
        }
    }
}

fn writeDecoyInput(reader: *fasta.Reader, tag: []const u8, output: Sink) !void {
    while (try reader.next()) |record| {
        try output.counts.add(.decoy, .read, record.sequence.len);
        output.counts.of(.decoy, .read).decoys += 1;
        const prefix = if (std.mem.startsWith(u8, record.identifier, tag)) "" else tag;
        try fasta.writeRecord(output.writer, &.{ prefix, record.identifier }, record.description, record.sequence);
        try output.analyze(.decoy, prefix, record.identifier, record.sequence);
    }
}

pub const Request = struct {
    inputs: *const streams.Inputs,
    settings: Options,
    order: Order = .interleaved,
    overlap: ?*const Definition = null,
    overlap_path: ?[]const u8 = null,
    scratch: *spill.Scratch,
};

pub const Outputs = struct {
    data: *std.Io.Writer,
    report: ?*std.Io.Writer = null,
};

pub const Summary = struct {
    counts: Counts = .{},
    peptides: ?overlap.Peptides = null,
    duplicates: ?overlap.DuplicateCounts = null,
};

pub fn run(allocator: std.mem.Allocator, io: std.Io, request: Request, outputs: Outputs, failure: *Failure) !Summary {
    return runJob(allocator, io, request, outputs, failure) catch |err| {
        if (err == error.ScratchFailed) request.scratch.describe(failure);
        return err;
    };
}

pub const SettingsError = error{ InvalidEntrapmentCopies, InvalidTag, ConflictingDecoySettings, RepeatedStandardInput, RuleWithoutCleavageSide };

pub fn validate(settings: Options, job_inputs: *const streams.Inputs, failure: *Failure) SettingsError!void {
    if (settings.entrapment) |entrapment| {
        if (entrapment.copies == 0 or entrapment.copies > MAX_ENTRAPMENT_COPIES) return error.InvalidEntrapmentCopies;
        checkTag(entrapment.tag) catch |err| {
            failure.value = entrapment.tag;
            return err;
        };
        const same_rule = if (settings.method.rule()) |profile| sameProfile(profile, entrapment.rule) else true;
        const same_seed = if (settings.method.seed()) |method_seed| method_seed == entrapment.seed else true;
        if (!same_rule or !same_seed) return error.ConflictingDecoySettings;
    }
    if (job_inputs.standardInputCount() > 1) return error.RepeatedStandardInput;
    checkTag(settings.tag) catch |err| {
        failure.value = settings.tag;
        return err;
    };
    if (settings.method.rule()) |profile| {
        if (cleavageOf(profile.rule) == null) return error.RuleWithoutCleavageSide;
    }
}

fn runJob(allocator: std.mem.Allocator, io: std.Io, request: Request, outputs: Outputs, failure: *Failure) !Summary {
    const settings = request.settings;
    const job_inputs = request.inputs;
    try validate(settings, job_inputs, failure);
    var decoyer = try Decoyer.init(allocator, settings);
    defer decoyer.deinit();
    var analysis: ?overlap.Analysis = if (request.overlap) |set| overlap.Analysis.init(allocator, set, request.scratch, .{ .duplicates = true }) else null;
    defer if (analysis) |*found| found.deinit();
    const reads_twice = request.order == .@"targets-first" or settings.entrapment != null;
    var spool = if (reads_twice) try streams.spoolStandardInput(allocator, io, job_inputs, request.scratch, failure) else null;
    defer if (spool) |*log| log.deinit();
    const spooled: ?*const spill.Log = if (spool) |*log| log else null;

    var entrapper: ?Entrapper = null;
    defer if (entrapper) |*generator| generator.deinit();
    if (settings.entrapment) |entrapment| {
        entrapper = try Entrapper.init(allocator, entrapment.rule.rule, entrapment.seed, entrapment.copies, request.scratch, Entrapper.bloomBits(targetSideBytes(io, job_inputs, spooled)));
        const generator = &entrapper.?;
        for ([_]bool{ true, false }) |target_side| {
            for (job_inputs.items(), 0..) |input, index| {
                if (input.role == .decoy or (!target_side and input.role != .target)) continue;
                var opened = try streams.open(allocator, io, job_inputs, index, .strict, spooled, failure);
                defer opened.deinit();
                while (opened.reader.next() catch |err| {
                    if (opened.failure()) |found| failure.* = found;
                    return err;
                }) |record| {
                    if (record.sequence.len > std.math.maxInt(u32)) {
                        failure.* = opened.stopped(true);
                        return error.RecordTooLarge;
                    }
                    if (target_side) {
                        try generator.addTargetSide(record.sequence);
                    } else if (matchingTag(settings.tag, record.identifier) == null) {
                        try generator.addTarget(record);
                    }
                }
            }
        }
        try generator.finish();
    }

    var summary: Summary = .{};
    const output = Sink{ .writer = outputs.data, .counts = &summary.counts, .analysis = if (analysis) |*found| found else null };
    const passes: []const Pass = switch (request.order) {
        .interleaved => &.{.interleaved},
        .@"targets-first" => &.{ .targets, .decoys },
        .@"decoys-only" => &.{.decoys},
    };
    for (passes) |pass| {
        if (entrapper) |*generator| try generator.begin();
        for (job_inputs.items(), 0..) |input, index| {
            if (input.role == .decoy) continue;
            var opened = try streams.open(allocator, io, job_inputs, index, .strict, spooled, failure);
            defer opened.deinit();
            var failed: TaggedRecord = .{};
            writeReader(&decoyer, if (entrapper) |*generator| generator else null, &opened.reader, input.role, pass, output, &failed) catch |err| {
                if (err == error.TaggedInput) failure.* = .{ .path = input.path, .record = failed.record, .identifier = .init(opened.reader.identifier()), .value = failed.tag };
                if (opened.failure()) |found| failure.* = found;
                return err;
            };
        }
    }
    for (job_inputs.items(), 0..) |input, index| {
        if (input.role != .decoy) continue;
        var opened = try streams.open(allocator, io, job_inputs, index, .strict, spooled, failure);
        defer opened.deinit();
        writeDecoyInput(&opened.reader, settings.tag, output) catch |err| {
            if (opened.failure()) |found| failure.* = found;
            return err;
        };
    }
    if (entrapper) |*generator| {
        summary.counts.entrapment = generator.counts;
        generator.deinit();
        entrapper = null;
    }
    if (analysis) |*found| {
        summary.peptides = try found.finish();
        summary.duplicates = try found.finishDuplicates();
    }
    if (outputs.report) |report| try writeReport(report, request, summary);
    return summary;
}

fn sameProfile(a: rules.Profile, b: rules.Profile) bool {
    return std.mem.eql(u8, a.canonical_id, b.canonical_id) and std.meta.eql(a.rule, b.rule);
}

fn writeReport(writer: *std.Io.Writer, request: Request, summary: Summary) std.Io.Writer.Error!void {
    const options = request.settings;
    const counts = summary.counts;
    const job_inputs = request.inputs.items();
    const ReportInput = struct { path: ReportText, role: []const u8 };
    var listed: [streams.MAX_INPUTS]ReportInput = undefined;
    for (job_inputs, 0..) |input, index| listed[index] = .{ .path = .{ .bytes = input.path }, .role = @tagName(input.role) };
    try std.json.Stringify.value(.{
        .schema = "zpx.decoy-report.v4",
        .definition = request.overlap,
        .settings = .{
            .inputs = listed[0..job_inputs.len],
            .method = @tagName(options.method),
            .rule = if (options.rule()) |profile| profile.canonical_id else null,
            .seed = options.seed(),
            .keep_initiator = options.method.keepsInitiator(),
            .tag = ReportText{ .bytes = options.tag },
            .tagged = @tagName(options.tagged),
            .order = @tagName(request.order),
            .contaminant_decoys = options.contaminant_decoys,
            .entrapment_copies = if (options.entrapment) |entrapment| entrapment.copies else 0,
            .entrapment_tag = if (options.entrapment) |entrapment| ReportText{ .bytes = entrapment.tag } else null,
            .overlap = if (request.overlap_path) |path| ReportText{ .bytes = path } else null,
        },
        .roles = .{
            .target = counts.read.get(.target),
            .contaminant = counts.read.get(.contaminant),
            .entrapment = counts.read.get(.entrapment),
            .generated_entrapment = counts.generated_entrapment,
            .decoy = counts.read.get(.decoy),
        },
        .tagged_records = counts.tagged,
        .entrapment = if (options.entrapment != null) counts.entrapment else null,
        .peptides = summary.peptides,
        .duplicates = summary.duplicates,
    }, .{ .whitespace = .indent_2 }, writer);
    try writer.writeByte('\n');
}

fn writeEntrapment(decoyer: *Decoyer, entrapper: *Entrapper, record: fasta.Record, pass: Pass, output: Sink) !void {
    const options = decoyer.options;
    const settings = options.entrapment orelse return;
    const counts = output.counts;
    const counting = pass != .targets;
    for (1..@as(usize, settings.copies) + 1) |copy| {
        var name_buffer: [3 * MAX_TAG_LEN + 8]u8 = undefined;
        const name = std.fmt.bufPrint(&name_buffer, "{s}{d}_", .{ settings.tag, copy }) catch unreachable;
        const sequence = try entrapper.make(record, @intCast(copy));
        const entrapment = fasta.Record{
            .input = record.input,
            .number = record.number,
            .identifier = record.identifier,
            .description = record.description,
            .sequence = sequence,
        };
        if (pass != .decoys) try fasta.writeRecord(output.writer, &.{ name, record.identifier }, record.description, sequence);
        if (counting) {
            try counts.add(.entrapment, .generated, sequence.len);
            try output.analyze(.entrapment, name, record.identifier, sequence);
            const decoy_name = std.fmt.bufPrint(name_buffer[name.len..], "{s}{s}", .{ options.tag, name }) catch unreachable;
            const decoy = try decoyer.apply(entrapment);
            try fasta.writeRecord(output.writer, &.{ decoy_name, record.identifier }, record.description, decoy);
            try output.analyze(.decoy, decoy_name, record.identifier, decoy);
            counts.of(.entrapment, .generated).decoys += 1;
        }
    }
}

// --- Tests ---

test "[property] - [peptide decoys]: a decoy peptide's residues follow its position map at every length" {
    const last = [_]usize{ 3, 2, 1, 0, 4 };
    for (last, 0..) |want, index| try std.testing.expectEqual(want, peptideReverse(.last, index, 5));
    const first = [_]usize{ 0, 4, 3, 2, 1 };
    for (first, 0..) |want, index| try std.testing.expectEqual(want, peptideReverse(.first, index, 5));
    const both = [_]usize{ 0, 3, 2, 1, 4 };
    for (both, 0..) |want, index| try std.testing.expectEqual(want, peptideReverse(.both, index, 5));
    var prng = std.Random.DefaultPrng.init(0x7e9e);
    const random = prng.random();
    var peptide: [80]u8 = undefined;
    var out: [80]u8 = undefined;
    for (1..peptide.len + 1) |len| {
        for (peptide[0..len]) |*residue| residue.* = 'A' + random.uintLessThan(u8, 26);
        for ([_]Kept{ .last, .first, .both }) |kept| {
            peptideDecoy(out[0..len], peptide[0..len], kept);
            var seen: [80]bool = @splat(false);
            for (peptide[0..len], 0..) |residue, index| {
                const to = peptideReverse(kept, index, len);
                try std.testing.expect(to < len and !seen[to]);
                seen[to] = true;
                try std.testing.expectEqual(residue, out[to]);
            }
        }
    }
}

test "[unit] - [random]: SplitMix64 and xoshiro256** equal their reference outputs" {
    try std.testing.expectEqual(@as(u64, 0xe220a8397b1dcdaf), mix(0));
    try std.testing.expectEqual(@as(u64, 0x6e789e6aa1b965f4), mix(GOLDEN_GAMMA));
    try std.testing.expectEqual(@as(u64, 0x06c45d188009454f), mix(GOLDEN_GAMMA *% 2));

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
    var h = mix(7);
    h = mix(h ^ 2);
    h = mix(h ^ std.mem.readInt(u64, "P1\x00\x00\x00\x00\x00\x00", .little));
    h = mix(h ^ 9);
    h = mix(h ^ std.mem.readInt(u64, "MKVLAAGI", .little));
    h = mix(h ^ std.mem.readInt(u64, "L\x00\x00\x00\x00\x00\x00\x00", .little));
    try std.testing.expectEqual(h, contentSeed(7, &.{ "P1", "MKVLAAGIL" }));

    try std.testing.expect(contentSeed(7, &.{ "P1", "MKV" }) != contentSeed(7, &.{ "P1M", "KV" }));
    try std.testing.expect(contentSeed(7, &.{ "P1", "MKV" }) != contentSeed(8, &.{ "P1", "MKV" }));
    try std.testing.expect(contentSeed(7, &.{ "A", "" }) != contentSeed(7, &.{"A"}));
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
    const kr = Cut.init(fasta.Set.init("KR"));
    reverseSwitch(&out, "AAKCCRDDEK", &kr, .after);
    try std.testing.expectEqualStrings("KEDRDCKCAA", &out);

    const d = Cut.init(fasta.Set.init("D"));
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
    var reference = Generator.init(3);
    var expected = "ACDEF".*;
    for ([_]usize{ 4, 3, 2, 1 }) |i| std.mem.swap(u8, &expected[i], &expected[reference.below(i + 1)]);
    try std.testing.expectEqualStrings(&expected, &out);
}

test "[unit] - [decoy job]: the report names the rule entrapment generation uses" {
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const listed = try streams.Inputs.init(&.{.{ .path = "in.fa", .role = .target }});
    const settings: Options = .{ .entrapment = .{ .copies = 1, .rule = try rules.resolve("trypsin"), .seed = 9 } };
    try writeReport(&writer, .{ .inputs = &listed, .settings = settings, .scratch = &scratch }, .{});
    try std.testing.expect(std.mem.indexOf(u8, writer.buffered(), "\"rule\": \"trypsin\"") != null);
    try std.testing.expect(std.mem.indexOf(u8, writer.buffered(), "\"seed\": 9") != null);
}

test "[unit] - [decoy job]: the report names every setting and count" {
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const settings: Options = .{ .method = .{ .@"reverse-switch" = try rules.resolve("trypsin") }, .contaminant_decoys = false };
    var counts: Counts = .{ .tagged = 1 };
    counts.read.set(.target, .{ .records = 4, .residues = 9, .decoys = 3 });
    counts.read.set(.contaminant, .{ .records = 1, .residues = 2 });
    const listed = try streams.Inputs.init(&.{ .{ .path = "in\"put.fa", .role = .target }, .{ .path = "crap.fa", .role = .contaminant } });
    try writeReport(&writer, .{ .inputs = &listed, .settings = settings, .order = .@"targets-first", .scratch = &scratch }, .{ .counts = counts });
    try std.testing.expectEqualStrings(
        \\{
        \\  "schema": "zpx.decoy-report.v4",
        \\  "definition": null,
        \\  "settings": {
        \\    "inputs": [
        \\      {
        \\        "path": "in\"put.fa",
        \\        "role": "target"
        \\      },
        \\      {
        \\        "path": "crap.fa",
        \\        "role": "contaminant"
        \\      }
        \\    ],
        \\    "method": "reverse-switch",
        \\    "rule": "trypsin",
        \\    "seed": null,
        \\    "keep_initiator": false,
        \\    "tag": "rev_",
        \\    "tagged": "fail",
        \\    "order": "targets-first",
        \\    "contaminant_decoys": false,
        \\    "entrapment_copies": 0,
        \\    "entrapment_tag": null,
        \\    "overlap": null
        \\  },
        \\  "roles": {
        \\    "target": {
        \\      "records": 4,
        \\      "residues": 9,
        \\      "decoys": 3
        \\    },
        \\    "contaminant": {
        \\      "records": 1,
        \\      "residues": 2,
        \\      "decoys": 0
        \\    },
        \\    "entrapment": {
        \\      "records": 0,
        \\      "residues": 0,
        \\      "decoys": 0
        \\    },
        \\    "generated_entrapment": {
        \\      "records": 0,
        \\      "residues": 0,
        \\      "decoys": 0
        \\    },
        \\    "decoy": {
        \\      "records": 0,
        \\      "residues": 0,
        \\      "decoys": 0
        \\    }
        \\  },
        \\  "tagged_records": 1,
        \\  "entrapment": null,
        \\  "peptides": null,
        \\  "duplicates": null
        \\}
        \\
    , writer.buffered());
}

fn testSites(finder: rules.SiteFinder, sequence: []const u8, out: []usize) usize {
    var found: std.ArrayList(usize) = .empty;
    defer found.deinit(std.testing.allocator);
    const boundaries = finder.boundaries(std.testing.allocator, &found, sequence) catch @panic("out of memory");
    const sites = boundaries[1 .. boundaries.len - 1];
    @memcpy(out[0..sites.len], sites);
    return sites.len;
}

test "[property] - [entrapment]: entrapment proteins keep every rule's sites, piece lengths, and composition" {
    var generator = Generator.init(15);
    var rule_count: usize = 0;
    for (rules.catalogIds()) |name| {
        const profile = rules.resolve(name) catch continue;
        rule_count += 1;
        try expectEntrapmentKeepsSites(profile.rule, &generator);
    }
    try std.testing.expect(rule_count > 60);
    const k_set = [_]fasta.Set{fasta.Set.init("K")};
    const p_set = [_]fasta.Set{fasta.Set.init("P")};
    const local = rules.Rule{ .context = .{ .alternatives = &.{.{ .match = .{ .before = &k_set }, .reject = &.{.{ .after = &p_set }} }} } };
    try expectEntrapmentKeepsSites(local, &generator);
}

fn expectEntrapmentKeepsSites(rule: rules.Rule, generator: *Generator) !void {
    const allocator = std.testing.allocator;
    var sequence: [400]u8 = undefined;
    var target_sites: [400]usize = undefined;
    var entrapment_sites: [400]usize = undefined;
    var named: [28]u8 = undefined;
    const alphabets = [_][]const u8{ fasta.LETTERS, namedLetters(rule, &named) };
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var entrapper = try Entrapper.init(allocator, rule, 9, 1, &scratch, Entrapper.BLOOM_MAX_BITS);
    defer entrapper.deinit();
    const finder = rules.SiteFinder.init(rule);
    var sequences: [80][400]u8 = undefined;
    var lens: [80]usize = undefined;
    for (&sequences, &lens, 0..) |*protein, *len, number| {
        len.* = @intCast(generator.below(protein.len + 1));
        const alphabet = alphabets[@intCast(generator.below(alphabets.len))];
        for (protein[0..len.*]) |*byte| byte.* = alphabet[@intCast(generator.below(alphabet.len))];
        try entrapper.addTargetSide(protein[0..len.*]);
        _ = number;
    }
    for (&sequences, lens, 0..) |*protein, len, number| {
        try entrapper.addTarget(.{ .input = 0, .number = @intCast(number), .identifier = "P1", .description = "", .sequence = protein[0..len] });
    }
    try entrapper.begin();
    for (&sequences, lens, 0..) |*protein, len, number| {
        @memcpy(sequence[0..len], protein[0..len]);
        const record = fasta.Record{ .input = 0, .number = @intCast(number), .identifier = "P1", .description = "", .sequence = sequence[0..len] };
        const made = try entrapper.make(record, 1);
        try std.testing.expectEqual(len, made.len);
        const a = if (len == 0) 0 else testSites(finder, sequence[0..len], &target_sites);
        const b = if (len == 0) 0 else testSites(finder, made, &entrapment_sites);
        try std.testing.expectEqualSlices(usize, target_sites[0..a], entrapment_sites[0..b]);
        var start: usize = 0;
        for (0..a + 1) |index| {
            const end = if (index < a) target_sites[index] else len;
            var want: [26]u32 = @splat(0);
            var got: [26]u32 = @splat(0);
            for (sequence[start..end]) |byte| want[byte - 'A'] += 1;
            for (made[start..end]) |byte| got[byte - 'A'] += 1;
            try std.testing.expectEqualSlices(u32, &want, &got);
            start = end;
        }
    }
}

fn namedLetters(rule: rules.Rule, buffer: *[28]u8) []const u8 {
    var seen: [26]bool = @splat(false);
    rule.forEachSet(&seen, struct {
        fn set(into: *[26]bool, members: fasta.Set) void {
            var count: usize = 0;
            for (fasta.LETTERS) |letter| count += @intFromBool(members.contains(letter));
            for (fasta.LETTERS, 0..) |letter, index| {
                if (members.contains(letter) == (count <= 13)) into[index] = true;
            }
        }
    }.set);
    var len: usize = 0;
    for (fasta.LETTERS, seen) |letter, named| {
        if (!named) continue;
        buffer[len] = letter;
        len += 1;
    }
    buffer[len] = 'G';
    buffer[len + 1] = 'A';
    return buffer[0 .. len + 2];
}

test "[regression] - [entrapment]: a rule file with more than 128 residue sets still shuffles within its exact groups" {
    const allocator = std.testing.allocator;
    const accept = comptime blk: {
        var text: []const u8 = "";
        for (0..64) |index| text = text ++ std.fmt.comptimePrint("{s}{{\"before\": [\"K\"], \"after\": [\"P\"]}}", .{if (index == 0) "" else ", "});
        break :blk text;
    };
    const document = "{\"schema\": \"zpx.rule.v1\", \"name\": \"many-sets\", \"kind\": \"context\", \"alphabet\": \"ABCDEFGHIJKLMNOPQRSTUVWXYZ\", \"boundary\": \"internal\", \"accept\": [" ++ accept ++ "], \"reject\": [{\"after\": [\"D\"]}]}";
    var owned = try rules.compile(allocator, document, null);
    defer owned.deinit();

    const target = "MSGTAVLDEKPGHRLPWNQSTYVACDEFGIKPLMNPRSTVWYAGKLPDEMRSTVAGLPEKTGSAVNLLRDPWEQSKPLAHVTG";
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var entrapper = try Entrapper.init(allocator, owned.rule, 6, 1, &scratch, Entrapper.BLOOM_MAX_BITS);
    defer entrapper.deinit();
    try entrapper.addTargetSide(target);
    const record = fasta.Record{ .input = 0, .number = 0, .identifier = "P1", .description = "", .sequence = target };
    try entrapper.addTarget(record);
    try entrapper.begin();
    const made = try entrapper.make(record, 1);
    try std.testing.expect(!std.mem.eql(u8, target, made));
    const finder = rules.SiteFinder.init(owned.rule);
    var target_sites: [target.len]usize = undefined;
    var made_sites: [target.len]usize = undefined;
    const target_count = testSites(finder, target, &target_sites);
    try std.testing.expectEqualSlices(usize, target_sites[0..target_count], made_sites[0..testSites(finder, made, &made_sites)]);
    var target_letters: [26]u32 = @splat(0);
    var made_letters: [26]u32 = @splat(0);
    for (target) |byte| target_letters[byte - 'A'] += 1;
    for (made) |byte| made_letters[byte - 'A'] += 1;
    try std.testing.expectEqualSlices(u32, &target_letters, &made_letters);

    var generator = Generator.init(21);
    try expectEntrapmentKeepsSites(owned.rule, &generator);
}

test "[unit] - [entrapment]: a piece whose every arrangement is a target piece stays the target's" {
    const allocator = std.testing.allocator;
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var entrapper = try Entrapper.init(allocator, (try rules.resolve("trypsin-low")).rule, 4, 1, &scratch, Entrapper.BLOOM_MAX_BITS);
    defer entrapper.deinit();
    for ([_][]const u8{ "AAGGGK", "AGAGGK", "AGGAGK", "AGGGAK", "GAAGGK", "GAGAGK", "GAGGAK", "GGAAGK", "GGAGAK", "GGGAAK", "AAAAG", "AAAGA", "AAGAA", "AGAAA", "GAAAA" }) |piece| {
        try entrapper.addTargetSide(piece);
    }
    const records = [_]fasta.Record{
        .{ .input = 0, .number = 0, .identifier = "P1", .description = "", .sequence = "GAGGAK" },
        .{ .input = 0, .number = 1, .identifier = "P2", .description = "", .sequence = "AAGAA" },
    };
    for (records) |record| try entrapper.addTarget(record);
    try entrapper.begin();
    for (records) |record| try std.testing.expectEqualStrings(record.sequence, try entrapper.make(record, 1));
    try std.testing.expectEqual(EntrapmentCounts{ .pieces = 2, .pieces_reshuffled = 2, .pieces_kept = 2 }, entrapper.counts);
}

test "[failure] - [entrapment]: refuses work out of order: the target side after the targets, a target after finishing, a protein before a pass" {
    const allocator = std.testing.allocator;
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var entrapper = try Entrapper.init(allocator, (try rules.resolve("trypsin-low")).rule, 4, 2, &scratch, Entrapper.BLOOM_MAX_BITS);
    defer entrapper.deinit();
    try entrapper.addTargetSide("PEPTIDEKAAAAAK");
    const record = fasta.Record{ .input = 0, .number = 0, .identifier = "P1", .description = "", .sequence = "PEPTIDEK" };
    try std.testing.expectError(error.EntrapmentBeforeBegin, entrapper.make(record, 1));
    try entrapper.addTarget(record);
    try std.testing.expectError(error.TargetSideAfterEntrapment, entrapper.addTargetSide("GLLR"));
    try entrapper.finish();
    try std.testing.expectError(error.TargetAfterFinish, entrapper.addTarget(record));
    try entrapper.begin();
    _ = try entrapper.make(record, 1);
    _ = try entrapper.make(record, 2);
    try std.testing.expectError(error.EntrapmentOutOfOrder, entrapper.make(record, 1));
}

test "[property] - [entrapment]: the Bloom filter's size changes no protein and no count" {
    const allocator = std.testing.allocator;
    var generator = Generator.init(91);
    const rule = (try rules.resolve("trypsin-low")).rule;
    var sequences: [60][80]u8 = undefined;
    var lens: [60]usize = undefined;
    for (&sequences, &lens) |*protein, *len| {
        len.* = @intCast(generator.below(protein.len + 1));
        for (protein[0..len.*]) |*byte| byte.* = "AAGGLIKVV"[@intCast(generator.below(9))];
    }
    var made: [2]std.ArrayList(u8) = .{ .empty, .empty };
    defer for (&made) |*list| list.deinit(allocator);
    var counts: [2]EntrapmentCounts = undefined;
    for ([_]usize{ Entrapper.BLOOM_MAX_BITS, 512 }, &made, &counts) |bits, *out, *count| {
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var entrapper = try Entrapper.init(allocator, rule, 5, 2, &scratch, bits);
        defer entrapper.deinit();
        for (sequences, lens) |protein, len| try entrapper.addTargetSide(protein[0..len]);
        for (&sequences, lens, 0..) |*protein, len, number| {
            try entrapper.addTarget(.{ .input = 0, .number = @intCast(number), .identifier = "P", .description = "", .sequence = protein[0..len] });
        }
        try entrapper.begin();
        for (&sequences, lens, 0..) |*protein, len, number| {
            const record = fasta.Record{ .input = 0, .number = @intCast(number), .identifier = "P", .description = "", .sequence = protein[0..len] };
            for (1..3) |copy| try out.appendSlice(allocator, try entrapper.make(record, @intCast(copy)));
        }
        count.* = entrapper.counts;
    }
    try std.testing.expectEqualStrings(made[0].items, made[1].items);
    try std.testing.expectEqual(counts[0], counts[1]);
    try std.testing.expect(counts[0].pieces_reshuffled > 0);
}

test "[edge] - [entrapment]: the Bloom filter's bits are twice the target side's bytes, rounded up to a power of two, between 2^19 and 2^27" {
    try std.testing.expectEqual(@as(usize, 1 << 19), Entrapper.bloomBits(0));
    try std.testing.expectEqual(@as(usize, 1 << 21), Entrapper.bloomBits(1 << 20));
    try std.testing.expectEqual(@as(usize, 1 << 27), Entrapper.bloomBits(1 << 26));
    try std.testing.expectEqual(@as(usize, 1 << 27), Entrapper.bloomBits(1 << 40));
    try std.testing.expectEqual(@as(usize, 1 << 27), Entrapper.bloomBits(std.math.maxInt(u64)));
}

test "[unit] - [entrapment]: pieces never equal a target-side piece, and copies differ" {
    const allocator = std.testing.allocator;
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var entrapper = try Entrapper.init(allocator, (try rules.resolve("trypsin-low")).rule, 3, 2, &scratch, Entrapper.BLOOM_MAX_BITS);
    defer entrapper.deinit();
    try entrapper.addTargetSide("PEPTIDEKAAAAAKGLLR");
    try entrapper.addTargetSide("PEPTLDEK");
    const record = fasta.Record{ .input = 0, .number = 0, .identifier = "P1", .description = "", .sequence = "PEPTIDEKAAAAAKGLLR" };
    try entrapper.addTarget(record);
    try entrapper.begin();
    var first: [18]u8 = undefined;
    @memcpy(&first, try entrapper.make(record, 1));
    try std.testing.expectEqualStrings("AAAAAK", first[8..14]);
    try std.testing.expect(!std.mem.eql(u8, "PEPTIDEK", first[0..8]) and !std.mem.eql(u8, "PEPTLDEK", first[0..8]));
    var second: [18]u8 = undefined;
    @memcpy(&second, try entrapper.make(record, 2));
    try std.testing.expect(!std.mem.eql(u8, &first, &second));
    try std.testing.expectEqual(@as(usize, 6), entrapper.counts.pieces);
    try std.testing.expectEqual(@as(usize, 2), entrapper.counts.pieces_kept);

    try entrapper.begin();
    try std.testing.expectEqualStrings(&first, try entrapper.make(record, 1));
    try std.testing.expectEqualStrings(&second, try entrapper.make(record, 2));
}

fn shuffleWithinClassesWith(piece: []u8, classes: *const Classes, generator: *Generator, positions: []u32) void {
    for (0..26) |class| {
        var len: usize = 0;
        for (piece, 0..) |byte, position| {
            if (classes.of[byte] != class) continue;
            positions[len] = @intCast(position);
            len += 1;
        }
        var i = len;
        while (i > 1) {
            i -= 1;
            const j = generator.below(i + 1);
            std.mem.swap(u8, &piece[positions[i]], &piece[positions[j]]);
        }
    }
}

fn referenceEntrapment(rule: rules.Rule, seed: u64, target_side: *const std.StringHashMapUnmanaged(void), record: fasta.Record, copy: u8, out: []u8, counts: *EntrapmentCounts) !void {
    const finder = rules.SiteFinder.init(rule);
    const classes = Classes.init(rule);
    var sites: [200]usize = undefined;
    var positions: [200]u32 = undefined;
    const sequence = record.sequence;
    const site_count = if (sequence.len == 0) 0 else testSites(finder, sequence, &sites);
    sites[site_count] = sequence.len;
    const copy_part = [_]u8{copy};
    const protein_seed = contentSeed(seed, &.{ "entrapment", &copy_part, record.identifier, sequence });
    var start: usize = 0;
    const ends = if (sequence.len == 0) sites[0..0] else sites[0 .. site_count + 1];
    for (ends, 0..) |end, k| {
        const piece = out[start..end];
        counts.pieces += 1;
        var attempt: u8 = 1;
        while (attempt <= Entrapper.ATTEMPTS) : (attempt += 1) {
            @memcpy(piece, sequence[start..end]);
            var generator = Generator.init(pieceSeed(protein_seed, k, attempt));
            shuffleWithinClassesWith(piece, &classes, &generator, &positions);
            var folded: [200]u8 = undefined;
            for (piece, folded[0..piece.len]) |byte, *into| into.* = fasta.foldLetter(byte);
            if (piece.len < Entrapper.CHECKED_LEN or !target_side.contains(folded[0..piece.len])) break;
        }
        if (attempt > 1) counts.pieces_reshuffled += 1;
        if (attempt > Entrapper.ATTEMPTS) {
            @memcpy(piece, sequence[start..end]);
            counts.pieces_kept += 1;
        }
        start = end;
    }
}

test "[property] - [entrapment]: every generated protein and count equals the sequential reference with a plain set" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    const target_path = try std.fs.path.join(allocator, &.{ parent, "targets.fa" });
    defer allocator.free(target_path);
    const extra_path = try std.fs.path.join(allocator, &.{ parent, "entrapment.fa" });
    defer allocator.free(extra_path);
    const profile = try rules.resolve("trypsin-low");
    var generator = Generator.init(77);
    for (0..12) |round| {
        var files: [2]std.Io.Writer.Allocating = .{ .init(allocator), .init(allocator) };
        defer for (&files) |*file| file.deinit();
        var pieces = std.heap.ArenaAllocator.init(allocator);
        defer pieces.deinit();
        var target_side: std.StringHashMapUnmanaged(void) = .empty;
        const finder = rules.SiteFinder.init(profile.rule);
        for (&files, 0..) |*file, which| {
            for (0..@as(usize, @intCast(generator.below(25)))) |number| {
                var sequence: [60]u8 = undefined;
                const len: usize = @intCast(generator.below(sequence.len));
                for (sequence[0..len]) |*byte| byte.* = "AAGGLIK"[@intCast(generator.below(7))];
                try file.writer.print(">{c}{d}\n{s}\n", .{ "TE"[which], number, sequence[0..len] });
                var sites: [60]usize = undefined;
                const count = if (len == 0) 0 else testSites(finder, sequence[0..len], &sites);
                sites[count] = len;
                var start: usize = 0;
                for (sites[0 .. count + @intFromBool(len > 0)]) |end| {
                    if (end - start >= Entrapper.CHECKED_LEN) {
                        const folded = try pieces.allocator().alloc(u8, end - start);
                        for (sequence[start..end], folded) |byte, *into| into.* = fasta.foldLetter(byte);
                        try target_side.put(pieces.allocator(), folded, {});
                    }
                    start = end;
                }
            }
        }
        try directory.dir.writeFile(io, .{ .sub_path = "targets.fa", .data = files[0].written() });
        try directory.dir.writeFile(io, .{ .sub_path = "entrapment.fa", .data = files[1].written() });

        const copies: u8 = @intCast(1 + round % 3);
        const seed = generator.next();
        const job_inputs = try streams.Inputs.init(&.{ .{ .path = target_path, .role = .target }, .{ .path = extra_path, .role = .entrapment } });
        var output: std.Io.Writer.Allocating = .init(allocator);
        defer output.deinit();
        var failure: Failure = .{};
        var scratch = spill.Scratch.init(allocator, io, .{ .disk = parent });
        defer scratch.deinit();
        const summary = try run(allocator, io, .{ .inputs = &job_inputs, .settings = .{ .entrapment = .{ .copies = copies, .rule = profile, .seed = seed } }, .scratch = &scratch }, .{ .data = &output.writer }, &failure);

        var expected_counts: EntrapmentCounts = .{};
        var targets = std.Io.Reader.fixed(files[0].written());
        var target_reader = fasta.Reader.init(allocator, &targets, 0, .strict);
        defer target_reader.deinit();
        var written = std.Io.Reader.fixed(output.written());
        var written_reader = fasta.Reader.init(allocator, &written, 0, .strict);
        defer written_reader.deinit();
        while (try target_reader.next()) |record| {
            _ = (try written_reader.next()).?;
            _ = (try written_reader.next()).?;
            for (1..@as(usize, copies) + 1) |copy| {
                var expected: [60]u8 = undefined;
                try referenceEntrapment(profile.rule, seed, &target_side, record, @intCast(copy), expected[0..record.sequence.len], &expected_counts);
                const made = (try written_reader.next()).?;
                try std.testing.expectEqualStrings(expected[0..record.sequence.len], made.sequence);
                _ = (try written_reader.next()).?;
            }
        }
        try std.testing.expectEqual(expected_counts, summary.counts.entrapment);
    }
}

test "[edge] - [decoy job]: an entrapment generator under settings without entrapment writes no copies" {
    const allocator = std.testing.allocator;
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var entrapper = try Entrapper.init(allocator, (try rules.resolve("trypsin")).rule, 1, 1, &scratch, Entrapper.BLOOM_MAX_BITS);
    defer entrapper.deinit();
    var decoyer = try Decoyer.init(allocator, .{});
    defer decoyer.deinit();
    var source = std.Io.Reader.fixed(">P1\nMAARKAAGGLLIIKR\n");
    var reader = fasta.Reader.init(allocator, &source, 0, .strict);
    defer reader.deinit();
    var buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var counts: Counts = .{};
    try writeReader(&decoyer, &entrapper, &reader, .target, .interleaved, .{ .writer = &writer, .counts = &counts }, null);
    try std.testing.expectEqualStrings(">P1\nMAARKAAGGLLIIKR\n>rev_P1\nRKIILLGGAAKRAAM\n", writer.buffered());
}
