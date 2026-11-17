//! The decoy job: writes target and decoy protein records, one protein at a time, by one named
//! method.

const std = @import("std");

const cleavage = @import("cleavage");
const fasta = @import("fasta");
const inputs = @import("inputs");
const overlap = @import("overlap");
const random = @import("random");
const residue = @import("residue");
const rules = @import("rules");
const spill = @import("spill");
const transform = @import("transform");

const Definition = @import("definition").Definition;

pub const Method = enum {
    reverse,
    @"reverse-switch",
    @"pseudo-reverse",
    shuffle,

    /// Whether the method needs a cleavage rule.
    pub fn usesRule(self: Method) bool {
        return self == .@"reverse-switch" or self == .@"pseudo-reverse";
    }

    /// Whether the method draws from a seeded generator.
    pub fn usesSeed(self: Method) bool {
        return self == .shuffle;
    }

    /// Whether the method can keep a leading M in place.
    pub fn usesInitiator(self: Method) bool {
        return self == .reverse or self == .shuffle;
    }
};

pub const Order = enum {
    /// Each target, then its decoy: one pass.
    interleaved,
    /// Every target, then every decoy: two passes over the input.
    @"targets-first",
    /// The decoys alone.
    @"decoys-only",
};

/// What happens to an input record whose identifier already starts with the tag.
pub const Tagged = enum {
    /// The job fails: decoying a database that already holds decoys is almost always a mistake.
    fail,
    /// The record is written as a target and never decoyed again; `decoys-only` leaves it out.
    pass,
};

/// How a decoy job makes decoys: the method, the rule and seed some methods use, the tag a decoy's
/// identifier starts with, what becomes of records that already carry it, and entrapment.
pub const Options = struct {
    method: Method = .reverse,
    /// Required by methods that use a rule; ignored by the others.
    profile: ?rules.Profile = null,
    /// Used by methods that draw from a generator.
    seed: u64 = 0,
    /// Keeps a leading M first; `reverse` and `shuffle` apply it.
    keep_initiator: bool = false,
    /// Starts every decoy's identifier; `checkTag` says which tags are valid.
    tag: []const u8 = "rev_",
    tagged: Tagged = .fail,
    /// Whether contaminant records get decoys.
    contaminant_decoys: bool = true,
    /// Entrapment proteins generated per target record; 0 generates none. Needs `profile`.
    entrapment_copies: u8 = 0,
    entrapment_tag: []const u8 = "entrap_",
};

/// The most entrapment copies per target.
pub const MAX_ENTRAPMENT_COPIES = 16;

pub const RoleCounts = struct {
    records: usize = 0,
    residues: usize = 0,
    /// Decoys written for the role's records.
    decoys: usize = 0,
};

pub const EntrapmentCounts = struct {
    /// Pieces of generated entrapment proteins.
    pieces: usize = 0,
    /// Pieces shuffled again because a shuffle equaled a target-side piece.
    pieces_reshuffled: usize = 0,
    /// Pieces left as the target's because every shuffle did.
    pieces_kept: usize = 0,
};

/// What the passes that read every record count: records, residues, and decoys written by role and
/// provenance, tagged records passed through, and entrapment pieces.
pub const Counts = struct {
    /// Records read, by their input's role.
    read: std.enums.EnumArray(inputs.Role, RoleCounts) = .initFill(.{}),
    /// Generated entrapment proteins, the only generated records counted as records; generated
    /// decoys are each group's `decoys`.
    generated_entrapment: RoleCounts = .{},
    /// Already-tagged target-side records passed through with `Tagged.pass`.
    tagged: usize = 0,
    entrapment: EntrapmentCounts = .{},

    /// The counts of `role`'s records of `provenance`; only entrapment is generated.
    pub fn of(self: *Counts, role: inputs.Role, provenance: inputs.Provenance) *RoleCounts {
        return switch (provenance) {
            .read => self.read.getPtr(role),
            .generated => blk: {
                std.debug.assert(role == .entrapment);
                break :blk &self.generated_entrapment;
            },
        };
    }

    fn add(self: *Counts, role: inputs.Role, provenance: inputs.Provenance, residues: usize) error{CounterOverflow}!void {
        const counts = self.of(role, provenance);
        counts.records += 1;
        counts.residues = std.math.add(usize, counts.residues, residues) catch return error.CounterOverflow;
    }
};

/// Which records one pass over the input writes.
pub const Pass = enum {
    interleaved,
    targets,
    decoys,
};

/// Makes each record's decoy. Holds the decoy and the rule's sites for the longest protein so far.
pub const Decoyer = struct {
    allocator: std.mem.Allocator,
    options: Options,
    cleavage: transform.Cleavage = .{ .side = .after, .residues = .{} },
    cut: transform.Cut = .init(.{}),
    finder: cleavage.SiteFinder = .init(.no_cleavage),
    out: std.ArrayList(u8) = .empty,
    boundaries: std.ArrayList(usize) = .empty,

    pub fn init(allocator: std.mem.Allocator, options: Options) error{ MissingDecoyRule, RuleWithoutCleavageSide, InvalidTag }!Decoyer {
        try checkTag(options.tag);
        var self = Decoyer{ .allocator = allocator, .options = options };
        if (options.method.usesRule()) {
            const profile = options.profile orelse return error.MissingDecoyRule;
            self.cleavage = transform.cleavageOf(profile.rule) orelse return error.RuleWithoutCleavageSide;
            self.cut = .init(self.cleavage.residues);
            self.finder = .init(profile.rule);
        }
        return self;
    }

    pub fn deinit(self: *Decoyer) void {
        self.out.deinit(self.allocator);
        self.boundaries.deinit(self.allocator);
    }

    /// The decoy of `record`, valid until the next call.
    pub fn apply(self: *Decoyer, record: fasta.Record) ![]const u8 {
        const sequence = record.sequence;
        // The transforms' room past the decoy lets them write 32 bytes at a time.
        try self.out.resize(self.allocator, std.math.add(usize, sequence.len, transform.ROOM) catch return error.InputTooLarge);
        const out = self.out.items;
        switch (self.options.method) {
            .reverse => transform.reverse(out, sequence, self.options.keep_initiator),
            .@"reverse-switch" => transform.reverseSwitch(out, sequence, &self.cut, self.cleavage.side),
            .@"pseudo-reverse" => transform.pseudoReverse(out, sequence, try self.finder.boundaries(self.allocator, &self.boundaries, sequence), self.cleavage.side),
            .shuffle => transform.shuffle(out, sequence, self.options.keep_initiator, random.contentSeed(self.options.seed, &.{ record.identifier, sequence })),
        }
        return out[0..sequence.len];
    }
};

/// Generates shuffled-peptide entrapment proteins: each target is cut at the rule's sites, and each
/// piece is shuffled within the rule's letter classes (`transform.Classes`), so the entrapment
/// protein keeps the target's sites, piece lengths, and composition. A piece of at least
/// `checked_len` residues whose shuffle equals a target-side piece under I = L is shuffled again,
/// up to `attempts` times, and then left as the target's piece. Attempt `a` of piece `k` shuffles
/// the target's piece afresh from `random.pieceSeed(protein_seed, k, a)`.
///
/// Collisions are found in fixed memory, in three steps: `addTargetSide` takes every target-side
/// protein, `addTarget` every target that gets entrapment, in reading order, and `finish` joins
/// the attempts it could not settle with the target side's pieces, both sorted on the scratch
/// place. A piece of `checked_len` letters is checked against a bitmap of the target side's
/// pieces of that length. A longer piece's attempt is settled at once when it repeats the
/// target's piece, which collides, or an earlier attempt, which it agrees with, or when a Bloom
/// filter of the longer target-side pieces shows it absent; only the rest are joined. `addTarget`
/// spools each protein as far as it is settled; each writing pass, started by `begin`, reads the
/// proteins back with `make` and draws again only the pieces the join settled.
pub const Entrapper = struct {
    allocator: std.mem.Allocator,
    scratch: *spill.Scratch,
    finder: cleavage.SiteFinder,
    classes: transform.Classes,
    seed: u64,
    copies: u8,
    /// The pieces made, drawn again, and kept, complete after `finish`.
    counts: EntrapmentCounts = .{},
    /// Bit `n` is set when a target-side piece of `checked_len` letters folds to the letters
    /// numbered `n` (base 26).
    fives: []u64,
    /// A blocked Bloom filter of the other target-side pieces, folded: `BLOOM_PROBES` bits a hash
    /// sets in one 512-bit block per piece. Absent bits prove a piece absent; bytes decide the rest,
    /// so its size changes how many attempts are joined, never the result.
    bloom: []u64,
    /// The filter's blocks less one; their number is a power of two.
    bloom_mask: usize,
    /// The target side's pieces that `fives` does not settle, folded; sorted from the first
    /// `addTarget` on, so their last buffer leaves memory before the attempts fill theirs.
    pieces: spill.Sorter,
    sorted_pieces: ?spill.Sorted = null,
    /// Attempts the filters do not settle, each a distinct arrangement of its piece: keyed by the
    /// folded attempt, valued by the piece's position, the attempt, and the piece's start and length.
    candidates: spill.Sorter,
    /// For each piece with an attempt the filters do not settle: its position and an attempt that
    /// collides with nothing, or `KEPT`, valued by the piece's start and length. A piece's least
    /// such attempt is its final one.
    finals: spill.Sorter,
    /// Each protein of each copy, in reading order, with every piece the filters settled final and
    /// every other at its first attempt.
    proteins: ?spill.Spool = null,
    /// After `finish`: `finals` sorted.
    retried: ?spill.Sorted = null,
    /// A writing pass's readers of `proteins` and `retried`.
    reader: ?spill.SpoolReader = null,
    retried_reader: ?spill.Reader = null,
    read_buffer: []u8 = &.{},
    /// The writing pass's next piece in `retried`: its position and final attempt, then its start
    /// and length.
    next_retried: ?[POSITION_LEN + 1 + 8]u8 = null,
    stage: enum { target_side, targets, writing } = .target_side,
    sites: std.ArrayList(usize) = .empty,
    positions: std.ArrayList(u32) = .empty,
    out: std.ArrayList(u8) = .empty,
    folded: std.ArrayList(u8) = .empty,
    /// One piece's attempts after the first.
    attempt: std.ArrayList(u8) = .empty,
    /// One piece's folded target, then its distinct joined attempts, each the piece's length.
    drawn: std.ArrayList(u8) = .empty,
    /// One protein's pieces whose filter blocks are being fetched.
    pending: std.ArrayList(Pending) = .empty,

    pub const checked_len = 5;
    pub const attempts = 20;

    /// A piece's position: its input, record, and copy, and its index among the protein's pieces,
    /// big-endian, so byte order is reading order.
    const POSITION_LEN = 11;
    /// The final attempt of a piece every attempt of which collides.
    const KEPT: u8 = 0xff;
    const FIVES = 26 * 26 * 26 * 26 * 26;
    /// The filter's bits: at most 16 MiB, at least 64 KiB, two per byte of the target side.
    pub const BLOOM_MAX_BITS = 1 << 27;
    const BLOOM_MIN_BITS = 1 << 19;
    const BLOCK_WORDS = 8;
    const BLOOM_PROBES = 6;
    const SPOOL_BUFFER_BYTES = 128 << 10;

    /// A piece whose filter bit is being fetched: its index and place, and its hash, or the number
    /// of its letters when `five`.
    const Pending = struct { k: u32, start: u32, end: u32, hash: u64, five: bool };

    /// The filter's bits for a target side of `bytes` bytes, a power of two: two bits per byte, a
    /// dozen or more per piece it may hold, within the bounds.
    pub fn bloomBits(bytes: u64) usize {
        const wanted = std.math.ceilPowerOfTwo(u64, @max(bytes, 1) *| 2) catch BLOOM_MAX_BITS;
        return @intCast(std.math.clamp(wanted, BLOOM_MIN_BITS, BLOOM_MAX_BITS));
    }

    /// `bloom_bits`, a power of two of at least 512, sizes the filter (`bloomBits`).
    pub fn init(allocator: std.mem.Allocator, rule: rules.Rule, seed: u64, copies: u8, scratch: *spill.Scratch, bloom_bits: usize) error{OutOfMemory}!Entrapper {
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
            .pieces = .init(allocator, scratch),
            .candidates = .init(allocator, scratch),
            .finals = .init(allocator, scratch),
        };
    }

    pub fn deinit(self: *Entrapper) void {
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
        self.sites.deinit(self.allocator);
        self.positions.deinit(self.allocator);
        self.out.deinit(self.allocator);
        self.folded.deinit(self.allocator);
        self.attempt.deinit(self.allocator);
        self.drawn.deinit(self.allocator);
        self.pending.deinit(self.allocator);
    }

    /// Adds a target-side protein's pieces, which entrapment pieces must not equal. Every
    /// target-side protein, each target that gets entrapment among them, comes before the first
    /// `addTarget`.
    pub fn addTargetSide(self: *Entrapper, sequence: []const u8) !void {
        if (self.stage != .target_side) return error.TargetSideAfterEntrapment;
        const sites = try self.findSites(sequence);
        const folded = foldAll(try self.prepare(sequence.len), sequence);
        // Each piece's bit is fetched first and set after, so the fetches overlap.
        self.pending.clearRetainingCapacity();
        var start: usize = 0;
        for (sites, 0..) |end, k| {
            defer start = end;
            if (end - start < checked_len) continue;
            const piece = folded[start..end];
            const five = if (piece.len == checked_len) fiveNumber(piece) else null;
            const hash = if (five) |number| number else std.hash.Wyhash.hash(0, piece);
            if (five) |number| @prefetch(&self.fives[number / 64], .{ .rw = .write }) else @prefetch(&self.bloom[self.blockOf(hash)], .{ .rw = .write });
            try self.pending.append(self.allocator, .{ .k = @intCast(k), .start = @intCast(start), .end = @intCast(end), .hash = hash, .five = five != null });
            if (five == null) try self.pieces.add(&.{piece}, &.{});
        }
        for (self.pending.items) |piece| {
            if (piece.five) setBit(self.fives, @intCast(piece.hash)) else self.bloomAdd(piece.hash);
        }
    }

    /// Adds a target that gets entrapment and spools its copies: every attempt of each piece up to
    /// the first that the filters show collides with nothing. Targets come in reading order, after
    /// every target-side protein.
    pub fn addTarget(self: *Entrapper, record: fasta.Record) !void {
        switch (self.stage) {
            .target_side => try self.startTargets(),
            .targets => {},
            .writing => return error.TargetAfterFinish,
        }
        const sequence = record.sequence;
        const sites = try self.findSites(sequence);
        const folded_buffer = try self.prepare(sequence.len);
        const out = self.out.items[0..sequence.len];
        for (1..@as(usize, self.copies) + 1) |copy| {
            const protein_seed = self.proteinSeed(record, @intCast(copy));
            @memcpy(out, sequence);
            var start: usize = 0;
            for (sites, 0..) |end, k| {
                defer start = end;
                self.counts.pieces += 1;
                self.draw(out[start..end], protein_seed, k, 1);
            }
            // Each first attempt's filter bit is fetched first and tested after, so the fetches
            // overlap.
            const folded = foldAll(folded_buffer, out);
            self.pending.clearRetainingCapacity();
            start = 0;
            for (sites, 0..) |end, k| {
                defer start = end;
                if (end - start < checked_len) continue;
                const piece = folded[start..end];
                const five = if (piece.len == checked_len and fiveNumber(sequence[start..end]) != null) fiveNumber(piece) else null;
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

    /// Draws a piece of `checked_len` letters whose first attempt collides until an attempt is
    /// absent from `fives`, or keeps the target's piece.
    fn settleFive(self: *Entrapper, piece: []u8, target: []const u8, protein_seed: u64, k: usize) void {
        self.counts.pieces_reshuffled += 1;
        for (2..attempts + 1) |attempt| {
            self.redraw(piece, target, protein_seed, k, @intCast(attempt));
            var folded: [checked_len]u8 = undefined;
            if (!hasBit(self.fives, fiveNumber(fold(&folded, piece)).?)) return;
        }
        @memcpy(piece, target);
        self.counts.pieces_kept += 1;
    }

    /// Draws one longer piece's attempts in turn, from the first, which the filters could not
    /// settle and `first` holds folded, until they show one collides with nothing, keeping for the
    /// join each attempt they cannot settle.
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
        attempt: for (1..attempts + 1) |attempt| {
            const folded = if (attempt == 1) first else blk: {
                self.redraw(piece, target, protein_seed, found.k, @intCast(attempt));
                break :blk fold(self.attempt.items[len..][0..len], piece);
            };
            // The target's own piece collides; a repeat agrees with the arrangement it repeats.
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

    /// Joins the attempts the filters could not settle with the target side's pieces, both sorted:
    /// each that collides with nothing joins its piece's final attempts. Then counts the pieces
    /// drawn again and kept.
    pub fn finish(self: *Entrapper) !void {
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

    /// Starts a writing pass: `make` then takes the targets in reading order again.
    pub fn begin(self: *Entrapper) !void {
        try self.finish();
        try self.openPass();
    }

    /// Opens the spooled proteins and the retried pieces from their first records.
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

    /// The entrapment protein of copy `copy` (1 based) of `record`, valid until the next call.
    /// Targets come in the order `addTarget` took them, in a pass `begin` started.
    pub fn make(self: *Entrapper, record: fasta.Record, copy: u8) ![]const u8 {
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

    /// Moves `next_retried` to the next piece after `used`, passing over its later attempts.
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

    /// The seed copy `copy` of `record` draws its pieces from.
    pub fn proteinSeed(self: *const Entrapper, record: fasta.Record, copy: u8) u64 {
        const copy_part = [_]u8{copy};
        return random.contentSeed(self.seed, &.{ "entrapment", &copy_part, record.identifier, record.sequence });
    }

    /// Writes attempt `attempt` of piece `k` to `piece`: the target's piece `target`, shuffled
    /// within the rule's classes.
    fn redraw(self: *Entrapper, piece: []u8, target: []const u8, protein_seed: u64, k: usize, attempt: u8) void {
        @memcpy(piece, target);
        self.draw(piece, protein_seed, k, attempt);
    }

    /// Shuffles `piece`, which holds the target's piece `k`, into attempt `attempt`.
    fn draw(self: *Entrapper, piece: []u8, protein_seed: u64, k: usize, attempt: u8) void {
        transform.shuffleWithinClasses(piece, &self.classes, random.pieceSeed(protein_seed, k, attempt), self.positions.items);
    }

    /// Sizes the buffers for a protein of `len` residues, and returns its folding buffer.
    fn prepare(self: *Entrapper, len: usize) ![]u8 {
        try self.out.resize(self.allocator, len);
        try self.positions.resize(self.allocator, len);
        try self.folded.resize(self.allocator, len);
        return self.folded.items;
    }

    /// The ends of `sequence`'s pieces: its sites, then its length (none for an empty protein).
    fn findSites(self: *Entrapper, sequence: []const u8) ![]const usize {
        const boundaries = try self.finder.boundaries(self.allocator, &self.sites, sequence);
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

    /// `sequence` with I written as L, into `out`, which holds at least its length; eight letters
    /// at a time.
    fn foldAll(out: []u8, sequence: []const u8) []u8 {
        var at: usize = 0;
        while (at + 8 <= sequence.len) : (at += 8) {
            std.mem.writeInt(u64, out[at..][0..8], residue.foldWord(std.mem.readInt(u64, sequence[at..][0..8], .little)), .little);
        }
        for (out[at..sequence.len], sequence[at..]) |*into, letter| into.* = residue.foldLetter(letter);
        return out[0..sequence.len];
    }

    /// `piece` with I written as L, into `out`, which has its length.
    fn fold(out: []u8, piece: []const u8) []u8 {
        for (out, piece) |*into, letter| into.* = residue.foldLetter(letter);
        return out;
    }

    /// The number (base 26) of the first `checked_len` bytes, when they are all letters.
    fn fiveNumber(piece: []const u8) ?u32 {
        var number: u32 = 0;
        for (piece[0..checked_len]) |byte| {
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

    /// The first word of the block a piece's hash chooses.
    fn blockOf(self: *const Entrapper, hash: u64) usize {
        return (@as(usize, @intCast(hash >> 40)) & self.bloom_mask) * BLOCK_WORDS;
    }

    /// Sets the piece's bits in its block: `BLOOM_PROBES` 9-bit fields of a second hash.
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

/// The bytes of the target-side inputs, which entrapment generation reads by path; an input it
/// cannot measure counts as the most.
fn targetSideBytes(io: std.Io, list: *const inputs.Inputs) u64 {
    var total: u64 = 0;
    for (list.items()) |input| {
        if (input.role == .decoy) continue;
        const file = std.Io.Dir.cwd().openFile(io, input.path, .{}) catch return std.math.maxInt(u64);
        defer file.close(io);
        const stat = file.stat(io) catch return std.math.maxInt(u64);
        total +|= stat.size;
    }
    return total;
}

/// The longest tag.
pub const MAX_TAG_LEN = 64;

/// A tag must be nonempty, at most `MAX_TAG_LEN` bytes, and fit in an identifier: no space, tab,
/// or control byte.
pub fn checkTag(tag: []const u8) error{InvalidTag}!void {
    if (tag.len == 0 or tag.len > MAX_TAG_LEN) return error.InvalidTag;
    for (tag) |byte| {
        if (byte <= 0x20 or byte == 0x7f) return error.InvalidTag;
    }
}

/// Where a pass writes: the records, their counts, and, with an overlap request, the analysis.
pub const Output = struct {
    writer: *std.Io.Writer,
    counts: *Counts,
    analysis: ?*overlap.Analysis = null,

    fn analyze(self: Output, role: inputs.Role, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
        if (self.analysis) |analysis| try analysis.add(role, prefix, identifier, sequence);
    }
};

/// Reads every record of a target, contaminant, or entrapment input and writes what `pass` asks
/// for. Counts and the analysis are kept by the passes that write decoys, which read every
/// record. `failed_record` receives the zero-based number of a record that stops the job.
pub fn writeReader(
    decoyer: *Decoyer,
    entrapper: ?*Entrapper,
    reader: *fasta.Reader,
    role: inputs.Role,
    pass: Pass,
    output: Output,
    failed_record: ?*u32,
) !void {
    std.debug.assert(role != .decoy);
    const options = decoyer.options;
    const writer = output.writer;
    const counts = output.counts;
    const counting = pass != .targets;
    const decoyed = role != .contaminant or options.contaminant_decoys;
    while (try reader.next()) |record| {
        if (counting) try counts.add(role, .read, record.sequence.len);
        if (inputs.movedByTag(options.tag, record.identifier)) {
            if (options.tagged == .fail) {
                if (failed_record) |slot| slot.* = record.number;
                return error.TaggedInput;
            }
            // Its tag makes it a decoy to an engine.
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

/// Writes every record of a decoy input as a decoy: unchanged when its identifier starts with
/// `tag`, else with `tag` in front.
pub fn writeDecoyInput(reader: *fasta.Reader, tag: []const u8, output: Output) !void {
    while (try reader.next()) |record| {
        try output.counts.add(.decoy, .read, record.sequence.len);
        const prefix = if (std.mem.startsWith(u8, record.identifier, tag)) "" else tag;
        try fasta.writeRecord(output.writer, &.{ prefix, record.identifier }, record.description, record.sequence);
        try output.analyze(.decoy, prefix, record.identifier, record.sequence);
    }
}

/// One decoy job: how to make decoys, the order to write in, and the inputs.
pub const Job = struct {
    options: Options,
    order: Order = .interleaved,
    /// Standard input (`-`) appears at most once, and only in a job that reads it once: not with
    /// `targets-first` or entrapment generation.
    inputs: *const inputs.Inputs,
    /// Takes every written record, for the overlap section, when set; it needs the `duplicates`
    /// section.
    analysis: ?*overlap.Analysis = null,
    /// Where entrapment generation sorts its pieces.
    scratch: *spill.Scratch,
};

/// What `run` returns.
pub const Result = struct {
    counts: Counts = .{},
    /// The peptide and duplicates sections, when the job has an analysis.
    peptides: ?overlap.Peptides = null,
    duplicates: ?overlap.DuplicateCounts = null,
};

/// Writes the target-decoy database of `job` to `writer`. Each input is read once per pass: once
/// for `interleaved` and `decoys-only`, twice for `targets-first`, and, for entrapment generation,
/// first once more for the target side's pieces and the targets once more for their first
/// attempts. When the job stops in an input, `failure` says
/// which and where.
pub fn run(allocator: std.mem.Allocator, io: std.Io, job: Job, writer: *std.Io.Writer, failure: *inputs.Failure) !Result {
    if (job.options.entrapment_copies > MAX_ENTRAPMENT_COPIES) return error.InvalidEntrapmentCopies;
    // Standard input can be read once, and only by a single pass.
    const stdin_inputs = job.inputs.standardInputs();
    if (stdin_inputs > 0 and job.order == .@"targets-first") return error.TargetsFirstFromStdin;
    if (stdin_inputs > 0 and job.options.entrapment_copies > 0) return error.EntrapmentFromStdin;
    if (stdin_inputs > 1) return error.RepeatedStandardInput;
    if (job.analysis) |analysis| {
        if (analysis.duplicates == null) return error.AnalysisWithoutDuplicates;
    }
    var decoyer = try Decoyer.init(allocator, job.options);
    defer decoyer.deinit();

    var entrapper: ?Entrapper = null;
    defer if (entrapper) |*generator| generator.deinit();
    if (job.options.entrapment_copies > 0) {
        try checkTag(job.options.entrapment_tag);
        const profile = job.options.profile orelse return error.MissingDecoyRule;
        entrapper = try Entrapper.init(allocator, profile.rule, job.options.seed, job.options.entrapment_copies, job.scratch, Entrapper.bloomBits(targetSideBytes(io, job.inputs)));
        const generator = &entrapper.?;
        // A first pass takes every target-side piece, which entrapment pieces must not equal; a
        // second, the first attempts of the pieces of the targets that get entrapment.
        for ([_]bool{ true, false }) |target_side| {
            for (job.inputs.items(), 0..) |input, index| {
                if (input.role == .decoy or (!target_side and input.role != .target)) continue;
                var opened = try inputs.open(allocator, io, job.inputs, index, .strict, failure);
                defer opened.deinit();
                while (opened.reader.next() catch |err| {
                    if (opened.failure(index)) |found| failure.* = found;
                    return err;
                }) |record| {
                    if (target_side) {
                        try generator.addTargetSide(record.sequence);
                    } else if (!inputs.movedByTag(job.options.tag, record.identifier)) {
                        try generator.addTarget(record);
                    }
                }
            }
        }
        try generator.finish();
    }

    var result: Result = .{};
    const output = Output{ .writer = writer, .counts = &result.counts, .analysis = job.analysis };
    const passes: []const Pass = switch (job.order) {
        .interleaved => &.{.interleaved},
        .@"targets-first" => &.{ .targets, .decoys },
        .@"decoys-only" => &.{.decoys},
    };
    for (passes) |pass| {
        if (entrapper) |*generator| try generator.begin();
        for (job.inputs.items(), 0..) |input, index| {
            if (input.role == .decoy) continue;
            var opened = try inputs.open(allocator, io, job.inputs, index, .strict, failure);
            defer opened.deinit();
            var failed_record: u32 = 0;
            writeReader(&decoyer, if (entrapper) |*generator| generator else null, &opened.reader, input.role, pass, output, &failed_record) catch |err| {
                if (err == error.TaggedInput) failure.* = .{ .input = index, .record = failed_record };
                if (opened.failure(index)) |found| failure.* = found;
                return err;
            };
        }
    }
    for (job.inputs.items(), 0..) |input, index| {
        if (input.role != .decoy) continue;
        var opened = try inputs.open(allocator, io, job.inputs, index, .strict, failure);
        defer opened.deinit();
        writeDecoyInput(&opened.reader, job.options.tag, output) catch |err| {
            if (opened.failure(index)) |found| failure.* = found;
            return err;
        };
    }
    if (entrapper) |*generator| result.counts.entrapment = generator.counts;
    if (job.analysis) |analysis| {
        result.peptides = try analysis.finish();
        result.duplicates = try analysis.duplicateCounts();
    }
    return result;
}

/// The `zpx.decoy-report.v4` document: the set definition of the overlap, null without one, the
/// request, the counts of the passes that read every record, and the job's peptide and
/// duplicates sections. It holds nothing about time or host, so
/// equal runs give equal reports. The rule is named when the method or entrapment generation uses
/// it.
pub fn writeReport(writer: *std.Io.Writer, job_inputs: []const inputs.Input, options: Options, order: Order, overlap_definition: ?[]const u8, set: ?*const Definition, result: Result) (std.Io.Writer.Error || error{MissingDecoyRule})!void {
    const counts = result.counts;
    const uses_rule = options.method.usesRule() or options.entrapment_copies > 0;
    const rule = if (uses_rule) (options.profile orelse return error.MissingDecoyRule).canonical_id else null;
    const ReportInput = struct { path: []const u8, role: []const u8 };
    var listed: [inputs.MAX_INPUTS]ReportInput = undefined;
    for (job_inputs, 0..) |input, index| listed[index] = .{ .path = input.path, .role = @tagName(input.role) };
    try std.json.Stringify.value(.{
        .schema = "zpx.decoy-report.v4",
        .definition = set,
        .settings = .{
            .inputs = listed[0..job_inputs.len],
            .method = @tagName(options.method),
            .rule = rule,
            .seed = if (options.method.usesSeed() or options.entrapment_copies > 0) options.seed else null,
            .keep_initiator = options.method.usesInitiator() and options.keep_initiator,
            .tag = options.tag,
            .tagged = @tagName(options.tagged),
            .order = @tagName(order),
            .contaminant_decoys = options.contaminant_decoys,
            .entrapment_copies = options.entrapment_copies,
            .entrapment_tag = if (options.entrapment_copies > 0) options.entrapment_tag else null,
            .overlap = overlap_definition,
        },
        .roles = .{
            .target = counts.read.get(.target),
            .contaminant = counts.read.get(.contaminant),
            .entrapment = counts.read.get(.entrapment),
            .generated_entrapment = counts.generated_entrapment,
            .decoy = counts.read.get(.decoy),
        },
        .tagged_records = counts.tagged,
        .entrapment = if (options.entrapment_copies > 0) counts.entrapment else null,
        .peptides = result.peptides,
        .duplicates = result.duplicates,
    }, .{ .whitespace = .indent_2 }, writer);
    try writer.writeByte('\n');
}

/// Writes the entrapment copies of one target record and their decoys, after the target.
fn writeEntrapment(decoyer: *Decoyer, entrapper: *Entrapper, record: fasta.Record, pass: Pass, output: Output) !void {
    const options = decoyer.options;
    const counts = output.counts;
    const counting = pass != .targets;
    for (1..@as(usize, options.entrapment_copies) + 1) |copy| {
        // The copy's name (entrapment tag, copy number, `_`), then its decoy's (tag, copy's name).
        var name_buffer: [3 * MAX_TAG_LEN + 8]u8 = undefined;
        const name = std.fmt.bufPrint(&name_buffer, "{s}{d}_", .{ options.entrapment_tag, copy }) catch unreachable;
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
