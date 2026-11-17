//! The search space of one set definition: every distinct target peptidoform with its exact mass,
//! the proteins it occurs in, its decoy, and whether that decoy collides with a target.
//!
//! The inputs are read once: spooled to scratch with their identifiers, or with the scratch place
//! in memory, into a protein store. A planning pass counts every span of the set exactly, binned
//! by peptide mass, without building anything. The build then runs in mass slices of a fixed
//! size, so its memory does not grow with the space. A bin too crowded for one slice is counted
//! again, finer, and split.
//!
//! With spooled proteins, one pass over them serves several slices: it collects the first slice in
//! memory and writes each span occurrence of the others to its slice's spool, and each slice is
//! then read back alone. An occurrence carries its residues into the slice's arena, so a slice
//! never reads the proteins, and memory holds one slice and the spools' write buffers. With the
//! proteins in memory, each slice reads them again and points into them.
//!
//! A slice holds span occurrences, not peptidoforms. Equal peptides are merged first, and each
//! distinct peptide's modified forms are expanded once, as its entries are handed out. Equal
//! peptidoforms share their residues, a decoy is a permutation of its target's residues, and a
//! colliding target holds the decoy's residues up to I and L, which weigh the same: all share their
//! peptide mass, so deduplication, pairing, and collisions stay inside one slice. Entries come out
//! ordered by peptide mass, then by the canonical key (role, residues, placement).
//!
//! One peptide mass, a group, is built in memory up to `GROUP_FORMS` forms. A group with more is
//! built again on scratch, one distinct peptide at a time: its forms, its decoys' forms, and their
//! pairs go to spools in output order, sorted there when a peptide's forms pass the buffer, and
//! come back in batches, so memory does not grow with a peptide's forms either. One exact peptide
//! mass occurring more often than a slice holds is sorted on scratch in a pass of its own, and
//! its runs, decoys, and occurrences stream from there the same way.
//!
//! The peptide mass is the residues' masses, fixed modifications on residues anywhere included,
//! plus water; the entry's mass adds every other modification it carries.

const std = @import("std");

const cleavage = @import("cleavage");
const definition = @import("definition");
const digest = @import("digest");
const fasta = @import("fasta");
const identity = @import("identity");
const inputs = @import("inputs");
const mass = @import("mass");
const mods = @import("mods");
const output = @import("output");
const residue = @import("residue");
const rules = @import("rules");
const sort = @import("sort");
const spill = @import("spill");
const transform = @import("transform");

const Definition = definition.Definition;

/// Span occurrences one slice holds: 24 MiB at 16 bytes each. Fixed, so the build's memory does
/// not grow with the space.
pub const SLICE_CAPACITY: usize = 3 << 19;

/// Bytes one slice holds with spooled proteins: each span occurrence's 16-byte item and, in the
/// slice's arena, its header and residues. One exact peptide mass past it takes a slice of its
/// own, up to `SLICE_CAPACITY` occurrences.
pub const SLICE_BYTES: u64 = 16 << 20;

/// The slices one pass serves at most, each after the first with a spool and its write buffer of
/// `SLICE_SPOOL_BUFFER`. A pass also ends before its spools would hold more than `PASS_SLICES - 1`
/// slices' bytes, a crowded mass's own slice counted at its size: at most 2 GiB of spools at once.
const PASS_SLICES = 128;
const SLICE_SPOOL_BUFFER = 64 << 10;

/// The write buffers of the protein and identifier spools, and each spool's read buffer.
const SPOOL_BUFFER = 128 << 10;

/// Target and decoy-input forms one group of equal peptide masses holds in memory: 16 MiB with
/// their decoys' forms and sort pairs. A group with more is built again on scratch.
const GROUP_FORMS = 1 << 17;

/// The peptide-level decoys and the identity policy a space takes when its definition states none.
pub const DEFAULT_DECOYS: definition.Decoys = .{};
pub const DEFAULT_IDENTITY: identity.Policy = .il;

/// What `Space.plan` knows before anything is built: the exact counts of the set, and what the
/// build will cost.
pub const Plan = struct {
    records: u64 = 0,
    residues: u64 = 0,
    /// Spans of the set with at least one peptidoform in the mass bounds, one per record and span.
    occurrences: u64 = 0,
    /// Spans of the set left out because they hold B, J, X, or Z, which have no mass.
    skipped: u64 = 0,
    /// Under the `reject` ambiguity policy: records left out because they hold B, J, X, or Z.
    rejected: u64 = 0,
    /// Peptidoform occurrences in the mass bounds, before deduplication.
    peptidoforms: u64 = 0,
    /// Mass slices the build runs in, and the passes it makes over the proteins.
    slices: u32 = 0,
    passes: u32 = 0,
    /// Bytes the build writes to scratch: the spooled proteins and identifiers, and the slice
    /// spools of every pass that outgrow their write buffers.
    scratch_bytes: u64 = 0,
};

/// What a build counted, from `Iterator.finish`: every count of the set, with no planning pass
/// over the forms.
pub const Built = struct {
    /// As in `Plan`. The build counts occurrences and peptidoforms itself, from its groups.
    records: u64 = 0,
    residues: u64 = 0,
    occurrences: u64 = 0,
    skipped: u64 = 0,
    rejected: u64 = 0,
    peptidoforms: u64 = 0,
    /// Distinct target entries, decoy entries, and decoys flagged as collisions.
    targets: u64 = 0,
    decoys: u64 = 0,
    collisions: u64 = 0,
    /// Bytes written to scratch beyond the plan's, for the groups and peptide masses built there.
    scratch_bytes: u64 = 0,
};

/// The modifications of one peptidoform that its residues do not imply: the variable ones, and the
/// fixed ones that depend on the peptide's ends. At most one per slot, in slot order. Slot 0 is the
/// N-terminal group, slot `i + 1` residue `i`, slot `len + 1` the C-terminal group. Fixed
/// modifications on residues anywhere follow from the residues and are not listed.
pub const Placement = struct {
    slots: [capacity]u16 = @splat(0),
    ids: [capacity]u8 = @splat(0),
    len: u8 = 0,

    pub const capacity = mods.MAX_VARIABLE_LIMIT + 4;
    /// Ids from `fixed_base` up name fixed modifications (`id - fixed_base`); lower ids name
    /// variable ones.
    pub const fixed_base: u8 = mods.MAX_DECLARATIONS;

    fn push(self: *Placement, slot: u32, id: u8) void {
        self.slots[self.len] = @intCast(slot);
        self.ids[self.len] = id;
        self.len += 1;
    }

    /// Position by position, then by id; a placement before any that extends it.
    fn order(a: *const Placement, b: *const Placement) std.math.Order {
        for (a.slots[0..@min(a.len, b.len)], b.slots[0..@min(a.len, b.len)], a.ids[0..@min(a.len, b.len)], b.ids[0..@min(a.len, b.len)]) |sa, sb, ia, ib| {
            if (sa != sb) return std.math.order(sa, sb);
            if (ia != ib) return std.math.order(ia, ib);
        }
        return std.math.order(a.len, b.len);
    }
};

/// One input record as stored.
pub const RecordView = struct {
    /// The input's index, in the order the inputs were added.
    input: u16,
    /// The record's zero-based number within its input.
    ordinal: usize,
    identifier: []const u8,
    role: inputs.Role,
};

/// Where an entry occurs: a record of the store and the span, zero-based and half-open.
pub const Occurrence = struct {
    record: usize,
    start: usize,
    end: usize,
};

/// An entry's occurrences, in store order: by input, then record, then start. The first is the
/// representative.
pub const Occurrences = struct {
    /// The occurrences of the entry's peptide; those whose `ends` the entry's form needs are its own.
    items: []const Item,
    mask: u8,
    count: usize,
    slice: *const Iterator,
    /// The slice the items belong to, as the iterator counts them.
    generation: usize,
    /// For a peptide mass sorted on scratch, where the peptide's occurrences are read instead of
    /// `items`.
    disk: ?*const DiskRun = null,

    pub fn len(self: Occurrences) usize {
        return self.count;
    }

    /// The occurrences one at a time. For a peptide mass sorted on scratch they are read from
    /// there, through one reader the space's iterator holds, so `next` can fail.
    pub fn iterator(self: Occurrences) OccurrenceIterator {
        return .{ .occurrences = self };
    }

    /// How many records hold the entry, the roles of their inputs, and the representative
    /// occurrence with its record, in one walk.
    pub fn spread(self: Occurrences) Spread {
        if (self.disk) |disk| return disk.spreads[self.mask];
        const space = self.slice.space;
        var result: Spread = .{ .records = 0, .sources = .{}, .first = undefined, .holder = undefined };
        // Occurrences come in reading order: a record's are adjacent.
        if (space.layout == .arena) {
            const arena = self.slice.arena.items;
            var last: u32 = 0;
            for (self.items) |*item| {
                if (!self.holds(item)) continue;
                const index = headerRecord(arena, item.offset);
                if (result.records != 0 and index == last) continue;
                const holder = self.slice.holder(headerName(arena, item.offset));
                if (result.records == 0) {
                    const start = headerStart(arena, item.offset);
                    result.first = .{ .record = index, .start = start, .end = start + item.len };
                    result.holder = holder;
                }
                last = index;
                result.records += 1;
                result.sources.insert(holder.role);
            }
            return result;
        }
        const records = space.records.items;
        var end: u32 = 0;
        for (self.items) |*item| {
            if (!self.holds(item) or (result.records != 0 and item.offset < end)) continue;
            const index = space.recordAt(item.offset);
            const stored = records[index];
            if (result.records == 0) {
                const start = item.offset - stored.offset;
                result.first = .{ .record = index, .start = start, .end = start + item.len };
                result.holder = space.storedRecord(index);
            }
            end = space.recordEnd(index);
            result.records += 1;
            result.sources.insert(stored.role);
        }
        return result;
    }

    /// Whether two entries have the same occurrences, as a decoy and its target do: the same
    /// span occurrences of one slice, held by the same forms.
    pub fn same(self: Occurrences, other: Occurrences) bool {
        if (self.disk != null or other.disk != null) {
            const a = self.disk orelse return false;
            const b = other.disk orelse return false;
            return self.mask == other.mask and self.generation == other.generation and a.offset == b.offset;
        }
        return self.mask == other.mask and self.generation == other.generation and
            self.items.len == other.items.len and self.items.ptr == other.items.ptr;
    }

    fn holds(self: Occurrences, item: *const Item) bool {
        return (self.mask >> @intCast(item.ends)) & 1 != 0;
    }
};

/// Each occurrence of one entry in store order, as its record and span.
pub const OccurrenceIterator = struct {
    occurrences: Occurrences,
    index: usize = 0,
    /// The record of the last occurrence, and where it ends in the store.
    record: usize = 0,
    end: u32 = 0,

    /// The next occurrence, or null after the last. Fails only reading a peptide mass sorted on
    /// scratch.
    pub fn next(self: *OccurrenceIterator) !?Occurrence {
        const occurrences = self.occurrences;
        if (occurrences.disk) |disk| {
            while (self.index < disk.count) {
                const found = try disk.reader.read(disk.offset + self.index * OCCURRENCE_RECORD);
                self.index += 1;
                if ((occurrences.mask >> @intCast(found.ends)) & 1 == 0) continue;
                return .{ .record = found.record, .start = found.start, .end = found.start + found.len };
            }
            return null;
        }
        const space = occurrences.slice.space;
        while (self.index < occurrences.items.len) {
            const item = &occurrences.items[self.index];
            self.index += 1;
            if (!occurrences.holds(item)) continue;
            if (space.layout == .arena) {
                const arena = occurrences.slice.arena.items;
                const start = headerStart(arena, item.offset);
                return .{ .record = headerRecord(arena, item.offset), .start = start, .end = start + item.len };
            }
            if (item.offset >= self.end) {
                self.record = space.recordAt(item.offset);
                self.end = space.recordEnd(self.record);
            }
            const start = item.offset - space.records.items[self.record].offset;
            return .{ .record = self.record, .start = start, .end = start + item.len };
        }
        return null;
    }
};

/// The records an entry occurs in, the roles of their inputs, and its representative occurrence
/// and record. The holder's identifier borrows the iterator until the next slice.
pub const Spread = struct {
    records: usize,
    sources: std.EnumSet(inputs.Role),
    first: Occurrence,
    holder: RecordView,
};

/// One entry of the space. `residues` borrows the iterator's state until its next `next` call.
pub const Entry = struct {
    /// Zero-based position in the space's order.
    id: u64,
    role: inputs.Side,
    residues: []const u8,
    placement: Placement,
    mass: u64,
    /// A generated decoy's target, or a target's decoy; null without generated decoys.
    pair: ?u64,
    /// A decoy whose residues equal some target's under the identity policy; false for targets.
    collision: bool,
    /// A generated decoy carries its target's occurrences.
    occurrences: Occurrences,
};

/// Store offsets per block of the record index: 1,024, about four bytes per kilobase.
const RECORD_BLOCK_SHIFT = 10;

/// Where a slice's span occurrences find their residues: in the protein store, which holds every
/// input in memory, or in the slice's arena, which holds each occurrence's header and residues.
const Layout = enum { store, arena };

/// The build's sizes, the constants above unless tests lower them to exercise slicing and passes,
/// and its layout, by default the store with the scratch place in memory and slice arenas on disk.
const Tuning = struct {
    capacity: usize = SLICE_CAPACITY,
    slice_bytes: u64 = SLICE_BYTES,
    pass_slices: usize = PASS_SLICES,
    spool_buffer: usize = SLICE_SPOOL_BUFFER,
    divide_bins: usize = DIVIDE_BINS,
    group_forms: usize = GROUP_FORMS,
    sort_bytes: usize = spill.BUFFER_BYTES,
    layout: ?Layout = null,
};

/// A span occurrence in a slice's arena and in a slice's log: these bytes, then its residues.
/// Little-endian: the peptide mass (8 bytes), the record (4), the start (4), the length (2), the
/// ends as `Item.ends` (1), and the input role (1). Once the slice's items are laid out, the last
/// four bytes hold the record's place among the slice's identifiers instead.
const HEADER_BYTES = 20;

fn writeHeader(out: *[HEADER_BYTES]u8, peptide_mass: u64, record_index: u32, start: u32, len: u16, ends: u8, role: inputs.Role) void {
    std.mem.writeInt(u64, out[0..8], peptide_mass, .little);
    std.mem.writeInt(u32, out[8..12], record_index, .little);
    std.mem.writeInt(u32, out[12..16], start, .little);
    std.mem.writeInt(u16, out[16..18], len, .little);
    out[18] = ends;
    out[19] = @intFromEnum(role);
}

/// The fields of the header before the residues at `offset` in `arena`.
fn headerMass(arena: []const u8, offset: usize) u64 {
    return std.mem.readInt(u64, arena[offset - 20 ..][0..8], .little);
}

fn headerRecord(arena: []const u8, offset: usize) u32 {
    return std.mem.readInt(u32, arena[offset - 12 ..][0..4], .little);
}

fn headerStart(arena: []const u8, offset: usize) u32 {
    return std.mem.readInt(u32, arena[offset - 8 ..][0..4], .little);
}

fn headerLen(arena: []const u8, offset: usize) u16 {
    return std.mem.readInt(u16, arena[offset - 4 ..][0..2], .little);
}

fn headerEnds(arena: []const u8, offset: usize) u8 {
    return arena[offset - 2];
}

fn headerRole(arena: []const u8, offset: usize) inputs.Role {
    return @enumFromInt(arena[offset - 1]);
}

/// The record's place among the slice's identifiers, written over the length, ends, and role.
fn headerName(arena: []const u8, offset: usize) u32 {
    return std.mem.readInt(u32, arena[offset - 4 ..][0..4], .little);
}

/// The record and start of the occurrence at `offset`, as one number in their order.
fn headerPlace(arena: []const u8, offset: usize) u64 {
    return @as(u64, headerRecord(arena, offset)) << 32 | headerStart(arena, offset);
}

/// A record of the identifier spool as a `RecordView`: its key the identifier, its value the
/// input, ordinal, and role.
fn identifierView(value: []const u8, identifier: []const u8) RecordView {
    return .{
        .input = std.mem.readInt(u16, value[0..2], .little),
        .ordinal = std.mem.readInt(u32, value[2..6], .little),
        .identifier = identifier,
        .role = @enumFromInt(value[6]),
    };
}

/// One record a slice's occurrences hold: its input, ordinal, role, and identifier in
/// `Iterator.identifiers`.
const Holder = struct {
    input: u16,
    role: inputs.Role,
    ordinal: u32,
    start: u32,
    len: u32,
};

/// Marks a bin of `Iterator.slice_of` divided among slices: the value names the first.
const DIVIDED: u32 = 1 << 31;

/// Bytes a slice's span occurrences take in memory: an item each and, with spooled proteins,
/// their headers and residues in the arena.
fn sliceBytes(layout: Layout, spans: u64, residues: u64) u64 {
    return switch (layout) {
        .store => spans * @sizeOf(Item),
        .arena => spans * (@sizeOf(Item) + HEADER_BYTES) + residues,
    };
}

/// The bytes `spool` wrote to scratch: all of them once it outgrew its write buffer.
fn spoolWritten(spool: spill.Spool) u64 {
    return if (spool.run != null) spool.len else 0;
}

/// Bytes a slice's arena and log take: each occurrence's header and residues.
fn arenaBytes(spans: u64, residues: u64) u64 {
    return spans * HEADER_BYTES + residues;
}

/// The longest peptide in a space: slots, one past each residue, are 16-bit.
const MAX_PEPTIDE_LEN = std.math.maxInt(u16) - 1;

/// One span occurrence of the set, before deduplication.
const Item = struct {
    /// The sort key, compared as one number: the peptide mass less its bucket's lowest (bits 32
    /// to 63; a slice's buckets are at most `MAX_BUCKET_WIDTH` wide), the role (bit 31, targets
    /// first), and the first four residues, I read as L, seven bits each, zero past the end (bits
    /// 3 to 30).
    key: u64,
    /// Where the span's residues start: in the protein store, where the record follows from it,
    /// or in the slice's arena, after the occurrence's header.
    offset: u32,
    len: u16,
    /// Bit 0 when the span starts its protein (after an initiator methionine too), bit 1 when it
    /// ends it; only for the ends some modification depends on, so equal peptides elsewhere merge.
    ends: u8,

    comptime {
        // `SLICE_CAPACITY` counts on this width.
        std.debug.assert(@sizeOf(Item) == 16);
    }

    fn massLow(self: Item) u32 {
        return @intCast(self.key >> 32);
    }

    fn role(self: Item) inputs.Side {
        return @enumFromInt((self.key >> 31) & 1);
    }

    /// The key without the mass: equal for occurrences of one peptide.
    fn peptideKey(self: Item) u32 {
        return @truncate(self.key);
    }
};

fn itemKey(mass_low: u32, role: inputs.Side, residues: []const u8) u64 {
    const prefix = prefixOf(residues);
    const packed_prefix = (prefix >> 24 & 0x7f) << 21 | (prefix >> 16 & 0x7f) << 14 | (prefix >> 8 & 0x7f) << 7 | (prefix & 0x7f);
    return @as(u64, mass_low) << 32 | @as(u64, @intFromEnum(role)) << 31 | @as(u64, packed_prefix) << 3;
}

/// One input record in the store: where its residues and identifier start; each ends where the
/// next record's begin.
const Record = struct {
    offset: u32,
    name_offset: u32,
    ordinal: u32,
    input: u16,
    role: inputs.Role,

    comptime {
        std.debug.assert(@sizeOf(Record) == 16);
    }
};

// --- Mass bins ---

/// Peptide masses are binned for planning: about 1.07 Da wide (2^30 nDa) below 2^46 nDa (about
/// 70 kDa), then one bin per doubling.
const BIN_SHIFT = 30;
const LINEAR_BINS = 1 << 16;
const BIN_COUNT = LINEAR_BINS + 64 - 46;
/// A crowded bin is counted again in up to this many parts, about 0.26 mDa each for a whole bin.
const PART_BITS = 12;
const PART_COUNT = 1 << PART_BITS;
/// A range wider than a linear bin is counted again in up to this many parts, a stretch of
/// buckets per pass over the proteins: few passes for the sparse masses past 2^46 nDa.
const WIDE_PART_BITS = 16;
/// Crowded bins counted again in one pass over the proteins: 16 MiB of part counts at most.
const DIVIDE_BINS = 256;
/// The widest bucket a slice sorts: an item holds its mass within the bucket in 32 bits.
const MAX_BUCKET_WIDTH: u64 = 1 << 32;

fn binOf(value: u64) usize {
    if (value < 1 << 46) return @intCast(value >> BIN_SHIFT);
    return LINEAR_BINS + (63 - @as(usize, @clz(value))) - 46;
}

fn binLow(bin: usize) u64 {
    if (bin < LINEAR_BINS) return @as(u64, bin) << BIN_SHIFT;
    return @as(u64, 1) << @intCast(46 + bin - LINEAR_BINS);
}

fn binHigh(bin: usize) u64 {
    if (bin + 1 == BIN_COUNT) return std.math.maxInt(u64);
    return binLow(bin + 1) - 1;
}

/// The lowest peptide mass of a slice's bucket.
fn bucketLow(slice: Slice, bucket: usize) u64 {
    if (slice.whole) return @max(binLow(slice.first + bucket), slice.min);
    return slice.low + (@as(u64, slice.first + bucket) << slice.shift);
}

/// The bucket of a slice that holds peptide mass `value`, or past the last when none does.
fn bucketOf(slice: Slice, value: u64) usize {
    if (slice.whole) return binOf(value) -% slice.first;
    return @as(usize, @intCast((value -% slice.low) >> slice.shift)) -% slice.first;
}

/// The first four residues, I read as L, big-endian, zero past the end.
fn prefixOf(residues: []const u8) u32 {
    if (residues.len >= 4) return @truncate(residue.foldWord(std.mem.readInt(u32, residues[0..4], .big)));
    var prefix: u32 = 0;
    for (0..4) |index| {
        const letter: u32 = if (index < residues.len) residue.foldLetter(residues[index]) else 0;
        prefix = prefix << 8 | letter;
    }
    return prefix;
}

/// The prefix, as `prefixOf`, of the decoy `writeDecoy` makes of `residues`.
fn decoyPrefix(side: rules.Direction, residues: []const u8) u32 {
    var prefix: u32 = 0;
    for (0..4) |index| {
        // The reversal is its own inverse: the decoy's residue at `index` comes from there.
        const letter: u32 = if (index < residues.len) residue.foldLetter(residues[Space.decoyPosition(side, index, residues.len)]) else 0;
        prefix = prefix << 8 | letter;
    }
    return prefix;
}

/// A range of peptide masses built at once, in buckets sorted one by one: whole bins `first` to
/// `last`, or parts `first` to `last` of a crowded or wide bin, part `i` starting at
/// `low + (i << shift)` with its count at `counts + i - first` in `Space.part_counts`.
const Slice = struct {
    min: u64,
    max: u64,
    first: usize = 0,
    last: usize = 0,
    whole: bool = true,
    low: u64 = 0,
    shift: u6 = 0,
    counts: usize = 0,
    spans: u64,
    /// The span occurrences' residues, counted with spooled proteins.
    residues: u64 = 0,
    /// One exact peptide mass past a slice's capacity or 4 GiB arena, with spooled proteins:
    /// sorted on scratch in a pass of its own, never held.
    sorted: bool = false,
};

// --- The space ---

pub const Space = struct {
    allocator: std.mem.Allocator,
    /// The set; its mass window bounds each entry's mass, null keeping every mass.
    definition: *const Definition,
    /// How decoys are made, and how a decoy's residues are compared with the targets' for a
    /// collision: the definition's, or the defaults where it states none.
    decoys: definition.Decoys.Method,
    policy: identity.Policy,
    modifications: *const mods.Plan,
    side: rules.Direction,
    /// Peptide-mass bounds that can hold an entry in the mass bounds, and the entries' own.
    span_min: u64,
    span_max: u64,
    entry_min: u64,
    entry_max: u64,
    /// The protein ends some modification depends on, as `Item.ends` bits.
    ends_used: u8,
    /// Every span has one form: no variable modification, no fixed one that depends on the ends.
    single_form: bool,
    /// Every form of every span is in the space: no mass bounds, no cap, and every form has a mass.
    every_form: bool,
    /// Every modification sits on a residue anywhere, so a peptide without a residue some
    /// variable one takes has one form.
    anywhere_only: bool,
    /// The longest term of any modification, for `peptidoformBound`.
    longest_term: usize,
    /// The residues a fixed modification on residues anywhere marks, for `renderPeptidoform`.
    fixed_letters: [26]u8 = undefined,
    fixed_letter_count: usize = 0,
    /// The store with the scratch place in memory, else slice arenas and spooled proteins.
    layout: Layout,
    scratch: *spill.Scratch,
    /// With spooled proteins: each stored record's residues and role, and its identifier, input,
    /// ordinal, and role, in reading order. Finished by the plan.
    proteins: ?spill.Spool = null,
    identifiers: ?spill.Spool = null,
    sealed: bool = false,
    /// With the proteins in memory: their residues, identifiers, and records.
    residues: std.ArrayList(u8) = .empty,
    names: std.ArrayList(u8) = .empty,
    records: std.ArrayList(Record) = .empty,
    /// Records stored, in memory or spooled.
    stored: usize = 0,
    inputs: u16 = 0,
    /// The plan, once `planned`; its records, residues, and rejected records count from `add`.
    plan_counts: Plan = .{},
    /// The span occurrences of the largest slice held in memory.
    largest: u64 = 0,
    slices: std.ArrayList(Slice) = .empty,
    /// Per block of `1 << RECORD_BLOCK_SHIFT` store offsets: the record holding its first.
    record_index: std.ArrayList(u32) = .empty,
    /// Span occurrences per mass bin, from the planning pass, and per part of the bins divided;
    /// with spooled proteins, their residues per bin, and no part counts, which each slice counts.
    bins: []u64 = &.{},
    bin_residues: []u64 = &.{},
    part_counts: std.ArrayList(u64) = .empty,
    /// The bytes of the largest slice's arena.
    largest_arena: u64 = 0,
    planned: bool = false,
    /// The plan's occurrences and peptidoforms are counted: `plan` ran, not only `iterator`.
    forms_counted: bool = false,
    tuning: Tuning,
    /// The identifier `record` read last from the identifier spool.
    identifier: std.ArrayList(u8) = .empty,
    /// After `error.InputTooLarge` (a protein whose mass sum overflows) or `error.PeptideTooLong`
    /// from the planning pass: the stored record it stopped in, for `record`.
    stopped: ?usize = null,

    /// The space of `set`, which must outlive it. A definition that states no decoys or no
    /// identity policy takes `DEFAULT_DECOYS` and `DEFAULT_IDENTITY`, and fails when it does not
    /// admit them: generated decoys from a rule whose cleavage residues sit on no one side
    /// (`RuleWithoutCleavageSide`), or I and L of unequal mass under I = L (`IlMassMismatch`).
    /// With `scratch` in memory, the proteins are held in memory and each slice reads them
    /// again; on disk, they are spooled there, with the slices a pass serves past its first.
    /// `scratch` must outlive the space.
    pub fn init(allocator: std.mem.Allocator, set: *const Definition, scratch: *spill.Scratch) !Space {
        return initTuned(allocator, set, scratch, .{});
    }

    /// `init` with the build's sizes and layout of `tuning`.
    fn initTuned(allocator: std.mem.Allocator, set: *const Definition, scratch: *spill.Scratch, tuning: Tuning) !Space {
        const decoys = set.decoys orelse DEFAULT_DECOYS;
        const policy = set.identity orelse DEFAULT_IDENTITY;
        // The validator checked what the definition states; the defaults are checked here.
        if (set.decoys == null or set.identity == null) try set.admits(decoys, policy);
        const modifications = &set.modifications;
        const side: rules.Direction = if (decoys.method == .none) .after else transform.cleavageOf(set.rule.rule).?.side;
        const window = set.mass orelse mass.Window{};
        const bounds = modifications.deltaBounds();
        const unbounded = std.math.maxInt(mass.Mass);
        var result: Space = .{
            .allocator = allocator,
            .definition = set,
            .decoys = decoys.method,
            .policy = policy,
            .modifications = modifications,
            .side = side,
            .span_min = window.min -| bounds.up,
            .span_max = if (window.max == unbounded) unbounded else window.max +| bounds.down,
            .entry_min = window.min,
            .entry_max = window.max,
            .ends_used = endsUsed(modifications),
            .single_form = modifications.onlyResidueFixed(),
            .every_form = set.mass == null and !modifications.capped and modifications.formsHaveMass(set.length.min),
            .anywhere_only = modifications.anywhereOnly(),
            .longest_term = longestTerm(modifications),
            .layout = tuning.layout orelse if (scratch.place == .memory) .store else .arena,
            .tuning = tuning,
            .scratch = scratch,
        };
        for (modifications.fixed_residue[0], 0..) |fixed, index| {
            if (fixed == 0) continue;
            result.fixed_letters[result.fixed_letter_count] = @intCast('A' + index);
            result.fixed_letter_count += 1;
        }
        if (result.layout == .arena) {
            result.proteins = try spill.Spool.init(allocator, scratch, SPOOL_BUFFER);
            errdefer result.proteins.?.deinit();
            result.identifiers = try spill.Spool.init(allocator, scratch, SPOOL_BUFFER);
        }
        return result;
    }

    pub fn deinit(self: *Space) void {
        if (self.proteins) |*spool| spool.deinit();
        if (self.identifiers) |*spool| spool.deinit();
        self.residues.deinit(self.allocator);
        self.names.deinit(self.allocator);
        self.records.deinit(self.allocator);
        self.slices.deinit(self.allocator);
        self.part_counts.deinit(self.allocator);
        self.record_index.deinit(self.allocator);
        self.allocator.free(self.bins);
        self.allocator.free(self.bin_residues);
        self.identifier.deinit(self.allocator);
    }

    /// Reads every record of one input: into the store, or spooled with its identifier. Inputs
    /// are numbered in the order they are added. A decoy input, a database that already holds decoys, needs `decoys = none`. Inputs
    /// come before the plan: once `plan` or `iterator` has run, `add` fails with `AlreadyPlanned`.
    pub fn add(self: *Space, reader: *fasta.Reader, role: inputs.Role) !void {
        if (self.planned or self.sealed) return error.AlreadyPlanned;
        if (role == .decoy and self.decoys != .none) return error.DecoyInputWithDecoys;
        if (self.inputs == std.math.maxInt(u16)) return error.TooManyInputs;
        const input = self.inputs;
        self.inputs += 1;
        while (try reader.next()) |protein| {
            if (self.definition.rejects(protein.sequence)) {
                // Read, so counted, but never stored.
                self.plan_counts.records += 1;
                self.plan_counts.residues += protein.sequence.len;
                self.plan_counts.rejected += 1;
                continue;
            }
            if (self.stored == std.math.maxInt(u32)) return error.InputTooLarge;
            switch (self.layout) {
                .store => {
                    const offset = self.residues.items.len;
                    if (protein.sequence.len > std.math.maxInt(u32) - offset) return error.InputTooLarge;
                    if (protein.identifier.len > std.math.maxInt(u32) - self.names.items.len) return error.InputTooLarge;
                    const name_offset = self.names.items.len;
                    try self.residues.appendSlice(self.allocator, protein.sequence);
                    try self.names.appendSlice(self.allocator, protein.identifier);
                    try self.records.append(self.allocator, .{
                        .offset = @intCast(offset),
                        .name_offset = @intCast(name_offset),
                        .ordinal = protein.number,
                        .input = input,
                        .role = role,
                    });
                },
                .arena => {
                    const role_byte = [1]u8{@intFromEnum(role)};
                    _ = try self.proteins.?.add(&.{protein.sequence}, &.{&role_byte});
                    var value: [7]u8 = undefined;
                    std.mem.writeInt(u16, value[0..2], input, .little);
                    std.mem.writeInt(u32, value[2..6], protein.number, .little);
                    value[6] = @intFromEnum(role);
                    _ = try self.identifiers.?.add(&.{protein.identifier}, &.{&value});
                },
            }
            self.stored += 1;
            self.plan_counts.records += 1;
            self.plan_counts.residues += protein.sequence.len;
        }
    }

    /// Ends the inputs: the spools are read from here on.
    fn seal(self: *Space) !void {
        if (self.sealed) return;
        self.sealed = true;
        if (self.proteins) |*spool| try spool.finish();
        if (self.identifiers) |*spool| try spool.finish();
    }

    /// Stored record `index`, as `Occurrence.record` and `stopped` name it. With the proteins in
    /// memory, the identifier borrows the space; with spooled proteins, it is read from the
    /// identifier spool, one record after another, and borrows the space until the next call.
    pub fn record(self: *Space, index: usize) !RecordView {
        if (self.layout == .store) return self.storedRecord(index);
        try self.seal();
        const buffer = try self.allocator.alloc(u8, SPOOL_BUFFER);
        defer self.allocator.free(buffer);
        var reader = try self.identifiers.?.reader(0, buffer);
        defer reader.deinit();
        for (0..index) |_| _ = try reader.next() orelse return error.PlanMismatch;
        const found = try reader.next() orelse return error.PlanMismatch;
        self.identifier.clearRetainingCapacity();
        try self.identifier.appendSlice(self.allocator, found.key);
        return identifierView(found.value, self.identifier.items);
    }

    /// Stored record `index` with the proteins in memory.
    fn storedRecord(self: *const Space, index: usize) RecordView {
        const records = self.records.items;
        const stored = records[index];
        const name_end = if (index + 1 < records.len) records[index + 1].name_offset else self.names.items.len;
        return .{
            .input = stored.input,
            .ordinal = stored.ordinal,
            .identifier = self.names.items[stored.name_offset..name_end],
            .role = stored.role,
        };
    }

    /// Where record `index`'s residues end in the store: where the next record's begin.
    fn recordEnd(self: *const Space, index: usize) u32 {
        const records = self.records.items;
        return if (index + 1 < records.len) records[index + 1].offset else @intCast(self.residues.items.len);
    }

    /// The record holding store offset `offset`: the last one starting at or before it, so an
    /// empty record never wins over the record that follows it. The record index narrows the
    /// search to the records starting in one block.
    fn recordAt(self: *const Space, offset: u32) usize {
        const records = self.records.items;
        const block = offset >> RECORD_BLOCK_SHIFT;
        // The answer lies from this block's first holder to the next block's.
        var low: usize = self.record_index.items[block];
        var high: usize = if (block + 1 < self.record_index.items.len) self.record_index.items[block + 1] + 1 else records.len;
        while (high - low > 1) {
            const middle = low + (high - low) / 2;
            if (records[middle].offset <= offset) low = middle else high = middle;
        }
        return low;
    }

    fn sequence(self: *const Space, index: usize) []const u8 {
        return self.residues.items[self.records.items[index].offset..self.recordEnd(index)];
    }

    /// An engine for the definition's spans whose peptide mass is `min` to `max`.
    fn spansWithin(self: *const Space, min: u64, max: u64) digest.Spans {
        return digest.Spans.initWindow(self.allocator, self.definition, .bounding, .{ .min = min, .max = max });
    }

    /// Counts every span and peptidoform exactly, without building any, and divides the peptide
    /// masses into slices of at most `SLICE_CAPACITY` span occurrences and, with spooled
    /// proteins, `SLICE_BYTES` bytes. One exact peptide mass past that is a slice of its own,
    /// held whole, or with spooled proteins and past `SLICE_CAPACITY` occurrences or a 4 GiB
    /// arena, sorted on scratch. Plans once; later calls return the same counts.
    pub fn plan(self: *Space) !Plan {
        return self.planWith(true);
    }

    /// Plans the slices; with `count_forms`, also every span's forms, which needs the placer on
    /// each span. A build counts them itself.
    fn planWith(self: *Space, count_forms: bool) !Plan {
        if (self.planned) {
            if (count_forms and !self.forms_counted) try self.countForms();
            return self.plan_counts;
        }
        const allocator = self.allocator;
        try self.seal();
        if (self.layout == .store) try self.indexRecords();
        if (self.bins.len == 0) self.bins = try allocator.alloc(u64, BIN_COUNT);
        @memset(self.bins, 0);
        if (self.layout == .arena) {
            if (self.bin_residues.len == 0) self.bin_residues = try allocator.alloc(u64, BIN_COUNT);
            @memset(self.bin_residues, 0);
        }
        self.slices.clearRetainingCapacity();
        self.part_counts.clearRetainingCapacity();
        self.largest = 0;
        self.plan_counts = .{ .records = self.plan_counts.records, .residues = self.plan_counts.residues, .rejected = self.plan_counts.rejected };

        try self.countPass(true, count_forms);
        self.forms_counted = count_forms;

        var crowded_bins = try CrowdedBins.init(allocator, self.tuning.divide_bins, self.layout == .arena);
        defer crowded_bins.deinit(allocator);
        var current: ?Slice = null;
        for (self.bins, 0..) |count, bin| {
            if (count == 0) continue;
            const residues = if (self.layout == .arena) self.bin_residues[bin] else 0;
            if (binHigh(bin) - binLow(bin) >= MAX_BUCKET_WIDTH) {
                try self.flush(&current);
                try self.divide(@max(binLow(bin), self.span_min), @min(binHigh(bin), self.span_max), null);
                continue;
            }
            if (self.crowded(count, residues)) {
                try self.flush(&current);
                if (crowded_bins.slotOf(bin) == null) try self.countCrowded(&crowded_bins, bin);
                const counted = crowded_bins.division(crowded_bins.slotOf(bin).?);
                try self.divide(counted.low, counted.high, counted);
                continue;
            }
            try self.pack(&current, .{ .min = binLow(bin), .max = binHigh(bin), .first = bin, .last = bin, .spans = count, .residues = residues });
        }
        try self.flush(&current);
        self.largest_arena = 0;
        for (self.slices.items) |*slice| {
            slice.min = @max(slice.min, self.span_min);
            slice.max = @min(slice.max, self.span_max);
            if (slice.sorted) continue;
            self.largest = @max(self.largest, slice.spans);
            if (self.layout == .arena) self.largest_arena = @max(self.largest_arena, arenaBytes(slice.spans, slice.residues));
        }
        self.plan_counts.slices = @intCast(self.slices.items.len);
        if (self.layout == .store) {
            self.plan_counts.passes = self.plan_counts.slices;
        } else {
            self.plan_counts.scratch_bytes = spoolWritten(self.proteins.?) + spoolWritten(self.identifiers.?);
            var first: usize = 0;
            while (first < self.slices.items.len) {
                const end = self.passEnd(first);
                for (self.slices.items[first + 1 .. end]) |slice| {
                    const bytes = arenaBytes(slice.spans, slice.residues);
                    if (bytes > self.tuning.spool_buffer) self.plan_counts.scratch_bytes += bytes;
                }
                self.plan_counts.passes += 1;
                first = end;
            }
        }
        self.planned = true;
        return self.plan_counts;
    }

    /// The slice after the last of a pass starting at slice `first`: at most `pass_slices`, and
    /// the spools of those after the first no larger than `pass_slices - 1` slices' bytes.
    fn passEnd(self: *const Space, first: usize) usize {
        // A sorted slice is a pass of its own.
        if (self.slices.items[first].sorted) return first + 1;
        const last = @min(first + self.tuning.pass_slices, self.slices.items.len);
        const budget = @as(u64, self.tuning.pass_slices - 1) * self.tuning.slice_bytes;
        var spooled: u64 = 0;
        var end = first + 1;
        while (end < last) : (end += 1) {
            const slice = self.slices.items[end];
            if (slice.sorted) break;
            spooled += arenaBytes(slice.spans, slice.residues);
            if (spooled > budget) break;
        }
        return end;
    }

    /// Whether span occurrences holding `residues` residues in all are more than a slice holds.
    fn crowded(self: *const Space, spans: u64, residues: u64) bool {
        return spans > self.tuning.capacity or (self.layout == .arena and sliceBytes(.arena, spans, residues) > self.tuning.slice_bytes);
    }

    /// One pass over the proteins: with `binned`, every span into its bin and the skipped spans
    /// counted; with `count_forms`, every span's forms in the mass bounds.
    fn countPass(self: *Space, binned: bool, count_forms: bool) !void {
        const allocator = self.allocator;
        var spans = self.spansWithin(self.span_min, self.span_max);
        defer spans.deinit();
        var placer = mods.Placer.init(allocator, self.modifications);
        defer placer.deinit();
        var form_counter = mods.Counter.init(allocator, self.modifications);
        defer form_counter.deinit();
        const with_placer = count_forms and !self.single_form;
        var proteins = try ProteinReader.init(self);
        defer proteins.deinit();
        while (try proteins.next()) |stored| {
            errdefer |err| if (err == error.InputTooLarge or err == error.PeptideTooLong) {
                self.stopped = stored.index;
            };
            const protein = stored.residues;
            if (protein.len == 0) continue;
            try spans.prepare(protein);
            if (binned) self.plan_counts.skipped += try spans.skipped();
            if (with_placer) {
                if (self.every_form) try form_counter.prepare(protein) else try placer.prepare(protein);
            }
            var counter = PlanCounter{
                .space = self,
                .spans = &spans,
                .placer = &placer,
                .form_counter = &form_counter,
                .protein_len = protein.len,
                .histogram = if (binned) self.bins else null,
                .residue_histogram = if (binned and self.layout == .arena) self.bin_residues else null,
                .count_forms = count_forms,
            };
            try eachSpan(&spans, self.definition.specificity, &counter);
        }
    }

    /// Counts the spans and forms in the mass bounds after a plan without them.
    fn countForms(self: *Space) !void {
        self.plan_counts.occurrences = 0;
        self.plan_counts.peptidoforms = 0;
        try self.countPass(false, true);
        self.forms_counted = true;
    }

    /// Builds `record_index`: for each block of store offsets, the record holding its first.
    fn indexRecords(self: *Space) !void {
        const blocks = (self.residues.items.len >> RECORD_BLOCK_SHIFT) + 1;
        try self.record_index.resize(self.allocator, blocks);
        var holder: usize = 0;
        const records = self.records.items;
        for (self.record_index.items, 0..) |*slot, block| {
            const offset = block << RECORD_BLOCK_SHIFT;
            while (holder + 1 < records.len and records[holder + 1].offset <= offset) holder += 1;
            slot.* = @intCast(holder);
        }
    }

    /// Divides peptide masses `low` to `high` into parts as `partShift` sets them, each a bucket
    /// no wider than `MAX_BUCKET_WIDTH`, counted again in a pass of their own unless `counted`
    /// holds them, and adds slices of whole parts; a part still too crowded is divided again,
    /// down to one exact mass.
    fn divide(self: *Space, low: u64, high: u64, counted: ?Division) !void {
        const allocator = self.allocator;
        // Wider than the buckets of one pass can cover: one pass per stretch they can.
        const stretch = MAX_BUCKET_WIDTH << WIDE_PART_BITS;
        if (counted == null and high - low >= stretch) {
            var stretch_low = low;
            while (true) {
                const stretch_high = if (high - stretch_low >= stretch) stretch_low + (stretch - 1) else high;
                try self.divide(stretch_low, stretch_high, null);
                if (stretch_high == high) return;
                stretch_low = stretch_high + 1;
            }
        }
        var owned: ?Division = null;
        defer if (owned) |division| {
            allocator.free(division.parts);
            allocator.free(division.residues);
        };
        const division = counted orelse blk: {
            const shift = partShift(low, high);
            const part_count: usize = @intCast(((high - low) >> shift) + 1);
            const parts = try allocator.alloc(u64, part_count);
            const part_residues = allocator.alloc(u64, if (self.layout == .arena) part_count else 0) catch |err| {
                allocator.free(parts);
                return err;
            };
            @memset(parts, 0);
            @memset(part_residues, 0);
            owned = .{ .low = low, .high = high, .shift = shift, .parts = parts, .residues = part_residues };

            var spans = self.spansWithin(low, high);
            defer spans.deinit();
            var proteins = try ProteinReader.init(self);
            defer proteins.deinit();
            while (try proteins.next()) |stored| {
                const protein = stored.residues;
                if (protein.len == 0) continue;
                try spans.prepare(protein);
                var counter = PartCounter{ .parts = parts, .residues = part_residues, .low = low, .shift = shift };
                try eachSpan(&spans, self.definition.specificity, &counter);
            }
            break :blk owned.?;
        };
        const shift = division.shift;
        var current: ?Slice = null;
        for (division.parts, 0..) |count, part| {
            if (count == 0) continue;
            const residues = if (self.layout == .arena) division.residues[part] else 0;
            const part_low = low + (@as(u64, part) << shift);
            const part_high = @min(high, part_low + ((@as(u64, 1) << shift) - 1));
            if (self.crowded(count, residues)) {
                try self.flush(&current);
                if (shift == 0) {
                    // One exact mass past a slice takes a slice of its own: held whole while its
                    // occurrences fit `capacity` and its arena 32-bit offsets, or with the proteins
                    // in memory, its one bucket's count kept as `pack` keeps a part's; otherwise
                    // sorted on scratch.
                    const sorted = self.layout == .arena and (count > self.tuning.capacity or arenaBytes(count, residues) > std.math.maxInt(u32));
                    var own = Slice{ .min = part_low, .max = part_high, .first = part, .last = part, .whole = false, .low = low, .shift = shift, .spans = count, .residues = residues, .sorted = sorted };
                    if (self.layout == .store) {
                        own.counts = self.part_counts.items.len;
                        try self.part_counts.append(allocator, count);
                    }
                    try self.slices.append(allocator, own);
                    continue;
                }
                try self.divide(part_low, part_high, null);
                continue;
            }
            try self.pack(&current, .{ .min = part_low, .max = part_high, .first = part, .last = part, .whole = false, .low = low, .shift = shift, .spans = count, .residues = residues });
        }
        try self.flush(&current);
    }

    /// Counts the parts of the crowded bins from `first` on, as many as `crowded_bins` holds, in
    /// one pass over the proteins.
    fn countCrowded(self: *Space, crowded_bins: *CrowdedBins, first: usize) !void {
        crowded_bins.clear();
        var bin = first;
        while (bin < LINEAR_BINS and crowded_bins.len < crowded_bins.bins.len) : (bin += 1) {
            const residues = if (self.layout == .arena) self.bin_residues[bin] else 0;
            if (self.bins[bin] == 0 or !self.crowded(self.bins[bin], residues)) continue;
            const low = @max(binLow(bin), self.span_min);
            const high = @min(binHigh(bin), self.span_max);
            crowded_bins.add(bin, low, high, partShift(low, high));
        }
        const last = crowded_bins.division(crowded_bins.len - 1);
        var spans = self.spansWithin(crowded_bins.division(0).low, last.high);
        defer spans.deinit();
        var proteins = try ProteinReader.init(self);
        defer proteins.deinit();
        while (try proteins.next()) |stored| {
            const protein = stored.residues;
            if (protein.len == 0) continue;
            try spans.prepare(protein);
            var counter = CrowdedCounter{ .crowded_bins = crowded_bins };
            try eachSpan(&spans, self.definition.specificity, &counter);
        }
    }

    /// Adds `unit`, one bin or one part of a divided range, to the slice being packed, or starts
    /// a new slice with it when the current one cannot hold its span occurrences too. With the
    /// proteins in memory, a slice of parts keeps their counts to lay out its buckets; with
    /// spooled proteins, each slice counts its own.
    fn pack(self: *Space, current: *?Slice, unit: Slice) !void {
        const allocator = self.allocator;
        if (current.*) |*slice| {
            if (!self.crowded(slice.spans + unit.spans, slice.residues + unit.residues)) {
                if (!slice.whole and self.layout == .store) {
                    // Empty parts between keep their zero counts: buckets are contiguous.
                    for (slice.last + 1..unit.first) |_| try self.part_counts.append(allocator, 0);
                    try self.part_counts.append(allocator, unit.spans);
                }
                slice.spans += unit.spans;
                slice.residues += unit.residues;
                slice.max = unit.max;
                slice.last = unit.last;
                return;
            }
            try self.slices.append(allocator, slice.*);
        }
        current.* = unit;
        if (!unit.whole and self.layout == .store) {
            current.*.?.counts = self.part_counts.items.len;
            try self.part_counts.append(allocator, unit.spans);
        }
    }

    /// Ends the slice being packed, if any.
    fn flush(self: *Space, current: *?Slice) !void {
        if (current.*) |slice| try self.slices.append(self.allocator, slice);
        current.* = null;
    }

    /// The entries in order. Plans the slices first when `plan` has not run, without counting
    /// forms: the build counts spans and forms itself, and `Iterator.finish` returns them with
    /// the built totals. Fails as `plan` does. Release with `deinit`.
    pub fn iterator(self: *Space) !Iterator {
        _ = try self.planWith(false);
        const allocator = self.allocator;
        var items: std.ArrayList(Item) = .empty;
        errdefer items.deinit(allocator);
        try items.ensureTotalCapacityPrecise(allocator, @intCast(self.largest));
        const starts = try allocator.alloc(u32, BIN_COUNT + 1);
        errdefer allocator.free(starts);
        const cursors = try allocator.alloc(u32, BIN_COUNT);
        errdefer allocator.free(cursors);
        var arena: std.ArrayList(u8) = .empty;
        errdefer arena.deinit(allocator);
        // With spooled proteins: the largest slice's arena, which slice holds each bin, and a
        // buffer to read the spools with.
        const slice_of = try allocator.alloc(u32, if (self.layout == .arena) BIN_COUNT else 0);
        errdefer allocator.free(slice_of);
        const read_buffer = try allocator.alloc(u8, if (self.layout == .arena) SPOOL_BUFFER else 0);
        errdefer allocator.free(read_buffer);
        if (self.layout == .arena) try arena.ensureTotalCapacityPrecise(allocator, @intCast(self.largest_arena));
        const expander = mods.Placer.init(allocator, self.modifications);
        const planned = self.plan_counts;
        return .{
            .space = self,
            .built = .{ .records = planned.records, .residues = planned.residues, .skipped = planned.skipped, .rejected = planned.rejected },
            .items = items,
            .starts = starts,
            .cursors = cursors,
            .arena = arena,
            .slice_of = slice_of,
            .read_buffer = read_buffer,
            .expander = expander,
        };
    }

    /// Writes an entry in ProForma 2.1, every modification inline: `[TERM]-` for the N-terminal
    /// group, `X[TERM]` for a residue, `-[TERM]` for the C-terminal group.
    pub fn writePeptidoform(self: *const Space, entry: Entry, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        const bound = self.peptidoformBound(entry);
        if (bound <= writer.buffer.len) {
            writer.advance(self.renderPeptidoform(entry, try writer.writableSliceGreedy(bound)));
            return;
        }
        return self.writePeptidoformByMarks(entry, writer);
    }

    /// The most bytes an entry's peptidoform takes: its residues, and a mark of the longest term
    /// on each residue and both termini.
    pub fn peptidoformBound(self: *const Space, entry: Entry) usize {
        return entry.residues.len + (entry.residues.len + 2) * (self.longest_term + 3);
    }

    /// Writes an entry's peptidoform as `writePeptidoform` does at the start of `out`, which holds
    /// at least `peptidoformBound` bytes, and returns its length.
    pub fn renderPeptidoform(self: *const Space, entry: Entry, out: []u8) usize {
        const plan_value = self.modifications;
        const marks = &entry.placement;
        const residues = entry.residues;
        var at: usize = 0;
        var written: usize = 0;
        var mark: usize = 0;
        if (mark < marks.len and marks.slots[mark] == 0) {
            at = renderMark(out, at, residues, &written, 0, self.term(marks.ids[mark]));
            mark += 1;
        }
        // The placement holds every mark but the fixed ones on residues anywhere, found 16
        // residues at a time; a placement mark on a slot replaces the fixed one there.
        const fixed_residue = &plan_value.fixed_residue[0];
        const none = std.math.maxInt(usize);
        var chunk: usize = 0;
        while (chunk < residues.len) : (chunk += 16) {
            var hits = self.fixedHits(residues, chunk);
            const chunk_last = @min(chunk + 16, residues.len);
            while (true) {
                const fixed_slot = if (hits != 0) chunk + @ctz(hits) + 1 else none;
                const mark_slot: usize = if (mark < marks.len and marks.slots[mark] <= chunk_last) marks.slots[mark] else none;
                if (fixed_slot == none and mark_slot == none) break;
                if (mark_slot <= fixed_slot) {
                    at = renderMark(out, at, residues, &written, mark_slot, self.term(marks.ids[mark]));
                    mark += 1;
                    if (mark_slot == fixed_slot) hits &= hits - 1;
                } else {
                    const letter = residues[fixed_slot - 1];
                    at = renderMark(out, at, residues, &written, fixed_slot, plan_value.fixedTerm(fixed_residue[letter - 'A'] - 1));
                    hits &= hits - 1;
                }
            }
        }
        if (mark < marks.len) at = renderMark(out, at, residues, &written, residues.len + 1, self.term(marks.ids[mark]));
        const rest = residues[written..];
        @memcpy(out[at..][0..rest.len], rest);
        return at + rest.len;
    }

    /// The residues from `start`, up to 16 of them, that a fixed modification on residues anywhere
    /// marks, a bit each from the first.
    inline fn fixedHits(self: *const Space, residues: []const u8, start: usize) u16 {
        if (self.fixed_letter_count == 0) return 0;
        var padded: [16]u8 = @splat(0);
        const count = @min(16, residues.len - start);
        @memcpy(padded[0..count], residues[start..][0..count]);
        const block: @Vector(16, u8) = padded;
        var hits: u16 = 0;
        for (self.fixed_letters[0..self.fixed_letter_count]) |letter| {
            hits |= @bitCast(block == @as(@Vector(16, u8), @splat(letter)));
        }
        return hits;
    }

    /// `writePeptidoform` a mark at a time, for a writer whose buffer is shorter than the bound.
    fn writePeptidoformByMarks(self: *const Space, entry: Entry, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        const plan_value = self.modifications;
        const marks = &entry.placement;
        const residues = entry.residues;
        var mark: usize = 0;
        var written: usize = 0;
        if (mark < marks.len and marks.slots[mark] == 0) {
            try mods.writeMark(writer, residues, &written, 0, self.term(marks.ids[mark]));
            mark += 1;
        }
        // The placement holds every mark but the fixed ones on residues anywhere.
        const fixed_residue = &plan_value.fixed_residue[0];
        for (residues, 1..) |letter, slot| {
            if (mark < marks.len and marks.slots[mark] == slot) {
                try mods.writeMark(writer, residues, &written, slot, self.term(marks.ids[mark]));
                mark += 1;
            } else if (fixed_residue[letter - 'A'] != 0) {
                try mods.writeMark(writer, residues, &written, slot, plan_value.fixedTerm(fixed_residue[letter - 'A'] - 1));
            }
        }
        if (mark < marks.len) try mods.writeMark(writer, residues, &written, residues.len + 1, self.term(marks.ids[mark]));
        try writer.writeAll(residues[written..]);
    }

    fn term(self: *const Space, id: u8) []const u8 {
        if (id >= Placement.fixed_base) return self.modifications.fixedTerm(id - Placement.fixed_base);
        return self.modifications.variableTerm(id);
    }

    /// Where the residue at `index` of a peptide of `len` residues goes in its decoy.
    fn decoyPosition(side: rules.Direction, index: usize, len: usize) usize {
        return switch (side) {
            .after => if (index + 1 == len) index else len - 2 - index,
            .before => if (index == 0) 0 else len - index,
        };
    }
};

/// Writes the residues of `peptide` from `written.*` to `slot` and the mark of `term` on that
/// slot into `out` at `at`, as `mods.writeMark` does, and returns the end.
inline fn renderMark(out: []u8, at: usize, peptide: []const u8, written: *usize, slot: usize, term: []const u8) usize {
    var end = at;
    if (slot == 0) {
        out[end] = '[';
        @memcpy(out[end + 1 ..][0..term.len], term);
        end += 1 + term.len;
        out[end..][0..2].* = "]-".*;
        return end + 2;
    }
    const last = @min(slot, peptide.len);
    const run = peptide[written.*..last];
    @memcpy(out[end..][0..run.len], run);
    end += run.len;
    written.* = last;
    if (slot == peptide.len + 1) {
        out[end..][0..2].* = "-[".*;
        end += 2;
    } else {
        out[end] = '[';
        end += 1;
    }
    @memcpy(out[end..][0..term.len], term);
    end += term.len;
    out[end] = ']';
    return end + 1;
}

/// The longest term of a fixed or variable modification of `plan`.
fn longestTerm(plan: *const mods.Plan) usize {
    var longest: usize = 0;
    for (0..plan.fixed_count) |id| longest = @max(longest, plan.fixedTerm(id).len);
    for (0..plan.variable_count) |id| longest = @max(longest, plan.variableTerm(id).len);
    return longest;
}

/// The protein ends some modification depends on, as `Item.ends` bits.
fn endsUsed(plan: *const mods.Plan) u8 {
    var used: u8 = 0;
    const protein_n = @intFromEnum(mods.Where.protein_n_term);
    const protein_c = @intFromEnum(mods.Where.protein_c_term);
    if (plan.fixed_group[protein_n - 1] != 0 or plan.variable_group[protein_n - 1] != 0) used |= 1;
    if (plan.fixed_group[protein_c - 1] != 0 or plan.variable_group[protein_c - 1] != 0) used |= 2;
    for (plan.fixed_residue[protein_n], plan.variable_residue[protein_n]) |fixed, variable| {
        if (fixed != 0 or variable != 0) used |= 1;
    }
    for (plan.fixed_residue[protein_c], plan.variable_residue[protein_c]) |fixed, variable| {
        if (fixed != 0 or variable != 0) used |= 2;
    }
    return used;
}

fn spanContext(spans: *const digest.Spans, span: anytype, protein_len: usize) mods.SpanContext {
    return .{
        .start = span.start,
        .end = span.end,
        .protein_n = cleavage.startsProtein(span.start, spans.options.initiator_start),
        .protein_c = span.end == protein_len,
    };
}

// --- Building ---

/// Hands out the space's entries in order, building one mass slice at a time: it holds that slice's
/// span occurrences and one peptide mass's forms. Each entry borrows the iterator until the next
/// call. Release with `deinit`.
pub const Iterator = struct {
    space: *Space,
    /// What the build has counted so far; complete once `next` returned null.
    built: Built = .{},
    /// The current slice's span occurrences, bucket after bucket; `starts[b]` is where bucket `b`
    /// begins and `cursors[b]` where its next one goes while collecting.
    items: std.ArrayList(Item),
    starts: []u32,
    cursors: []u32,
    /// With spooled proteins: the current slice's span occurrences in reading order, each its
    /// header and residues, which its items point into.
    arena: std.ArrayList(u8),
    /// With spooled proteins: the slice of the current pass holding each bin's spans, `DIVIDED`
    /// marking the first of several, and a buffer to read spools with.
    slice_of: []u32,
    read_buffer: []u8,
    /// The spools of the current pass's slices after its first, each removed once read; the
    /// pass's first slice and the slice after its last.
    spools: std.ArrayList(?spill.Log) = .empty,
    pass_first: usize = 0,
    pass_end: usize = 0,
    /// With spooled proteins and entries handed out: the records the current slice's occurrences
    /// hold, their identifiers in `identifiers`.
    holders: std.ArrayList(Holder) = .empty,
    identifiers: std.ArrayList(u8) = .empty,
    /// Whether slices read their records' identifiers: not when `finish` builds without output.
    named: bool = true,
    /// Expands one distinct peptide into its forms.
    expander: mods.Placer,
    /// The variable candidates of the peptide being expanded, for plans with every modification on
    /// residues anywhere, and the uses of each capped modification so far.
    candidates: std.ArrayList(mods.Candidate) = .empty,
    used: [mods.MAX_DECLARATIONS]u8 = @splat(0),
    spans: ?digest.Spans = null,
    runs: std.ArrayList(Run) = .empty,
    forms: std.ArrayList(Form) = .empty,
    /// The group's runs in output order, and the next entry: run `emit_at`, its form `emit_form`.
    emission: std.ArrayList(u32) = .empty,
    emit_at: usize = 0,
    emit_form: u32 = 0,
    order: std.ArrayList(u32) = .empty,
    /// A generated decoy's forms as (key, target) before they take their order.
    pairs: std.ArrayList(KeyPair) = .empty,
    scratch: std.ArrayList(u8) = .empty,
    /// The first target run a collision lookup has not passed.
    collision_target: usize = 0,
    slice: usize = 0,
    /// The slice being handed out, and the bucket of the current group.
    current: Slice = .{ .min = 0, .max = 0, .spans = 0 },
    bucket: usize = 0,
    position: usize = 0,
    group_id: u64 = 0,
    group_base: u64 = 0,
    next_id: u64 = 0,
    /// The id of the group's first entry, which forms' pairs count from: `group_id`, except in a
    /// group built on scratch, whose batches each set `group_id` to their first entry.
    pair_base: u64 = 0,
    /// The forms the group being expanded may hold before `formsFull`.
    form_limit: usize = 0,
    /// The group being built on scratch and handed out, if any, and one record per run of it.
    large: ?LargeGroup = null,
    large_runs: std.ArrayList(LargeRun) = .empty,
    /// The peptide mass sorted on scratch being built and handed out, if any, and the
    /// occurrences of each run of its current batch.
    crowded: ?CrowdedMass = null,
    disk_runs: std.ArrayList(DiskRun) = .empty,

    pub fn deinit(self: *Iterator) void {
        const allocator = self.space.allocator;
        self.items.deinit(allocator);
        allocator.free(self.starts);
        allocator.free(self.cursors);
        self.arena.deinit(allocator);
        allocator.free(self.slice_of);
        allocator.free(self.read_buffer);
        self.clearSpools();
        self.spools.deinit(allocator);
        self.holders.deinit(allocator);
        self.identifiers.deinit(allocator);
        self.expander.deinit();
        self.candidates.deinit(allocator);
        if (self.spans) |*spans| spans.deinit();
        self.runs.deinit(allocator);
        self.forms.deinit(allocator);
        self.emission.deinit(allocator);
        self.order.deinit(allocator);
        self.pairs.deinit(allocator);
        self.scratch.deinit(allocator);
        if (self.large) |*large| large.deinit();
        self.large_runs.deinit(allocator);
        if (self.crowded) |*crowded| crowded.deinit();
        self.disk_runs.deinit(allocator);
    }

    /// The next entry, or null after the last. The entry and everything it borrows (its residues,
    /// its occurrences, and what they read) are valid until the next call of `next` or `finish`.
    pub fn next(self: *Iterator) !?Entry {
        if (self.emit_at == self.emission.items.len and !try self.refill()) return null;
        const run = &self.runs.items[self.emission.items[self.emit_at]];
        const form = self.emit_form;
        self.emit_form += 1;
        if (self.emit_form == run.forms_len) {
            self.emit_at += 1;
            self.emit_form = 0;
        }
        return self.entry(run, form);
    }

    /// Builds every remaining entry without handing it out and returns what the build counted;
    /// after `next` returned null, nothing remains and the totals are returned at once.
    pub fn finish(self: *Iterator) !Built {
        self.named = false;
        while (true) {
            self.emit_at = self.emission.items.len;
            if (!try self.refill()) return self.built;
        }
    }

    /// Builds the next group with an entry, slice by slice; false after the last. Kept out of
    /// `next` so the per-entry path stays small.
    noinline fn refill(self: *Iterator) !bool {
        while (self.emit_at == self.emission.items.len) {
            if (self.crowded != null) {
                try self.nextCrowdedBatch();
            } else if (self.large != null) {
                try self.nextBatch();
            } else if (self.position < self.items.items.len) {
                try self.buildGroup();
            } else if (self.slice < self.space.slices.items.len) {
                try self.buildSlice(self.slice);
                self.slice += 1;
            } else return false;
        }
        return true;
    }

    fn residuesOf(self: *const Iterator, run: *const Run) []const u8 {
        return self.scratch.items[run.offset..][0..run.residues_len];
    }

    fn entry(self: *const Iterator, run: *const Run, index: u32) Entry {
        if (self.crowded != null) return self.diskEntry(run, index);
        const items = self.items.items[run.start..][0..run.len];
        const occurrences: Occurrences = .{ .items = items, .mask = run.ends_present, .count = items.len, .slice = self, .generation = self.slice };
        if (run.single) {
            return .{
                .id = self.group_id + run.first,
                .role = run.role,
                .residues = self.residuesOf(run),
                .placement = .{},
                .mass = self.group_base,
                .pair = if (run.partner == NO_PARTNER) null else self.group_id + self.runs.items[run.partner].first,
                .collision = run.collision,
                .occurrences = occurrences,
            };
        }
        const form = &self.forms.items[run.forms_start + index];
        var held = occurrences;
        if (form.mask & run.ends_present != run.ends_present) {
            held.mask = form.mask;
            held.count = 0;
            for (items) |item| held.count += @intFromBool((form.mask >> @intCast(item.ends)) & 1 != 0);
        }
        return .{
            .id = self.group_id + run.first + index,
            .role = run.role,
            .residues = self.residuesOf(run),
            .placement = form.placement,
            .mass = form.mass,
            .pair = if (form.pair == NO_PAIR) null else self.pair_base + form.pair,
            .collision = run.collision,
            .occurrences = held,
        };
    }

    /// Builds slice `index` into sorted items: from the proteins in memory, or from the arena,
    /// filled by a new pass or from the slice's spool. Kept out of `refill`, whose group loop
    /// runs 1.2% more instructions on the human proteome with this inlined into it.
    noinline fn buildSlice(self: *Iterator, index: usize) !void {
        const slice = self.space.slices.items[index];
        self.current = slice;
        self.bucket = 0;
        self.runs.clearRetainingCapacity();
        self.emission.clearRetainingCapacity();
        self.emit_at = 0;
        self.emit_form = 0;
        self.position = 0;
        if (slice.sorted) return self.buildCrowded(index);
        switch (self.space.layout) {
            .store => try self.collect(slice),
            .arena => {
                if (index >= self.pass_end) try self.distribute(index) else try self.readSpool(index);
                try self.layArena(slice);
                if (self.named) try self.nameRecords();
            },
        }
    }

    /// The bytes the items' offsets point into.
    fn residueBase(self: *const Iterator) []const u8 {
        return if (self.space.layout == .arena) self.arena.items else self.space.residues.items;
    }

    /// The record of a slice's occurrences that `name` places.
    fn holder(self: *const Iterator, name: u32) RecordView {
        const found = self.holders.items[name];
        return .{ .input = found.input, .ordinal = found.ordinal, .identifier = self.identifiers.items[found.start..][0..found.len], .role = found.role };
    }

    /// Removes the current pass's spools.
    fn clearSpools(self: *Iterator) void {
        for (self.spools.items) |*slot| if (slot.*) |*spool| spool.deinit();
        self.spools.clearRetainingCapacity();
    }

    /// Collects every span occurrence of one slice from the proteins in memory straight into its
    /// bucket, whose size the plan counted, and sorts each bucket.
    fn collect(self: *Iterator, slice: Slice) !void {
        const space = self.space;
        const buckets = slice.last - slice.first + 1;
        var start: u32 = 0;
        for (0..buckets) |bucket| {
            self.starts[bucket] = start;
            self.cursors[bucket] = start;
            start += @intCast(if (slice.whole) space.bins[slice.first + bucket] else space.part_counts.items[slice.counts + bucket]);
        }
        self.starts[buckets] = start;
        self.items.items.len = start;
        const items = self.items.items;
        if (self.spans) |*spans| spans.deinit();
        self.spans = null;
        self.spans = space.spansWithin(slice.min, slice.max);
        const spans = &self.spans.?;
        for (space.records.items, 0..) |stored, index| {
            const protein = space.sequence(index);
            if (protein.len == 0) continue;
            try spans.prepare(protein);
            var collector = Collector{
                .iterator = self,
                .slice = slice,
                .buckets = buckets,
                .offset = stored.offset,
                .protein = protein,
                .role = inputs.sideOf(stored.role),
                .initiator = spans.options.initiator_start,
            };
            try eachSpan(spans, space.definition.specificity, &collector);
        }
        for (0..buckets) |bucket| {
            if (self.cursors[bucket] != self.starts[bucket + 1]) return error.PlanMismatch;
            sortItems(items[self.starts[bucket]..self.starts[bucket + 1]], ItemOrder{ .residues = space.residues.items, .layout = .store });
        }
    }

    /// Starts a pass at slice `first`: reads every protein once, collecting the span occurrences
    /// of `first` into the arena and writing those of the slices after it, up to `pass_slices`
    /// in all, each to its slice's spool.
    fn distribute(self: *Iterator, first: usize) !void {
        const space = self.space;
        const allocator = space.allocator;
        const slices = space.slices.items;
        const end = space.passEnd(first);
        self.clearSpools();
        try self.spools.ensureTotalCapacity(allocator, end - first - 1);
        for (first + 1..end) |_| self.spools.appendAssumeCapacity(try spill.Log.init(allocator, space.scratch, space.tuning.spool_buffer));
        self.pass_first = first;
        self.pass_end = end;
        // From the last slice back, so a bin divided among several names the first.
        var at = end;
        while (at > first) {
            at -= 1;
            const slice = slices[at];
            if (slice.whole) {
                for (slice.first..slice.last + 1) |bin| self.slice_of[bin] = @intCast(at);
            } else self.slice_of[binOf(slice.min)] = @as(u32, @intCast(at)) | DIVIDED;
        }

        self.arena.clearRetainingCapacity();
        var spans = space.spansWithin(slices[first].min, slices[end - 1].max);
        defer spans.deinit();
        var proteins = try ProteinReader.init(space);
        defer proteins.deinit();
        while (try proteins.next()) |stored| {
            if (stored.residues.len == 0) continue;
            try spans.prepare(stored.residues);
            var distributor = Distributor{
                .iterator = self,
                .slices = slices,
                .record = @intCast(stored.index),
                .protein = stored.residues,
                .role = stored.role,
                .initiator = spans.options.initiator_start,
            };
            try eachSpan(&spans, space.definition.specificity, &distributor);
        }
        for (self.spools.items) |*slot| try slot.*.?.finish();
    }

    /// Reads slice `index`'s log into the arena, then removes it.
    fn readSpool(self: *Iterator, index: usize) !void {
        const slot = &self.spools.items[index - self.pass_first - 1];
        const len: usize = @intCast(slot.*.?.len);
        if (len > self.arena.capacity) return error.PlanMismatch;
        self.arena.items.len = len;
        try slot.*.?.read(self.arena.items);
        slot.*.?.deinit();
        slot.* = null;
    }

    /// Lays the arena's span occurrences out as items in their buckets, counted by the plan for a
    /// slice of whole bins and from the occurrences for a slice of parts, and sorts each bucket.
    fn layArena(self: *Iterator, slice: Slice) !void {
        const arena = self.arena.items;
        const buckets = slice.last - slice.first + 1;
        if (slice.whole) {
            for (0..buckets) |bucket| self.cursors[bucket] = @intCast(self.space.bins[slice.first + bucket]);
        } else {
            @memset(self.cursors[0..buckets], 0);
            var at: usize = 0;
            while (at < arena.len) {
                const offset = at + HEADER_BYTES;
                const bucket = bucketOf(slice, headerMass(arena, offset));
                if (bucket >= buckets) return error.PlanMismatch;
                self.cursors[bucket] += 1;
                at = offset + headerLen(arena, offset);
            }
        }
        var start: u32 = 0;
        for (0..buckets) |bucket| {
            const count = self.cursors[bucket];
            self.starts[bucket] = start;
            self.cursors[bucket] = start;
            start += count;
        }
        self.starts[buckets] = start;
        if (start != slice.spans) return error.PlanMismatch;
        self.items.items.len = start;
        const items = self.items.items;
        var at: usize = 0;
        while (at < arena.len) {
            const offset = at + HEADER_BYTES;
            const len = headerLen(arena, offset);
            const residues = arena[offset..][0..len];
            const peptide_mass = headerMass(arena, offset);
            const bucket = bucketOf(slice, peptide_mass);
            if (bucket >= buckets or self.cursors[bucket] == self.starts[bucket + 1]) return error.PlanMismatch;
            items[self.cursors[bucket]] = .{
                .key = itemKey(@intCast(peptide_mass - bucketLow(slice, bucket)), inputs.sideOf(headerRole(arena, offset)), residues),
                .offset = @intCast(offset),
                .len = len,
                .ends = headerEnds(arena, offset),
            };
            self.cursors[bucket] += 1;
            at = offset + len;
        }
        for (0..buckets) |bucket| {
            if (self.cursors[bucket] != self.starts[bucket + 1]) return error.PlanMismatch;
            sortItems(items[self.starts[bucket]..self.starts[bucket + 1]], ItemOrder{ .residues = arena, .layout = .arena });
        }
    }

    /// Reads the identifier of each record the slice's occurrences hold, beside the arena, which
    /// holds them in reading order, and writes each occurrence's place among them into its header.
    fn nameRecords(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const arena = self.arena.items;
        self.holders.clearRetainingCapacity();
        self.identifiers.clearRetainingCapacity();
        var reader = try space.identifiers.?.reader(0, self.read_buffer);
        defer reader.deinit();
        // The record `reader` reads next, and the last one named.
        var next_record: usize = 0;
        var last: usize = 0;
        var at: usize = 0;
        while (at < arena.len) {
            const offset = at + HEADER_BYTES;
            const index = headerRecord(arena, offset);
            if (self.holders.items.len == 0 or index != last) {
                while (next_record < index) : (next_record += 1) _ = try reader.next() orelse return error.PlanMismatch;
                const found = try reader.next() orelse return error.PlanMismatch;
                next_record += 1;
                const named = identifierView(found.value, found.key);
                try self.holders.append(allocator, .{
                    .input = named.input,
                    .role = named.role,
                    .ordinal = @intCast(named.ordinal),
                    .start = @intCast(self.identifiers.items.len),
                    .len = @intCast(found.key.len),
                });
                try self.identifiers.appendSlice(allocator, found.key);
                last = index;
            }
            const len = headerLen(arena, offset);
            std.mem.writeInt(u32, arena[offset - 4 ..][0..4], @intCast(self.holders.items.len - 1), .little);
            at = offset + len;
        }
    }

    /// Splits the next run of equal peptide masses into distinct peptides, expands their forms,
    /// makes their decoys, and flags collisions.
    fn buildGroup(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const store = self.residueBase();
        const items = self.items.items;
        const start = self.position;
        while (start >= self.starts[self.bucket + 1]) self.bucket += 1;
        const mass_low = items[start].massLow();
        const base = bucketLow(self.current, self.bucket) + mass_low;
        // A bucket ends where the next begins; equal masses never cross one.
        const bucket_end = self.starts[self.bucket + 1];
        var end = start + 1;
        while (end < bucket_end and items[end].massLow() == mass_low) end += 1;
        self.position = end;
        self.runs.clearRetainingCapacity();
        self.forms.clearRetainingCapacity();
        self.emission.clearRetainingCapacity();
        self.scratch.clearRetainingCapacity();
        self.emit_at = 0;
        self.emit_form = 0;
        self.group_id = self.next_id;
        self.group_base = base;
        self.pair_base = self.next_id;
        self.form_limit = space.tuning.group_forms;

        // Runs and residues grow with the group's distinct peptides, not its occurrences; no
        // more runs than occurrences, with room for a generated decoy run each.
        if (self.runs.capacity < 2 * (end - start)) try self.runs.ensureTotalCapacity(allocator, 2 * (end - start));
        var index = start;
        var target_runs: usize = 0;
        while (index < end) {
            // Residues sit in the store in protein order, not mass order: fetch ahead.
            if (index + PREFETCH_DISTANCE < items.len) @prefetch(&store[items[index + PREFETCH_DISTANCE].offset], .{});
            const item = &items[index];
            var ends_present: u8 = @as(u8, 1) << @intCast(item.ends);
            var run_end = index + 1;
            while (run_end < end and samePeptide(store, item, &items[run_end])) : (run_end += 1) {
                ends_present |= @as(u8, 1) << @intCast(items[run_end].ends);
            }
            const offset = self.scratch.items.len;
            try self.scratch.appendSlice(allocator, store[item.offset..][0..item.len]);
            self.runs.appendAssumeCapacity(.{
                .role = item.role(),
                .start = @intCast(index),
                .len = @intCast(run_end - index),
                .offset = @intCast(offset),
                .residues_len = item.len,
                .prefix = prefixOf(store[item.offset..][0..item.len]),
                .ends_present = ends_present,
            });
            target_runs += @intFromBool(item.role() == .target);
            index = run_end;
        }
        // Forms of every peptide; runs come targets first, then decoy inputs. A group whose forms
        // pass `group_forms` starts again on scratch.
        for (0..self.runs.items.len) |run| self.expand(@intCast(run), base) catch |err| switch (err) {
            error.GroupPastMemory => return self.buildLarge(base, target_runs),
            else => |other| return other,
        };
        try self.countOccurrences();
        if (space.decoys == .@"enzyme-reverse") try self.generateDecoyRuns(target_runs);

        // Output order and positions: targets, decoy inputs, then generated decoys by residues.
        var position: u32 = 0;
        const item_runs = self.runs.items.len - self.order.items.len;
        if (self.emission.capacity < self.runs.items.len) try self.emission.ensureTotalCapacity(allocator, self.runs.items.len);
        for (0..item_runs) |run| self.place(@intCast(run), &position);
        const target_forms = if (target_runs == 0) 0 else blk: {
            var forms: u64 = 0;
            for (self.runs.items[0..target_runs]) |run| forms += run.forms_len;
            break :blk forms;
        };
        if (space.decoys == .@"enzyme-reverse") {
            for (self.order.items) |run| self.place(run, &position);
            // Mirrored forms, in placement order, and the pairs across.
            for (self.order.items) |run| {
                const decoy_run = &self.runs.items[run];
                if (decoy_run.single) continue;
                const source = self.runs.items[decoy_run.partner];
                decoy_run.forms_start = @intCast(self.forms.items.len);
                try self.mirrorForms(source, source.first, decoy_run.first);
            }
        }

        self.next_id += position;
        self.built.targets += target_forms;
        self.built.decoys += position - target_forms;
        self.collision_target = 0;
        if (self.runs.items.len > target_runs) self.flagCollisions(target_runs);
    }

    /// Appends each target run's generated decoy run, its residues reversed into `scratch`, and
    /// lists them in `order` by their residues.
    fn generateDecoyRuns(self: *Iterator, target_runs: usize) !void {
        const space = self.space;
        const allocator = space.allocator;
        self.order.clearRetainingCapacity();
        if (self.order.capacity < target_runs) try self.order.ensureTotalCapacity(allocator, target_runs);
        if (self.runs.capacity < self.runs.items.len + target_runs) try self.runs.ensureUnusedCapacity(allocator, target_runs);
        for (0..target_runs) |target| {
            const source = self.runs.items[target];
            if (source.forms_len == 0) continue;
            const offset = self.scratch.items.len;
            const out = try self.scratch.addManyAsSlice(allocator, source.residues_len);
            writeDecoy(space.side, self.scratch.items[source.offset..][0..source.residues_len], out);
            var generated = source;
            generated.role = .decoy;
            generated.offset = @intCast(offset);
            // From the target's residues: the decoy's were just written byte by byte.
            generated.prefix = decoyPrefix(space.side, self.scratch.items[source.offset..][0..source.residues_len]);
            generated.partner = @intCast(target);
            self.runs.items[target].partner = @intCast(self.runs.items.len);
            self.order.appendAssumeCapacity(@intCast(self.runs.items.len));
            self.runs.appendAssumeCapacity(generated);
        }
        sortDecoyRuns(self.order.items, DecoyRunOrder{ .runs = self.runs.items, .scratch = self.scratch.items }, 0);
    }

    /// Appends the generated decoy's forms of the target run `source`, whose forms are in
    /// `forms`, in placement order, and pairs them: a target form's pair is `decoy_first` plus its
    /// decoy's rank, a decoy form's `target_first` plus its target's.
    fn mirrorForms(self: *Iterator, source: Run, target_first: u64, decoy_first: u64) !void {
        const space = self.space;
        const allocator = space.allocator;
        const first = self.forms.items.len;
        if (space.anywhere_only and !source.wide and source.residues_len < 511) {
            // Each target's decoy key straight from the target's marks: sorted as (key, target)
            // pairs and decoded, no placement mirrored or moved.
            try self.pairs.resize(allocator, source.forms_len);
            const pairs = self.pairs.items;
            for (pairs, 0..) |*pair, at| {
                const target = &self.forms.items[source.forms_start + at];
                pair.* = .{ .key = mirroredKey(&target.placement, source.residues_len, space.side), .target = @intCast(at) };
            }
            if (pairs.len > 1) sort.introsort(KeyPair, pairs, KeyPairOrder{});
            try self.forms.ensureUnusedCapacity(allocator, pairs.len);
            for (pairs, 0..) |pair, at| {
                const target = &self.forms.items[source.forms_start + pair.target];
                target.pair = decoy_first + at;
                self.forms.appendAssumeCapacity(.{
                    .placement = decodeKey(pair.key),
                    .key = pair.key,
                    .mass = target.mass,
                    .mask = target.mask,
                    .pair = target_first + pair.target,
                });
            }
            return;
        }
        for (0..source.forms_len) |at| {
            const target = self.forms.items[source.forms_start + at];
            const mirrored = mirror(target.placement, source.residues_len, space.side);
            try self.forms.append(allocator, .{
                .placement = mirrored,
                .key = placementKey(&mirrored),
                .mass = target.mass,
                .mask = target.mask,
                // The target's index, until the sort settles the decoy's.
                .pair = at,
            });
        }
        const generated = self.forms.items[first..];
        if (generated.len > 1) sort.introsort(Form, generated, FormOrder{});
        for (generated, 0..) |*form, at| {
            self.forms.items[source.forms_start + form.pair].pair = decoy_first + at;
            form.pair += target_first;
        }
    }

    /// Adds the group's span occurrences with a form in the mass bounds, and their forms, to the
    /// counts: what the plan counts span by span with the placer.
    fn countOccurrences(self: *Iterator) error{CounterOverflow}!void {
        const counts = &self.built;
        for (self.runs.items) |*run| {
            if (run.forms_len == 0) continue;
            if (run.single) {
                counts.occurrences += run.len;
                counts.peptidoforms += run.len;
                continue;
            }
            const forms = self.forms.items[run.forms_start..][0..run.forms_len];
            // Without modifications on protein ends, every form holds every occurrence.
            var everywhere = self.space.ends_used == 0;
            if (!everywhere) {
                everywhere = true;
                for (forms) |form| everywhere = everywhere and form.mask == run.ends_present;
            }
            if (everywhere) {
                counts.occurrences += run.len;
                const held = std.math.mul(u64, run.len, run.forms_len) catch return error.CounterOverflow;
                counts.peptidoforms = std.math.add(u64, counts.peptidoforms, held) catch return error.CounterOverflow;
                continue;
            }
            // Forms that need protein ends: each occurrence counts the forms it holds.
            for (self.items.items[run.start..][0..run.len]) |item| {
                var held: u64 = 0;
                for (forms) |form| held += (form.mask >> @intCast(item.ends)) & 1;
                if (held == 0) continue;
                counts.occurrences += 1;
                counts.peptidoforms = std.math.add(u64, counts.peptidoforms, held) catch return error.CounterOverflow;
            }
        }
    }

    /// Gives a run with entries its group position and its place in the output, which
    /// `buildGroup` reserved.
    fn place(self: *Iterator, run_index: u32, position: *u32) void {
        const run = &self.runs.items[run_index];
        if (run.forms_len == 0) return;
        run.first = position.*;
        position.* += run.forms_len;
        self.emission.appendAssumeCapacity(run_index);
    }

    /// The variable candidates of `residues` when every modification sits on residues anywhere.
    fn anywhereCandidates(self: *Iterator, residues: []const u8) !void {
        const plan = self.space.modifications;
        self.candidates.clearRetainingCapacity();
        if (self.candidates.capacity < residues.len) try self.candidates.ensureTotalCapacity(self.space.allocator, residues.len);
        for (residues, 1..) |letter, slot| {
            const candidate = plan.anywhereCandidate(letter - 'A', @intCast(slot));
            if (candidate.mask != 0) self.candidates.appendAssumeCapacity(candidate);
        }
    }

    /// Expands one peptide: its forms in the mass bounds for each `ends` value among its
    /// occurrences, equal forms merged, in placement order; or the one plain form.
    fn expand(self: *Iterator, run_index: u32, base: u64) !void {
        const space = self.space;
        const run = &self.runs.items[run_index];
        const residues = self.scratch.items[run.offset..][0..run.residues_len];
        if (!space.single_form and space.anywhere_only) {
            // Every modification on residues anywhere: the peptide's own candidates, no placer.
            try self.anywhereCandidates(residues);
            if (self.candidates.items.len > 0) {
                const first = self.forms.items.len;
                run.forms_start = @intCast(first);
                var walk = AnywhereWalk{ .iterator = self, .base = base, .mask = run.ends_present };
                try walk.visit(0, 0, 0, .{}, 0);
                run.forms_len = @intCast(self.forms.items.len - first);
                run.wide = walk.wide;
                return;
            }
        }
        if (space.single_form or space.anywhere_only) {
            // Only fixed modifications on residues anywhere, which the peptide mass holds.
            if (base < space.entry_min or base > space.entry_max) return;
            run.single = true;
            run.forms_len = 1;
            return;
        }
        const first = self.forms.items.len;
        run.forms_start = @intCast(first);
        try self.expander.prepare(residues);
        var expansion = Expansion{ .iterator = self, .base = base, .min = space.entry_min, .max = space.entry_max };
        for (0..4) |ends| {
            if ((run.ends_present >> @intCast(ends)) & 1 == 0) continue;
            try self.expander.select(.{ .start = 0, .end = residues.len, .protein_n = ends & 1 != 0, .protein_c = ends & 2 != 0 });
            expansion.mask = @as(u8, 1) << @intCast(ends);
            try self.expander.forEach(&expansion);
        }
        const forms = self.forms.items[first..];
        // One `ends` value and no conditional fixed modification: `forEach` already visits the
        // forms in placement order.
        if (@popCount(run.ends_present) == 1 and self.expander.conditional_count == 0) {
            run.forms_len = @intCast(forms.len);
            return;
        }
        sort.introsort(Form, forms, FormOrder{});
        // Forms equal across `ends` values are one entry.
        var kept: usize = 0;
        for (forms) |form| {
            if (kept > 0 and forms[kept - 1].key == form.key and Placement.order(&forms[kept - 1].placement, &form.placement) == .eq) {
                forms[kept - 1].mask |= form.mask;
                continue;
            }
            forms[kept] = form;
            kept += 1;
        }
        self.forms.items.len = first + kept;
        run.forms_len = @intCast(kept);
    }

    /// Appends a form of the run being expanded, past `form_limit` through `formsFull`.
    fn pushForm(self: *Iterator, form: Form) !void {
        if (self.forms.items.len == self.form_limit) try self.formsFull();
        try self.forms.append(self.space.allocator, form);
    }

    /// A group in memory past `group_forms` stops, to start again on scratch; a run of a group on
    /// scratch moves its forms out of the buffer.
    noinline fn formsFull(self: *Iterator) !void {
        const large = if (self.large) |*large| large else return error.GroupPastMemory;
        if (!large.spilled) {
            large.spilled = true;
            // The walk over residues anywhere, and the placer over one `ends` value without a
            // conditional fixed modification, visit the forms in placement order.
            const run = self.runs.items[large.run];
            large.ordered = self.space.anywhere_only or (@popCount(run.ends_present) == 1 and self.expander.conditional_count == 0);
        }
        try large.moveOut(self, self.forms.items[large.run_start..]);
        self.forms.items.len = large.run_start;
    }

    /// Builds the current group again on scratch, its forms having passed `group_forms` in
    /// memory: run by run into a `LargeGroup`, then its decoy runs, positions, counts, and
    /// collisions as `buildGroup` makes them.
    noinline fn buildLarge(self: *Iterator, base: u64, target_runs: usize) !void {
        const space = self.space;
        const allocator = space.allocator;
        // The walk stopped partway: the uses of capped modifications count from zero again.
        self.used = @splat(0);
        self.expander.used = @splat(0);
        self.forms.clearRetainingCapacity();
        self.large = try LargeGroup.init(allocator, space.scratch, space.tuning, self.named);
        const item_runs = self.runs.items.len;
        try self.large_runs.resize(allocator, item_runs);
        @memset(self.large_runs.items, .{});
        const generate = space.decoys == .@"enzyme-reverse";
        for (0..item_runs) |index| {
            const run = self.runs.items[index];
            var by_ends: [4]u64 = @splat(0);
            for (self.items.items[run.start..][0..run.len]) |item| by_ends[item.ends] += 1;
            try self.expandLarge(@intCast(index), base, generate and index < target_runs, by_ends);
        }
        if (generate) try self.generateDecoyRuns(target_runs);
        for (self.runs.items[item_runs..]) |run| {
            const source = self.large_runs.items[run.partner];
            try self.large_runs.append(allocator, .{ .forms = source.forms, .decoy_offset = source.decoy_offset });
        }

        // Output order and positions: targets, decoy inputs, then generated decoys by residues.
        var position: u64 = 0;
        for (self.large_runs.items[0..item_runs]) |*info| {
            info.first = position;
            position += info.forms;
        }
        var target_forms: u64 = 0;
        for (self.large_runs.items[0..target_runs]) |info| target_forms += info.forms;
        for (self.order.items) |run| {
            self.large_runs.items[run].first = position;
            position += self.large_runs.items[run].forms;
        }
        self.next_id += position;
        self.built.targets += target_forms;
        self.built.decoys += position - target_forms;
        self.collision_target = 0;
        if (self.runs.items.len > target_runs) self.flagCollisions(target_runs);

        const large = &self.large.?;
        large.real_runs = self.runs.items.len;
        large.item_runs = item_runs;
        if (large.emit) try large.startHanding() else self.endLarge();
    }

    /// Expands run `index` of a group built on scratch into its spools, counts it with its
    /// occurrences of each `ends` value, and with `with_decoy` orders its generated decoy's forms.
    fn expandLarge(self: *Iterator, index: u32, base: u64, with_decoy: bool, by_ends: [4]u64) !void {
        const allocator = self.space.allocator;
        const large = &self.large.?;
        const info = &self.large_runs.items[index];
        info.form_offset = large.forms.len;
        info.decoy_offset = large.decoys.len;
        large.run = index;
        large.run_start = self.forms.items.len;
        large.spilled = false;
        large.ordering_used = false;
        large.mirrored_used = false;
        large.with_decoy = with_decoy and large.emit;
        self.form_limit = large.run_start + self.space.tuning.group_forms;
        try self.expand(index, base);
        const run = &self.runs.items[index];
        if (run.single) {
            run.single = false;
            try self.forms.append(allocator, .{ .placement = .{}, .key = 0, .mass = base, .mask = run.ends_present });
        }
        const buffered = self.forms.items[large.run_start..];
        if (large.spilled) {
            try large.moveOut(self, buffered);
            self.forms.items.len = large.run_start;
            try large.finishRun(self);
        } else {
            // The forms fit: `expand` left them distinct and in placement order.
            for (buffered) |form| try large.keep(self, form);
            if (large.with_decoy and buffered.len > 0) {
                var source = run.*;
                source.forms_start = @intCast(large.run_start);
                source.forms_len = @intCast(buffered.len);
                try self.mirrorForms(source, 0, 0);
                for (self.forms.items[large.run_start + buffered.len ..]) |decoy| {
                    var bytes: [8 + FORM_BYTES]u8 = undefined;
                    std.mem.writeInt(u64, bytes[0..8], decoy.pair, .little);
                    const form = formBytes(bytes[8..], &decoy.placement, decoy.mass, decoy.mask);
                    _ = try large.decoys.add(&.{}, &.{bytes[0 .. 8 + form.len]});
                }
                for (self.forms.items[large.run_start..][0..buffered.len]) |target| {
                    var rank: [8]u8 = undefined;
                    std.mem.writeInt(u64, &rank, target.pair, .little);
                    _ = try large.ranks.add(&.{}, &.{&rank});
                }
            }
            self.forms.items.len = large.run_start;
        }
        run.forms_len = @intFromBool(info.forms > 0);
        try self.countLarge(info.*, by_ends);
    }

    /// Adds a run built on scratch to the counts, as `countOccurrences` does: each of its
    /// `by_ends` occurrences of an `ends` value with the forms that hold it.
    fn countLarge(self: *Iterator, info: LargeRun, by_ends: [4]u64) error{CounterOverflow}!void {
        const counts = &self.built;
        for (by_ends, info.held) |occurrences, held| {
            if (held == 0) continue;
            counts.occurrences += occurrences;
            const forms = std.math.mul(u64, occurrences, held) catch return error.CounterOverflow;
            counts.peptidoforms = std.math.add(u64, counts.peptidoforms, forms) catch return error.CounterOverflow;
        }
    }

    /// Hands out the next batch of the group built on scratch: up to `group_forms` forms read
    /// back into `forms`, under runs of their own after the group's; ends the group after its
    /// last.
    noinline fn nextBatch(self: *Iterator) !void {
        const allocator = self.space.allocator;
        const large = &self.large.?;
        const limit = self.space.tuning.group_forms;
        self.runs.items.len = large.real_runs;
        self.forms.clearRetainingCapacity();
        self.emission.clearRetainingCapacity();
        self.emit_at = 0;
        self.emit_form = 0;
        self.group_id = self.pair_base + large.position;
        while (self.forms.items.len < limit) {
            if (large.left == 0 and !try large.nextRun(self)) break;
            const real = self.runs.items[large.index];
            const take: u32 = @intCast(@min(large.left, limit - self.forms.items.len));
            var batch = real;
            batch.single = false;
            batch.forms_start = @intCast(self.forms.items.len);
            batch.forms_len = take;
            batch.first = @intCast(self.forms.items.len);
            try self.forms.ensureUnusedCapacity(allocator, take);
            for (0..take) |_| self.forms.appendAssumeCapacity(try large.readForm(self, real));
            try self.emission.append(allocator, @intCast(self.runs.items.len));
            try self.runs.append(allocator, batch);
            large.left -= take;
            large.position += take;
        }
        if (self.forms.items.len == 0) self.endLarge();
    }

    /// Frees the group built on scratch, its scratch counted in `scratch_bytes`.
    noinline fn endLarge(self: *Iterator) void {
        const large = &self.large.?;
        self.built.scratch_bytes += large.scratch.written - large.written_before;
        large.deinit();
        self.large = null;
    }

    /// Builds slice `index`, one peptide mass sorted on scratch, so that no part of it is held
    /// whole, as `CrowdedMass` describes.
    noinline fn buildCrowded(self: *Iterator, index: usize) !void {
        const space = self.space;
        const slice = space.slices.items[index];
        self.items.items.len = 0;
        self.clearSpools();
        self.pass_first = index;
        self.pass_end = index + 1;
        self.group_id = self.next_id;
        self.pair_base = self.next_id;
        self.group_base = slice.min;
        self.crowded = try CrowdedMass.init(space.allocator, space.scratch, space.tuning, self.named);
        try self.sortCrowded(slice);
        try self.scanCrowded(slice);
        if (self.named) try self.nameCrowded();
        try self.expandCrowded(slice.min);
        try self.pairCrowded();
        if (!self.named) return self.endCrowded();
        try self.large.?.startHanding();
        const crowded = &self.crowded.?;
        try crowded.occurrences.finish();
        try crowded.decoy_runs.finish();
        try crowded.flags.finish();
        crowded.disk = .{ .spool = &crowded.occurrences, .buffer = crowded.buffer(3) };
        crowded.run_reader = try crowded.runs.reader(0, crowded.buffer(0));
        crowded.decoy_run_reader = try crowded.decoy_runs.reader(0, crowded.buffer(1));
        crowded.flag_reader = try crowded.flags.reader(0, crowded.buffer(2));
        if (crowded.decoy_firsts) |*firsts| crowded.first_reader = try firsts.reader();
    }

    /// One pass over the proteins sorting every span occurrence of the slice's one mass.
    fn sortCrowded(self: *Iterator, slice: Slice) !void {
        const space = self.space;
        const crowded = &self.crowded.?;
        var spans = space.spansWithin(slice.min, slice.max);
        defer spans.deinit();
        var proteins = try ProteinReader.init(space);
        defer proteins.deinit();
        while (try proteins.next()) |stored| {
            if (stored.residues.len == 0) continue;
            try spans.prepare(stored.residues);
            var sorter = CrowdSorter{
                .sorter = &crowded.sorter,
                .mass = slice.min,
                .record = @intCast(stored.index),
                .protein = stored.residues,
                .role = stored.role,
                .initiator = spans.options.initiator_start,
                .ends_used = space.ends_used,
            };
            try eachSpan(&spans, space.definition.specificity, &sorter);
        }
    }

    /// Walks the sorted occurrences once: with output, each into `occurrences` and each spread's
    /// representative into a sort by record; each run, with its counts and spreads, into
    /// `scanned`.
    fn scanCrowded(self: *Iterator, slice: Slice) !void {
        const allocator = self.space.allocator;
        const crowded = &self.crowded.?;
        var sorted = try crowded.sorter.finish();
        defer sorted.deinit();
        var reader = try sorted.reader();
        defer reader.deinit();
        var names = crowded.newSorter();
        defer names.deinit();
        var scan: RunScan = .{};
        defer scan.peptide.deinit(allocator);
        var run_index: u64 = 0;
        var total: u64 = 0;
        while (try reader.next()) |record| {
            const len = (record.key.len - 10) / 2;
            const peptide = record.key[0 .. 2 * len + 2];
            if (scan.count == 0 or !std.mem.eql(u8, peptide, scan.peptide.items)) {
                if (scan.count > 0) {
                    try self.endScan(&scan, run_index, &names);
                    run_index += 1;
                }
                try scan.begin(allocator, peptide, crowded.occurrences.len);
            }
            const occurrence = DiskOccurrence{
                .record = std.mem.readInt(u32, record.key[2 * len + 2 ..][0..4], .big),
                .start = std.mem.readInt(u32, record.key[2 * len + 6 ..][0..4], .big),
                .len = @intCast(len),
                .ends = record.value[0],
                .role = @enumFromInt(record.value[1]),
            };
            scan.add(occurrence);
            total += 1;
            if (crowded.emit) {
                var bytes: [12]u8 = undefined;
                _ = try crowded.occurrences.add(&.{}, &.{occurrence.bytes(&bytes)});
            }
        }
        if (scan.count > 0) try self.endScan(&scan, run_index, &names);
        // The plan counted the mass's occurrences exactly.
        if (total != slice.spans) return error.PlanMismatch;
        if (crowded.emit) crowded.names = try names.finish();
    }

    /// Writes the scanned run `run_index` to `scanned`, with its spread for each set of `ends`
    /// values among its occurrences, and with output, each representative into `names`.
    fn endScan(self: *Iterator, scan: *const RunScan, run_index: u64, names: *spill.Sorter) !void {
        const allocator = self.space.allocator;
        const crowded = &self.crowded.?;
        crowded.spreads.clearRetainingCapacity();
        var spreads: u8 = 0;
        if (crowded.emit) {
            for (1..16) |mask| {
                if (mask & ~@as(usize, scan.ends_present) != 0) continue;
                const first = scan.first[mask];
                const spread = CrowdSpread{ .records = scan.records[mask], .first_record = first.record, .first_start = first.start, .first_len = first.len, .mask = @intCast(mask), .sources = scan.sources[mask] };
                try crowded.spreads.appendSlice(allocator, std.mem.asBytes(&spread));
                spreads += 1;
                var key: [13]u8 = undefined;
                std.mem.writeInt(u32, key[0..4], first.record, .big);
                std.mem.writeInt(u64, key[4..12], run_index, .big);
                key[12] = @intCast(mask);
                try names.add(&.{&key}, &.{});
            }
        }
        const run = CrowdRun{
            .occurrence_offset = scan.offset,
            .occurrences = scan.count,
            .by_ends = scan.by_ends,
            .residues_len = @intCast(scan.residues().len),
            .side = scan.peptide.items[0],
            .ends_present = scan.ends_present,
            .spreads = spreads,
        };
        try CrowdRecord.write(&crowded.record, allocator, run, scan.residues(), crowded.spreads.items);
        _ = try crowded.scanned.add(&.{}, &.{crowded.record.items});
    }

    /// Reads each spread's representative's record from the identifier spool, in one pass, and
    /// sorts their identifiers back by run and set of `ends` values.
    fn nameCrowded(self: *Iterator) !void {
        const space = self.space;
        const crowded = &self.crowded.?;
        var by_record = crowded.names.?;
        crowded.names = null;
        defer by_record.deinit();
        var reader = try by_record.reader();
        defer reader.deinit();
        var identifiers = try space.identifiers.?.reader(0, self.read_buffer);
        defer identifiers.deinit();
        var by_run = crowded.newSorter();
        defer by_run.deinit();
        // The record `identifiers` reads next, and the one read last, kept as its value and identifier.
        var next_record: u64 = 0;
        var named: ?u32 = null;
        var found: std.ArrayList(u8) = .empty;
        defer found.deinit(space.allocator);
        while (try reader.next()) |record| {
            const index = std.mem.readInt(u32, record.key[0..4], .big);
            if (named != index) {
                while (next_record < index) : (next_record += 1) _ = try identifiers.next() orelse return error.PlanMismatch;
                const stored = try identifiers.next() orelse return error.PlanMismatch;
                next_record += 1;
                found.clearRetainingCapacity();
                try found.appendSlice(space.allocator, stored.value[0..7]);
                try found.appendSlice(space.allocator, stored.key);
                named = index;
            }
            try by_run.add(&.{record.key[4..13]}, &.{found.items});
        }
        crowded.names = try by_run.finish();
    }

    /// Expands each scanned run, in output order, as the one run of the mass's `LargeGroup`: its
    /// forms, its generated decoy's, and their ranks to that group's spools; the run, with its
    /// forms, group position, and named spreads, to `runs`; each target's generated decoy run to
    /// `decoy_order`, sorted by the decoy's residues.
    fn expandCrowded(self: *Iterator, base: u64) !void {
        const space = self.space;
        const allocator = space.allocator;
        const crowded = &self.crowded.?;
        try crowded.scanned.finish();
        var scanned = try crowded.scanned.reader(0, crowded.buffer(0));
        defer scanned.deinit();
        var names: ?spill.Reader = if (crowded.names) |*sorted| try sorted.reader() else null;
        defer if (names) |*reader| reader.deinit();
        self.large = try LargeGroup.init(allocator, space.scratch, space.tuning, crowded.emit);
        const generate = space.decoys == .@"enzyme-reverse";
        var decoys = crowded.newSorter();
        defer decoys.deinit();
        var decoy_key: std.ArrayList(u8) = .empty;
        defer decoy_key.deinit(allocator);
        var position: u64 = 0;
        var run_index: u64 = 0;
        while (try scanned.next()) |stored| : (run_index += 1) {
            const record = CrowdRecord.parse(stored.value);
            var run = record.run;
            // The run alone, as `expandLarge` expands a run of a group.
            self.runs.clearRetainingCapacity();
            self.scratch.clearRetainingCapacity();
            self.forms.clearRetainingCapacity();
            try self.scratch.appendSlice(allocator, record.residues);
            try self.runs.append(allocator, .{
                .role = @enumFromInt(run.side),
                .start = 0,
                .len = 0,
                .offset = 0,
                .residues_len = run.residues_len,
                .prefix = prefixOf(record.residues),
                .ends_present = run.ends_present,
            });
            try self.large_runs.resize(allocator, 1);
            self.large_runs.items[0] = .{};
            const with_decoy = generate and run.side == @intFromEnum(inputs.Side.target);
            try self.expandLarge(0, base, with_decoy, run.by_ends);
            const info = self.large_runs.items[0];
            run.forms = info.forms;
            run.first = position;
            run.form_offset = info.form_offset;
            run.decoy_offset = info.decoy_offset;
            run.held = info.held;
            position += info.forms;
            if (run.side == @intFromEnum(inputs.Side.target)) self.built.targets += info.forms else self.built.decoys += info.forms;
            // The spreads with their representatives' records.
            crowded.spreads.clearRetainingCapacity();
            var walk = SpreadWalk{ .bytes = record.spreads };
            while (walk.next()) |found| {
                var spread = found.spread;
                const name = (try names.?.next()) orelse return error.PlanMismatch;
                if (std.mem.readInt(u64, name.key[0..8], .big) != run_index or name.key[8] != spread.mask) return error.PlanMismatch;
                const view = identifierView(name.value[0..7], name.value[7..]);
                spread.input = view.input;
                spread.ordinal = @intCast(view.ordinal);
                spread.role = @intFromEnum(view.role);
                spread.identifier_len = @intCast(view.identifier.len);
                try crowded.spreads.appendSlice(allocator, std.mem.asBytes(&spread));
                try crowded.spreads.appendSlice(allocator, view.identifier);
            }
            try CrowdRecord.write(&crowded.record, allocator, run, record.residues, crowded.spreads.items);
            _ = try crowded.runs.add(&.{}, &.{crowded.record.items});
            if (!with_decoy or info.forms == 0) continue;
            // The decoy's residues, as `DecoyRunOrder` orders them: I read as L, then the bytes.
            try decoy_key.resize(allocator, 2 * record.residues.len + 1);
            const raw = decoy_key.items[record.residues.len + 1 ..];
            writeDecoy(space.side, record.residues, raw);
            for (raw, decoy_key.items[0..record.residues.len]) |letter, *out| out.* = residue.foldLetter(letter);
            decoy_key.items[record.residues.len] = 0;
            try decoys.add(&.{decoy_key.items}, &.{crowded.record.items});
        }
        crowded.item_forms = position;
        if (generate) crowded.decoy_order = try decoys.finish();
    }

    /// Pairs the mass's decoys: its generated decoy runs in order, each placed after the item
    /// runs, flagged when its residues equal a target's, written to `decoy_runs`, and its group
    /// position sorted by its target's; or its decoy-input runs flagged the same way, in `flags`.
    fn pairCrowded(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const crowded = &self.crowded.?;
        try crowded.runs.finish();
        const generate = space.decoys == .@"enzyme-reverse";
        var targets = try crowded.runs.reader(0, crowded.buffer(0));
        defer targets.deinit();
        // Generated decoy runs from their sort, or the decoy-input runs after the targets.
        var by_decoy = crowded.decoy_order;
        crowded.decoy_order = null;
        defer if (by_decoy) |*sorted| sorted.deinit();
        var sorted_reader: ?spill.Reader = if (by_decoy) |*sorted| try sorted.reader() else null;
        defer if (sorted_reader) |*reader| reader.deinit();
        var inputs_reader: ?spill.SpoolReader = if (generate) null else try crowded.runs.reader(0, crowded.buffer(1));
        defer if (inputs_reader) |*reader| reader.deinit();
        var firsts = crowded.newSorter();
        defer firsts.deinit();
        var window = CollisionWindow{ .allocator = allocator, .exact = space.policy == .exact };
        defer window.deinit();
        var decoy_residues: std.ArrayList(u8) = .empty;
        defer decoy_residues.deinit(allocator);
        var position = crowded.item_forms;
        while (true) {
            const bytes = if (sorted_reader) |*reader| ((try reader.next()) orelse break).value else blk: {
                const stored = (try inputs_reader.?.next()) orelse break;
                break :blk stored.value;
            };
            const record = CrowdRecord.parse(bytes);
            var run = record.run;
            if (!generate and run.side == @intFromEnum(inputs.Side.target)) continue;
            const residues = if (generate) blk: {
                try decoy_residues.resize(allocator, record.residues.len);
                writeDecoy(space.side, record.residues, decoy_residues.items);
                break :blk decoy_residues.items;
            } else record.residues;
            const collision = run.forms > 0 and try window.collides(&targets, residues);
            if (collision) self.built.collisions += run.forms;
            if (!generate) {
                if (crowded.emit) _ = try crowded.flags.add(&.{}, &.{&.{@intFromBool(collision)}});
                continue;
            }
            self.built.decoys += run.forms;
            if (crowded.emit) {
                run.target_first = run.first;
                run.first = position;
                run.side = @intFromEnum(inputs.Side.decoy);
                run.collision = @intFromBool(collision);
                try CrowdRecord.write(&crowded.record, allocator, run, residues, record.spreads);
                _ = try crowded.decoy_runs.add(&.{}, &.{crowded.record.items});
                var key: [8]u8 = undefined;
                std.mem.writeInt(u64, &key, run.target_first, .big);
                var value: [8]u8 = undefined;
                std.mem.writeInt(u64, &value, position, .little);
                try firsts.add(&.{&key}, &.{&value});
            }
            position += run.forms;
        }
        self.next_id += position;
        if (generate and crowded.emit) crowded.decoy_firsts = try firsts.finish();
    }

    /// Hands out the next batch of the sorted mass: up to `group_forms` forms and `BATCH_RUNS`
    /// runs, each run's residues in `scratch` and its occurrences in `disk_runs`; ends the mass
    /// after its last.
    noinline fn nextCrowdedBatch(self: *Iterator) !void {
        const allocator = self.space.allocator;
        const crowded = &self.crowded.?;
        const limit = self.space.tuning.group_forms;
        self.runs.clearRetainingCapacity();
        self.forms.clearRetainingCapacity();
        self.emission.clearRetainingCapacity();
        self.scratch.clearRetainingCapacity();
        self.disk_runs.clearRetainingCapacity();
        self.identifiers.clearRetainingCapacity();
        crowded.names_at.clearRetainingCapacity();
        self.emit_at = 0;
        self.emit_form = 0;
        self.group_id = self.pair_base + crowded.position;
        while (self.forms.items.len < limit and self.runs.items.len < BATCH_RUNS) {
            if (crowded.left == 0 and !try self.nextCrowdedRun()) break;
            const record = CrowdRecord.parse(crowded.current.items);
            const run = record.run;
            const take: u32 = @intCast(@min(crowded.left, limit - self.forms.items.len));
            const disk_index: u32 = @intCast(self.disk_runs.items.len);
            var disk = DiskRun{ .offset = run.occurrence_offset, .count = run.occurrences, .by_ends = run.by_ends, .spreads = undefined, .reader = &crowded.disk };
            var walk = SpreadWalk{ .bytes = record.spreads };
            while (walk.next()) |found| {
                const spread = found.spread;
                disk.spreads[spread.mask] = .{
                    .records = spread.records,
                    .sources = sourcesFrom(spread.sources),
                    .first = .{ .record = spread.first_record, .start = spread.first_start, .end = spread.first_start + spread.first_len },
                    .holder = .{ .input = spread.input, .ordinal = spread.ordinal, .identifier = &.{}, .role = @enumFromInt(spread.role) },
                };
                try crowded.names_at.append(allocator, .{ .run = disk_index, .mask = spread.mask, .start = @intCast(self.identifiers.items.len), .len = @intCast(found.identifier.len) });
                try self.identifiers.appendSlice(allocator, found.identifier);
            }
            try self.disk_runs.append(allocator, disk);
            const offset = self.scratch.items.len;
            try self.scratch.appendSlice(allocator, record.residues);
            try self.forms.ensureUnusedCapacity(allocator, take);
            const forms_start = self.forms.items.len;
            for (0..take) |_| self.forms.appendAssumeCapacity(try self.readCrowdedForm(run));
            try self.emission.append(allocator, @intCast(self.runs.items.len));
            try self.runs.append(allocator, .{
                .role = @enumFromInt(run.side),
                .start = disk_index,
                .len = 0,
                .offset = @intCast(offset),
                .residues_len = run.residues_len,
                .prefix = prefixOf(record.residues),
                .ends_present = run.ends_present,
                .collision = run.collision != 0,
                .forms_start = @intCast(forms_start),
                .forms_len = take,
                .first = @intCast(forms_start),
            });
            crowded.left -= take;
            crowded.position += take;
        }
        // The batch's identifiers stop moving here.
        for (crowded.names_at.items) |name| self.disk_runs.items[name.run].spreads[name.mask].holder.identifier = self.identifiers.items[name.start..][0..name.len];
        if (self.forms.items.len == 0) self.endCrowded();
    }

    /// Starts the next run of the sorted mass with entries, its item runs first, then its
    /// generated decoy runs; false after the last.
    fn nextCrowdedRun(self: *Iterator) !bool {
        const allocator = self.space.allocator;
        const crowded = &self.crowded.?;
        while (true) {
            const stored = if (!crowded.decoy_stage) (try crowded.run_reader.?.next()) else (try crowded.decoy_run_reader.?.next());
            const found = stored orelse {
                if (crowded.decoy_stage) return false;
                crowded.decoy_stage = true;
                continue;
            };
            var record = CrowdRecord.parse(found.value);
            if (!crowded.decoy_stage and record.run.side == @intFromEnum(inputs.Side.decoy) and self.space.decoys == .none) {
                // A decoy-input run carries its collision flag in `flags`.
                const flag = (try crowded.flag_reader.?.next()) orelse return error.PlanMismatch;
                record.run.collision = flag.value[0];
            }
            if (record.run.forms == 0) continue;
            try CrowdRecord.write(&crowded.current, allocator, record.run, record.residues, record.spreads);
            crowded.left = record.run.forms;
            crowded.current_pair = NO_PAIR;
            if (crowded.decoy_stage) {
                crowded.current_pair = record.run.target_first;
                const large = &self.large.?;
                if (large.decoy_reader) |*reader| reader.deinit();
                large.decoy_reader = null;
                const size = self.space.tuning.spool_buffer;
                large.decoy_reader = try large.decoys.reader(record.run.decoy_offset, large.buffers[2 * size ..][0..size]);
            } else if (crowded.first_reader) |*reader| {
                if (record.run.side == @intFromEnum(inputs.Side.target)) {
                    const first = (try reader.next()) orelse return error.PlanMismatch;
                    if (std.mem.readInt(u64, first.key[0..8], .big) != record.run.first) return error.PlanMismatch;
                    crowded.current_pair = std.mem.readInt(u64, first.value[0..8], .little);
                }
            }
            return true;
        }
    }

    /// The current run's next form, its pair a group position.
    fn readCrowdedForm(self: *Iterator, run: CrowdRun) !Form {
        const crowded = &self.crowded.?;
        const large = &self.large.?;
        if (crowded.decoy_stage) {
            const record = (try large.decoy_reader.?.next()) orelse return error.PlanMismatch;
            var form = formFrom(record.value[8..]);
            form.pair = run.target_first + std.mem.readInt(u64, record.value[0..8], .little);
            return form;
        }
        var form = formFrom(((try large.form_reader.?.next()) orelse return error.PlanMismatch).value);
        if (crowded.current_pair != NO_PAIR) {
            const rank = (try large.rank_reader.?.next()) orelse return error.PlanMismatch;
            form.pair = crowded.current_pair + std.mem.readInt(u64, rank.value[0..8], .little);
        }
        return form;
    }

    /// Frees the sorted mass and its group, their scratch counted in `scratch_bytes`.
    noinline fn endCrowded(self: *Iterator) void {
        const crowded = &self.crowded.?;
        self.built.scratch_bytes += crowded.scratch.written - crowded.written_before;
        crowded.deinit();
        self.crowded = null;
        if (self.large) |*large| large.deinit();
        self.large = null;
        self.runs.clearRetainingCapacity();
        self.forms.clearRetainingCapacity();
        self.emission.clearRetainingCapacity();
        self.disk_runs.clearRetainingCapacity();
    }

    /// An entry of a sorted mass's batch: its occurrences read from scratch.
    fn diskEntry(self: *const Iterator, run: *const Run, index: u32) Entry {
        const form = &self.forms.items[run.forms_start + index];
        const disk = &self.disk_runs.items[run.start];
        var count: u64 = 0;
        for (disk.by_ends, 0..) |held, ends| count += if ((form.mask >> @intCast(ends)) & 1 != 0) held else 0;
        return .{
            .id = self.group_id + run.first + index,
            .role = run.role,
            .residues = self.residuesOf(run),
            .placement = form.placement,
            .mass = form.mass,
            .pair = if (form.pair == NO_PAIR) null else self.pair_base + form.pair,
            .collision = run.collision,
            .occurrences = .{ .items = &.{}, .mask = form.mask, .count = @intCast(count), .slice = self, .generation = self.slice, .disk = disk },
        };
    }

    /// Flags every decoy run of the group whose residues equal a target's under the identity
    /// policy, and counts its entries as collisions. Targets and decoys are both in peptide
    /// order, I read as L first: one pass over each finds every pair equal up to I and L.
    fn flagCollisions(self: *Iterator, target_runs: usize) void {
        if (self.order.items.len > 0) {
            for (self.order.items) |run| self.flagCollision(run, target_runs);
        } else {
            for (target_runs..self.runs.items.len) |run| self.flagCollision(@intCast(run), target_runs);
        }
    }

    /// The order of two runs' residues, I read as L: by prefix, then by residues.
    fn foldedOrder(self: *const Iterator, a: *const Run, b: *const Run) std.math.Order {
        if (a.prefix != b.prefix) return std.math.order(a.prefix, b.prefix);
        return identity.orderFolded(self.residuesOf(a), self.residuesOf(b));
    }

    /// Advances `collision_target` to the first target not below the decoy run, I read as L, and
    /// looks through the targets equal to it that far.
    fn flagCollision(self: *Iterator, run: u32, target_runs: usize) void {
        const candidate = &self.runs.items[run];
        if (candidate.forms_len == 0) return;
        const residues = self.residuesOf(candidate);
        const exact = self.space.policy == .exact;
        while (self.collision_target < target_runs and
            self.foldedOrder(&self.runs.items[self.collision_target], candidate) == .lt) self.collision_target += 1;
        var target = self.collision_target;
        while (target < target_runs) : (target += 1) {
            const target_run = &self.runs.items[target];
            if (self.foldedOrder(target_run, candidate) != .eq) break;
            const target_residues = self.residuesOf(target_run);
            if (target_run.forms_len == 0) continue;
            if (exact and !std.mem.eql(u8, target_residues, residues)) continue;
            candidate.collision = true;
            self.built.collisions += if (self.large != null) self.large_runs.items[run].forms else candidate.forms_len;
            return;
        }
    }
};

/// Calls `visitor.span(start, end, base)` for every span of the protein `spans` holds, its
/// peptide mass `base`, choosing the cursor once per protein so its steps inline.
inline fn eachSpan(spans: *const digest.Spans, specificity: cleavage.Specificity, visitor: anytype) !void {
    const running = spans.options.mass.?.running;
    switch (specificity) {
        .full => {
            var cursor = try spans.massWindowCursor();
            while (cursor.next()) |span| try visitor.span(span.start, span.end, running[span.end] - running[span.start] + mass.WATER);
        },
        .none => {
            var cursor = try spans.massEndCursor();
            while (cursor.next()) |starts| {
                const top = running[starts.end] + mass.WATER;
                for (starts.first..starts.last + 1) |start| try visitor.span(start, starts.end, top - running[start]);
            }
        },
        .semi => {
            var cursor = try spans.massSiteCursor();
            while (cursor.next()) |run| {
                if (run.by_start) {
                    const from = running[run.anchor];
                    for (run.first..run.last + 1) |end| try visitor.span(run.anchor, end, running[end] - from + mass.WATER);
                } else {
                    const top = running[run.anchor] + mass.WATER;
                    for (run.first..run.last + 1) |start| try visitor.span(start, run.anchor, top - running[start]);
                }
            }
        },
    }
}

/// One stored record as a pass reads it: its place in reading order, residues, and input role.
const Stored = struct {
    index: usize,
    residues: []const u8,
    role: inputs.Role,
};

/// Reads the stored records in order, from the proteins in memory or the protein spool; spooled
/// residues borrow the reader until the next call.
const ProteinReader = struct {
    space: *const Space,
    index: usize = 0,
    spooled: ?spill.SpoolReader = null,
    buffer: []u8 = &.{},

    fn init(space: *const Space) !ProteinReader {
        var reader = ProteinReader{ .space = space };
        if (space.layout == .arena) {
            reader.buffer = try space.allocator.alloc(u8, SPOOL_BUFFER);
            errdefer space.allocator.free(reader.buffer);
            reader.spooled = try space.proteins.?.reader(0, reader.buffer);
        }
        return reader;
    }

    fn deinit(self: *ProteinReader) void {
        if (self.spooled) |*spooled| spooled.deinit();
        self.space.allocator.free(self.buffer);
    }

    fn next(self: *ProteinReader) !?Stored {
        const index = self.index;
        if (index == self.space.stored) return null;
        self.index += 1;
        if (self.spooled) |*spooled| {
            const found = try spooled.next() orelse return error.PlanMismatch;
            return .{ .index = index, .residues = found.key, .role = @enumFromInt(found.value[0]) };
        }
        return .{ .index = index, .residues = self.space.sequence(index), .role = self.space.records.items[index].role };
    }
};

/// The planning pass over one protein: every span into its bin, and its forms counted.
const PlanCounter = struct {
    space: *Space,
    spans: *const digest.Spans,
    placer: *mods.Placer,
    form_counter: *mods.Counter,
    protein_len: usize,
    histogram: ?[]u64,
    /// With spooled proteins: each bin's residues, which slices are packed by too.
    residue_histogram: ?[]u64,
    count_forms: bool,

    fn span(self: *PlanCounter, start: usize, end: usize, base: u64) !void {
        const space = self.space;
        if (end - start > MAX_PEPTIDE_LEN) return error.PeptideTooLong;
        // Slices hold every span in the window; one whose forms all miss the mass bounds gives
        // no entry.
        if (self.histogram) |histogram| histogram[binOf(base)] += 1;
        if (self.residue_histogram) |residues| residues[binOf(base)] += end - start;
        if (!self.count_forms) return;
        const window = cleavage.Window{ .start = start, .end = end, .missed = 0 };
        const forms: u64 = if (space.single_form) 1 else if (space.every_form) (try self.form_counter.countSpan(spanContext(self.spans, window, self.protein_len))).forms else blk: {
            try self.placer.select(spanContext(self.spans, window, self.protein_len));
            break :blk try self.placer.countWithin(base, space.entry_min, space.entry_max);
        };
        if (forms == 0) return;
        space.plan_counts.occurrences += 1;
        space.plan_counts.peptidoforms = std.math.add(u64, space.plan_counts.peptidoforms, forms) catch return error.CounterOverflow;
    }
};

/// The width of the parts of `low` to `high`, as a shift: at most `1 << PART_BITS` of them, or
/// `1 << WIDE_PART_BITS` for a range wider than a linear bin.
fn partShift(low: u64, high: u64) u6 {
    const most: u7 = if (high - low >= 1 << BIN_SHIFT) WIDE_PART_BITS else PART_BITS;
    const bits: u7 = 64 - @as(u7, @clz(high - low));
    return if (bits > most) @intCast(bits - most) else 0;
}

/// The part counts of one divided range: span occurrences per part of `1 << shift` peptide
/// masses from `low`, and their residues with spooled proteins.
const Division = struct {
    low: u64,
    high: u64,
    shift: u6,
    parts: []u64,
    residues: []u64,
};

/// The part counts of crowded bins counted in one pass, a slot each, and the slot of each bin.
const CrowdedBins = struct {
    /// Per slot: its bin, range, and part width; its counts are slot `i` of `parts` and
    /// `residues`, `PART_COUNT` each.
    bins: []Division,
    parts: []u64,
    residues: []u64,
    len: usize = 0,
    /// The slot of each linear bin counted, `NO_SLOT` for the others.
    slots: []u16,

    const NO_SLOT = std.math.maxInt(u16);

    fn init(allocator: std.mem.Allocator, count: usize, with_residues: bool) !CrowdedBins {
        std.debug.assert(count > 0 and count < NO_SLOT);
        const bins = try allocator.alloc(Division, count);
        errdefer allocator.free(bins);
        const parts = try allocator.alloc(u64, count * PART_COUNT);
        errdefer allocator.free(parts);
        const residues = try allocator.alloc(u64, if (with_residues) count * PART_COUNT else 0);
        errdefer allocator.free(residues);
        const slots = try allocator.alloc(u16, LINEAR_BINS);
        @memset(slots, NO_SLOT);
        return .{ .bins = bins, .parts = parts, .residues = residues, .slots = slots };
    }

    fn deinit(self: *CrowdedBins, allocator: std.mem.Allocator) void {
        allocator.free(self.bins);
        allocator.free(self.parts);
        allocator.free(self.residues);
        allocator.free(self.slots);
    }

    fn clear(self: *CrowdedBins) void {
        for (self.bins[0..self.len]) |counted| self.slots[binOf(counted.low)] = NO_SLOT;
        self.len = 0;
    }

    fn add(self: *CrowdedBins, bin: usize, low: u64, high: u64, shift: u6) void {
        const slot = self.len;
        const part_count: usize = @intCast(((high - low) >> shift) + 1);
        const parts = self.parts[slot * PART_COUNT ..][0..part_count];
        @memset(parts, 0);
        const residues = if (self.residues.len == 0) self.residues else self.residues[slot * PART_COUNT ..][0..part_count];
        @memset(residues, 0);
        self.bins[slot] = .{ .low = low, .high = high, .shift = shift, .parts = parts, .residues = residues };
        self.slots[bin] = @intCast(slot);
        self.len += 1;
    }

    fn slotOf(self: *const CrowdedBins, bin: usize) ?usize {
        if (bin >= LINEAR_BINS or self.slots[bin] == NO_SLOT) return null;
        return self.slots[bin];
    }

    fn division(self: *const CrowdedBins, slot: usize) Division {
        return self.bins[slot];
    }
};

/// The counting pass of crowded bins over one protein: every span of a bin counted into its
/// part, the spans of the bins between passed over.
const CrowdedCounter = struct {
    crowded_bins: *CrowdedBins,

    inline fn span(self: *CrowdedCounter, start: usize, end: usize, base: u64) !void {
        const slot = self.crowded_bins.slots[binOf(base)];
        if (slot == CrowdedBins.NO_SLOT) return;
        const division = self.crowded_bins.bins[slot];
        const part: usize = @intCast((base - division.low) >> division.shift);
        division.parts[part] += 1;
        if (division.residues.len != 0) division.residues[part] += end - start;
    }
};

/// The counting pass of a divided bin over one protein: every span into its part, with its
/// residues when `residues` is not empty.
const PartCounter = struct {
    parts: []u64,
    residues: []u64,
    low: u64,
    shift: u6,

    inline fn span(self: *PartCounter, start: usize, end: usize, base: u64) !void {
        const part: usize = @intCast((base - self.low) >> self.shift);
        self.parts[part] += 1;
        if (self.residues.len != 0) self.residues[part] += end - start;
    }
};

/// The collecting pass of a slice over one protein: every span into its bucket.
const Collector = struct {
    iterator: *Iterator,
    slice: Slice,
    buckets: usize,
    offset: u32,
    protein: []const u8,
    role: inputs.Side,
    initiator: bool,

    inline fn span(self: *Collector, start: usize, end: usize, base: u64) !void {
        const iterator = self.iterator;
        const slice = self.slice;
        const bucket = bucketOf(slice, base);
        // The plan counted every bucket exactly; a span outside them is a defect.
        if (bucket >= self.buckets or iterator.cursors[bucket] == iterator.starts[bucket + 1]) return error.PlanMismatch;
        const protein_n = cleavage.startsProtein(start, self.initiator);
        const protein_c = end == self.protein.len;
        iterator.items.items[iterator.cursors[bucket]] = .{
            .key = itemKey(@intCast(base - bucketLow(slice, bucket)), self.role, self.protein[start..end]),
            .offset = self.offset + @as(u32, @intCast(start)),
            .len = @intCast(end - start),
            .ends = (@as(u8, @intFromBool(protein_n)) | @as(u8, @intFromBool(protein_c)) << 1) & iterator.space.ends_used,
        };
        iterator.cursors[bucket] += 1;
    }
};

/// A pass over one protein with spooled proteins: every span's header and residues into the
/// arena for the pass's first slice, or to its slice's spool.
const Distributor = struct {
    iterator: *Iterator,
    slices: []const Slice,
    record: u32,
    protein: []const u8,
    role: inputs.Role,
    initiator: bool,

    inline fn span(self: *Distributor, start: usize, end: usize, base: u64) !void {
        const iterator = self.iterator;
        // The plan's slices hold every span of the pass; a span outside them is a defect.
        var at: usize = iterator.slice_of[binOf(base)];
        if (at & DIVIDED != 0) {
            at &= ~@as(usize, DIVIDED);
            while (at < iterator.pass_end and self.slices[at].max < base) at += 1;
        }
        if (at < iterator.pass_first or at >= iterator.pass_end or base < self.slices[at].min or base > self.slices[at].max) return error.PlanMismatch;
        const protein_n = cleavage.startsProtein(start, self.initiator);
        const protein_c = end == self.protein.len;
        const ends = (@as(u8, @intFromBool(protein_n)) | @as(u8, @intFromBool(protein_c)) << 1) & iterator.space.ends_used;
        const residues = self.protein[start..end];
        const len = HEADER_BYTES + residues.len;
        const out = if (at == iterator.pass_first) blk: {
            const arena = &iterator.arena;
            if (arena.unusedCapacitySlice().len < len) return error.PlanMismatch;
            arena.items.len += len;
            break :blk arena.items[arena.items.len - len ..];
        } else blk: {
            const log = &iterator.spools.items[at - iterator.pass_first - 1].?;
            if (len > log.buffer.len) {
                var header: [HEADER_BYTES]u8 = undefined;
                writeHeader(&header, base, self.record, @intCast(start), @intCast(residues.len), ends, self.role);
                try log.append(&header);
                return log.append(residues);
            }
            break :blk try log.writable(len);
        };
        writeHeader(out[0..HEADER_BYTES], base, self.record, @intCast(start), @intCast(residues.len), ends, self.role);
        @memcpy(out[HEADER_BYTES..], residues);
    }
};

/// The occurrences of one distinct peptide in the current group, or a generated decoy's.
const Run = struct {
    role: inputs.Side,
    /// The run's items in the slice; a generated decoy's are its target's.
    start: u32,
    len: u32,
    /// Residues in the group's scratch: each peptide's copied there once from the store, which
    /// holds them in protein order, not mass order.
    offset: u32,
    residues_len: u16,
    /// The first four residues, I read as L, as `prefixOf` packs them.
    prefix: u32,
    /// One form, without a placement, at the peptide mass, held by every occurrence: no record
    /// in `forms`.
    single: bool = false,
    /// The `ends` values among the run's items, a bit each.
    ends_present: u8,
    collision: bool = false,
    /// The run's forms in `forms`, unless `single`.
    forms_start: u32 = 0,
    /// Zero when every form misses the mass bounds: the peptide is not in the space.
    forms_len: u32 = 0,
    /// A generated decoy's target run, or a target's generated decoy run.
    partner: u32 = NO_PARTNER,
    /// The group position of the run's first entry.
    first: u32 = 0,
    /// Some form's placement is too wide for a packed key (`WIDE_KEY`).
    wide: bool = false,
};

/// One form of a run with more than the plain one, pending output.
const Form = struct {
    placement: Placement,
    /// `placementKey` of the placement.
    key: u64,
    mass: u64,
    /// The `ends` values of the run's items that hold this form, a bit each.
    mask: u8,
    /// The group position of a generated decoy's target or a target's decoy: 64-bit, since a
    /// group built on scratch has no bound on its entries.
    pair: u64 = NO_PAIR,
};

const NO_PARTNER = std.math.maxInt(u32);
const NO_PAIR = std.math.maxInt(u64);

/// One run of a group built on scratch: its distinct forms, a generated decoy run its target's,
/// the group position of its first entry, where its forms start in the form spool and its
/// generated decoy's in the decoy spool, and how many of its forms hold each `ends` value.
const LargeRun = struct {
    forms: u64 = 0,
    first: u64 = 0,
    form_offset: u64 = 0,
    decoy_offset: u64 = 0,
    held: [4]u64 = @splat(0),
};

/// A group whose forms passed `group_forms` in memory, built again one run at a time and handed
/// out in batches of at most `group_forms`. `forms` holds each run's distinct forms in placement
/// order, run after run in output order; `decoys` each generated decoy's forms in placement
/// order, with their target form's index; `ranks` each target form's decoy rank, in target
/// order. A run's forms past the buffer are ordered by `ordering` when they do not come in
/// placement order, and its decoy's by `mirrored`, then ranked by target index on scratch.
/// Without output (`Iterator.finish`) nothing but counts is kept.
const LargeGroup = struct {
    allocator: std.mem.Allocator,
    scratch: *spill.Scratch,
    tuning: Tuning,
    emit: bool,
    /// The scratch written before the group, so that `scratch_bytes` counts what it writes.
    written_before: u64,
    forms: spill.Spool,
    decoys: spill.Spool,
    ranks: spill.Spool,
    /// Made on first use and kept for every run after, each finished empty; whether the current
    /// run put records in the first two.
    ordering: ?spill.Sorter = null,
    mirrored: ?spill.Sorter = null,
    ranking: ?spill.Sorter = null,
    ordering_used: bool = false,
    mirrored_used: bool = false,
    /// The run being expanded, where its forms start in `Iterator.forms`, whether some passed
    /// the buffer, whether they come in placement order, and whether its decoy is generated.
    run: u32 = 0,
    run_start: usize = 0,
    spilled: bool = false,
    ordered: bool = true,
    with_decoy: bool = false,
    /// Handing out: the runs of the group itself, those before its generated decoy runs, the
    /// stage, the next run of it to start, the current run, its forms not yet handed out, and
    /// the group position of the next entry.
    real_runs: usize = 0,
    item_runs: usize = 0,
    decoy_stage: bool = false,
    next: usize = 0,
    index: usize = 0,
    left: u64 = 0,
    position: u64 = 0,
    buffers: []u8 = &.{},
    form_reader: ?spill.SpoolReader = null,
    rank_reader: ?spill.SpoolReader = null,
    decoy_reader: ?spill.SpoolReader = null,

    fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch, tuning: Tuning, emit: bool) !LargeGroup {
        var forms = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer forms.deinit();
        var decoys = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer decoys.deinit();
        const ranks = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        return .{ .allocator = allocator, .scratch = scratch, .tuning = tuning, .emit = emit, .written_before = scratch.written, .forms = forms, .decoys = decoys, .ranks = ranks };
    }

    fn deinit(self: *LargeGroup) void {
        if (self.form_reader) |*reader| reader.deinit();
        if (self.rank_reader) |*reader| reader.deinit();
        if (self.decoy_reader) |*reader| reader.deinit();
        if (self.ordering) |*ordering| ordering.deinit();
        if (self.mirrored) |*mirrored| mirrored.deinit();
        if (self.ranking) |*ranking| ranking.deinit();
        self.forms.deinit();
        self.decoys.deinit();
        self.ranks.deinit();
        self.allocator.free(self.buffers);
    }

    /// A sorter of `tuning.sort_bytes` in `slot`, made on first use.
    fn sorter(self: *LargeGroup, slot: *?spill.Sorter) *spill.Sorter {
        if (slot.* == null) {
            var made = spill.Sorter.init(self.allocator, self.scratch);
            made.capacity = self.tuning.sort_bytes;
            slot.* = made;
        }
        return &slot.*.?;
    }

    /// Moves forms of the current run out of `Iterator.forms`: kept in order, or into
    /// `ordering` to be ordered.
    fn moveOut(self: *LargeGroup, iterator: *Iterator, forms: []const Form) !void {
        if (self.ordered) {
            for (forms) |form| try self.keep(iterator, form);
            return;
        }
        const ordering = self.sorter(&self.ordering);
        self.ordering_used = true;
        for (forms) |form| {
            var key: [PLACEMENT_BYTES]u8 = undefined;
            var value: [9]u8 = undefined;
            std.mem.writeInt(u64, value[0..8], form.mass, .little);
            value[8] = form.mask;
            try ordering.add(&.{placementBytes(&key, &form.placement)}, &.{&value});
        }
    }

    /// Keeps the current run's next distinct form, in placement order: counts it, writes it to
    /// `forms`, and once the run passed the buffer, its decoy form to `mirrored`.
    fn keep(self: *LargeGroup, iterator: *Iterator, form: Form) !void {
        const info = &iterator.large_runs.items[self.run];
        const index = info.forms;
        info.forms += 1;
        for (&info.held, 0..) |*held, ends| held.* += (form.mask >> @intCast(ends)) & 1;
        if (!self.emit) return;
        var bytes: [FORM_BYTES]u8 = undefined;
        _ = try self.forms.add(&.{}, &.{formBytes(&bytes, &form.placement, form.mass, form.mask)});
        if (!(self.spilled and self.with_decoy)) return;
        const run = iterator.runs.items[self.run];
        const decoy = mirror(form.placement, run.residues_len, iterator.space.side);
        var key: [PLACEMENT_BYTES]u8 = undefined;
        var value: [17]u8 = undefined;
        std.mem.writeInt(u64, value[0..8], index, .little);
        std.mem.writeInt(u64, value[8..16], form.mass, .little);
        value[16] = form.mask;
        self.mirrored_used = true;
        try self.sorter(&self.mirrored).add(&.{placementBytes(&key, &decoy)}, &.{&value});
    }

    /// Ends the current run once it passed the buffer: its ordered forms kept, equal ones merged,
    /// then its decoy's forms written in placement order and each target form's rank in target
    /// order.
    fn finishRun(self: *LargeGroup, iterator: *Iterator) !void {
        if (self.ordering_used) {
            self.ordering_used = false;
            var sorted = try self.ordering.?.finish();
            defer sorted.deinit();
            var reader = try sorted.reader();
            defer reader.deinit();
            var pending: ?Form = null;
            while (try reader.next()) |record| {
                const form = Form{ .placement = placementFrom(record.key), .key = 0, .mass = std.mem.readInt(u64, record.value[0..8], .little), .mask = record.value[8] };
                if (pending) |*kept| {
                    if (Placement.order(&kept.placement, &form.placement) == .eq) {
                        kept.mask |= form.mask;
                        continue;
                    }
                    try self.keep(iterator, kept.*);
                }
                pending = form;
            }
            if (pending) |kept| try self.keep(iterator, kept);
        }
        if (self.mirrored_used) {
            self.mirrored_used = false;
            var sorted = try self.mirrored.?.finish();
            defer sorted.deinit();
            var reader = try sorted.reader();
            defer reader.deinit();
            const by_target = self.sorter(&self.ranking);
            var rank: u64 = 0;
            while (try reader.next()) |record| : (rank += 1) {
                var bytes: [8 + FORM_BYTES]u8 = undefined;
                @memcpy(bytes[0..8], record.value[0..8]);
                const placement_value = placementFrom(record.key);
                const form = formBytes(bytes[8..], &placement_value, std.mem.readInt(u64, record.value[8..16], .little), record.value[16]);
                _ = try self.decoys.add(&.{}, &.{bytes[0 .. 8 + form.len]});
                var key: [8]u8 = undefined;
                std.mem.writeInt(u64, &key, std.mem.readInt(u64, record.value[0..8], .little), .big);
                var value: [8]u8 = undefined;
                std.mem.writeInt(u64, &value, rank, .little);
                try by_target.add(&.{&key}, &.{&value});
            }
            var ranked = try by_target.finish();
            defer ranked.deinit();
            var ranks = try ranked.reader();
            defer ranks.deinit();
            while (try ranks.next()) |record| _ = try self.ranks.add(&.{}, &.{record.value});
        }
    }

    /// Ends writing and opens the readers that hand the group out.
    fn startHanding(self: *LargeGroup) !void {
        try self.forms.finish();
        try self.decoys.finish();
        try self.ranks.finish();
        self.buffers = try self.allocator.alloc(u8, 3 * self.tuning.spool_buffer);
        const size = self.tuning.spool_buffer;
        self.form_reader = try self.forms.reader(0, self.buffers[0..size]);
        self.rank_reader = try self.ranks.reader(0, self.buffers[size..][0..size]);
    }

    /// Starts the next run with entries, targets and decoy inputs first, then generated decoys
    /// in `Iterator.order`; false after the last.
    fn nextRun(self: *LargeGroup, iterator: *const Iterator) !bool {
        while (true) {
            if (!self.decoy_stage and self.next == self.item_runs) {
                self.decoy_stage = true;
                self.next = 0;
            }
            if (self.decoy_stage and self.next == iterator.order.items.len) return false;
            self.index = if (self.decoy_stage) iterator.order.items[self.next] else self.next;
            self.next += 1;
            const info = iterator.large_runs.items[self.index];
            if (info.forms == 0) continue;
            self.left = info.forms;
            if (self.decoy_stage) {
                if (self.decoy_reader) |*reader| reader.deinit();
                self.decoy_reader = null;
                const size = self.tuning.spool_buffer;
                self.decoy_reader = try self.decoys.reader(info.decoy_offset, self.buffers[2 * size ..][0..size]);
            }
            return true;
        }
    }

    /// The current run's next form, its pair a group position.
    fn readForm(self: *LargeGroup, iterator: *const Iterator, run: Run) !Form {
        if (self.decoy_stage) {
            const record = (try self.decoy_reader.?.next()).?;
            var form = formFrom(record.value[8..]);
            form.pair = iterator.large_runs.items[run.partner].first + std.mem.readInt(u64, record.value[0..8], .little);
            return form;
        }
        var form = formFrom((try self.form_reader.?.next()).?.value);
        if (run.partner != NO_PARTNER) {
            const rank = (try self.rank_reader.?.next()).?;
            form.pair = iterator.large_runs.items[run.partner].first + std.mem.readInt(u64, rank.value[0..8], .little);
        }
        return form;
    }
};

/// Bytes a placement's marks take as `placementBytes` writes them, and a form as `formBytes`.
const PLACEMENT_BYTES = 3 * Placement.capacity;
const FORM_BYTES = 9 + PLACEMENT_BYTES;

/// A placement's marks as bytes whose order is `Placement.order`: each slot big-endian, then
/// its id.
fn placementBytes(out: *[PLACEMENT_BYTES]u8, placement_value: *const Placement) []const u8 {
    for (placement_value.slots[0..placement_value.len], placement_value.ids[0..placement_value.len], 0..) |slot, id, at| {
        std.mem.writeInt(u16, out[3 * at ..][0..2], slot, .big);
        out[3 * at + 2] = id;
    }
    return out[0 .. 3 * placement_value.len];
}

fn placementFrom(bytes: []const u8) Placement {
    var result: Placement = .{};
    var at: usize = 0;
    while (at < bytes.len) : (at += 3) result.push(std.mem.readInt(u16, bytes[at..][0..2], .big), bytes[at + 2]);
    return result;
}

/// A form as the spools of a group built on scratch hold it: its mass, little-endian, its
/// `ends` mask, then its marks as `placementBytes` writes them.
fn formBytes(out: []u8, placement_value: *const Placement, form_mass: u64, mask: u8) []const u8 {
    std.mem.writeInt(u64, out[0..8], form_mass, .little);
    out[8] = mask;
    const marks = placementBytes(out[9..][0..PLACEMENT_BYTES], placement_value);
    return out[0 .. 9 + marks.len];
}

fn formFrom(bytes: []const u8) Form {
    const placement_value = placementFrom(bytes[9..]);
    return .{ .placement = placement_value, .key = placementKey(&placement_value), .mass = std.mem.readInt(u64, bytes[0..8], .little), .mask = bytes[8] };
}

// --- Masses sorted on scratch ---

/// Bytes one occurrence takes in `CrowdedMass.occurrences`: a spool record of an empty key and a
/// 12-byte value, framed by two one-byte lengths.
const OCCURRENCE_RECORD = 14;

/// The runs one batch of a sorted peptide mass holds at most, whatever their forms.
const BATCH_RUNS = 1024;

/// One occurrence of a peptide mass sorted on scratch.
const DiskOccurrence = struct {
    record: u32,
    start: u32,
    len: u16,
    ends: u8,
    role: inputs.Role,

    fn bytes(self: DiskOccurrence, out: *[12]u8) []const u8 {
        std.mem.writeInt(u32, out[0..4], self.record, .little);
        std.mem.writeInt(u32, out[4..8], self.start, .little);
        std.mem.writeInt(u16, out[8..10], self.len, .little);
        out[10] = self.ends;
        out[11] = @intFromEnum(self.role);
        return out;
    }

    fn from(value: []const u8) DiskOccurrence {
        return .{
            .record = std.mem.readInt(u32, value[0..4], .little),
            .start = std.mem.readInt(u32, value[4..8], .little),
            .len = std.mem.readInt(u16, value[8..10], .little),
            .ends = value[10],
            .role = @enumFromInt(value[11]),
        };
    }
};

/// Reads `CrowdedMass.occurrences` at any record: one reader shared by every entry of a batch,
/// moved when an entry reads elsewhere.
const DiskReader = struct {
    spool: *const spill.Spool,
    buffer: []u8,
    reader: ?spill.SpoolReader = null,
    /// The offset the reader reads next.
    at: u64 = 0,

    fn deinit(self: *DiskReader) void {
        if (self.reader) |*reader| reader.deinit();
        self.reader = null;
    }

    fn read(self: *DiskReader, offset: u64) !DiskOccurrence {
        if (self.reader == null or self.at != offset) {
            self.deinit();
            self.reader = try self.spool.reader(offset, self.buffer);
        }
        const record = try self.reader.?.next() orelse return error.PlanMismatch;
        self.at = offset + OCCURRENCE_RECORD;
        return DiskOccurrence.from(record.value);
    }
};

/// A run of a batch of a sorted peptide mass: where its occurrences are, how many hold each
/// `ends` value, and their spread for each set of those values its forms can hold.
const DiskRun = struct {
    offset: u64,
    count: u64,
    by_ends: [4]u64,
    spreads: [16]Spread,
    reader: *DiskReader,
};

/// A run of a sorted peptide mass as the mass's spools hold it: its residues follow, then
/// `spreads` records of `CrowdSpread`, each followed by its identifier.
const CrowdRun = extern struct {
    /// Its first occurrence's offset in `CrowdedMass.occurrences`, their count, and how many
    /// hold each `ends` value.
    occurrence_offset: u64,
    occurrences: u64,
    by_ends: [4]u64,
    /// As `LargeRun` has them, once expanded; for a generated decoy run, its target's, and the
    /// target's group position.
    forms: u64 = 0,
    first: u64 = 0,
    form_offset: u64 = 0,
    decoy_offset: u64 = 0,
    held: [4]u64 = .{ 0, 0, 0, 0 },
    target_first: u64 = 0,
    residues_len: u16,
    side: u8,
    ends_present: u8,
    spreads: u8 = 0,
    collision: u8 = 0,
};

/// The spread of a run's occurrences that hold one set of `ends` values, `mask`, and its
/// representative's record, once named.
const CrowdSpread = extern struct {
    records: u64,
    first_record: u32,
    first_start: u32,
    ordinal: u32 = 0,
    input: u16 = 0,
    identifier_len: u16 = 0,
    first_len: u16,
    mask: u8,
    sources: u8,
    role: u8 = 0,
};

/// A run record of a sorted peptide mass, borrowing its bytes.
const CrowdRecord = struct {
    run: CrowdRun,
    residues: []const u8,
    /// Its spreads and their identifiers, as written.
    spreads: []const u8,

    fn parse(bytes: []const u8) CrowdRecord {
        const run = std.mem.bytesToValue(CrowdRun, bytes[0..@sizeOf(CrowdRun)]);
        return .{ .run = run, .residues = bytes[@sizeOf(CrowdRun)..][0..run.residues_len], .spreads = bytes[@sizeOf(CrowdRun) + run.residues_len ..] };
    }

    /// Writes a record of `run`, `residues`, and `spreads` into `out`, which it clears.
    fn write(out: *std.ArrayList(u8), allocator: std.mem.Allocator, run: CrowdRun, residues: []const u8, spreads: []const u8) !void {
        out.clearRetainingCapacity();
        try out.appendSlice(allocator, std.mem.asBytes(&run));
        try out.appendSlice(allocator, residues);
        try out.appendSlice(allocator, spreads);
    }
};

/// Walks the spreads of a `CrowdRecord`: each record and its identifier.
const SpreadWalk = struct {
    bytes: []const u8,

    fn next(self: *SpreadWalk) ?struct { spread: CrowdSpread, identifier: []const u8 } {
        if (self.bytes.len == 0) return null;
        const spread = std.mem.bytesToValue(CrowdSpread, self.bytes[0..@sizeOf(CrowdSpread)]);
        const identifier = self.bytes[@sizeOf(CrowdSpread)..][0..spread.identifier_len];
        self.bytes = self.bytes[@sizeOf(CrowdSpread) + spread.identifier_len ..];
        return .{ .spread = spread, .identifier = identifier };
    }
};

/// The targets of a sorted mass whose residues, I read as L, equal those of the decoy being
/// flagged. Decoys come in that order and the targets are read from `runs` in it too, so each
/// target is read once; the window holds the I/L variants of one sequence.
const CollisionWindow = struct {
    allocator: std.mem.Allocator,
    exact: bool,
    /// The residues the window was found for, and its targets with entries, one after another.
    key: std.ArrayList(u8) = .empty,
    residues: std.ArrayList(u8) = .empty,
    lens: std.ArrayList(u16) = .empty,
    found: bool = false,
    /// The next target, read but not yet passed, and whether the targets ended.
    pending: std.ArrayList(u8) = .empty,
    has_pending: bool = false,
    ended: bool = false,

    fn deinit(self: *CollisionWindow) void {
        self.key.deinit(self.allocator);
        self.residues.deinit(self.allocator);
        self.lens.deinit(self.allocator);
        self.pending.deinit(self.allocator);
    }

    /// The next target's record, or null after the last target.
    fn peek(self: *CollisionWindow, targets: *spill.SpoolReader) !?CrowdRecord {
        if (!self.has_pending) {
            if (self.ended) return null;
            const stored = try targets.next() orelse {
                self.ended = true;
                return null;
            };
            const record = CrowdRecord.parse(stored.value);
            if (record.run.side != @intFromEnum(inputs.Side.target)) {
                self.ended = true;
                return null;
            }
            self.pending.clearRetainingCapacity();
            try self.pending.appendSlice(self.allocator, stored.value);
            self.has_pending = true;
        }
        return CrowdRecord.parse(self.pending.items);
    }

    /// Whether `residues` equal some target's with entries under the identity policy.
    fn collides(self: *CollisionWindow, targets: *spill.SpoolReader, residues: []const u8) !bool {
        if (!self.found or identity.orderFolded(self.key.items, residues) != .eq) {
            self.key.clearRetainingCapacity();
            try self.key.appendSlice(self.allocator, residues);
            self.residues.clearRetainingCapacity();
            self.lens.clearRetainingCapacity();
            self.found = true;
            while (try self.peek(targets)) |target| {
                const order = identity.orderFolded(target.residues, residues);
                if (order == .gt) break;
                if (order == .eq and target.run.forms > 0) {
                    try self.residues.appendSlice(self.allocator, target.residues);
                    try self.lens.append(self.allocator, @intCast(target.residues.len));
                }
                self.has_pending = false;
            }
        }
        if (!self.exact) return self.lens.items.len > 0;
        var at: usize = 0;
        for (self.lens.items) |len| {
            if (std.mem.eql(u8, self.residues.items[at..][0..len], residues)) return true;
            at += len;
        }
        return false;
    }
};

fn sourcesFrom(bits: u8) std.EnumSet(inputs.Role) {
    var set: std.EnumSet(inputs.Role) = .{};
    for (std.enums.values(inputs.Role)) |role| {
        if ((bits >> @intFromEnum(role)) & 1 != 0) set.insert(role);
    }
    return set;
}

/// One run as the walk over a sorted mass's occurrences finds it: its peptide (side, residues
/// with I read as L, a zero byte, residues), its occurrences, and for each set of `ends` values,
/// the distinct records, input roles, and first occurrence of those that hold it.
const RunScan = struct {
    peptide: std.ArrayList(u8) = .empty,
    offset: u64 = 0,
    count: u64 = 0,
    by_ends: [4]u64 = @splat(0),
    ends_present: u8 = 0,
    records: [16]u64 = @splat(0),
    sources: [16]u8 = @splat(0),
    last: [16]u32 = @splat(0),
    first: [16]DiskOccurrence = undefined,

    fn begin(self: *RunScan, allocator: std.mem.Allocator, peptide: []const u8, offset: u64) !void {
        self.peptide.clearRetainingCapacity();
        try self.peptide.appendSlice(allocator, peptide);
        self.offset = offset;
        self.count = 0;
        self.by_ends = @splat(0);
        self.ends_present = 0;
        self.records = @splat(0);
        self.sources = @splat(0);
    }

    fn add(self: *RunScan, occurrence: DiskOccurrence) void {
        self.count += 1;
        self.by_ends[occurrence.ends] += 1;
        self.ends_present |= @as(u8, 1) << @intCast(occurrence.ends);
        const role_bit = @as(u8, 1) << @intFromEnum(occurrence.role);
        for (1..16) |mask| {
            if ((mask >> @intCast(occurrence.ends)) & 1 == 0) continue;
            if (self.records[mask] == 0) {
                self.first[mask] = occurrence;
            } else if (occurrence.record == self.last[mask]) {
                continue;
            }
            self.records[mask] += 1;
            self.last[mask] = occurrence.record;
            self.sources[mask] |= role_bit;
        }
    }

    /// The run's residues, past its side, folded residues, and their zero byte.
    fn residues(self: *const RunScan) []const u8 {
        return self.peptide.items[(self.peptide.items.len + 2) / 2 ..];
    }
};

/// A pass over one protein for a sorted peptide mass: every span of the mass into the sort, its
/// key the side, the residues with I read as L, a zero byte, the residues, the record, and the
/// start, big-endian; its value the `ends` and the input role.
const CrowdSorter = struct {
    sorter: *spill.Sorter,
    mass: u64,
    record: u32,
    protein: []const u8,
    role: inputs.Role,
    initiator: bool,
    ends_used: u8,

    inline fn span(self: *CrowdSorter, start: usize, end: usize, base: u64) !void {
        // The pass covers this one mass; a span of another is a defect.
        if (base != self.mass) return error.PlanMismatch;
        const residues = self.protein[start..end];
        const len = residues.len;
        const key_len = 2 * len + 10;
        const room = try self.sorter.reserve(key_len + 2);
        room[0] = @intFromEnum(inputs.sideOf(self.role));
        for (residues, room[1..][0..len]) |letter, *out| out.* = residue.foldLetter(letter);
        room[1 + len] = 0;
        @memcpy(room[2 + len ..][0..len], residues);
        std.mem.writeInt(u32, room[2 + 2 * len ..][0..4], self.record, .big);
        std.mem.writeInt(u32, room[6 + 2 * len ..][0..4], @intCast(start), .big);
        const protein_n = cleavage.startsProtein(start, self.initiator);
        const protein_c = end == self.protein.len;
        room[key_len] = (@as(u8, @intFromBool(protein_n)) | @as(u8, @intFromBool(protein_c)) << 1) & self.ends_used;
        room[key_len + 1] = @intFromEnum(self.role);
        try self.sorter.commit(key_len, 2);
    }
};

/// A peptide mass past a slice with spooled proteins, built in phases through scratch so that
/// no part of it is held whole: its occurrences sorted by peptide, then walked into
/// `occurrences` and `scanned`; its representatives named; each run expanded as a run of a
/// `LargeGroup` and written to `runs`; its generated decoy runs sorted, paired with their
/// targets, flagged as collisions, and written to `decoy_runs`; then handed out in batches of
/// at most `group_forms` forms and `BATCH_RUNS` runs. Without output, only counts are kept.
const CrowdedMass = struct {
    allocator: std.mem.Allocator,
    scratch: *spill.Scratch,
    tuning: Tuning,
    emit: bool,
    /// The scratch written before the mass, so that `scratch_bytes` counts what it writes.
    written_before: u64,
    sorter: spill.Sorter,
    occurrences: spill.Spool,
    scanned: spill.Spool,
    runs: spill.Spool,
    decoy_runs: spill.Spool,
    /// Each decoy-input run's collision flag, one byte, in `runs` order.
    flags: spill.Spool,
    /// The identifier of each spread's representative, by run and set of `ends` values.
    names: ?spill.Sorted = null,
    /// Each target run with a generated decoy, by the decoy's residues; then each such
    /// decoy's group position, by its target's.
    decoy_order: ?spill.Sorted = null,
    decoy_firsts: ?spill.Sorted = null,
    buffers: []u8,
    record: std.ArrayList(u8) = .empty,
    spreads: std.ArrayList(u8) = .empty,
    disk: DiskReader,
    /// The entries of its target and decoy-input runs, which its generated decoys follow.
    item_forms: u64 = 0,
    /// Handing out: the stage, the current run's record and forms not yet handed out, the group
    /// position of the next entry, and the readers.
    decoy_stage: bool = false,
    current: std.ArrayList(u8) = .empty,
    current_pair: u64 = NO_PAIR,
    left: u64 = 0,
    position: u64 = 0,
    run_reader: ?spill.SpoolReader = null,
    decoy_run_reader: ?spill.SpoolReader = null,
    flag_reader: ?spill.SpoolReader = null,
    first_reader: ?spill.Reader = null,
    /// Each batch spread's identifier: its run, set of `ends` values, and place in
    /// `Iterator.identifiers`, set once the batch's identifiers stop moving.
    names_at: std.ArrayList(struct { run: u32, mask: u8, start: u32, len: u32 }) = .empty,

    fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch, tuning: Tuning, emit: bool) !CrowdedMass {
        const written_before = scratch.written;
        var sorter = spill.Sorter.init(allocator, scratch);
        sorter.capacity = tuning.sort_bytes;
        errdefer sorter.deinit();
        var occurrences = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer occurrences.deinit();
        var scanned = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer scanned.deinit();
        var runs = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer runs.deinit();
        var decoy_runs = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer decoy_runs.deinit();
        var flags = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer flags.deinit();
        const buffers = try allocator.alloc(u8, 4 * tuning.spool_buffer);
        return .{
            .allocator = allocator,
            .scratch = scratch,
            .tuning = tuning,
            .emit = emit,
            .written_before = written_before,
            .sorter = sorter,
            .occurrences = occurrences,
            .scanned = scanned,
            .runs = runs,
            .decoy_runs = decoy_runs,
            .flags = flags,
            .buffers = buffers,
            .disk = .{ .spool = undefined, .buffer = &.{} },
        };
    }

    fn deinit(self: *CrowdedMass) void {
        if (self.run_reader) |*reader| reader.deinit();
        if (self.decoy_run_reader) |*reader| reader.deinit();
        if (self.flag_reader) |*reader| reader.deinit();
        if (self.first_reader) |*reader| reader.deinit();
        self.disk.deinit();
        if (self.names) |*names| names.deinit();
        if (self.decoy_order) |*order| order.deinit();
        if (self.decoy_firsts) |*firsts| firsts.deinit();
        self.sorter.deinit();
        self.occurrences.deinit();
        self.scanned.deinit();
        self.runs.deinit();
        self.decoy_runs.deinit();
        self.flags.deinit();
        self.allocator.free(self.buffers);
        self.record.deinit(self.allocator);
        self.spreads.deinit(self.allocator);
        self.current.deinit(self.allocator);
        self.names_at.deinit(self.allocator);
    }

    /// Read buffer `index` of four.
    fn buffer(self: *const CrowdedMass, index: usize) []u8 {
        const size = self.tuning.spool_buffer;
        return self.buffers[index * size ..][0..size];
    }

    /// A sorter of `tuning.sort_bytes`.
    fn newSorter(self: *const CrowdedMass) spill.Sorter {
        var sorter = spill.Sorter.init(self.allocator, self.scratch);
        sorter.capacity = self.tuning.sort_bytes;
        return sorter;
    }
};

/// How many occurrences ahead the group builder fetches residues.
const PREFETCH_DISTANCE = 16;

/// The forms of one peptide when every modification sits on a residue anywhere: the walk of
/// `mods.Placer.forEach` over the peptide's own candidates, so the forms come in placement order,
/// within `max_variable` and the caps, each variable modification replacing the fixed one on its
/// residue.
const AnywhereWalk = struct {
    iterator: *Iterator,
    base: u64,
    mask: u8,
    /// Some form's placement did not fit a packed key.
    wide: bool = false,

    fn visit(self: *AnywhereWalk, depth: usize, from: usize, delta: mass.Delta, marks: Placement, key: u64) !void {
        const iterator = self.iterator;
        const space = iterator.space;
        const plan = space.modifications;
        const total = @as(i128, self.base) + delta;
        if (total > 0 and total >= space.entry_min and total <= space.entry_max) {
            self.wide = self.wide or key == WIDE_KEY;
            try iterator.pushForm(.{ .placement = marks, .key = key, .mass = @intCast(total), .mask = self.mask });
        }
        if (depth == plan.max_variable) return;
        for (iterator.candidates.items[from..], from..) |candidate, index| {
            var ids = candidate.mask;
            while (ids != 0) : (ids &= ids - 1) {
                const id: u8 = @ctz(ids);
                const cap = plan.variable[id].cap;
                if (cap != 0 and iterator.used[id] == cap) continue;
                iterator.used[id] += 1;
                var next = marks;
                next.push(candidate.slot, id);
                // The packed key grows a field at a time, as `placementKey` packs it.
                const next_key = if (key == WIDE_KEY or depth >= 4 or candidate.slot >= 511) WIDE_KEY else key | ((@as(u64, candidate.slot) + 1) << 6 | id) << @intCast(15 * (3 - depth));
                try self.visit(depth + 1, index + 1, delta + plan.variable[id].delta - candidate.displaced, next, next_key);
                iterator.used[id] -= 1;
            }
        }
    }
};

/// A generated decoy form's packed key and its target's index among the target's forms.
const KeyPair = struct { key: u64, target: u32 };

const KeyPairOrder = struct {
    pub fn lessThan(_: KeyPairOrder, a: *const KeyPair, b: *const KeyPair) bool {
        return a.key < b.key;
    }
};

/// The placement a packed key (not `WIDE_KEY`) holds.
fn decodeKey(key: u64) Placement {
    var result: Placement = .{};
    for (0..4) |at| {
        const field: u32 = @intCast((key >> @intCast(15 * (3 - at))) & 0x7fff);
        if (field == 0) break;
        result.push((field >> 6) - 1, @intCast(field & 0x3f));
    }
    return result;
}

/// `placementKey` of the decoy of the placement `marks`, for placements of residue marks only:
/// each moved with its residue. The reversal is its own inverse, so it also maps a decoy's
/// placement back to its target's.
fn mirroredKey(marks: *const Placement, len: u32, side: rules.Direction) u64 {
    if (marks.len > 4) return WIDE_KEY;
    var slots: [4]u32 = undefined;
    var ids: [4]u8 = undefined;
    var count: usize = 0;
    // Back in slot order: the reversed residues' marks in reverse, the kept residue's in place.
    const kept_first = side == .before and marks.len > 0 and marks.slots[0] == 1;
    const kept_last = side == .after and marks.len > 0 and marks.slots[marks.len - 1] == len;
    if (kept_first) {
        slots[0] = 1;
        ids[0] = marks.ids[0];
        count = 1;
    }
    var index = marks.len - @intFromBool(kept_last);
    const low = @intFromBool(kept_first);
    while (index > low) {
        index -= 1;
        slots[count] = mirroredSlot(side, marks.slots[index], len);
        ids[count] = marks.ids[index];
        count += 1;
    }
    if (kept_last) {
        slots[count] = len;
        ids[count] = marks.ids[marks.len - 1];
        count += 1;
    }
    return packMarks(&slots, &ids, count);
}

/// Receives the forms of one peptide from `mods.Placer.forEach`.
const Expansion = struct {
    iterator: *Iterator,
    base: u64,
    min: u64,
    max: u64,
    mask: u8 = 0,

    pub fn form(self: *Expansion, placer: *mods.Placer, depth: usize, delta: mass.Delta) !void {
        const total = @as(i128, self.base) + delta;
        if (total <= 0 or total < self.min or total > self.max) return;
        const marks = placement(placer, depth);
        try self.iterator.pushForm(.{ .placement = marks, .key = placementKey(&marks), .mass = @intCast(total), .mask = self.mask });
    }
};

/// Sorts span occurrences by `ItemOrder`: in place by key (mass, role, first four residues), a
/// digit of up to 11 bits at a time from the top, about one part per item, then each part of one
/// key by its residues past the fourth.
fn sortItems(items: []Item, order: ItemOrder) void {
    if (items.len <= 32) return sort.introsort(Item, items, order);
    var low: u64 = std.math.maxInt(u64);
    var high: u64 = 0;
    for (items) |item| {
        low = @min(low, item.key);
        high = @max(high, item.key);
    }
    if (low == high) return sortPeptides(items, order, 4);
    const digit_bits: u7 = @min(11, std.math.log2_int(usize, items.len));
    const bits: u7 = 64 - @as(u7, @clz(high - low));
    const shift: u6 = if (bits > digit_bits) @intCast(bits - digit_bits) else 0;
    const parts = @as(usize, 1) << @intCast(@min(bits, digit_bits));
    var tails_buffer: [sort.MAX_PARTS]u32 = undefined;
    const tails = tails_buffer[0..parts];
    sort.distribute(Item, items, tails, struct {
        low: u64,
        shift: u6,
        pub fn of(self: @This(), item: Item) usize {
            return @intCast((item.key - self.low) >> self.shift);
        }
    }{ .low = low, .shift = shift });
    var start: u32 = 0;
    for (tails) |end| {
        if (end - start > 1) sortItems(items[start..end], order);
        start = end;
    }
}

/// Sorts span occurrences of one key by `ItemOrder`, whose first `depth` residues, I read as L,
/// are equal: in place by the residue at `depth`, then each part by comparison once it is small.
fn sortPeptides(items: []Item, order: ItemOrder, depth: usize) void {
    if (items.len <= 32) return sortSameKey(items, order, 32);
    // Per role, part 0: peptides that end at `depth`; 1 to 26: the residue there, A to Z.
    var tails: [27 * 2]u32 = undefined;
    sort.distribute(Item, items, &tails, struct {
        order: ItemOrder,
        depth: usize,
        pub fn of(self: @This(), item: Item) usize {
            return self.order.digit(item, self.depth);
        }
    }{ .order = order, .depth = depth });
    var start: u32 = 0;
    for (tails, 0..) |end, part| {
        // Peptides that ended are equal up to I and L: mostly copies of one.
        if (end - start > 1) {
            if (part % 27 == 0) sortSameKey(items[start..end], order, 32) else sortPeptides(items[start..end], order, depth + 1);
        }
        start = end;
    }
}

/// Sorts occurrences of one key by `ItemOrder`. Mostly they are copies of a few peptides in
/// several proteins: a three-way partition around one peptide leaves its copies ordered by their
/// offsets alone, and each side is sorted the same way, by comparison past `budget` partitions.
fn sortSameKey(items: []Item, order: ItemOrder, budget: usize) void {
    if (items.len < 2) return;
    if (budget == 0) return sort.introsort(Item, items, order);
    const pivot = items[items.len / 2];
    const residues = order.residues[pivot.offset..][0..pivot.len];
    var less: usize = 0;
    var index: usize = 0;
    var greater = items.len;
    while (index < greater) {
        switch (orderPeptides(order.residues[items[index].offset..][0..items[index].len], residues)) {
            .lt => {
                std.mem.swap(Item, &items[less], &items[index]);
                less += 1;
                index += 1;
            },
            .eq => index += 1,
            .gt => {
                greater -= 1;
                std.mem.swap(Item, &items[index], &items[greater]);
            },
        }
    }
    sort.introsort(Item, items[less..greater], PlaceOrder{ .order = order });
    sortSameKey(items[0..less], order, budget - 1);
    sortSameKey(items[greater..], order, budget - 1);
}

/// Occurrences by their place in reading order.
const PlaceOrder = struct {
    order: ItemOrder,

    pub fn lessThan(self: PlaceOrder, a: *const Item, b: *const Item) bool {
        return self.order.place(a) < self.order.place(b);
    }
};

/// Sorts generated decoy runs by `DecoyRunOrder`, whose first `depth` residues, I read as L, are
/// equal: in place by the residue at `depth`, then each part by comparison once it is small.
fn sortDecoyRuns(runs: []u32, order: DecoyRunOrder, depth: usize) void {
    if (runs.len <= 32) return sort.introsort(u32, runs, order);
    // Part 0: residues that end at `depth`; 1 to 26: the residue there, A to Z.
    var tails: [27]u32 = undefined;
    sort.distribute(u32, runs, &tails, struct {
        order: DecoyRunOrder,
        depth: usize,
        pub fn of(self: @This(), run: u32) usize {
            return self.order.digit(run, self.depth);
        }
    }{ .order = order, .depth = depth });
    var start: u32 = 0;
    for (tails, 0..) |end, part| {
        if (end - start > 1) {
            if (part == 0) sort.introsort(u32, runs[start..end], order) else sortDecoyRuns(runs[start..end], order, depth + 1);
        }
        start = end;
    }
}

/// Equal role and residues: one distinct peptide.
fn samePeptide(store: []const u8, a: *const Item, b: *const Item) bool {
    return a.peptideKey() == b.peptideKey() and a.len == b.len and std.mem.eql(u8, store[a.offset..][0..a.len], store[b.offset..][0..b.len]);
}

/// Residues with I read as L, then residue bytes: equal peptides, and I/L variants, side by side.
fn orderPeptides(a: []const u8, b: []const u8) std.math.Order {
    return identity.orderFoldedThenBytes(a, b);
}

/// Peptide mass, then role, then residues (I read as L, then bytes), then the occurrence's place
/// in reading order. `residues` is what the items' offsets point into.
const ItemOrder = struct {
    residues: []const u8,
    layout: Layout,

    pub fn lessThan(self: ItemOrder, a: *const Item, b: *const Item) bool {
        if (a.key != b.key) return a.key < b.key;
        switch (orderPeptides(self.residues[a.offset..][0..a.len], self.residues[b.offset..][0..b.len])) {
            .lt => return true,
            .gt => return false,
            .eq => return self.place(a) < self.place(b),
        }
    }

    /// The occurrence's place in reading order: its store offset, or its record and start.
    fn place(self: ItemOrder, item: *const Item) u64 {
        return switch (self.layout) {
            .store => item.offset,
            .arena => headerPlace(self.residues, item.offset),
        };
    }

    /// The radix part of an occurrence at `depth`: its role, then its residue there (I read as L),
    /// or 0 past its end.
    fn digit(self: ItemOrder, item: Item, depth: usize) usize {
        const role = @as(usize, @intFromEnum(item.role())) * 27;
        if (depth >= item.len) return role;
        return role + residue.foldLetter(self.residues[item.offset + depth]) - 'A' + 1;
    }
};

/// Generated decoy runs by their residues, as `orderPeptides`; the values index `runs`.
const DecoyRunOrder = struct {
    runs: []const Run,
    scratch: []const u8,

    fn residues(self: DecoyRunOrder, index: u32) []const u8 {
        const run = self.runs[index];
        return self.scratch[run.offset..][0..run.residues_len];
    }

    fn digit(self: DecoyRunOrder, index: u32, depth: usize) usize {
        const run = self.runs[index];
        if (depth >= run.residues_len) return 0;
        return residue.foldLetter(self.scratch[run.offset + depth]) - 'A' + 1;
    }

    pub fn lessThan(self: DecoyRunOrder, a: *const u32, b: *const u32) bool {
        const x = self.runs[a.*].prefix;
        const y = self.runs[b.*].prefix;
        if (x != y) return x < y;
        return orderPeptides(self.residues(a.*), self.residues(b.*)) == .lt;
    }
};

const FormOrder = struct {
    pub fn lessThan(_: FormOrder, a: *const Form, b: *const Form) bool {
        if (a.key != WIDE_KEY and b.key != WIDE_KEY) return a.key < b.key;
        return Placement.order(&a.placement, &b.placement) == .lt;
    }
};

/// The placement of the form `placer` is visiting: its variable modifications merged in slot order
/// with the span's conditional fixed ones, a variable one replacing a fixed one on its slot.
fn placement(placer: *const mods.Placer, depth: usize) Placement {
    var result: Placement = .{};
    const chosen = placer.choices(depth);
    const fixed = placer.conditional[0..placer.conditional_count];
    var c: usize = 0;
    var f: usize = 0;
    while (c < chosen.len or f < fixed.len) {
        const chosen_slot = if (c < chosen.len) placer.choiceSlot(chosen[c]) else std.math.maxInt(u32);
        const fixed_slot = if (f < fixed.len) fixed[f].slot else std.math.maxInt(u32);
        if (fixed_slot < chosen_slot) {
            result.push(fixed_slot, Placement.fixed_base + fixed[f].id);
            f += 1;
        } else {
            if (fixed_slot == chosen_slot) f += 1;
            result.push(chosen_slot, chosen[c].id);
            c += 1;
        }
    }
    return result;
}

/// Where the mark on residue slot `slot` of a peptide of `len` residues goes in its decoy, for a
/// residue the decoy moves: `Space.decoyPosition` in slots, which count from 1.
fn mirroredSlot(side: rules.Direction, slot: u32, len: u32) u32 {
    return @intCast(Space.decoyPosition(side, slot - 1, len) + 1);
}

/// A placement moved with its residues into the decoy; group modifications stay.
fn mirror(source: Placement, len: u32, side: rules.Direction) Placement {
    // Marks come in slot order; the reversed residues' marks come out in reverse.
    var result: Placement = .{};
    const slots = source.slots[0..source.len];
    var low: usize = 0;
    while (low < slots.len and slots[low] == 0) : (low += 1) result.push(0, source.ids[low]);
    var high = slots.len;
    while (high > low and slots[high - 1] == len + 1) high -= 1;
    // The residue the reversal keeps in place: the last one for rules that cut after, the first
    // for rules that cut before.
    var kept: ?usize = null;
    switch (side) {
        .after => if (high > low and slots[high - 1] == len) {
            kept = high - 1;
            high -= 1;
        },
        .before => if (high > low and slots[low] == 1) {
            result.push(1, source.ids[low]);
            low += 1;
        },
    }
    var index = high;
    while (index > low) {
        index -= 1;
        result.push(mirroredSlot(side, slots[index], len), source.ids[index]);
    }
    if (kept) |mark| result.push(len, source.ids[mark]);
    for (slots[high + @intFromBool(kept != null) ..], high + @intFromBool(kept != null)..) |_, mark| result.push(len + 1, source.ids[mark]);
    return result;
}

/// A placement as one number in placement order, when it has at most four marks on slots below
/// 511: each mark `(slot + 1) << 6 | id` in 15 bits, the first highest, zero past the last.
/// Others get `WIDE_KEY`, above every packed key, and compare as placements.
fn placementKey(placement_value: *const Placement) u64 {
    return packMarks(&placement_value.slots, &placement_value.ids, placement_value.len);
}

/// The first `len` marks of `slots` and `ids`, in placement order, packed as `placementKey`
/// describes.
inline fn packMarks(slots: anytype, ids: anytype, len: usize) u64 {
    if (len > 4) return WIDE_KEY;
    var key: u64 = 0;
    for (0..4) |index| {
        key <<= 15;
        if (index >= len) continue;
        if (slots[index] >= 511) return WIDE_KEY;
        key |= (@as(u64, slots[index]) + 1) << 6 | ids[index];
    }
    return key;
}

const WIDE_KEY = std.math.maxInt(u64);

/// Writes a decoy's residues: the cleavage-side residue in place, the rest reversed.
fn writeDecoy(side: rules.Direction, residues: []const u8, out: []u8) void {
    const len = residues.len;
    switch (side) {
        .after => {
            reverseInto(out[0 .. len - 1], residues[0 .. len - 1]);
            out[len - 1] = residues[len - 1];
        },
        .before => {
            out[0] = residues[0];
            reverseInto(out[1..len], residues[1..]);
        },
    }
}

/// `out` is `source` backwards, eight bytes at a time: a peptide is short.
fn reverseInto(out: []u8, source: []const u8) void {
    const n = source.len;
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        std.mem.writeInt(u64, out[at..][0..8], @byteSwap(std.mem.readInt(u64, source[n - at - 8 ..][0..8], .little)), .little);
    }
    while (at < n) : (at += 1) out[at] = source[n - 1 - at];
}

// --- Tests ---

test "[unit] - [search space]: mass bins tile every peptide mass in order" {
    try std.testing.expectEqual(@as(usize, 0), binOf(0));
    try std.testing.expectEqual(@as(usize, LINEAR_BINS - 1), binOf((1 << 46) - 1));
    try std.testing.expectEqual(@as(usize, LINEAR_BINS), binOf(1 << 46));
    try std.testing.expectEqual(@as(usize, BIN_COUNT - 1), binOf(std.math.maxInt(u64)));
    for ([_]usize{ 0, 1, 1000, LINEAR_BINS - 1, LINEAR_BINS, LINEAR_BINS + 5, BIN_COUNT - 2 }) |bin| {
        try std.testing.expectEqual(bin, binOf(binLow(bin)));
        try std.testing.expectEqual(bin, binOf(binHigh(bin)));
        try std.testing.expectEqual(binHigh(bin) + 1, binLow(bin + 1));
    }
}

test "[unit] - [search space]: decoy positions keep the cleavage-side residue and reverse the rest" {
    const after = [_]usize{ 3, 2, 1, 0, 4 };
    for (after, 0..) |want, index| try std.testing.expectEqual(want, Space.decoyPosition(.after, index, 5));
    const before = [_]usize{ 0, 4, 3, 2, 1 };
    for (before, 0..) |want, index| try std.testing.expectEqual(want, Space.decoyPosition(.before, index, 5));
    try std.testing.expectEqual(@as(usize, 0), Space.decoyPosition(.after, 0, 1));
    try std.testing.expectEqual(@as(usize, 0), Space.decoyPosition(.before, 0, 1));
    var out: [5]u8 = undefined;
    for ([_][]const u8{ "K", "AK", "PEPTK" }) |residues| {
        for ([_]rules.Direction{ .after, .before }) |side| {
            writeDecoy(side, residues, out[0..residues.len]);
            for (residues, 0..) |letter, index| try std.testing.expectEqual(letter, out[Space.decoyPosition(side, index, residues.len)]);
        }
    }
}

test "[unit] - [search space]: occurrences of one key sort as by comparison" {
    // Copies of a few peptides, I/L variants among them, at shuffled offsets in one store.
    const peptides = [_][]const u8{ "PEPTIDEK", "PEPTLDEK", "PEPTIDEI", "PEPTLDEL", "PEPTIDE", "PEPTIDEKA" };
    var store: [6 * 9 * 8]u8 = undefined;
    var items: [6 * 8]Item = undefined;
    var prng = std.Random.DefaultPrng.init(7);
    const random = prng.random();
    var at: usize = 0;
    for (&items) |*item| {
        const residues = peptides[random.uintLessThan(usize, peptides.len)];
        @memcpy(store[at..][0..residues.len], residues);
        item.* = .{ .key = itemKey(5, .target, residues[0..4]), .offset = @intCast(at), .len = @intCast(residues.len), .ends = 0 };
        at += residues.len;
    }
    random.shuffle(Item, &items);
    const order = ItemOrder{ .residues = &store, .layout = .store };
    var expected = items;
    sort.introsort(Item, &expected, order);
    for ([_]usize{ 32, 1, 0 }) |budget| {
        var actual = items;
        sortSameKey(&actual, order, budget);
        for (expected, actual) |want, got| try std.testing.expectEqual(want.offset, got.offset);
    }
}

test "[unit] - [search space]: a decoy's prefix is the prefix of its residues" {
    var out: [9]u8 = undefined;
    for ([_][]const u8{ "K", "AK", "PIK", "PEPTIDEK", "MILKR" }) |residues| {
        for ([_]rules.Direction{ .after, .before }) |side| {
            writeDecoy(side, residues, out[0..residues.len]);
            try std.testing.expectEqual(prefixOf(out[0..residues.len]), decoyPrefix(side, residues));
        }
    }
}

test "[unit] - [search space]: placement keys order as placements, and mirroring reverses the kept residues' marks" {
    var prng = std.Random.DefaultPrng.init(0x9ace);
    const random = prng.random();
    var placements: [64]Placement = undefined;
    for (0..2000) |_| {
        const len: u32 = 1 + random.uintLessThan(u32, 12);
        for (&placements) |*one| {
            one.* = .{};
            var slot: u32 = 0;
            while (one.len < 6) {
                slot += random.uintLessThan(u32, 5);
                if (slot > len + 1) break;
                one.push(slot, random.uintLessThan(u8, 40));
                slot += 1;
            }
        }
        for (placements[0..63], placements[1..]) |*a, *b| {
            const want = Placement.order(a, b);
            const ka = placementKey(a);
            const kb = placementKey(b);
            if (ka != WIDE_KEY and kb != WIDE_KEY) try std.testing.expectEqual(want, std.math.order(ka, kb));
            for ([_]rules.Direction{ .after, .before }) |side| {
                // Mirrored marks against each residue moved one by one.
                var want_mirror: Placement = .{};
                var moved: [8]struct { u32, u8 } = undefined;
                for (a.slots[0..a.len], a.ids[0..a.len], 0..) |slot, id, at| {
                    const to: u32 = if (slot == 0 or slot == len + 1) slot else @intCast(Space.decoyPosition(side, slot - 1, len) + 1);
                    moved[at] = .{ to, id };
                }
                std.mem.sort(struct { u32, u8 }, moved[0..a.len], {}, struct {
                    pub fn lessThan(_: void, x: struct { u32, u8 }, y: struct { u32, u8 }) bool {
                        return x[0] < y[0];
                    }
                }.lessThan);
                for (moved[0..a.len]) |mark| want_mirror.push(mark[0], mark[1]);
                const got = mirror(a.*, len, side);
                try std.testing.expectEqual(Placement.order(&want_mirror, &got), .eq);
            }
        }
    }
}

test "[unit] - [search space]: packed keys decode to their placements and mirror as placements do" {
    var prng = std.Random.DefaultPrng.init(0xdec0);
    const random = prng.random();
    for (0..20000) |_| {
        const len: u32 = 1 + random.uintLessThan(u32, 40);
        var marks: Placement = .{};
        var slot: u32 = 1;
        while (marks.len < 4 and slot <= len) {
            if (random.boolean()) marks.push(slot, random.uintLessThan(u8, 32));
            slot += 1 + random.uintLessThan(u32, 4);
        }
        const key = placementKey(&marks);
        try std.testing.expectEqual(.eq, Placement.order(&marks, &decodeKey(key)));
        for ([_]rules.Direction{ .after, .before }) |side| {
            const mirrored = mirror(marks, len, side);
            try std.testing.expectEqual(placementKey(&mirrored), mirroredKey(&marks, len, side));
        }
    }
}

/// One input of a test space: its role and FASTA text.
const TestInput = struct { role: inputs.Role, text: []const u8 };

/// Builds the space of `test_inputs` with `tuning` and its scratch in memory or under `parent`,
/// and writes every entry, with its occurrences and spread, then the built counts, as text.
fn testSpace(allocator: std.mem.Allocator, settings: *const Definition, test_inputs: []const TestInput, parent: ?[]const u8, tuning: Tuning) ![]u8 {
    var scratch = spill.Scratch.init(allocator, std.testing.io, if (parent) |path| .{ .disk = path } else .memory);
    defer scratch.deinit();
    var built = try Space.initTuned(allocator, settings, &scratch, tuning);
    defer built.deinit();
    for (test_inputs) |input| {
        var source = std.Io.Reader.fixed(input.text);
        var reader = fasta.Reader.init(allocator, &source, 0, .strict);
        defer reader.deinit();
        try built.add(&reader, input.role);
    }
    var out: std.Io.Writer.Allocating = .init(allocator);
    errdefer out.deinit();
    const writer = &out.writer;
    var entries = try built.iterator();
    defer entries.deinit();
    while (try entries.next()) |entry| {
        try writer.print("{d} {s} ", .{ entry.id, @tagName(entry.role) });
        try built.writePeptidoform(entry, writer);
        try writer.print(" {d} {?d} {d}", .{ entry.mass, entry.pair, @intFromBool(entry.collision) });
        var each = entry.occurrences.iterator();
        while (try each.next()) |occurrence| try writer.print(" {d}:{d}-{d}", .{ occurrence.record, occurrence.start, occurrence.end });
        const spread = entry.occurrences.spread();
        try writer.print(" | {d} {d}:{d}-{d} {s} {d} {d}", .{ spread.records, spread.first.record, spread.first.start, spread.first.end, spread.holder.identifier, spread.holder.input, spread.holder.ordinal });
        for (std.enums.values(inputs.Role)) |role| {
            if (spread.sources.contains(role)) try writer.print(" {s}", .{@tagName(role)});
        }
        try writer.writeByte('\n');
    }
    const counts = try entries.finish();
    try writer.print("{d} {d} {d} {d} {d}\n", .{ counts.occurrences, counts.peptidoforms, counts.targets, counts.decoys, counts.collisions });
    // A build on disk writes what its plan says it writes, and what its groups built on scratch add.
    if (parent != null) try std.testing.expectEqual(built.plan_counts.scratch_bytes + counts.scratch_bytes, scratch.written);
    return out.toOwnedSlice();
}

/// Builds the space of `test_inputs` with each of `tunings`, in memory and on disk, and checks
/// that each gives the entries of the build with the constants in memory.
fn expectTuningsAgree(settings: *const Definition, test_inputs: []const TestInput, tunings: []const Tuning) !void {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    const expected = try testSpace(allocator, settings, test_inputs, null, .{});
    defer allocator.free(expected);
    for ([_]?[]const u8{ null, parent }) |place| for (tunings) |tuning| {
        const actual = try testSpace(allocator, settings, test_inputs, place, tuning);
        defer allocator.free(actual);
        try std.testing.expectEqualStrings(expected, actual);
    };
}

test "[property] - [search space]: every slice size, pass size, and layout gives the same entries" {
    var prng = std.Random.DefaultPrng.init(0x51ce);
    const random = prng.random();
    const plan = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y" },
        .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
    };
    const plan_limit = 2;
    // Slices of the constants, of a few occurrences or bytes each, which divides crowded bins
    // down to single masses, their parts counted one, two, or many bins to a pass; one slice
    // per pass, two, and as many as allowed; spools that outgrow a small buffer.
    const tunings = [_]Tuning{
        .{ .layout = .arena },
        .{ .capacity = 8 },
        .{ .capacity = 3 },
        .{ .layout = .arena, .capacity = 8, .pass_slices = 1 },
        .{ .layout = .arena, .capacity = 8, .pass_slices = 2 },
        .{ .layout = .arena, .capacity = 8, .spool_buffer = 64 },
        .{ .layout = .arena, .capacity = 3 },
        .{ .capacity = 3, .divide_bins = 1 },
        .{ .layout = .arena, .capacity = 8, .divide_bins = 2 },
        .{ .layout = .arena, .slice_bytes = 4000, .spool_buffer = 64 },
        .{ .layout = .arena, .slice_bytes = 4000, .pass_slices = 1 },
    };
    for (0..4) |trial| {
        // Targets and a contaminant input, whose records share peptides now and then.
        var texts: [2]std.ArrayList(u8) = .{ .empty, .empty };
        defer for (&texts) |*text| text.deinit(std.testing.allocator);
        for (&texts, 0..) |*text, input| {
            for (0..3 + random.uintLessThan(usize, 4)) |record| {
                try text.print(std.testing.allocator, ">i{d}r{d}\n", .{ input, record });
                for (0..20 + random.uintLessThan(usize, 30)) |_| try text.append(std.testing.allocator, "MSTYKRPCAGLIE"[random.uintLessThan(usize, 13)]);
                try text.append(std.testing.allocator, '\n');
            }
        }
        const test_inputs = [_]TestInput{ .{ .role = .target, .text = texts[0].items }, .{ .role = .contaminant, .text = texts[1].items } };
        const settings = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .specificity = if (trial % 2 == 0) .semi else .full,
            .missed = 2,
            .modifications = &plan,
            .max_variable = plan_limit,
        }, null);
        try expectTuningsAgree(&settings, &test_inputs, &tunings);
    }
}

/// The built totals of `test_inputs` counted by `Iterator.finish`, which hands nothing out.
fn testCounts(allocator: std.mem.Allocator, settings: *const Definition, test_inputs: []const TestInput, tuning: Tuning) ![5]u64 {
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var built = try Space.initTuned(allocator, settings, &scratch, tuning);
    defer built.deinit();
    for (test_inputs) |input| {
        var source = std.Io.Reader.fixed(input.text);
        var reader = fasta.Reader.init(allocator, &source, 0, .strict);
        defer reader.deinit();
        try built.add(&reader, input.role);
    }
    var entries = try built.iterator();
    defer entries.deinit();
    const counts = try entries.finish();
    return .{ counts.occurrences, counts.peptidoforms, counts.targets, counts.decoys, counts.collisions };
}

test "[property] - [search space]: groups past the forms memory holds, built again on scratch, give the same entries and counts" {
    var prng = std.Random.DefaultPrng.init(0x6a46);
    const random = prng.random();
    // Every modification on residues anywhere, one capped, walked in placement order; and
    // modifications on termini, protein termini, and N-terminal Q, one fixed, which the placer
    // merges across protein ends.
    const anywhere = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y^1" },
        .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
    };
    const anywhere_limit = 3;
    const ends = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Acetyl]@Protein-N-term,K" },
        .{ .kind = .variable, .text = "[Gln->pyro-Glu]@N-term:Q" },
        .{ .kind = .variable, .text = "[Deamidated]@N,Q^1" },
        .{ .kind = .fixed, .text = "[Formyl]@Protein-N-term:M" },
        .{ .kind = .fixed, .text = "[Dimethyl]@C-term:R" },
    };
    const ends_limit = 2;
    // One, two, or three forms in memory; sorts of a few records, and spools of a few.
    const tunings = [_]Tuning{
        .{ .group_forms = 1 },
        .{ .layout = .arena, .group_forms = 2 },
        .{ .group_forms = 3, .sort_bytes = 1024, .spool_buffer = 64 },
        .{ .layout = .arena, .group_forms = 2, .sort_bytes = 512, .spool_buffer = 64 },
        .{ .layout = .arena, .capacity = 8, .group_forms = 2, .sort_bytes = 2048, .spool_buffer = 64 },
        .{ .capacity = 3, .group_forms = 3 },
    };
    // Six trials take every value of trial % 2, % 3, % 4, and % 5 that the settings read.
    for (0..6) |trial| {
        var texts: [2]std.ArrayList(u8) = .{ .empty, .empty };
        defer for (&texts) |*text| text.deinit(std.testing.allocator);
        for (&texts, 0..) |*text, input| {
            for (0..2 + random.uintLessThan(usize, 3)) |record| {
                try text.print(std.testing.allocator, ">i{d}r{d}\n", .{ input, record });
                for (0..20 + random.uintLessThan(usize, 30)) |_| try text.append(std.testing.allocator, "MSTYKRQNCAGLIE"[random.uintLessThan(usize, 14)]);
                try text.append(std.testing.allocator, '\n');
            }
        }
        // Every third trial: no generated decoys, and a decoy input instead of a contaminant.
        const decoy_input = trial % 3 == 2;
        const test_inputs = [_]TestInput{ .{ .role = .target, .text = texts[0].items }, .{ .role = if (decoy_input) .decoy else .contaminant, .text = texts[1].items } };
        const settings = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .specificity = if (trial % 2 == 0) .semi else .full,
            .missed = 2,
            .modifications = if (trial % 4 < 2) &anywhere else &ends,
            .max_variable = if (trial % 4 < 2) anywhere_limit else ends_limit,
            .decoys = .{ .method = if (decoy_input) .none else .@"enzyme-reverse" },
            .identity = if (trial % 5 < 2) .exact else .il,
        }, null);
        try expectTuningsAgree(&settings, &test_inputs, &tunings);
        const expected = try testCounts(std.testing.allocator, &settings, &test_inputs, .{});
        for (tunings) |tuning| {
            try std.testing.expectEqual(expected, try testCounts(std.testing.allocator, &settings, &test_inputs, tuning));
        }
    }
}

test "[property] - [search space]: peptides past 70 kDa, in wide bins divided into parts, give the same entries in slices" {
    var prng = std.Random.DefaultPrng.init(0x70da);
    const random = prng.random();
    const plan = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
    };
    const plan_limit = 1;
    // Prefixes and suffixes of 700 and 1,200 residues reach about 150 kDa.
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(std.testing.allocator);
    for ([_]usize{ 700, 1200 }, 0..) |len, record| {
        try text.print(std.testing.allocator, ">w{d}\n", .{record});
        for (0..len) |at| {
            const oxidizable = at == len / 4 or at == len / 2 or at == 3 * len / 4;
            try text.append(std.testing.allocator, if (oxidizable) 'M' else "WYRKAGS"[random.uintLessThan(usize, 7)]);
        }
        try text.append(std.testing.allocator, '\n');
    }
    const test_inputs = [_]TestInput{.{ .role = .target, .text = text.items }};
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .semi, .modifications = &plan, .max_variable = plan_limit }, null);
    try expectTuningsAgree(&settings, &test_inputs, &.{
        .{ .layout = .arena },
        .{ .capacity = 7 },
        .{ .layout = .arena, .capacity = 7, .pass_slices = 3 },
        .{ .layout = .arena, .slice_bytes = 3000, .spool_buffer = 256 },
    });
}

test "[property] - [search space]: one exact peptide mass past a slice, sorted on scratch or held whole, gives the same entries" {
    const allocator = std.testing.allocator;
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none }, null);
    // A, 64 times: the spans of each length share one exact mass.
    const text = ">r\n" ++ "A" ** 64 ++ "\n";
    // Slices of ten occurrences or 1,600 bytes: the 64 occurrences of A, and the 63 of AA, and so
    // on, pass a slice and are sorted on scratch, or held whole with the proteins in memory, in
    // memory and on disk, beside passes whose spools hold one or two slices' bytes and sorts and
    // spools of a few records.
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    const inputs_one = [_]TestInput{.{ .role = .target, .text = text }};
    const expected = try testSpace(allocator, &settings, &inputs_one, null, .{});
    defer allocator.free(expected);
    for ([_]Tuning{
        .{ .layout = .arena, .slice_bytes = 40 * 40 },
        .{ .slice_bytes = 40 * 40 },
        .{ .layout = .arena, .slice_bytes = 40 * 40, .pass_slices = 2, .spool_buffer = 64 },
        .{ .layout = .arena, .slice_bytes = 40 * 40, .pass_slices = 3, .spool_buffer = 64 },
        .{ .capacity = 10 },
        .{ .layout = .arena, .capacity = 10 },
        .{ .layout = .arena, .capacity = 10, .sort_bytes = 1024, .spool_buffer = 64, .group_forms = 1 },
    }) |tuning| for ([_]?[]const u8{ null, parent }) |place| {
        const actual = try testSpace(allocator, &settings, &inputs_one, place, tuning);
        defer allocator.free(actual);
        try std.testing.expectEqualStrings(expected, actual);
    };
}

test "[property] - [search space]: a pass spools at most its slices' bytes less one, a crowded mass's own slice counted at its size" {
    const allocator = std.testing.allocator;
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none }, null);
    // A, 64 times: each length's spans share one exact mass, and from length 9 on, that mass's
    // own slice has more arena bytes than a slice of 1,600 bytes.
    const text = ">r\n" ++ "A" ** 64 ++ "\n";
    for ([_]usize{ 2, 3 }) |pass_slices| {
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var built = try Space.initTuned(allocator, &settings, &scratch, .{ .layout = .arena, .slice_bytes = 40 * 40, .pass_slices = pass_slices });
        defer built.deinit();
        var source = std.Io.Reader.fixed(text);
        var reader = fasta.Reader.init(allocator, &source, 0, .strict);
        defer reader.deinit();
        try built.add(&reader, .target);
        const counts = try built.plan();
        const slices = built.slices.items;
        var first: usize = 0;
        var passes: usize = 0;
        while (first < slices.len) : (passes += 1) {
            const end = built.passEnd(first);
            try std.testing.expect(end > first);
            var spooled: u64 = 0;
            for (slices[first + 1 .. end]) |slice| spooled += arenaBytes(slice.spans, slice.residues);
            try std.testing.expect(spooled <= (pass_slices - 1) * 40 * 40);
            first = end;
        }
        try std.testing.expectEqual(counts.passes, passes);
        // The bytes, not the slice count alone, ended some pass.
        try std.testing.expect(passes > (slices.len + pass_slices - 1) / pass_slices);
    }
}

/// Plans and builds a small semi-specific space in slices of six occurrences, which divides two
/// crowded bins, each counted in a pass of its own, in `layout`.
fn planCrowded(allocator: std.mem.Allocator, layout: Layout) !void {
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    var prng = std.Random.DefaultPrng.init(1);
    const random = prng.random();
    for (0..3) |record| {
        try text.print(allocator, ">r{d}\n", .{record});
        for (0..30) |_| try text.append(allocator, "MSTYKRPCAGLIE"[random.uintLessThan(usize, 13)]);
        try text.append(allocator, '\n');
    }
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .specificity = .semi, .missed = 2 }, null);
    var built = try Space.initTuned(allocator, &settings, &scratch, .{ .capacity = 6, .divide_bins = 1, .layout = layout });
    defer built.deinit();
    var source = std.Io.Reader.fixed(text.items);
    var reader = fasta.Reader.init(allocator, &source, 0, .strict);
    defer reader.deinit();
    try built.add(&reader, .target);
    _ = try built.plan();
    var divided: usize = 0;
    for (built.slices.items) |slice| divided += @intFromBool(!slice.whole);
    try std.testing.expectEqual(@as(usize, 2), divided);
    var entries = try built.iterator();
    defer entries.deinit();
    while (try entries.next()) |_| {}
}

/// Builds the non-specific space of 24 A in slices of five occurrences, each length's spans one
/// exact mass past a slice, sorted on scratch in `layout` .arena, in sorts and spools of a few
/// records, and reads every entry's occurrences.
fn buildCrowdedMass(allocator: std.mem.Allocator, layout: Layout) !void {
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none }, null);
    var built = try Space.initTuned(allocator, &settings, &scratch, .{ .capacity = 5, .sort_bytes = 1024, .spool_buffer = 64, .layout = layout });
    defer built.deinit();
    var source = std.Io.Reader.fixed(">r\n" ++ "A" ** 24 ++ "\n");
    var reader = fasta.Reader.init(allocator, &source, 0, .strict);
    defer reader.deinit();
    try built.add(&reader, .target);
    var entries = try built.iterator();
    defer entries.deinit();
    var occurrences: usize = 0;
    while (try entries.next()) |entry| {
        var each = entry.occurrences.iterator();
        while (try each.next()) |_| occurrences += 1;
    }
    // Each length's peptide and its decoy, which reverses to it, at every place.
    try std.testing.expectEqual(@as(usize, 2 * 300), occurrences);
}

/// Builds a small space with Oxidation, a capped Phospho, and modifications on protein ends, two
/// forms to a group in memory, so most groups are built again on scratch, in sorts and spools of
/// a few records, in `layout`.
fn buildLargeGroups(allocator: std.mem.Allocator, layout: Layout) !void {
    const plan = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y^1" },
        .{ .kind = .variable, .text = "[Acetyl]@Protein-N-term" },
        .{ .kind = .fixed, .text = "[Formyl]@Protein-N-term:M" },
    };
    const plan_limit = 2;
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .missed = 1, .modifications = &plan, .max_variable = plan_limit }, null);
    var built = try Space.initTuned(allocator, &settings, &scratch, .{ .group_forms = 2, .sort_bytes = 1024, .spool_buffer = 64, .layout = layout });
    defer built.deinit();
    var source = std.Io.Reader.fixed(">a\nMSTYKMSTYRSMK\n>b\nMSTYKSTMKR\n");
    var reader = fasta.Reader.init(allocator, &source, 0, .strict);
    defer reader.deinit();
    try built.add(&reader, .target);
    var entries = try built.iterator();
    defer entries.deinit();
    var count: usize = 0;
    while (try entries.next()) |_| count += 1;
    try std.testing.expect(count > 20);
}

test "[failure] - [search space]: a plan and build failing at any allocation free what they made" {
    for ([_]Layout{ .store, .arena }) |layout| {
        try std.testing.checkAllAllocationFailures(std.testing.allocator, planCrowded, .{layout});
        try std.testing.checkAllAllocationFailures(std.testing.allocator, buildCrowdedMass, .{layout});
        try std.testing.checkAllAllocationFailures(std.testing.allocator, buildLargeGroups, .{layout});
    }
}

test "[property] - [search space]: a peptidoform renders the same into a slice as a mark at a time" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x7e47);
    const random = prng.random();
    // Marks of every kind: variable and fixed on residues, on the N-terminal and C-terminal
    // groups, and on the protein N-terminus.
    const plan = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y" },
        .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
        .{ .kind = .variable, .text = "[Acetyl]@Protein-N-term" },
        .{ .kind = .variable, .text = "[Amidated]@C-term" },
        .{ .kind = .fixed, .text = "[+0.984]@N-term" },
    };
    const plan_limit = 3;
    for (0..6) |_| {
        var text: std.ArrayList(u8) = .empty;
        defer text.deinit(allocator);
        for (0..4) |record| {
            try text.print(allocator, ">r{d}\n", .{record});
            for (0..20 + random.uintLessThan(usize, 40)) |_| try text.append(allocator, "MSTYKRPCAGLIE"[random.uintLessThan(usize, 13)]);
            try text.append(allocator, '\n');
        }
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .specificity = .semi, .missed = 1, .modifications = &plan, .max_variable = plan_limit }, null);
        var built = try Space.init(allocator, &settings, &scratch);
        defer built.deinit();
        var source = std.Io.Reader.fixed(text.items);
        var reader = fasta.Reader.init(allocator, &source, 0, .strict);
        defer reader.deinit();
        try built.add(&reader, .target);
        var entries = try built.iterator();
        defer entries.deinit();
        var rendered: std.ArrayList(u8) = .empty;
        defer rendered.deinit(allocator);
        while (try entries.next()) |entry| {
            try rendered.resize(allocator, built.peptidoformBound(entry));
            const len = built.renderPeptidoform(entry, rendered.items);
            var marked: std.Io.Writer.Allocating = .init(allocator);
            defer marked.deinit();
            try built.writePeptidoformByMarks(entry, &marked.writer);
            try std.testing.expectEqualStrings(marked.written(), rendered.items[0..len]);
        }
    }
}
