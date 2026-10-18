//! The search space of one set definition: every distinct target peptidoform with its exact mass,
//! the proteins it occurs in, its decoy, and whether that decoy collides with a target.
//!
//! The inputs are read once into a protein store. A planning pass counts every span of the set
//! exactly, binned by peptide mass, without building anything. The build then runs in mass slices
//! of at most `slice_capacity` span occurrences, so it holds the store and a fixed working set
//! however large the space. A bin too crowded for one slice is counted again, finer, and split.
//!
//! A slice holds span occurrences, not peptidoforms. Equal peptides are merged first, and each
//! distinct peptide's modified forms are expanded once, as its entries are handed out. Equal
//! peptidoforms share their residues, a decoy is a permutation of its target's residues, and a
//! colliding target holds the decoy's residues up to I and L, which weigh the same: all share their
//! peptide mass, so deduplication, pairing, and collisions stay inside one slice. Entries come out
//! ordered by peptide mass, then by the canonical key (role, residues, placement).
//!
//! The peptide mass is the residues' masses, fixed modifications on residues anywhere included,
//! plus water; the entry's mass adds every other modification it carries.

const std = @import("std");

const cleavage = @import("cleavage");
const decoy = @import("decoy");
const digest = @import("digest");
const fasta = @import("fasta");
const mass = @import("mass");
const mods = @import("mods");
const output = @import("output");
const residue = @import("residue");
const rules = @import("rules");

pub const InputRole = decoy.InputRole;

/// Whether an entry is a target or a decoy.
pub const Role = enum(u8) { target, decoy };

/// How decoys are made. `enzyme-reverse` reverses each distinct target peptidoform and keeps its
/// cleavage-side residue in place (the C-terminal one for rules that cut after a residue, the
/// N-terminal one for rules that cut before), moving modifications with their residues; terminal
/// group modifications stay on their terminus. `none` makes no decoys.
pub const Decoys = enum { @"enzyme-reverse", none };

/// How a decoy's residues are compared with the targets' for a collision.
pub const Identity = enum { il, exact };

/// Span occurrences one slice holds: 24 MiB at 16 bytes each. Fixed, so the build's memory does
/// not grow with the space.
pub const slice_capacity: usize = 3 << 19;

/// Store offsets per block of the record index: 1,024, about four bytes per kilobase.
const record_block_shift = 10;

/// The longest peptide in a space: slots, one past each residue, are 16-bit.
pub const max_peptide_len = std.math.maxInt(u16) - 1;

/// The set definition of one search space.
pub const Settings = struct {
    /// The rule and every digestion setting. `set.mass` bounds each entry's mass, null keeping
    /// every mass; its `residues` table is not used, as the modifications decide residue masses.
    /// `set.nonspecific_sites` is not used either: the space reads no missed counts.
    set: digest.SpanSet,
    modifications: ?*const mods.Plan = null,
    decoys: Decoys = .@"enzyme-reverse",
    identity: Identity = .il,
};

/// Exact counts. The first group comes from the planning pass; the build fills the second.
pub const Counts = struct {
    records: usize = 0,
    residues: usize = 0,
    /// Spans of the set with at least one peptidoform in the mass bounds.
    spans: u64 = 0,
    /// Spans of the set left out because they hold B, J, X, or Z, which have no mass.
    skipped: u64 = 0,
    /// Under the `reject` ambiguity policy: records left out because they hold B, J, X, or Z.
    rejected: usize = 0,
    /// Peptidoform occurrences in the mass bounds, before deduplication.
    forms: u64 = 0,
    /// Mass slices the build runs in, and the span occurrences of the largest.
    slices: usize = 0,
    largest: u64 = 0,
    /// Distinct target entries, decoy entries, and decoys flagged as collisions.
    targets: u64 = 0,
    decoys: u64 = 0,
    collisions: u64 = 0,
};

/// The modifications of one peptidoform that its residues do not imply: the variable ones, and the
/// fixed ones that depend on the peptide's ends. At most one per slot, in slot order. Slot 0 is the
/// N-terminal group, slot `i + 1` residue `i`, slot `len + 1` the C-terminal group. Fixed
/// modifications on residues anywhere follow from the residues and are not listed.
pub const Placement = struct {
    slots: [capacity]u16 = @splat(0),
    ids: [capacity]u8 = @splat(0),
    len: u8 = 0,

    pub const capacity = mods.max_variable_limit + 4;
    /// Ids from `fixed_base` up name fixed modifications (`id - fixed_base`); lower ids name
    /// variable ones.
    pub const fixed_base: u8 = mods.max_declarations;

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

/// One span occurrence of the set, before deduplication.
const Item = struct {
    /// The sort key, compared as one number: the peptide mass less its bucket's lowest (bits 32
    /// to 63; a slice's buckets are at most `max_bucket_width` wide), the role (bit 31, targets
    /// first), and the first four residues, I read as L, seven bits each, zero past the end (bits
    /// 3 to 30).
    key: u64,
    /// Where the span's residues start in the protein store; the record follows from it.
    offset: u32,
    len: u16,
    /// Bit 0 when the span starts its protein (after an initiator methionine too), bit 1 when it
    /// ends it; only for the ends some modification depends on, so equal peptides elsewhere merge.
    ends: u8,

    comptime {
        // `slice_capacity` counts on this width.
        std.debug.assert(@sizeOf(Item) == 16);
    }

    fn massLow(self: Item) u32 {
        return @intCast(self.key >> 32);
    }

    fn role(self: Item) Role {
        return @enumFromInt((self.key >> 31) & 1);
    }

    /// The key without the mass: equal for occurrences of one peptide.
    fn peptideKey(self: Item) u32 {
        return @truncate(self.key);
    }
};

fn itemKey(mass_low: u32, role: Role, residues: []const u8) u64 {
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
    role: InputRole,

    comptime {
        std.debug.assert(@sizeOf(Record) == 16);
    }
};

/// One input record as stored.
pub const RecordView = struct {
    /// The input's index, in the order the inputs were added.
    input: u16,
    /// The record's zero-based number within its input.
    ordinal: usize,
    identifier: []const u8,
    role: InputRole,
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
    space: *const Space,

    pub fn len(self: Occurrences) usize {
        return self.count;
    }

    pub fn iterator(self: Occurrences) OccurrenceIterator {
        return .{ .occurrences = self };
    }

    /// The representative occurrence.
    pub fn first(self: Occurrences) Occurrence {
        var occurrences = self.iterator();
        return occurrences.next().?;
    }

    /// How many records hold the entry, the roles of their inputs, and the representative
    /// occurrence, in one walk.
    pub fn spread(self: Occurrences) Spread {
        const records = self.space.records.items;
        var result: Spread = .{ .records = 0, .sources = .{}, .first = undefined };
        // Occurrences come in store order: a record's are adjacent.
        var end: u32 = 0;
        for (self.items) |*item| {
            if (!self.holds(item) or (result.records != 0 and item.offset < end)) continue;
            const index = self.space.recordAt(item.offset);
            const stored = records[index];
            if (result.records == 0) {
                const start = item.offset - stored.offset;
                result.first = .{ .record = index, .start = start, .end = start + item.len };
            }
            end = self.space.recordEnd(index);
            result.records += 1;
            result.sources.insert(stored.role);
        }
        return result;
    }

    /// Whether two entries have the same occurrences, as a decoy and its target do: the same
    /// span occurrences, held by the same forms.
    pub fn same(self: Occurrences, other: Occurrences) bool {
        return self.mask == other.mask and self.items.len == other.items.len and
            self.items.len != 0 and self.items[0].offset == other.items[0].offset and self.items[0].len == other.items[0].len;
    }

    fn holds(self: Occurrences, item: *const Item) bool {
        return (self.mask >> @intCast(item.ends)) & 1 != 0;
    }
};

pub const OccurrenceIterator = struct {
    occurrences: Occurrences,
    index: usize = 0,
    /// The record of the last occurrence, and where it ends in the store.
    record: usize = 0,
    end: u32 = 0,

    pub fn next(self: *OccurrenceIterator) ?Occurrence {
        const occurrences = self.occurrences;
        const records = occurrences.space.records.items;
        while (self.index < occurrences.items.len) {
            const item = &occurrences.items[self.index];
            self.index += 1;
            if (!occurrences.holds(item)) continue;
            if (item.offset >= self.end) {
                self.record = occurrences.space.recordAt(item.offset);
                self.end = occurrences.space.recordEnd(self.record);
            }
            const start = item.offset - records[self.record].offset;
            return .{ .record = self.record, .start = start, .end = start + item.len };
        }
        return null;
    }
};

/// The records an entry occurs in, the roles of their inputs, and its representative occurrence.
pub const Spread = struct {
    records: usize,
    sources: std.EnumSet(InputRole),
    first: Occurrence,
};

/// One entry of the space. `residues` borrows the iterator's state until its next `next` call.
pub const Entry = struct {
    /// Zero-based position in the space's order.
    id: u64,
    role: Role,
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

const empty_plan = mods.Plan{};

/// The header of `writeTable`.
pub const table_header = "entry\trole\tpeptidoform\tmass\tpair\tcollision\trecords\toccurrences\tsources\tinput\trecord\tidentifier\tstart\tend\n";

/// Writes `value` in decimal straight into the writer's buffer.
fn writeDecimal(writer: *std.Io.Writer, value: usize) std.Io.Writer.Error!void {
    const digits = output.decimalLength(value);
    output.writeDecimal(try writer.writableSlice(digits), value);
}

// --- Mass bins ---

/// Peptide masses are binned for planning: about 1.07 Da wide (2^30 nDa) below 2^46 nDa (about
/// 70 kDa), then one bin per doubling.
const bin_shift = 30;
const linear_bins = 1 << 16;
const bin_count = linear_bins + 64 - 46;
/// A crowded bin is counted again in up to this many parts.
const part_count = 1 << 16;
/// The widest bucket a slice sorts: an item holds its mass within the bucket in 32 bits.
const max_bucket_width: u64 = 1 << 32;

fn binOf(value: u64) usize {
    if (value < 1 << 46) return @intCast(value >> bin_shift);
    return linear_bins + (63 - @as(usize, @clz(value))) - 46;
}

fn binLow(bin: usize) u64 {
    if (bin < linear_bins) return @as(u64, bin) << bin_shift;
    return @as(u64, 1) << @intCast(46 + bin - linear_bins);
}

fn binHigh(bin: usize) u64 {
    if (bin + 1 == bin_count) return std.math.maxInt(u64);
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
};

// --- The space ---

pub const Space = struct {
    allocator: std.mem.Allocator,
    settings: Settings,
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
    residues: std.ArrayList(u8) = .empty,
    names: std.ArrayList(u8) = .empty,
    records: std.ArrayList(Record) = .empty,
    inputs: u16 = 0,
    counts: Counts = .{},
    slices: std.ArrayList(Slice) = .empty,
    /// Per block of `1 << record_block_shift` store offsets: the record holding its first.
    record_index: std.ArrayList(u32) = .empty,
    /// Span occurrences per mass bin, from the planning pass, and per part of the bins divided.
    bins: []u64 = &.{},
    part_counts: std.ArrayList(u64) = .empty,
    planned: bool = false,
    /// `counts.spans` and `counts.forms` come from a counting pass, not only from a build.
    forms_counted: bool = false,
    /// Span occurrences one slice holds: `slice_capacity`, lowered by tests to exercise slicing.
    capacity: usize = slice_capacity,
    /// After `error.PeptideMassTooCrowded`: the peptide mass and its span occurrences.
    overfull: Slice = .{ .min = 0, .max = 0, .spans = 0 },
    /// After `error.InputTooLarge` (a protein whose mass sum overflows) or `error.PeptideTooLong`
    /// from the planning pass: the stored record it stopped in, for `record`.
    stopped: ?usize = null,

    pub fn init(allocator: std.mem.Allocator, settings: Settings) !Space {
        if (settings.set.min_len == 0 or settings.set.min_len > settings.set.max_len) return error.InvalidLength;
        const modifications = settings.modifications orelse &empty_plan;
        try modifications.checkResidues();
        const table = modifications.residues();
        if (settings.identity == .il and table.of('I') != table.of('L')) return error.IlMassMismatch;
        const side: rules.Direction = if (settings.decoys == .none) .after else (decoy.cleavageOf(settings.set.profile.rule) orelse return error.RuleWithoutCleavageSide).side;
        const window = settings.set.mass orelse mass.Window{};
        if (window.min > window.max) return error.InvalidMass;
        const bounds = modifications.deltaBounds();
        const unbounded = std.math.maxInt(mass.Mass);
        return .{
            .allocator = allocator,
            .settings = settings,
            .modifications = modifications,
            .side = side,
            .span_min = window.min -| bounds.up,
            .span_max = if (window.max == unbounded) unbounded else window.max +| bounds.down,
            .entry_min = window.min,
            .entry_max = window.max,
            .ends_used = endsUsed(modifications),
            .single_form = modifications.onlyResidueFixed(),
            .every_form = settings.set.mass == null and !modifications.capped and modifications.formsHaveMass(settings.set.min_len),
            .anywhere_only = modifications.anywhereOnly(),
        };
    }

    pub fn deinit(self: *Space) void {
        self.residues.deinit(self.allocator);
        self.names.deinit(self.allocator);
        self.records.deinit(self.allocator);
        self.slices.deinit(self.allocator);
        self.part_counts.deinit(self.allocator);
        self.record_index.deinit(self.allocator);
        self.allocator.free(self.bins);
    }

    /// Reads every record of one input into the store. Inputs are numbered in the order they are
    /// added. A decoy input, a database that already holds decoys, needs `decoys = none`. Inputs
    /// come before the plan: once `plan` or `iterator` has run, `add` fails with `AlreadyPlanned`.
    pub fn add(self: *Space, reader: *fasta.Reader, role: InputRole) !void {
        if (self.planned) return error.AlreadyPlanned;
        if (role == .decoy and self.settings.decoys != .none) return error.DecoyInputWithDecoys;
        if (self.inputs == std.math.maxInt(u16)) return error.TooManyInputs;
        const input = self.inputs;
        self.inputs += 1;
        while (try reader.next()) |protein| {
            if (self.settings.set.rejects(protein.sequence)) {
                // Read, so counted, but never stored.
                self.counts.records += 1;
                self.counts.residues += protein.sequence.len;
                self.counts.rejected += 1;
                continue;
            }
            const offset = self.residues.items.len;
            if (protein.sequence.len > std.math.maxInt(u32) - offset) return error.InputTooLarge;
            if (protein.identifier.len > std.math.maxInt(u32) - self.names.items.len) return error.InputTooLarge;
            if (self.records.items.len == std.math.maxInt(u32) or protein.ordinal > std.math.maxInt(u32)) return error.InputTooLarge;
            const name_offset = self.names.items.len;
            try self.residues.appendSlice(self.allocator, protein.sequence);
            try self.names.appendSlice(self.allocator, protein.identifier);
            try self.records.append(self.allocator, .{
                .offset = @intCast(offset),
                .name_offset = @intCast(name_offset),
                .ordinal = @intCast(protein.ordinal),
                .input = input,
                .role = role,
            });
            self.counts.records += 1;
            self.counts.residues += protein.sequence.len;
        }
    }

    pub fn record(self: *const Space, index: usize) RecordView {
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
        const block = offset >> record_block_shift;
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

    /// The settings' spans whose peptide mass is `min` to `max`.
    fn spanSet(self: *const Space, min: u64, max: u64) digest.SpanSet {
        var set = self.settings.set;
        set.mass = .{ .min = min, .max = max, .residues = self.modifications.residues() };
        // The space reads no missed counts.
        set.nonspecific_sites = false;
        return set;
    }

    /// Counts every span and peptidoform exactly, without building any, and divides the peptide
    /// masses into slices of at most `capacity` span occurrences. Plans once; later calls return
    /// the same counts. Fails with `error.PeptideMassTooCrowded` when one exact peptide mass
    /// occurs more often than a slice holds (`overfull` names it).
    pub fn plan(self: *Space) !Counts {
        return self.planWith(true);
    }

    /// Plans the slices; with `count_forms`, also every span's forms, which needs the placer on
    /// each span. A build counts them itself.
    fn planWith(self: *Space, count_forms: bool) !Counts {
        if (self.planned) {
            if (count_forms and !self.forms_counted) try self.countForms();
            return self.counts;
        }
        const allocator = self.allocator;
        try self.indexRecords();
        if (self.bins.len == 0) self.bins = try allocator.alloc(u64, bin_count);
        const histogram = self.bins;
        @memset(histogram, 0);
        self.slices.clearRetainingCapacity();
        self.part_counts.clearRetainingCapacity();
        self.counts = .{ .records = self.counts.records, .residues = self.counts.residues, .rejected = self.counts.rejected };

        try self.countPass(histogram, count_forms);
        self.forms_counted = count_forms;

        var current: ?Slice = null;
        for (histogram, 0..) |count, bin| {
            if (count == 0) continue;
            if (count > self.capacity or binHigh(bin) - binLow(bin) >= max_bucket_width) {
                try self.flush(&current);
                try self.divide(@max(binLow(bin), self.span_min), @min(binHigh(bin), self.span_max));
                continue;
            }
            try self.pack(&current, .{ .min = binLow(bin), .max = binHigh(bin), .first = bin, .last = bin, .spans = count });
        }
        try self.flush(&current);
        for (self.slices.items) |*slice| {
            slice.min = @max(slice.min, self.span_min);
            slice.max = @min(slice.max, self.span_max);
            self.counts.largest = @max(self.counts.largest, slice.spans);
        }
        self.counts.slices = self.slices.items.len;
        self.planned = true;
        return self.counts;
    }

    /// One pass over the store: every span into `histogram` and the skipped spans counted, when
    /// `histogram` is given; with `count_forms`, every span's forms in the mass bounds.
    fn countPass(self: *Space, histogram: ?[]u64, count_forms: bool) !void {
        const allocator = self.allocator;
        var spans = try digest.Spans.init(allocator, self.spanSet(self.span_min, self.span_max));
        defer spans.deinit();
        var placer = mods.Placer.init(allocator, self.modifications);
        defer placer.deinit();
        placer.record_marks = false;
        const with_placer = count_forms and !self.single_form;
        for (0..self.records.items.len) |index| {
            errdefer |err| if (err == error.InputTooLarge or err == error.PeptideTooLong) {
                self.stopped = index;
            };
            const protein = self.sequence(index);
            if (protein.len == 0) continue;
            try spans.prepare(protein);
            if (histogram != null) self.counts.skipped += try spans.skipped();
            if (with_placer) {
                if (self.every_form) try placer.prepareCounting(protein) else try placer.prepare(protein);
            }
            var counter = PlanCounter{ .space = self, .spans = &spans, .placer = &placer, .protein_len = protein.len, .histogram = histogram, .count_forms = count_forms };
            try eachSpan(&spans, self.settings.set.specificity, &counter);
        }
    }

    /// Counts the spans and forms in the mass bounds after a plan without them.
    fn countForms(self: *Space) !void {
        self.counts.spans = 0;
        self.counts.forms = 0;
        try self.countPass(null, true);
        self.forms_counted = true;
    }

    /// Builds `record_index`: for each block of store offsets, the record holding its first.
    fn indexRecords(self: *Space) !void {
        const blocks = (self.residues.items.len >> record_block_shift) + 1;
        try self.record_index.resize(self.allocator, blocks);
        var holder: usize = 0;
        const records = self.records.items;
        for (self.record_index.items, 0..) |*slot, block| {
            const offset = block << record_block_shift;
            while (holder + 1 < records.len and records[holder + 1].offset <= offset) holder += 1;
            slot.* = @intCast(holder);
        }
    }

    /// Counts the span occurrences of peptide masses `low` to `high` again, in up to
    /// `part_count` parts, each a bucket no wider than `max_bucket_width`, and adds slices of
    /// whole parts; a part still too crowded is divided again, down to one exact mass.
    fn divide(self: *Space, low: u64, high: u64) !void {
        const allocator = self.allocator;
        // Wider than `part_count` buckets can cover: one pass per stretch they can.
        const stretch = max_bucket_width * part_count;
        if (high - low >= stretch) {
            var stretch_low = low;
            while (true) {
                const stretch_high = if (high - stretch_low >= stretch) stretch_low + (stretch - 1) else high;
                try self.divide(stretch_low, stretch_high);
                if (stretch_high == high) return;
                stretch_low = stretch_high + 1;
            }
        }
        const width = high - low;
        const bits: u7 = 64 - @as(u7, @clz(width));
        const shift: u6 = if (bits > 16) @intCast(bits - 16) else 0;
        const parts = try allocator.alloc(u64, @intCast((width >> shift) + 1));
        std.debug.assert(parts.len <= part_count);
        defer allocator.free(parts);
        @memset(parts, 0);

        var spans = try digest.Spans.init(allocator, self.spanSet(low, high));
        defer spans.deinit();
        for (0..self.records.items.len) |index| {
            const protein = self.sequence(index);
            if (protein.len == 0) continue;
            try spans.prepare(protein);
            var counter = PartCounter{ .parts = parts, .low = low, .shift = shift };
            try eachSpan(&spans, self.settings.set.specificity, &counter);
        }

        var current: ?Slice = null;
        for (parts, 0..) |count, part| {
            if (count == 0) continue;
            const part_low = low + (@as(u64, part) << shift);
            const part_high = @min(high, part_low + ((@as(u64, 1) << shift) - 1));
            if (count > self.capacity) {
                try self.flush(&current);
                if (shift == 0) {
                    self.overfull = .{ .min = part_low, .max = part_high, .spans = count };
                    return error.PeptideMassTooCrowded;
                }
                try self.divide(part_low, part_high);
                continue;
            }
            try self.pack(&current, .{ .min = part_low, .max = part_high, .first = part, .last = part, .whole = false, .low = low, .shift = shift, .spans = count });
        }
        try self.flush(&current);
    }

    /// Adds `unit`, one bin or one part of a divided range, to the slice being packed, or starts
    /// a new slice with it when the current one cannot hold its span occurrences too.
    fn pack(self: *Space, current: *?Slice, unit: Slice) !void {
        const allocator = self.allocator;
        if (current.*) |*slice| {
            if (slice.spans + unit.spans <= self.capacity) {
                if (!slice.whole) {
                    // Empty parts between keep their zero counts: buckets are contiguous.
                    for (slice.last + 1..unit.first) |_| try self.part_counts.append(allocator, 0);
                    try self.part_counts.append(allocator, unit.spans);
                }
                slice.spans += unit.spans;
                slice.max = unit.max;
                slice.last = unit.last;
                return;
            }
            try self.slices.append(allocator, slice.*);
        }
        current.* = unit;
        if (!unit.whole) {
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
    /// forms: the build counts spans and forms itself, and `counts` holds them, with the built
    /// totals, once the iterator ends. Fails as `plan` does. Release with `deinit`.
    pub fn iterator(self: *Space) !Iterator {
        _ = try self.planWith(false);
        // The built totals count this iteration alone.
        self.counts.spans = 0;
        self.counts.forms = 0;
        self.counts.targets = 0;
        self.counts.decoys = 0;
        self.counts.collisions = 0;
        const allocator = self.allocator;
        var items: std.ArrayList(Item) = .empty;
        errdefer items.deinit(allocator);
        try items.ensureTotalCapacityPrecise(allocator, @intCast(self.counts.largest));
        const starts = try allocator.alloc(u32, bin_count + 1);
        errdefer allocator.free(starts);
        const cursors = try allocator.alloc(u32, bin_count);
        var expander = mods.Placer.init(allocator, self.modifications);
        expander.record_marks = false;
        return .{ .space = self, .items = items, .starts = starts, .cursors = cursors, .expander = expander };
    }

    /// Writes an entry in ProForma 2.1, every modification inline: `[TERM]-` for the N-terminal
    /// group, `X[TERM]` for a residue, `-[TERM]` for the C-terminal group.
    pub fn writePeptidoform(self: *const Space, entry: Entry, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        const plan_value = self.modifications;
        const marks = &entry.placement;
        var mark: usize = 0;
        if (mark < marks.len and marks.slots[mark] == 0) {
            try writer.writeByte('[');
            try writer.writeAll(self.term(marks.ids[mark]));
            try writer.writeAll("]-");
            mark += 1;
        }
        // Residues without a modification go out in runs.
        const fixed_residue = &plan_value.fixed_residue[0];
        var run: usize = 0;
        for (entry.residues, 1..) |letter, slot| {
            const marked = mark < marks.len and marks.slots[mark] == slot;
            const fixed = fixed_residue[letter - 'A'];
            if (!marked and fixed == 0) continue;
            try writer.writeAll(entry.residues[run..slot]);
            run = slot;
            try writer.writeByte('[');
            if (marked) {
                try writer.writeAll(self.term(marks.ids[mark]));
                mark += 1;
            } else {
                try writer.writeAll(plan_value.fixedTerm(fixed - 1));
            }
            try writer.writeByte(']');
        }
        try writer.writeAll(entry.residues[run..]);
        if (mark < marks.len) {
            try writer.writeAll("-[");
            try writer.writeAll(self.term(marks.ids[mark]));
            try writer.writeByte(']');
        }
    }

    /// Writes the entries `entries` hands out as the `zpx space` table: one row per entry, its
    /// id, role, peptidoform, mass, pair, collision flag, records, occurrences, source roles, and
    /// representative occurrence (input, record, identifier, start, end). The header waits for the
    /// first entry, so a build failing early writes nothing; an empty space writes the header
    /// alone. On failure the writer may hold part of the table, which the caller discards.
    pub fn writeTable(self: *Space, entries: *Iterator, writer: *std.Io.Writer) !void {
        var wrote_header = false;
        var spread: Spread = undefined;
        var last: ?Occurrences = null;
        // Each row's fields, written straight into the output buffer.
        while (try entries.next()) |entry| {
            if (!wrote_header) {
                try writer.writeAll(table_header);
                wrote_header = true;
            }
            try writeDecimal(writer, entry.id);
            try writer.writeAll(if (entry.role == .target) "\ttarget\t" else "\tdecoy\t");
            try self.writePeptidoform(entry, writer);
            try writer.writeByte('\t');
            try mass.formatDaltons(entry.mass, writer);
            try writer.writeByte('\t');
            if (entry.pair) |pair| try writeDecimal(writer, pair);
            try writer.writeAll(if (entry.role == .target) "\t" else if (entry.collision) "\t1" else "\t0");

            // A decoy shares its target's occurrences: the spread is reused, not walked again.
            const occurrences = entry.occurrences;
            if (last == null or !last.?.same(occurrences)) {
                spread = occurrences.spread();
                last = occurrences;
            }
            try writer.writeByte('\t');
            try writeDecimal(writer, spread.records);
            try writer.writeByte('\t');
            try writeDecimal(writer, occurrences.len());
            try writer.writeByte('\t');
            var first_source = true;
            for ([_]InputRole{ .target, .contaminant, .entrapment, .decoy }) |role| {
                if (!spread.sources.contains(role)) continue;
                if (!first_source) try writer.writeByte(',');
                first_source = false;
                try writer.writeAll(@tagName(role));
            }
            const first = spread.first;
            const holder = self.record(first.record);
            try writer.writeByte('\t');
            try writeDecimal(writer, holder.input);
            try writer.writeByte('\t');
            try writeDecimal(writer, holder.ordinal);
            try writer.writeByte('\t');
            try writer.writeAll(holder.identifier);
            try writer.writeByte('\t');
            try writeDecimal(writer, first.start);
            try writer.writeByte('\t');
            try writeDecimal(writer, first.end);
            try writer.writeByte('\n');
        }
        // The header waits for the first entry so that a build failing early writes nothing.
        if (!wrote_header) try writer.writeAll(table_header);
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
        .protein_n = span.start == 0 or (spans.options.initiator_start and span.start == 1),
        .protein_c = span.end == protein_len,
    };
}

// --- Building ---

/// Calls `visitor.span(start, end, base)` for every span of the protein `spans` holds, its
/// peptide mass `base`, choosing the cursor once per protein so its steps inline.
inline fn eachSpan(spans: *const digest.Spans, specificity: cleavage.Specificity, visitor: anytype) !void {
    const running = spans.options.mass.?.running;
    switch (specificity) {
        .full => {
            var cursor = try spans.massWindowCursor();
            while (cursor.next()) |span| try visitor.span(span.start, span.end, running[span.end] - running[span.start] + mass.water);
        },
        .none => {
            var cursor = try spans.massEndCursor();
            while (cursor.next()) |starts| {
                const top = running[starts.end] + mass.water;
                for (starts.first..starts.last + 1) |start| try visitor.span(start, starts.end, top - running[start]);
            }
        },
        .semi => {
            var cursor = try spans.massSiteCursor();
            while (cursor.next()) |run| {
                if (run.by_start) {
                    const from = running[run.anchor];
                    for (run.first..run.last + 1) |end| try visitor.span(run.anchor, end, running[end] - from + mass.water);
                } else {
                    const top = running[run.anchor] + mass.water;
                    for (run.first..run.last + 1) |start| try visitor.span(start, run.anchor, top - running[start]);
                }
            }
        },
    }
}

/// The planning pass over one protein: every span into its bin, and its forms counted.
const PlanCounter = struct {
    space: *Space,
    spans: *const digest.Spans,
    placer: *mods.Placer,
    protein_len: usize,
    histogram: ?[]u64,
    count_forms: bool,

    fn span(self: *PlanCounter, start: usize, end: usize, base: u64) !void {
        const space = self.space;
        if (end - start > max_peptide_len) return error.PeptideTooLong;
        // Slices hold every span in the window; one whose forms all miss the mass bounds gives
        // no entry.
        if (self.histogram) |histogram| histogram[binOf(base)] += 1;
        if (!self.count_forms) return;
        const window = cleavage.Window{ .start = start, .end = end, .missed = 0 };
        const forms: u64 = if (space.single_form) 1 else if (space.every_form) (try self.placer.countSpan(spanContext(self.spans, window, self.protein_len))).forms else blk: {
            try self.placer.select(spanContext(self.spans, window, self.protein_len));
            break :blk try self.placer.countWithin(base, space.entry_min, space.entry_max);
        };
        if (forms == 0) return;
        space.counts.spans += 1;
        space.counts.forms = std.math.add(u64, space.counts.forms, forms) catch return error.CounterOverflow;
    }
};

/// The counting pass of a divided bin over one protein: every span into its part.
const PartCounter = struct {
    parts: []u64,
    low: u64,
    shift: u6,

    inline fn span(self: *PartCounter, _: usize, _: usize, base: u64) !void {
        self.parts[@intCast((base - self.low) >> self.shift)] += 1;
    }
};

/// The collecting pass of a slice over one protein: every span into its bucket.
const Collector = struct {
    iterator: *Iterator,
    slice: Slice,
    buckets: usize,
    offset: u32,
    protein: []const u8,
    role: Role,
    initiator: bool,

    inline fn span(self: *Collector, start: usize, end: usize, base: u64) !void {
        const iterator = self.iterator;
        const slice = self.slice;
        const bucket = bucketOf(slice, base);
        // The plan counted every bucket exactly; a span outside them is a defect.
        if (bucket >= self.buckets or iterator.cursors[bucket] == iterator.starts[bucket + 1]) return error.PlanMismatch;
        const protein_n = start == 0 or (self.initiator and start == 1);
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

/// The occurrences of one distinct peptide in the current group, or a generated decoy's.
const Run = struct {
    role: Role,
    /// The run's items in the slice; a generated decoy's are its target's.
    start: u32,
    len: u32,
    /// Residues in the group's scratch: each peptide's copied there once from the store, which
    /// holds them in protein order, not mass order.
    offset: u32,
    residues_len: u16,
    /// The first four residues, I read as L, as `Item.prefix`.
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
    partner: u32 = no_partner,
    /// The group position of the run's first entry.
    first: u32 = 0,
    /// Some form's placement is too wide for a packed key (`wide_key`).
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
    /// The group position of a generated decoy's target or a target's decoy.
    pair: u32 = no_partner,
};

const no_partner = std.math.maxInt(u32);

/// How many occurrences ahead the group builder fetches residues.
const prefetch_distance = 16;

pub const Iterator = struct {
    space: *Space,
    /// The current slice's span occurrences, bucket after bucket; `starts[b]` is where bucket `b`
    /// begins and `cursors[b]` where its next one goes while collecting.
    items: std.ArrayList(Item),
    starts: []u32,
    cursors: []u32,
    /// Expands one distinct peptide into its forms.
    expander: mods.Placer,
    /// The variable candidates of the peptide being expanded, for plans with every modification on
    /// residues anywhere, and the uses of each capped modification so far.
    candidates: std.ArrayList(mods.Candidate) = .empty,
    used: [mods.max_declarations]u8 = @splat(0),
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

    pub fn deinit(self: *Iterator) void {
        const allocator = self.space.allocator;
        self.items.deinit(allocator);
        allocator.free(self.starts);
        allocator.free(self.cursors);
        self.expander.deinit();
        self.candidates.deinit(allocator);
        if (self.spans) |*spans| spans.deinit();
        self.runs.deinit(allocator);
        self.forms.deinit(allocator);
        self.emission.deinit(allocator);
        self.order.deinit(allocator);
        self.pairs.deinit(allocator);
        self.scratch.deinit(allocator);
    }

    /// The next entry, or null after the last. The space's `counts` hold the built totals once
    /// this returns null.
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

    /// Builds every remaining entry without handing it out, so `counts` holds the built totals.
    pub fn finish(self: *Iterator) !void {
        while (true) {
            self.emit_at = self.emission.items.len;
            if (!try self.refill()) return;
        }
    }

    /// Builds the next group with an entry, slice by slice; false after the last. Kept out of
    /// `next` so the per-entry path stays small.
    noinline fn refill(self: *Iterator) !bool {
        while (self.emit_at == self.emission.items.len) {
            if (self.position < self.items.items.len) {
                try self.buildGroup();
            } else if (self.slice < self.space.slices.items.len) {
                try self.buildSlice(self.space.slices.items[self.slice]);
                self.slice += 1;
            } else return false;
        }
        return true;
    }

    fn residuesOf(self: *const Iterator, run: *const Run) []const u8 {
        return self.scratch.items[run.offset..][0..run.residues_len];
    }

    fn entry(self: *const Iterator, run: *const Run, index: u32) Entry {
        const items = self.items.items[run.start..][0..run.len];
        const occurrences: Occurrences = .{ .items = items, .mask = run.ends_present, .count = items.len, .space = self.space };
        if (run.single) {
            return .{
                .id = self.group_id + run.first,
                .role = run.role,
                .residues = self.residuesOf(run),
                .placement = .{},
                .mass = self.group_base,
                .pair = if (run.partner == no_partner) null else self.group_id + self.runs.items[run.partner].first,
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
            .pair = if (form.pair == no_partner) null else self.group_id + form.pair,
            .collision = run.collision,
            .occurrences = held,
        };
    }

    /// Collects every span occurrence of one slice straight into its bucket, whose size the plan
    /// counted, and sorts each bucket.
    fn buildSlice(self: *Iterator, slice: Slice) !void {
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
        self.current = slice;
        self.bucket = 0;
        const items = self.items.items;
        self.runs.clearRetainingCapacity();
        self.emission.clearRetainingCapacity();
        self.emit_at = 0;
        self.emit_form = 0;
        self.position = 0;
        if (self.spans) |*spans| spans.deinit();
        self.spans = null;
        self.spans = try digest.Spans.init(space.allocator, space.spanSet(slice.min, slice.max));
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
                .role = if (stored.role == .decoy) .decoy else .target,
                .initiator = spans.options.initiator_start,
            };
            try eachSpan(spans, space.settings.set.specificity, &collector);
        }
        for (0..buckets) |bucket| {
            if (self.cursors[bucket] != self.starts[bucket + 1]) return error.PlanMismatch;
            sortItems(items[self.starts[bucket]..self.starts[bucket + 1]], ItemOrder{ .residues = space.residues.items });
        }
    }

    /// Splits the next run of equal peptide masses into distinct peptides, expands their forms,
    /// makes their decoys, and flags collisions.
    fn buildGroup(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const store = space.residues.items;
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

        // Runs and residues grow with the group's distinct peptides, not its occurrences.
        var index = start;
        var target_runs: usize = 0;
        while (index < end) {
            // Residues sit in the store in protein order, not mass order: fetch ahead.
            if (index + prefetch_distance < items.len) @prefetch(&store[items[index + prefetch_distance].offset], .{});
            const item = &items[index];
            var ends_present: u8 = @as(u8, 1) << @intCast(item.ends);
            var run_end = index + 1;
            while (run_end < end and samePeptide(store, item, &items[run_end])) : (run_end += 1) {
                ends_present |= @as(u8, 1) << @intCast(items[run_end].ends);
            }
            const offset = self.scratch.items.len;
            try self.scratch.appendSlice(allocator, store[item.offset..][0..item.len]);
            try self.runs.append(allocator, .{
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
        // Forms of every peptide; runs come targets first, then decoy inputs.
        for (0..self.runs.items.len) |run| try self.expand(@intCast(run), base);
        try self.countOccurrences();

        if (space.settings.decoys == .@"enzyme-reverse") {
            // Each target peptide's decoy residues, then the decoy runs in residue order.
            self.order.clearRetainingCapacity();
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
                try self.order.append(allocator, @intCast(self.runs.items.len));
                try self.runs.append(allocator, generated);
            }
            sortDecoyRuns(self.order.items, DecoyRunOrder{ .runs = self.runs.items, .scratch = self.scratch.items }, 0);
        }

        // Output order and positions: targets, decoy inputs, then generated decoys by residues.
        var position: u32 = 0;
        const item_runs = self.runs.items.len - self.order.items.len;
        for (0..item_runs) |run| try self.place(@intCast(run), &position);
        const target_forms = if (target_runs == 0) 0 else blk: {
            var forms: u64 = 0;
            for (self.runs.items[0..target_runs]) |run| forms += run.forms_len;
            break :blk forms;
        };
        if (space.settings.decoys == .@"enzyme-reverse") {
            for (self.order.items) |run| try self.place(run, &position);
            // Mirrored forms, in placement order, and the pairs across.
            for (self.order.items) |run| {
                const decoy_run = &self.runs.items[run];
                if (decoy_run.single) continue;
                const source = self.runs.items[decoy_run.partner];
                const first = self.forms.items.len;
                if (space.anywhere_only and !source.wide and source.residues_len < 511) {
                    // Each target's decoy key straight from the target's marks: sorted as
                    // (key, target) pairs and decoded, no placement mirrored or moved.
                    try self.pairs.resize(allocator, source.forms_len);
                    const pairs = self.pairs.items;
                    for (pairs, 0..) |*pair, at| {
                        const target = &self.forms.items[source.forms_start + at];
                        pair.* = .{ .key = mirroredKey(&target.placement, source.residues_len, space.side), .target = @intCast(at) };
                    }
                    if (pairs.len > 1) sort(KeyPair, pairs, KeyPairOrder{});
                    decoy_run.forms_start = @intCast(first);
                    try self.forms.ensureUnusedCapacity(allocator, pairs.len);
                    for (pairs, 0..) |pair, at| {
                        const target = &self.forms.items[source.forms_start + pair.target];
                        target.pair = decoy_run.first + @as(u32, @intCast(at));
                        self.forms.appendAssumeCapacity(.{
                            .placement = decodeKey(pair.key),
                            .key = pair.key,
                            .mass = target.mass,
                            .mask = target.mask,
                            .pair = source.first + pair.target,
                        });
                    }
                    continue;
                }
                for (0..source.forms_len) |at| {
                    const target = self.forms.items[source.forms_start + at];
                    const mirrored = mirror(target.placement, source.residues_len, space.side);
                    try self.forms.append(allocator, .{
                        .placement = mirrored,
                        .key = placementKey(&mirrored),
                        .mass = target.mass,
                        .mask = target.mask,
                        // The target's position, until the sort settles the decoy's.
                        .pair = source.first + @as(u32, @intCast(at)),
                    });
                }
                const generated = self.forms.items[first..];
                if (generated.len > 1) sort(Form, generated, FormOrder{});
                for (generated, 0..) |form, at| {
                    self.forms.items[source.forms_start + (form.pair - source.first)].pair = self.runs.items[run].first + @as(u32, @intCast(at));
                }
                self.runs.items[run].forms_start = @intCast(first);
            }
        }

        self.next_id += position;
        space.counts.targets += target_forms;
        space.counts.decoys += position - target_forms;
        self.collision_target = 0;
        if (self.runs.items.len > target_runs) self.flagCollisions(target_runs);
    }

    /// Adds the group's span occurrences with a form in the mass bounds, and their forms, to the
    /// counts: what the plan counts span by span with the placer.
    fn countOccurrences(self: *Iterator) error{CounterOverflow}!void {
        const counts = &self.space.counts;
        for (self.runs.items) |*run| {
            if (run.forms_len == 0) continue;
            if (run.single) {
                counts.spans += run.len;
                counts.forms += run.len;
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
                counts.spans += run.len;
                const held = std.math.mul(u64, run.len, run.forms_len) catch return error.CounterOverflow;
                counts.forms = std.math.add(u64, counts.forms, held) catch return error.CounterOverflow;
                continue;
            }
            // Forms that need protein ends: each occurrence counts the forms it holds.
            for (self.items.items[run.start..][0..run.len]) |item| {
                var held: u64 = 0;
                for (forms) |form| held += (form.mask >> @intCast(item.ends)) & 1;
                if (held == 0) continue;
                counts.spans += 1;
                counts.forms = std.math.add(u64, counts.forms, held) catch return error.CounterOverflow;
            }
        }
    }

    /// Gives a run with entries its group position and its place in the output.
    fn place(self: *Iterator, run_index: u32, position: *u32) !void {
        const run = &self.runs.items[run_index];
        if (run.forms_len == 0) return;
        run.first = position.*;
        position.* += run.forms_len;
        try self.emission.append(self.space.allocator, run_index);
    }

    /// The variable candidates of `residues` when every modification sits on residues anywhere.
    fn anywhereCandidates(self: *Iterator, residues: []const u8) !void {
        const plan = self.space.modifications;
        self.candidates.clearRetainingCapacity();
        for (residues, 1..) |letter, slot| {
            const index = letter - 'A';
            const variable = plan.variable_residue[0][index];
            if (variable == 0) continue;
            const fixed = plan.fixed_residue[0][index];
            try self.candidates.append(self.space.allocator, .{ .slot = @intCast(slot), .mask = variable, .displaced = if (fixed != 0) plan.fixed[fixed - 1].delta else 0 });
        }
    }

    /// Expands one peptide: its forms in the mass bounds for each `ends` value among its
    /// occurrences, equal forms merged, in placement order; or the one plain form.
    fn expand(self: *Iterator, run_index: u32, base: u64) !void {
        const space = self.space;
        const allocator = space.allocator;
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
        var expansion = Expansion{ .forms = &self.forms, .allocator = allocator, .base = base, .min = space.entry_min, .max = space.entry_max };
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
        sort(Form, forms, FormOrder{});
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
        return orderFolded(self.residuesOf(a), self.residuesOf(b));
    }

    /// Advances `collision_target` to the first target not below the decoy run, I read as L, and
    /// looks through the targets equal to it that far.
    fn flagCollision(self: *Iterator, run: u32, target_runs: usize) void {
        const candidate = &self.runs.items[run];
        if (candidate.forms_len == 0) return;
        const residues = self.residuesOf(candidate);
        const exact = self.space.settings.identity == .exact;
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
            self.space.counts.collisions += candidate.forms_len;
            return;
        }
    }
};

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

    fn visit(self: *AnywhereWalk, depth: usize, from: usize, delta: mods.Delta, marks: Placement, key: u64) !void {
        const iterator = self.iterator;
        const space = iterator.space;
        const plan = space.modifications;
        const total = @as(i128, self.base) + delta;
        if (total > 0 and total >= space.entry_min and total <= space.entry_max) {
            self.wide = self.wide or key == wide_key;
            try iterator.forms.append(space.allocator, .{ .placement = marks, .key = key, .mass = @intCast(total), .mask = self.mask });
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
                const next_key = if (key == wide_key or depth >= 4 or candidate.slot >= 511) wide_key else key | ((@as(u64, candidate.slot) + 1) << 6 | id) << @intCast(15 * (3 - depth));
                try self.visit(depth + 1, index + 1, delta + plan.variable[id].delta - candidate.displaced, next, next_key);
                iterator.used[id] -= 1;
            }
        }
    }
};

/// A generated decoy form's packed key and its target's index among the target's forms.
const KeyPair = struct { key: u64, target: u32 };

const KeyPairOrder = struct {
    fn lessThan(_: KeyPairOrder, a: *const KeyPair, b: *const KeyPair) bool {
        return a.key < b.key;
    }
};

/// The placement a packed key (not `wide_key`) holds.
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
    if (marks.len > 4) return wide_key;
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
        slots[count] = switch (side) {
            .after => len - marks.slots[index],
            .before => len + 2 - marks.slots[index],
        };
        ids[count] = marks.ids[index];
        count += 1;
    }
    if (kept_last) {
        slots[count] = len;
        ids[count] = marks.ids[marks.len - 1];
        count += 1;
    }
    var key: u64 = 0;
    for (0..4) |at| {
        key <<= 15;
        if (at >= count) continue;
        if (slots[at] >= 511) return wide_key;
        key |= (@as(u64, slots[at]) + 1) << 6 | ids[at];
    }
    return key;
}

/// Receives the forms of one peptide from `mods.Placer.forEach`.
const Expansion = struct {
    forms: *std.ArrayList(Form),
    allocator: std.mem.Allocator,
    base: u64,
    min: u64,
    max: u64,
    mask: u8 = 0,

    pub fn form(self: *Expansion, placer: *mods.Placer, depth: usize, delta: mods.Delta) !void {
        const total = @as(i128, self.base) + delta;
        if (total <= 0 or total < self.min or total > self.max) return;
        const marks = placement(placer, depth);
        try self.forms.append(self.allocator, .{ .placement = marks, .key = placementKey(&marks), .mass = @intCast(total), .mask = self.mask });
    }
};

/// Sorts span occurrences by `ItemOrder`: in place by key (mass, role, first four residues), a
/// digit of up to 11 bits at a time from the top, about one part per item, then each part of one
/// key by its residues past the fourth.
fn sortItems(items: []Item, order: ItemOrder) void {
    if (items.len <= 32) return sort(Item, items, order);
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
    var heads_buffer: [2048]u32 = undefined;
    var tails_buffer: [2048]u32 = undefined;
    const heads = heads_buffer[0..parts];
    const tails = tails_buffer[0..parts];
    @memset(heads, 0);
    for (items) |item| heads[@intCast((item.key - low) >> shift)] += 1;
    var total: u32 = 0;
    for (heads, tails) |*head, *tail| {
        total += head.*;
        tail.* = total;
        head.* = total - head.*;
    }
    // Each item moves straight to its part, the displaced one taking its turn.
    for (0..parts) |part| {
        while (heads[part] < tails[part]) {
            var value = items[heads[part]];
            var key: usize = @intCast((value.key - low) >> shift);
            while (key != part) {
                const displaced = items[heads[key]];
                items[heads[key]] = value;
                heads[key] += 1;
                value = displaced;
                key = @intCast((value.key - low) >> shift);
            }
            items[heads[part]] = value;
            heads[part] += 1;
        }
    }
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
    const parts = 27 * 2;
    var heads: [parts]u32 = @splat(0);
    for (items) |item| heads[order.digit(item, depth)] += 1;
    var tails: [parts]u32 = undefined;
    var total: u32 = 0;
    for (&heads, &tails) |*head, *tail| {
        total += head.*;
        tail.* = total;
        head.* = total - head.*;
    }
    for (0..parts) |part| {
        while (heads[part] < tails[part]) {
            var value = items[heads[part]];
            var key = order.digit(value, depth);
            while (key != part) {
                const displaced = items[heads[key]];
                items[heads[key]] = value;
                heads[key] += 1;
                value = displaced;
                key = order.digit(value, depth);
            }
            items[heads[part]] = value;
            heads[part] += 1;
        }
    }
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
    if (budget == 0) return sort(Item, items, order);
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
    sort(Item, items[less..greater], OffsetOrder{});
    sortSameKey(items[0..less], order, budget - 1);
    sortSameKey(items[greater..], order, budget - 1);
}

const OffsetOrder = struct {
    fn lessThan(_: OffsetOrder, a: *const Item, b: *const Item) bool {
        return a.offset < b.offset;
    }
};

/// Sorts generated decoy runs by `DecoyRunOrder`, whose first `depth` residues, I read as L, are
/// equal: in place by the residue at `depth`, then each part by comparison once it is small.
fn sortDecoyRuns(runs: []u32, order: DecoyRunOrder, depth: usize) void {
    if (runs.len <= 32) return sort(u32, runs, order);
    // Part 0: residues that end at `depth`; 1 to 26: the residue there, A to Z.
    var heads: [27]u32 = @splat(0);
    for (runs) |run| heads[order.digit(run, depth)] += 1;
    var tails: [27]u32 = undefined;
    var total: u32 = 0;
    for (&heads, &tails) |*head, *tail| {
        total += head.*;
        tail.* = total;
        head.* = total - head.*;
    }
    for (0..27) |part| {
        while (heads[part] < tails[part]) {
            var value = runs[heads[part]];
            var key = order.digit(value, depth);
            while (key != part) {
                const displaced = runs[heads[key]];
                runs[heads[key]] = value;
                heads[key] += 1;
                value = displaced;
                key = order.digit(value, depth);
            }
            runs[heads[part]] = value;
            heads[part] += 1;
        }
    }
    var start: u32 = 0;
    for (tails, 0..) |end, part| {
        if (end - start > 1) {
            if (part == 0) sort(u32, runs[start..end], order) else sortDecoyRuns(runs[start..end], order, depth + 1);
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
    const folded = orderFolded(a, b);
    if (folded != .eq) return folded;
    return orderBytes(a, b);
}

/// Byte order of two residue strings, I read as L; eight residues at a time.
fn orderFolded(a: []const u8, b: []const u8) std.math.Order {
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

/// Peptide mass, then role, then residues (I read as L, then bytes), then the occurrence.
const ItemOrder = struct {
    residues: []const u8,

    fn lessThan(self: ItemOrder, a: *const Item, b: *const Item) bool {
        if (a.key != b.key) return a.key < b.key;
        switch (orderPeptides(self.residues[a.offset..][0..a.len], self.residues[b.offset..][0..b.len])) {
            .lt => return true,
            .gt => return false,
            .eq => return a.offset < b.offset,
        }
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

    fn lessThan(self: DecoyRunOrder, a: *const u32, b: *const u32) bool {
        const x = self.runs[a.*].prefix;
        const y = self.runs[b.*].prefix;
        if (x != y) return x < y;
        return orderPeptides(self.residues(a.*), self.residues(b.*)) == .lt;
    }
};

const FormOrder = struct {
    fn lessThan(_: FormOrder, a: *const Form, b: *const Form) bool {
        if (a.key != wide_key and b.key != wide_key) return a.key < b.key;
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
        const slot: u32 = switch (side) {
            .after => len - slots[index],
            .before => len + 2 - slots[index],
        };
        result.push(slot, source.ids[index]);
    }
    if (kept) |mark| result.push(len, source.ids[mark]);
    for (slots[high + @intFromBool(kept != null) ..], high + @intFromBool(kept != null)..) |_, mark| result.push(len + 1, source.ids[mark]);
    return result;
}

/// A placement as one number in placement order, when it has at most four marks on slots below
/// 511: each mark `(slot + 1) << 6 | id` in 15 bits, the first highest, zero past the last.
/// Others get `wide_key`, above every packed key, and compare as placements.
fn placementKey(placement_value: *const Placement) u64 {
    if (placement_value.len > 4) return wide_key;
    var key: u64 = 0;
    for (0..4) |index| {
        key <<= 15;
        if (index >= placement_value.len) continue;
        const slot = placement_value.slots[index];
        if (slot >= 511) return wide_key;
        key |= (@as(u64, slot) + 1) << 6 | placement_value.ids[index];
    }
    return key;
}

const wide_key = std.math.maxInt(u64);

/// Sorts `items` by `order.lessThan`: an introsort that moves whole values and inserts by
/// shifting. Values here are wide, and `std.sort` swaps them byte by byte.
fn sort(comptime T: type, items: []T, order: anytype) void {
    if (items.len < 2) return;
    introsort(T, items, order, 2 * std.math.log2_int(usize, items.len));
}

fn introsort(comptime T: type, all: []T, order: anytype, depth_limit: usize) void {
    var items = all;
    var depth = depth_limit;
    while (items.len > 16) {
        if (depth == 0) {
            const Context = struct {
                items: []T,
                order: @TypeOf(order),

                pub fn lessThan(self: @This(), a: usize, b: usize) bool {
                    return self.order.lessThan(&self.items[a], &self.items[b]);
                }

                pub fn swap(self: @This(), a: usize, b: usize) void {
                    std.mem.swap(T, &self.items[a], &self.items[b]);
                }
            };
            std.sort.heapContext(0, items.len, Context{ .items = items, .order = order });
            return;
        }
        depth -= 1;
        // Median of three to the front as the pivot, then a Hoare partition around it.
        const middle = items.len / 2;
        const last = items.len - 1;
        if (order.lessThan(&items[middle], &items[0])) swapValues(T, items, middle, 0);
        if (order.lessThan(&items[last], &items[middle])) {
            swapValues(T, items, last, middle);
            if (order.lessThan(&items[middle], &items[0])) swapValues(T, items, middle, 0);
        }
        swapValues(T, items, 0, middle);
        var low: usize = 1;
        var high: usize = last;
        while (true) {
            while (order.lessThan(&items[low], &items[0])) low += 1;
            while (order.lessThan(&items[0], &items[high])) high -= 1;
            if (low >= high) break;
            swapValues(T, items, low, high);
            low += 1;
            high -= 1;
        }
        swapValues(T, items, 0, high);
        // Recurse into the smaller side, loop on the larger.
        if (high < items.len - high) {
            introsort(T, items[0..high], order, depth);
            items = items[high + 1 ..];
        } else {
            introsort(T, items[high + 1 ..], order, depth);
            items = items[0..high];
        }
    }
    if (items.len < 2) return;
    for (1..items.len) |i| {
        if (!order.lessThan(&items[i], &items[i - 1])) continue;
        const value = items[i];
        var j = i;
        while (j > 0 and order.lessThan(&value, &items[j - 1])) : (j -= 1) items[j] = items[j - 1];
        items[j] = value;
    }
}

fn swapValues(comptime T: type, items: []T, a: usize, b: usize) void {
    const value = items[a];
    items[a] = items[b];
    items[b] = value;
}

/// Byte order of two strings, eight bytes at a time.
fn orderBytes(a: []const u8, b: []const u8) std.math.Order {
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

/// Writes a decoy's residues: the cleavage-side residue in place, the rest reversed.
fn writeDecoy(side: rules.Direction, residues: []const u8, out: []u8) void {
    const len = residues.len;
    switch (side) {
        .after => {
            for (residues[0 .. len - 1], 0..) |letter, at| out[len - 2 - at] = letter;
            out[len - 1] = residues[len - 1];
        },
        .before => {
            out[0] = residues[0];
            for (residues[1..], 1..) |letter, at| out[len - at] = letter;
        },
    }
}

// --- Tests ---

test "[unit] - [search space]: mass bins tile every peptide mass in order" {
    try std.testing.expectEqual(@as(usize, 0), binOf(0));
    try std.testing.expectEqual(@as(usize, linear_bins - 1), binOf((1 << 46) - 1));
    try std.testing.expectEqual(@as(usize, linear_bins), binOf(1 << 46));
    try std.testing.expectEqual(@as(usize, bin_count - 1), binOf(std.math.maxInt(u64)));
    for ([_]usize{ 0, 1, 1000, linear_bins - 1, linear_bins, linear_bins + 5, bin_count - 2 }) |bin| {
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

test "[unit] - [search space]: the sort orders any input, duplicates and runs included" {
    const Order = struct {
        fn lessThan(_: @This(), a: *const u32, b: *const u32) bool {
            return a.* < b.*;
        }
    };
    var prng = std.Random.DefaultPrng.init(0x5017);
    const random = prng.random();
    var values: [3000]u32 = undefined;
    var expected: [3000]u32 = undefined;
    for (0..300) |trial| {
        const len = random.uintLessThan(usize, values.len);
        const spread = 1 + random.uintLessThan(u32, 50) * @as(u32, @intCast(trial % 3));
        for (values[0..len], 0..) |*value, index| value.* = switch (trial % 4) {
            0 => random.uintLessThan(u32, spread + 1),
            1 => @intCast(index),
            2 => @intCast(len - index),
            else => random.int(u32),
        };
        @memcpy(expected[0..len], values[0..len]);
        std.sort.pdq(u32, expected[0..len], {}, std.sort.asc(u32));
        sort(u32, values[0..len], Order{});
        try std.testing.expectEqualSlices(u32, expected[0..len], values[0..len]);
    }
    // The depth limit sends a hostile input to the heap sort; it still sorts.
    for (values[0..64], 0..) |*value, index| value.* = @intCast(64 - index);
    introsort(u32, values[0..64], Order{}, 0);
    for (values[0..64], 1..) |value, want| try std.testing.expectEqual(@as(u32, @intCast(want)), value);
}

test "[unit] - [search space]: byte order compares by words and by bytes alike" {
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
    const order = ItemOrder{ .residues = &store };
    var expected = items;
    sort(Item, &expected, order);
    for ([_]usize{ 32, 1, 0 }) |budget| {
        var actual = items;
        sortSameKey(&actual, order, budget);
        for (expected, actual) |want, got| try std.testing.expectEqual(want.offset, got.offset);
    }
}

test "[unit] - [search space]: folded order reads I as L, by words and by bytes alike" {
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
            if (ka != wide_key and kb != wide_key) try std.testing.expectEqual(want, std.math.order(ka, kb));
            for ([_]rules.Direction{ .after, .before }) |side| {
                // Mirrored marks against each residue moved one by one.
                var want_mirror: Placement = .{};
                var moved: [8]struct { u32, u8 } = undefined;
                for (a.slots[0..a.len], a.ids[0..a.len], 0..) |slot, id, at| {
                    const to: u32 = if (slot == 0 or slot == len + 1) slot else @intCast(Space.decoyPosition(side, slot - 1, len) + 1);
                    moved[at] = .{ to, id };
                }
                std.mem.sort(struct { u32, u8 }, moved[0..a.len], {}, struct {
                    fn lessThan(_: void, x: struct { u32, u8 }, y: struct { u32, u8 }) bool {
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
