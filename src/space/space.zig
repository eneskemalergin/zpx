//! The search space of one set definition: every distinct target peptidoform with its exact mass,
//! the proteins it occurs in, its decoy, and whether that decoy collides with a target.
//!
//! The inputs are read once into a protein store. A planning pass counts every peptidoform
//! exactly, binned by peptide mass, without building any. The build then runs in mass slices
//! sized to a memory budget. Equal peptidoforms share their residues, a decoy is a permutation of
//! its target's residues, and a colliding target holds the decoy's residues up to I and L, which
//! weigh the same: all three share their peptide mass, so deduplication, pairing, and collisions
//! stay inside one slice. Entries come out ordered by peptide mass, then by the canonical key (role,
//! residues, placement), which is the same order for every budget.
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

/// The memory budget when the caller gives none: 1 GiB.
pub const default_memory: usize = 1 << 30;

/// Bytes one peptidoform occurrence takes in a slice; a budget holds the protein store and
/// `bytes_per_form` for each occurrence of the largest slice.
pub const bytes_per_form = @sizeOf(Item);

/// The longest peptide in a space: slots, one past each residue, are 16-bit.
pub const max_peptide_len = std.math.maxInt(u16) - 1;

/// The set definition of one search space.
pub const Settings = struct {
    profile: rules.Profile,
    specificity: cleavage.Specificity = .full,
    /// Ignored when `specificity` is `.none`.
    missed: usize = 0,
    min_len: usize = 1,
    max_len: usize = std.math.maxInt(usize),
    initiator_met: bool = false,
    /// Bounds on each entry's mass; null keeps every mass. Its `residues` table is not used: the
    /// modifications decide the residue masses.
    mass: ?mass.Window = null,
    modifications: ?*const mods.Plan = null,
    decoys: Decoys = .@"enzyme-reverse",
    identity: Identity = .il,
    /// Bytes the build may hold at once: the protein store and one slice of peptidoform
    /// occurrences, `bytes_per_form` each. Beyond it, the iterator holds the distinct entries of
    /// one peptide mass at a time.
    memory: usize = default_memory,
};

/// Exact counts. The first group comes from the planning pass; the build fills the second.
pub const Counts = struct {
    records: usize = 0,
    residues: usize = 0,
    /// Spans of the set with at least one peptidoform in the mass bounds.
    spans: u64 = 0,
    /// Spans of the set left out because they hold B, J, X, or Z, which have no mass.
    skipped: u64 = 0,
    /// Peptidoform occurrences in the mass bounds, before deduplication.
    forms: u64 = 0,
    /// Mass slices the build runs in, and the occurrences of the largest.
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

/// One peptidoform occurrence, before deduplication.
const Item = struct {
    /// The peptide mass, the first sort key.
    base: u64,
    mass: u64,
    /// Where the occurrence's residues start in the protein store, and the record holding them.
    offset: u32,
    record: u32,
    len: u16,
    placement: Placement,
    role: Role,

    comptime {
        // The memory budget counts on this width.
        std.debug.assert(@sizeOf(Item) == 56);
    }
};

const Record = struct {
    offset: u32,
    len: u32,
    ordinal: usize,
    input: u16,
    role: InputRole,
    name_offset: u32,
    name_len: u32,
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
    items: []const Item,
    space: *const Space,

    pub fn len(self: Occurrences) usize {
        return self.items.len;
    }

    pub fn get(self: Occurrences, index: usize) Occurrence {
        const item = self.items[index];
        const start = item.offset - self.space.records.items[item.record].offset;
        return .{ .record = item.record, .start = start, .end = start + item.len };
    }

    /// How many records hold the entry, and the roles of their inputs.
    pub fn spread(self: Occurrences) Spread {
        const records = self.space.records.items;
        var result: Spread = .{ .records = 0, .sources = .{} };
        var previous: u32 = std.math.maxInt(u32);
        for (self.items) |item| {
            if (item.record == previous) continue;
            previous = item.record;
            result.records += 1;
            result.sources.insert(records[item.record].role);
        }
        return result;
    }
};

/// The records an entry occurs in and the roles of their inputs.
pub const Spread = struct {
    records: usize,
    sources: std.EnumSet(InputRole),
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

// --- Mass bins ---

/// Peptide masses are binned for planning: about 1.07 Da wide (2^30 nDa) below 2^46 nDa (about
/// 70 kDa), then one bin per doubling. A slice is a run of whole bins.
const bin_shift = 30;
const linear_bins = 1 << 16;
const bin_count = linear_bins + 64 - 46;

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

/// A run of whole mass bins: its peptide-mass bounds, its first and last bin, and its occurrences.
const Slice = struct {
    min: u64,
    max: u64,
    first: usize = 0,
    last: usize = 0,
    forms: u64,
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
    residues: std.ArrayList(u8) = .empty,
    names: std.ArrayList(u8) = .empty,
    records: std.ArrayList(Record) = .empty,
    inputs: u16 = 0,
    counts: Counts = .{},
    slices: std.ArrayList(Slice) = .empty,
    /// Occurrences per mass bin, from the planning pass.
    bins: []u64 = &.{},
    planned: bool = false,
    /// After `error.SliceTooLarge`: the peptide-mass bin, in nanodaltons, and its occurrences.
    overfull: Slice = .{ .min = 0, .max = 0, .forms = 0 },

    pub fn init(allocator: std.mem.Allocator, settings: Settings) !Space {
        if (settings.min_len == 0 or settings.min_len > settings.max_len) return error.InvalidLength;
        const modifications = settings.modifications orelse &empty_plan;
        try modifications.checkResidues();
        const table = modifications.residues();
        if (settings.identity == .il and table.of('I') != table.of('L')) return error.IlMassMismatch;
        const side: rules.Direction = if (settings.decoys == .none) .after else (decoy.cleavageOf(settings.profile.rule) orelse return error.RuleWithoutCleavageSide).side;
        const window = settings.mass orelse mass.Window{};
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
        };
    }

    pub fn deinit(self: *Space) void {
        self.residues.deinit(self.allocator);
        self.names.deinit(self.allocator);
        self.records.deinit(self.allocator);
        self.slices.deinit(self.allocator);
        self.allocator.free(self.bins);
    }

    /// Reads every record of one input into the store. Inputs are numbered in the order they are
    /// added. A decoy input, a database that already holds decoys, needs `decoys = none`.
    pub fn add(self: *Space, reader: *fasta.Reader, role: InputRole) !void {
        std.debug.assert(!self.planned);
        if (role == .decoy and self.settings.decoys != .none) return error.DecoyInputWithDecoys;
        if (self.inputs == std.math.maxInt(u16)) return error.TooManyInputs;
        const input = self.inputs;
        self.inputs += 1;
        while (try reader.next()) |protein| {
            const offset = self.residues.items.len;
            if (protein.sequence.len > std.math.maxInt(u32) - offset) return error.InputTooLarge;
            if (protein.identifier.len > std.math.maxInt(u32) - self.names.items.len) return error.InputTooLarge;
            if (self.records.items.len == std.math.maxInt(u32)) return error.InputTooLarge;
            const name_offset = self.names.items.len;
            try self.residues.appendSlice(self.allocator, protein.sequence);
            try self.names.appendSlice(self.allocator, protein.identifier);
            try self.records.append(self.allocator, .{
                .offset = @intCast(offset),
                .len = @intCast(protein.sequence.len),
                .ordinal = protein.ordinal,
                .input = input,
                .role = role,
                .name_offset = @intCast(name_offset),
                .name_len = @intCast(protein.identifier.len),
            });
            self.counts.records += 1;
            self.counts.residues += protein.sequence.len;
        }
    }

    pub fn record(self: *const Space, index: usize) RecordView {
        const stored = self.records.items[index];
        return .{
            .input = stored.input,
            .ordinal = stored.ordinal,
            .identifier = self.names.items[stored.name_offset..][0..stored.name_len],
            .role = stored.role,
        };
    }

    fn sequence(self: *const Space, stored: Record) []const u8 {
        return self.residues.items[stored.offset..][0..stored.len];
    }

    /// The bytes the protein store takes.
    fn storeBytes(self: *const Space) u64 {
        return self.residues.items.len + self.names.items.len + self.records.items.len * @sizeOf(Record);
    }

    /// The smallest memory budget that holds the protein store and a slice of `forms` occurrences.
    pub fn memoryFor(self: *const Space, forms: u64) u64 {
        return self.storeBytes() +| forms *| bytes_per_form;
    }

    /// The occurrences one slice may hold: the budget less the protein store, over the bytes of one.
    fn sliceCapacity(self: *const Space) !u64 {
        const store = self.storeBytes();
        if (self.settings.memory <= store) return error.MemoryTooSmall;
        const capacity = (self.settings.memory - store) / bytes_per_form;
        if (capacity == 0) return error.MemoryTooSmall;
        return @min(capacity, std.math.maxInt(u32));
    }

    fn spanSet(self: *const Space, min: u64, max: u64) digest.SpanSet {
        const settings = self.settings;
        return .{
            .profile = settings.profile,
            .specificity = settings.specificity,
            .missed = settings.missed,
            .min_len = settings.min_len,
            .max_len = settings.max_len,
            .initiator_met = settings.initiator_met,
            .mass = .{ .min = min, .max = max, .residues = self.modifications.residues() },
        };
    }

    /// Counts every peptidoform exactly, without building any, and divides the peptide masses
    /// into slices that fit the memory budget. Runs once; later calls return the same counts.
    /// Fails with `error.SliceTooLarge` when one mass bin alone holds more occurrences than the
    /// budget (`overfull` names it).
    pub fn plan(self: *Space) !Counts {
        if (self.planned) return self.counts;
        const allocator = self.allocator;
        const plan_value = self.modifications;
        var spans = try digest.Spans.init(allocator, self.spanSet(self.span_min, self.span_max));
        defer spans.deinit();
        var placer = mods.Placer.init(allocator, plan_value);
        defer placer.deinit();
        placer.record_marks = false;
        // Without mass bounds every form is in the space, unless a modification can take a mass
        // below zero; then each span's forms are checked by their masses.
        const every_form = self.settings.mass == null and !plan_value.capped and plan_value.deltaBounds().down == 0;
        if (self.bins.len == 0) self.bins = try allocator.alloc(u64, bin_count);
        const histogram = self.bins;
        @memset(histogram, 0);
        self.slices.clearRetainingCapacity();
        self.counts = .{ .records = self.counts.records, .residues = self.counts.residues };

        for (self.records.items) |stored| {
            if (stored.len == 0) continue;
            const protein = self.sequence(stored);
            try spans.prepare(protein);
            self.counts.skipped += try spans.skipped();
            if (every_form) try placer.prepareCounting(protein) else try placer.prepare(protein);
            const after_initiator = spans.options.initiator_start;
            var cursor = try spans.cursor();
            while (cursor.next()) |span| {
                if (span.end - span.start > max_peptide_len) return error.PeptideTooLong;
                const base = spans.peptideMass(span);
                const context = mods.SpanContext{
                    .start = span.start,
                    .end = span.end,
                    .protein_n = span.start == 0 or (after_initiator and span.start == 1),
                    .protein_c = span.end == protein.len,
                };
                const forms = if (every_form) placer.countSpan(context).forms else blk: {
                    try placer.select(context);
                    break :blk placer.countWithin(base, self.entry_min, self.entry_max);
                };
                if (forms == 0) continue;
                self.counts.spans += 1;
                self.counts.forms +|= forms;
                const bin = binOf(base);
                histogram[bin] +|= forms;
            }
        }

        const capacity = try self.sliceCapacity();
        var current: ?Slice = null;
        for (histogram, 0..) |forms, bin| {
            if (forms == 0) continue;
            if (forms > capacity) {
                self.overfull = .{ .min = binLow(bin), .max = binHigh(bin), .forms = forms };
                return error.SliceTooLarge;
            }
            if (current) |*slice| {
                if (slice.forms + forms <= capacity) {
                    slice.forms += forms;
                    slice.max = binHigh(bin);
                    slice.last = bin;
                    continue;
                }
                try self.slices.append(allocator, slice.*);
            }
            current = .{ .min = binLow(bin), .max = binHigh(bin), .first = bin, .last = bin, .forms = forms };
        }
        if (current) |slice| try self.slices.append(allocator, slice);
        for (self.slices.items) |*slice| {
            slice.min = @max(slice.min, self.span_min);
            slice.max = @min(slice.max, self.span_max);
            self.counts.largest = @max(self.counts.largest, slice.forms);
        }
        self.counts.slices = self.slices.items.len;
        self.planned = true;
        return self.counts;
    }

    /// The entries in order. Plans first when `plan` has not run. Release with `deinit`.
    pub fn iterator(self: *Space) !Iterator {
        _ = try self.plan();
        var items: std.ArrayList(Item) = .empty;
        errdefer items.deinit(self.allocator);
        try items.ensureTotalCapacityPrecise(self.allocator, @intCast(self.counts.largest));
        const starts = try self.allocator.alloc(usize, bin_count + 1);
        errdefer self.allocator.free(starts);
        const cursors = try self.allocator.alloc(usize, bin_count);
        var placer = mods.Placer.init(self.allocator, self.modifications);
        placer.record_marks = false;
        return .{ .space = self, .items = items, .starts = starts, .cursors = cursors, .placer = placer };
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

// --- Building ---

/// One distinct entry of the current group, pending output.
const Pending = struct {
    role: Role,
    run_start: usize,
    run_len: usize,
    /// Residues in the store, or in the iterator's decoy scratch.
    offset: usize,
    in_scratch: bool,
    len: u32,
    placement: Placement,
    mass: u64,
    id: u64 = 0,
    pair: ?u64 = null,
    collision: bool = false,
    /// A generated decoy's target, as an index into the pending list.
    partner: usize = 0,
};

/// How many occurrences ahead the group builder fetches residues.
const prefetch_distance = 16;

/// Folded target residues of the current group, for collision lookups.
const Key = struct { offset: usize, len: usize };

pub const Iterator = struct {
    space: *Space,
    /// The current slice's occurrences, bin after bin; `starts[bin]` is where a bin's begin and
    /// `cursors[bin]` where its next one goes while collecting.
    items: std.ArrayList(Item),
    starts: []usize,
    cursors: []usize,
    placer: mods.Placer,
    spans: ?digest.Spans = null,
    pending: std.ArrayList(Pending) = .empty,
    scratch: std.ArrayList(u8) = .empty,
    folded: std.ArrayList(u8) = .empty,
    keys: std.ArrayList(Key) = .empty,
    probe: std.ArrayList(u8) = .empty,
    slice: usize = 0,
    position: usize = 0,
    emitted: usize = 0,
    next_id: u64 = 0,

    pub fn deinit(self: *Iterator) void {
        const allocator = self.space.allocator;
        self.items.deinit(allocator);
        allocator.free(self.starts);
        allocator.free(self.cursors);
        self.placer.deinit();
        if (self.spans) |*spans| spans.deinit();
        self.pending.deinit(allocator);
        self.scratch.deinit(allocator);
        self.folded.deinit(allocator);
        self.keys.deinit(allocator);
        self.probe.deinit(allocator);
    }

    /// The next entry, or null after the last. The space's `counts` hold the built totals once
    /// this returns null.
    pub fn next(self: *Iterator) !?Entry {
        while (true) {
            if (self.emitted < self.pending.items.len) {
                const pending = &self.pending.items[self.emitted];
                self.emitted += 1;
                return self.entry(pending);
            }
            if (self.position < self.items.items.len) {
                try self.buildGroup();
                continue;
            }
            if (self.slice < self.space.slices.items.len) {
                try self.buildSlice(self.space.slices.items[self.slice]);
                self.slice += 1;
                continue;
            }
            return null;
        }
    }

    fn residuesOf(self: *const Iterator, pending: *const Pending) []const u8 {
        const source = if (pending.in_scratch) self.scratch.items else self.space.residues.items;
        return source[pending.offset..][0..pending.len];
    }

    fn entry(self: *const Iterator, pending: *const Pending) Entry {
        const residues = self.residuesOf(pending);
        return .{
            .id = pending.id,
            .role = pending.role,
            .residues = residues,
            .placement = pending.placement,
            .mass = pending.mass,
            .pair = pending.pair,
            .collision = pending.collision,
            .occurrences = .{ .items = self.items.items[pending.run_start..][0..pending.run_len], .space = self.space },
        };
    }

    /// Collects every peptidoform occurrence of one slice straight into its mass bin, whose size
    /// the plan counted, and sorts each bin.
    fn buildSlice(self: *Iterator, slice: Slice) !void {
        const space = self.space;
        var start: usize = 0;
        for (slice.first..slice.last + 1) |bin| {
            self.starts[bin] = start;
            self.cursors[bin] = start;
            start += @intCast(space.bins[bin]);
        }
        self.starts[slice.last + 1] = start;
        self.items.items.len = start;
        self.pending.clearRetainingCapacity();
        self.emitted = 0;
        self.position = 0;
        if (self.spans) |*spans| spans.deinit();
        self.spans = null;
        self.spans = try digest.Spans.init(space.allocator, space.spanSet(slice.min, slice.max));
        const spans = &self.spans.?;
        var collector = Collector{
            .items = self.items.items,
            .starts = self.starts,
            .cursors = self.cursors,
            .first = slice.first,
            .last = slice.last,
            .min = space.entry_min,
            .max = space.entry_max,
        };
        for (space.records.items, 0..) |stored, record| {
            if (stored.len == 0) continue;
            const protein = space.sequence(stored);
            try spans.prepare(protein);
            try self.placer.prepare(protein);
            collector.role = if (stored.role == .decoy) .decoy else .target;
            const after_initiator = spans.options.initiator_start;
            var cursor = try spans.cursor();
            while (cursor.next()) |span| {
                const len = span.end - span.start;
                if (len > max_peptide_len) return error.PeptideTooLong;
                try self.placer.select(.{
                    .start = span.start,
                    .end = span.end,
                    .protein_n = span.start == 0 or (after_initiator and span.start == 1),
                    .protein_c = span.end == protein.len,
                });
                collector.base = spans.peptideMass(span);
                collector.bin = binOf(collector.base);
                collector.offset = stored.offset + @as(u32, @intCast(span.start));
                collector.record = @intCast(record);
                collector.len = @intCast(len);
                try self.placer.forEach(&collector);
            }
        }
        // The plan counted these exactly; a difference is a defect, not an input error.
        for (slice.first..slice.last + 1) |bin| {
            if (self.cursors[bin] != self.starts[bin + 1]) return error.PlanMismatch;
            sort(Item, self.items.items[self.starts[bin]..self.starts[bin + 1]], ItemOrder{ .residues = space.residues.items });
        }
    }

    /// Splits the next run of equal peptide masses into distinct entries, makes their decoys, and
    /// flags collisions.
    fn buildGroup(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const store = space.residues.items;
        const items = self.items.items;
        const start = self.position;
        var end = start + 1;
        while (end < items.len and items[end].base == items[start].base) end += 1;
        self.position = end;
        self.pending.clearRetainingCapacity();
        self.scratch.clearRetainingCapacity();
        self.emitted = 0;

        var index = start;
        var targets: usize = 0;
        while (index < end) {
            // Residues sit in the store in protein order, not mass order: fetch ahead.
            if (index + prefetch_distance < items.len) @prefetch(&store[items[index + prefetch_distance].offset], .{});
            var run_end = index + 1;
            while (run_end < end and sameEntry(store, &items[index], &items[run_end])) run_end += 1;
            const item = &items[index];
            try self.pending.append(allocator, .{
                .role = item.role,
                .run_start = index,
                .run_len = run_end - index,
                .offset = item.offset,
                .in_scratch = false,
                .len = item.len,
                .placement = item.placement,
                .mass = item.mass,
            });
            if (item.role == .target) targets += 1;
            index = run_end;
        }

        if (space.settings.decoys == .@"enzyme-reverse") {
            for (0..targets) |target| {
                const source = self.pending.items[target];
                const residues = store[source.offset..][0..source.len];
                const offset = self.scratch.items.len;
                const out = try self.scratch.addManyAsSlice(allocator, residues.len);
                writeDecoy(space.side, residues, out);
                try self.pending.append(allocator, .{
                    .role = .decoy,
                    .run_start = source.run_start,
                    .run_len = source.run_len,
                    .offset = offset,
                    .in_scratch = true,
                    .len = source.len,
                    .placement = mirror(source.placement, source.len, space.side),
                    .mass = source.mass,
                    .partner = target,
                });
            }
            sort(Pending, self.pending.items[targets..], DecoyOrder{ .scratch = self.scratch.items });
        }

        for (self.pending.items, 0..) |*pending, at| pending.id = self.next_id + at;
        self.next_id += self.pending.items.len;
        if (space.settings.decoys == .@"enzyme-reverse") {
            for (self.pending.items[targets..]) |*generated| {
                const target = &self.pending.items[generated.partner];
                generated.pair = target.id;
                target.pair = generated.id;
            }
        }
        space.counts.targets += targets;
        space.counts.decoys += self.pending.items.len - targets;
        if (self.pending.items.len > targets) try self.flagCollisions(targets);
    }

    /// Flags every decoy of the group whose residues equal a target's under the identity policy.
    fn flagCollisions(self: *Iterator, targets: usize) !void {
        const space = self.space;
        const allocator = space.allocator;
        const fold = space.settings.identity == .il;
        const candidates = self.pending.items[targets..];
        // Most groups are a few entries: compare each pair. Larger ones sort folded keys.
        if (targets * candidates.len <= 64) {
            for (candidates) |*candidate| {
                const residues = self.residuesOf(candidate);
                for (self.pending.items[0..targets]) |*target| {
                    if (sameResidues(residues, self.residuesOf(target), fold)) {
                        candidate.collision = true;
                        space.counts.collisions += 1;
                        break;
                    }
                }
            }
            return;
        }
        self.folded.clearRetainingCapacity();
        self.keys.clearRetainingCapacity();
        for (self.pending.items[0..targets]) |target| {
            const residues = space.residues.items[target.offset..][0..target.len];
            const offset = self.folded.items.len;
            try appendFolded(allocator, &self.folded, residues, fold);
            try self.keys.append(allocator, .{ .offset = offset, .len = residues.len });
        }
        const folded = self.folded.items;
        std.sort.pdq(Key, self.keys.items, folded, keyLessThan);
        for (candidates) |*candidate| {
            const residues = self.residuesOf(candidate);
            self.probe.clearRetainingCapacity();
            try appendFolded(allocator, &self.probe, residues, fold);
            candidate.collision = containsKey(folded, self.keys.items, self.probe.items);
            if (candidate.collision) space.counts.collisions += 1;
        }
    }
};

/// Receives every peptidoform of one span from `mods.Placer.forEach`.
const Collector = struct {
    items: []Item,
    starts: []const usize,
    cursors: []usize,
    first: usize,
    last: usize,
    min: u64,
    max: u64,
    role: Role = .target,
    base: u64 = 0,
    bin: usize = 0,
    offset: u32 = 0,
    record: u32 = 0,
    len: u16 = 0,

    pub fn form(self: *Collector, placer: *mods.Placer, depth: usize, delta: mods.Delta) !void {
        const total = @as(i128, self.base) + delta;
        if (total <= 0 or total < self.min or total > self.max) return;
        // The plan sized every bin exactly; a form outside them would be a defect.
        const bin = self.bin;
        if (bin < self.first or bin > self.last or self.cursors[bin] == self.starts[bin + 1]) return error.PlanMismatch;
        self.items[self.cursors[bin]] = .{
            .base = self.base,
            .mass = @intCast(total),
            .offset = self.offset,
            .record = self.record,
            .len = self.len,
            .placement = placement(placer, depth),
            .role = self.role,
        };
        self.cursors[bin] += 1;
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
    var result = source;
    for (result.slots[0..result.len]) |*slot| {
        if (slot.* == 0 or slot.* == len + 1) continue;
        slot.* = @intCast(Space.decoyPosition(side, slot.* - 1, len) + 1);
    }
    // At most nine marks: an insertion sort restores slot order.
    for (1..@max(result.len, 1)) |i| {
        const slot = result.slots[i];
        const id = result.ids[i];
        var j = i;
        while (j > 0 and result.slots[j - 1] > slot) : (j -= 1) {
            result.slots[j] = result.slots[j - 1];
            result.ids[j] = result.ids[j - 1];
        }
        result.slots[j] = slot;
        result.ids[j] = id;
    }
    return result;
}

fn sameEntry(store: []const u8, a: *const Item, b: *const Item) bool {
    return a.role == b.role and a.len == b.len and
        std.mem.eql(u8, store[a.offset..][0..a.len], store[b.offset..][0..b.len]) and
        Placement.order(&a.placement, &b.placement) == .eq;
}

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

/// Peptide mass, then the canonical key (role, residues, placement), then the occurrence.
const ItemOrder = struct {
    residues: []const u8,

    fn lessThan(self: ItemOrder, a: *const Item, b: *const Item) bool {
        if (a.base != b.base) return a.base < b.base;
        if (a.role != b.role) return @intFromEnum(a.role) < @intFromEnum(b.role);
        switch (orderBytes(self.residues[a.offset..][0..a.len], self.residues[b.offset..][0..b.len])) {
            .lt => return true,
            .gt => return false,
            .eq => {},
        }
        switch (Placement.order(&a.placement, &b.placement)) {
            .lt => return true,
            .gt => return false,
            .eq => return a.offset < b.offset,
        }
    }
};

/// Generated decoys of one group: residues, then placement.
const DecoyOrder = struct {
    scratch: []const u8,

    fn lessThan(self: DecoyOrder, a: *const Pending, b: *const Pending) bool {
        switch (orderBytes(self.scratch[a.offset..][0..a.len], self.scratch[b.offset..][0..b.len])) {
            .lt => return true,
            .gt => return false,
            .eq => return Placement.order(&a.placement, &b.placement) == .lt,
        }
    }
};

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

/// Whether two residue strings are equal, I read as L when `fold` is set.
fn sameResidues(a: []const u8, b: []const u8, fold: bool) bool {
    if (a.len != b.len) return false;
    if (!fold) return std.mem.eql(u8, a, b);
    for (a, b) |x, y| {
        if (x != y and !((x == 'I' or x == 'L') and (y == 'I' or y == 'L'))) return false;
    }
    return true;
}

fn appendFolded(allocator: std.mem.Allocator, out: *std.ArrayList(u8), residues: []const u8, fold: bool) !void {
    const destination = try out.addManyAsSlice(allocator, residues.len);
    for (residues, destination) |letter, *slot| slot.* = if (fold and letter == 'I') 'L' else letter;
}

fn keyLessThan(folded: []const u8, a: Key, b: Key) bool {
    return orderBytes(folded[a.offset..][0..a.len], folded[b.offset..][0..b.len]) == .lt;
}

fn containsKey(folded: []const u8, keys: []const Key, probe: []const u8) bool {
    var low: usize = 0;
    var high = keys.len;
    while (low < high) {
        const middle = low + (high - low) / 2;
        const key = keys[middle];
        switch (orderBytes(folded[key.offset..][0..key.len], probe)) {
            .lt => low = middle + 1,
            .gt => high = middle,
            .eq => return true,
        }
    }
    return false;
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
