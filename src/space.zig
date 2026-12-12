//! The search space of one set definition: every distinct target peptidoform with its exact mass,
//! the proteins it occurs in, its decoy, and whether that decoy collides with a target. Entries
//! come ordered by peptide mass (residues, fixed modifications on residues anywhere, and water),
//! then role, residues, and placement.
//!
//! Inputs are added, every span is counted exactly, and one of two builds runs: slices, or packed
//! peptides for the counts and the file of most spaces. Either gives the same counts and bytes,
//! and neither holds the space in memory.
//!
//! - Slices: ranges of peptide mass, built one at a time in memory of fixed size. A range that a
//!   slice cannot hold is divided, all such ranges of a level in one pass over the proteins, down
//!   to single masses. One pass then writes each slice's spans to a region of their own. A build is
//!   read three ways. `iterator` hands out every entry (`next`) or only counts (`finish`);
//!   `peptides` hands out each distinct peptide of the target side and of supplied decoys that has
//!   a form in the mass window (`nextPeptide`), counting its forms and placing none. What an entry
//!   or a peptide borrows from the iterator lasts until the next call. Once a slice's records are
//!   named, the last four bytes of a span's header hold its record's name in place of its length,
//!   ends, role, and missed cleavages. A placement compares by a key of 15 bits a mark, a slot
//!   below 511 and an id; one it cannot hold is `WIDE_KEY`, and compares in full. A protein on
//!   scratch carries its role and a sum of both, checked before the protein is used.
//! - Crowded masses: a mass that no slice holds, or whose peptides and forms take more than
//!   `GROUP_BYTES` beside its slice, is built on scratch in memory of fixed size. Its spans are
//!   sorted by peptide, each peptide's forms are placed alone, and its decoys are sorted by their
//!   residues and merged with the targets, which come in the same order, so no more than one
//!   target is held to find the collisions. A decoy of few forms carries them through that sort, so
//!   they are read back in order.
//! - Packed peptides: a build without slices, for `Space.counts` and `Space.writeFile`.
//!   - Data: the residues stay in memory at 5 bits a letter. A span on scratch is 8 bytes: from
//!     its lowest bits its place in the residues, whether it starts and ends its protein, its
//!     length, and its mass within a region of like masses. In a place of 32 bits those two ends
//!     are the highest bits. A bit a residue gives the cleavage sites a row counts. An input's
//!     proteins lie side by side, so where each input begins tells whose a place is.
//!   - Peptides: a region is read back and parted by mass into splits of about 256 spans, so what
//!     is sorted at once stays in the cache. A peptide is one integer whose order is its letters',
//!     I read as L, so merging, decoys, and collisions compare integers. It holds 25 letters at
//!     most; past them, the rest are read from the residues where the first are alike. Spans equal
//!     so far are told apart by their letters as written, then by place. Most decoys are ruled out
//!     as collisions by their first four letters, before any is made.
//!   - Forms: a peptide's forms follow from its signature: how many letters of each group of alike
//!     modified letters it has, the letters at its ends that a rule names, the protein ends it
//!     meets, and whether it is one residue. They are placed once for each and remembered.
//!   - Rows: the peptides come in the file's order, so its rows go into the file as they are made.
//!     The width of their mass buckets depends on how many there are, so it is foreseen, and rows
//!     written under a wrong one are written once more.
//!   - Choice: `begin` returns null for a space it does not take, and a mass that turns out to
//!     hold more spans or forms than the tables take stops the build with `TooCrowded`; the
//!     slices build it then. It takes a space with scratch in use, no peptide past 63 residues, at
//!     most four groups of letters that variable modifications take anywhere, no supplied decoys,
//!     at most 28 MiB for the residues and what the file's rows need (a bit a
//!     residue, 8 bytes a protein, and two 8-byte buckets for 512 spans), and no bin of 2^30 nDa
//!     with more than a region's 2^19 spans.
//!   - Damage: a region's spans are summed as they are written and as they are read, each mixed
//!     again after its product so that two spans trading a bit change the sum, and a peptide's
//!     mass is added again from its letters, so what changed in between stops the build.
//! - Peptides by input: with two inputs or more, a build also counts, for each input and each
//!   role, the distinct peptides it holds and those it holds alone (`Space.holdings`, which the
//!   space owns until its next build or `deinit`). An input holds a peptide of the space that
//!   occurs in it; under `il`, spellings that differ in I and L are one peptide. Each side is
//!   counted apart, so a target is alone among target-side inputs. Up to 64 inputs, the holders
//!   of a peptide are a word with a bit for each (`InputTally.add`); past that, each input keeps
//!   the number of the last peptide it was counted for (`InputTally.hold`), so memory is 20
//!   bytes an input and a peptide costs one step an occurrence.
//! - The space job: `run`, what `zpx space` runs, reads its inputs into one space, fills the
//!   decoys and identity the definition leaves unstated, writes the table, the count line, the
//!   plan line, or the file, and returns the counts. When it stops at a record it names it in its
//!   `Failure`, and when a file write fails, the system's cause.
//! - File: writes the space as an mzPithos file of kind `zpx.space` (`mzpithos.zig` holds the
//!   frame), whose sections and rows the wiki's output reference describes. A `FileWriter` is set
//!   on the space before its inputs are added; it streams the residues into the file, keeps 5
//!   bytes a record in memory, and spools the other columns. Decoys and modified forms are not
//!   stored: a reader derives them from the definition the file carries. A space whose residues or
//!   occurrences pass 2^32 - 1 is written as kind version 4, any other as version 3.
//! - File reader: built once for each kind version, so version 3 is read with its offsets and
//!   widths compiled in: `FileReader` reads version 3 and `wide.Reader` version 4, and each refuses
//!   the other's file. `openPath` maps a path read-only, `openMapped` opens over a map another
//!   owner holds, and `open` over bytes in memory; the map or the bytes must outlive the reader.
//!   Opening checks the sections against each other and reads no row, record, or repeat to do so.
//!   The `row...` accessors give a row's stored fields as they are; `row`, `rowResidues`,
//!   `occurrencesAt`, and `record` check every value they hand out, and `verify` checks the rest;
//!   `diagnostic` names a bad value by section and offset. `holdings` counts the peptides by input
//!   again from the rows, and `peptideSources` gives the roles that hold one row's peptide in any
//!   spelling, where `rowSources` gives those of its own spelling. `release` lets the kernel drop a
//!   mapped file's pages. A borrowed value lives until `deinit`.
//! - File entries: `FileEntries` reads a file's rows back as the table's entries, one mass group
//!   in memory at a time, through the build's own code, so a form's rank and an entry's number are
//!   the table's. `FileReader.writeTable` renders the table and `writeCountLine` the count line.
//! - File candidates: `FileCandidates` gives the rows of a mass window in order, each target-side
//!   row followed by its generated decoy, written into the caller's buffer of `decoyBound()`
//!   bytes. It never reads `peptide.missed`; `FileReader.rowMissed` gives that for a row kept.
//! - File peptidoforms: `FilePeptidoforms` gives the peptidoforms whose own mass is in a range,
//!   ascending, each named by its key: its row, its rank among the row's forms, and whether it is
//!   that form's generated decoy, which comes right after it. The forms that share a delta (what
//!   modifications add to a row's mass) come in row order, so a lane of entries for each delta,
//!   merged by mass and then row, gives the order in the memory of one mass group a lane. Where a
//!   row's site counts and protein ends decide its deltas (`SiteNeeds`), a lane places only the
//!   rows that hold its delta; any other plan costs a first pass over the rows to find the deltas.
//!   `FileKeys` resolves a key alone, and `FileReader.parts` gives the edges of ranges of about
//!   equal work, from the forms by mass, without reading a row.

const std = @import("std");

const mods = @import("mods.zig");
const digest = @import("digest.zig");
const definition = @import("definition.zig");
const fasta = @import("fasta.zig");
const streams = @import("streams.zig");
const tsv = @import("tsv.zig");
const Failure = @import("failure.zig").Failure;
const writePath = @import("failure.zig").writePath;
const overlap = @import("overlap.zig");
const mass = @import("mass.zig");
const rules = @import("rules.zig");
const spill = @import("spill.zig");
const decoy = @import("decoy.zig");
const mzpithos = @import("mzpithos.zig");

const Definition = definition.Definition;

pub const SLICE_CAPACITY: usize = 3 << 19;

pub const SLICE_BYTES: u64 = 12 << 20;

pub const PASS_SLICES = 1024;
pub const PASS_BYTES: u64 = 2 << 30;
pub const PASS_SPOOL_FACTOR = 2;
const PASS_BUFFER_BYTES = 8 << 20;
const SLICE_SPOOL_BUFFER_BYTES = 64 << 10;
const SORT_BYTES = 2 << 20;

const SPOOL_BUFFER_BYTES = 128 << 10;

pub const GROUP_BYTES = 8 << 20;
const RUN_COST = 2 * @sizeOf(Run) + 3 * @sizeOf(u32);
const FORM_COST = 2 * @sizeOf(Form) + @sizeOf(KeyPair);
const MAX_COUNTED_FORMS = std.math.maxInt(u31);

pub const DEFAULT_DECOYS: definition.Decoys = .{};
pub const DEFAULT_IDENTITY: overlap.Policy = .il;

pub const Plan = struct {
    records: u64 = 0,
    residues: u64 = 0,
    occurrences: u64 = 0,
    skipped: u64 = 0,
    rejected: u64 = 0,
    peptidoforms: u64 = 0,
    slices: u32 = 0,
    passes: u32 = 0,
    scratch_bytes: u64 = 0,
};

pub const Built = struct {
    records: u64 = 0,
    residues: u64 = 0,
    occurrences: u64 = 0,
    skipped: u64 = 0,
    rejected: u64 = 0,
    peptidoforms: u64 = 0,
    targets: u64 = 0,
    decoys: u64 = 0,
    collisions: u64 = 0,
    scratch_bytes: u64 = 0,
};

pub const Holding = struct { peptides: u64 = 0, only: u64 = 0 };

pub const Holdings = struct {
    inputs: []Holding,
    roles: std.EnumArray(fasta.Role, Holding) = .initFill(.{}),

    fn init(allocator: std.mem.Allocator, inputs: usize) error{OutOfMemory}!Holdings {
        const counts = try allocator.alloc(Holding, inputs);
        @memset(counts, .{});
        return .{ .inputs = counts };
    }

    pub fn deinit(self: *Holdings, allocator: std.mem.Allocator) void {
        allocator.free(self.inputs);
    }

    fn clone(self: *const Holdings, allocator: std.mem.Allocator) error{OutOfMemory}!Holdings {
        return .{ .inputs = try allocator.dupe(Holding, self.inputs), .roles = self.roles };
    }
};

const WORD_INPUTS = 64;

const InputParts = struct {
    starts: std.ArrayList(u64) = .empty,
    roles: std.ArrayList(u8) = .empty,
    of_role: [std.enums.values(fasta.Role).len]u64 = @splat(0),

    fn deinit(self: *InputParts, allocator: std.mem.Allocator) void {
        self.starts.deinit(allocator);
        self.roles.deinit(allocator);
    }

    fn clone(self: *const InputParts, allocator: std.mem.Allocator) error{OutOfMemory}!InputParts {
        var result = self.*;
        result.starts = try self.starts.clone(allocator);
        errdefer result.starts.deinit(allocator);
        result.roles = try self.roles.clone(allocator);
        return result;
    }

    inline fn count(self: *const InputParts) usize {
        return self.roles.items.len;
    }

    fn add(self: *InputParts, allocator: std.mem.Allocator, start: u64, role: fasta.Role) error{OutOfMemory}!void {
        const input = self.count();
        try self.roles.append(allocator, @intFromEnum(role));
        if (input == self.starts.items.len) try self.starts.appendNTimes(allocator, std.math.maxInt(u64), @max(1, input));
        self.starts.items[input] = start;
        if (input < WORD_INPUTS) self.of_role[@intFromEnum(role)] |= @as(u64, 1) << @intCast(input);
    }

    inline fn at(self: *const InputParts, place: u64) usize {
        return inputAt(self.starts.items, place);
    }

    inline fn holder(self: *const InputParts, place: u64) u64 {
        return holderAt(self.starts.items, place);
    }

    inline fn inputAt(starts: []const u64, place: u64) usize {
        var input: usize = 0;
        var step = starts.len / 2;
        while (step > 0) : (step /= 2) input += step * @intFromBool(starts[input + step] <= place);
        return input;
    }

    inline fn holderAt(starts: []const u64, place: u64) u64 {
        if (starts.len == 2) return @as(u64, 1) + @intFromBool(starts[1] <= place);
        return @as(u64, 1) << @intCast(inputAt(starts, place));
    }

    inline fn sources(self: *const InputParts, holders: u64) u8 {
        var found: u8 = 0;
        for (self.of_role, 0..) |inputs, role| found |= @as(u8, @intFromBool(holders & inputs != 0)) << @intCast(role);
        return found;
    }
};

const InputTally = struct {
    counts: Holdings,
    seen: []u32 = &.{},
    peptide: u32 = 1,
    held: u32 = 0,
    last: usize = 0,
    roles: u8 = 0,

    fn init(allocator: std.mem.Allocator, inputs: usize) error{OutOfMemory}!InputTally {
        var counts = try Holdings.init(allocator, inputs);
        errdefer counts.deinit(allocator);
        const seen = try allocator.alloc(u32, if (inputs > WORD_INPUTS) inputs else 0);
        @memset(seen, 0);
        return .{ .counts = counts, .seen = seen };
    }

    fn deinit(self: *InputTally, allocator: std.mem.Allocator) void {
        self.counts.deinit(allocator);
        allocator.free(self.seen);
    }

    fn take(self: *InputTally, allocator: std.mem.Allocator) Holdings {
        allocator.free(self.seen);
        return self.counts;
    }

    inline fn many(self: *const InputTally) bool {
        return self.seen.len > 0;
    }

    fn add(self: *InputTally, parts: *const InputParts, holders: u64, peptides: u64) void {
        const alone = if (holders & (holders - 1) == 0) peptides else 0;
        var rest = holders;
        while (rest != 0) : (rest &= rest - 1) {
            const input = &self.counts.inputs[@ctz(rest)];
            input.peptides += peptides;
            input.only += alone;
        }
        for (&self.counts.roles.values, parts.of_role) |*role, inputs| {
            if (holders & inputs != 0) role.peptides += peptides;
            if (holders & ~inputs == 0) role.only += peptides;
        }
    }

    fn hold(self: *InputTally, parts: *const InputParts, input: usize) void {
        if (self.seen[input] == self.peptide) return;
        self.seen[input] = self.peptide;
        self.counts.inputs[input].peptides += 1;
        self.held += 1;
        self.last = input;
        self.roles |= @as(u8, 1) << @intCast(parts.roles.items[input]);
    }

    fn endPeptide(self: *InputTally) void {
        if (self.held == 0) return;
        if (self.held == 1) self.counts.inputs[self.last].only += 1;
        for (&self.counts.roles.values, 0..) |*role, index| {
            const bit = @as(u8, 1) << @intCast(index);
            if (self.roles & bit == 0) continue;
            role.peptides += 1;
            role.only += @intFromBool(self.roles == bit);
        }
        self.held = 0;
        self.roles = 0;
        self.peptide +%= 1;
        if (self.peptide != 0) return;
        @memset(self.seen, 0);
        self.peptide = 1;
    }
};

const RecordView = struct {
    input: u16,
    ordinal: usize,
    identifier: []const u8,
    role: fasta.Role,
};

pub const Occurrence = struct {
    record: usize,
    start: usize,
    end: usize,
};

pub const Occurrences = struct {
    items: []const Item,
    mask: u8,
    count: usize,
    owner: *const Iterator,
    generation: usize,
    disk: ?*const DiskRun = null,

    pub fn len(self: Occurrences) usize {
        return self.count;
    }

    pub fn iterator(self: Occurrences) OccurrenceIterator {
        return .{ .occurrences = self };
    }

    fn spread(self: Occurrences) Spread {
        if (self.disk) |disk| return disk.spreads[self.mask];
        const space = self.owner.space;
        var result: Spread = .{ .records = 0, .sources = .{}, .first = undefined, .holder = undefined };
        if (space.layout == .arena) {
            const arena = self.owner.arena.items;
            var last: u32 = 0;
            for (self.items) |*item| {
                if (!self.holds(item)) continue;
                const index = headerRecord(arena, item.offset);
                if (result.records != 0 and index == last) continue;
                const holder = self.owner.holder(headerName(arena, item.offset));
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

    fn same(self: Occurrences, other: Occurrences) bool {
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

pub const OccurrenceIterator = struct {
    occurrences: Occurrences,
    index: usize = 0,
    record: usize = 0,
    record_end: u32 = 0,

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
        const space = occurrences.owner.space;
        while (self.index < occurrences.items.len) {
            const item = &occurrences.items[self.index];
            self.index += 1;
            if (!occurrences.holds(item)) continue;
            if (space.layout == .arena) {
                const arena = occurrences.owner.arena.items;
                const start = headerStart(arena, item.offset);
                return .{ .record = headerRecord(arena, item.offset), .start = start, .end = start + item.len };
            }
            if (item.offset >= self.record_end) {
                self.record = space.recordAt(item.offset);
                self.record_end = space.recordEnd(self.record);
            }
            const start = item.offset - space.records.items[self.record].offset;
            return .{ .record = self.record, .start = start, .end = start + item.len };
        }
        return null;
    }
};

const Spread = struct {
    records: usize,
    sources: std.EnumSet(fasta.Role),
    first: Occurrence,
    holder: RecordView,
};

const Peptide = struct {
    residues: []const u8,
    mass: u64,
    side: fasta.Side,
    ends: u8,
    collision: bool,
    occurrences: OccurrenceIterator,
    count: u64,
    missed: u8,
    forms: u64,
};

pub const Entry = struct {
    id: u64,
    side: fasta.Side,
    residues: []const u8,
    placement: mods.Placement,
    mass: u64,
    pair: ?u64,
    collision: bool,
    occurrences: Occurrences,
};

const RECORD_BLOCK_SHIFT = 10;

const Layout = enum { store, arena };

const Tuning = struct {
    capacity: usize = SLICE_CAPACITY,
    slice_bytes: u64 = SLICE_BYTES,
    pass_slices: usize = PASS_SLICES,
    pass_bytes: u64 = PASS_BYTES,
    spool_buffer: usize = SLICE_SPOOL_BUFFER_BYTES,
    divide_bins: usize = DIVIDE_BINS,
    group_bytes: usize = GROUP_BYTES,
    group_forms: usize = std.math.maxInt(usize),
    sort_bytes: usize = SORT_BYTES,
    layout: ?Layout = null,
    store_bytes: u64 = std.math.maxInt(u32),
    wide_file: bool = false,
    packed_peptides: bool = true,
    packed_held: usize = PACKED_HELD_BYTES,
    packed_region: usize = PACKED_REGION_SPANS,
    packed_split: usize = PACKED_SPLIT_LIMIT,
    packed_shift: ?u6 = null,
};

pub const HEADER_BYTES = 20;

fn writeHeader(out: *[HEADER_BYTES]u8, peptide_mass: u64, record_index: u32, start: u32, len: u16, ends: u8, role: fasta.Role, missed: u8) void {
    std.mem.writeInt(u64, out[0..8], peptide_mass, .little);
    std.mem.writeInt(u32, out[8..12], record_index, .little);
    std.mem.writeInt(u32, out[12..16], start, .little);
    std.mem.writeInt(u16, out[16..18], len, .little);
    out[18] = ends | @as(u8, @intFromEnum(role)) << 2;
    out[19] = missed;
}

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
    return arena[offset - 2] & 3;
}

fn headerRole(arena: []const u8, offset: usize) fasta.Role {
    return @enumFromInt(arena[offset - 2] >> 2);
}

fn headerMissed(arena: []const u8, offset: usize) u8 {
    return arena[offset - 1];
}

fn headerName(arena: []const u8, offset: usize) u32 {
    return std.mem.readInt(u32, arena[offset - 4 ..][0..4], .little);
}

fn headerPlace(arena: []const u8, offset: usize) u64 {
    return @as(u64, headerRecord(arena, offset)) << 32 | headerStart(arena, offset);
}

fn skipTo(identifiers: *spill.SpoolReader, next_record: *usize, index: usize) !spill.Record {
    if (index > next_record.* and !try identifiers.skip(index - next_record.*)) return error.PlanMismatch;
    next_record.* = index + 1;
    return try identifiers.next() orelse error.PlanMismatch;
}

fn identifierView(value: []const u8, identifier: []const u8) RecordView {
    return .{
        .input = std.mem.readInt(u16, value[0..2], .little),
        .ordinal = std.mem.readInt(u32, value[2..6], .little),
        .identifier = identifier,
        .role = @enumFromInt(value[6]),
    };
}

fn identifierValue(record: RecordView) [7]u8 {
    var value: [7]u8 = undefined;
    std.mem.writeInt(u16, value[0..2], record.input, .little);
    std.mem.writeInt(u32, value[2..6], @intCast(record.ordinal), .little);
    value[6] = @intFromEnum(record.role);
    return value;
}

const Holder = struct {
    input: u16,
    role: fasta.Role,
    ordinal: u32,
    start: u32,
    len: u32,
};

const DIVIDED: u32 = 1 << 31;

fn sliceBytes(spans: u64, residues: u64) u64 {
    return spans * (@sizeOf(Item) + HEADER_BYTES) + residues;
}

fn spoolWritten(spool: spill.Spool) u64 {
    return if (spool.run != null) spool.len else 0;
}

fn arenaBytes(spans: u64, residues: u64) u64 {
    return spans * HEADER_BYTES + residues;
}

const MAX_PEPTIDE_LEN = mods.MAX_PEPTIDE_LEN;

const Item = struct {
    key: u64,
    offset: u32,
    len: u16,
    ends: u8,
    missed: u8 = 0,

    comptime {
        std.debug.assert(@sizeOf(Item) == 16);
    }

    fn massLow(self: Item) u32 {
        return @intCast(self.key >> 32);
    }

    fn side(self: Item) fasta.Side {
        return @enumFromInt((self.key >> 31) & 1);
    }

    fn prefixKey(self: Item) u32 {
        return @truncate(self.key);
    }
};

fn itemKey(mass_low: u32, side: fasta.Side, residues: []const u8) u64 {
    const prefix = prefixOf(residues);
    const packed_prefix = (prefix >> 24 & 0x7f) << 21 | (prefix >> 16 & 0x7f) << 14 | (prefix >> 8 & 0x7f) << 7 | (prefix & 0x7f);
    return @as(u64, mass_low) << 32 | @as(u64, @intFromEnum(side)) << 31 | @as(u64, packed_prefix) << 3;
}

const Record = struct {
    offset: u32,
    name_offset: u32,
    ordinal: u32,
    input: u16,
    role: fasta.Role,

    comptime {
        std.debug.assert(@sizeOf(Record) == 16);
    }
};

const BIN_SHIFT = 30;
const LINEAR_BINS = 1 << 16;
const BIN_COUNT = LINEAR_BINS + 64 - 46;
const PART_BITS = 12;
const PART_COUNT = 1 << PART_BITS;
const WIDE_PART_BITS = 16;
const DIVIDE_BINS = 256;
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

fn bucketLow(slice: Slice, bucket: usize) u64 {
    if (slice.whole) return @max(binLow(slice.first + bucket), slice.min);
    return slice.low + (@as(u64, slice.first + bucket) << slice.shift);
}

fn sitesBefore(allocator: std.mem.Allocator, out: *std.ArrayList(u32), boundaries: []const usize, len: usize) ![]const u32 {
    try out.resize(allocator, len + 1);
    var count: u32 = 0;
    var next: usize = 0;
    for (out.items, 0..) |*slot, position| {
        while (next < boundaries.len and boundaries[next] < position) : (next += 1) count += 1;
        slot.* = count;
    }
    return out.items;
}

inline fn missedIn(before: []const u32, start: usize, end: usize) u8 {
    if (before.len == 0) return 0;
    return @intCast(@min(before[end] - before[start + 1], std.math.maxInt(u8)));
}

inline fn endsOf(protein_n: bool, protein_c: bool) u8 {
    return @as(u8, @intFromBool(protein_n)) | @as(u8, @intFromBool(protein_c)) << 1;
}

fn bucketOf(slice: Slice, value: u64) usize {
    if (slice.whole) return binOf(value) -% slice.first;
    return @as(usize, @intCast((value -% slice.low) >> slice.shift)) -% slice.first;
}

fn prefixOf(residues: []const u8) u32 {
    if (residues.len >= 4) return @truncate(fasta.foldWord(std.mem.readInt(u32, residues[0..4], .big)));
    var prefix: u32 = 0;
    for (0..4) |index| {
        const letter: u32 = if (index < residues.len) fasta.foldLetter(residues[index]) else 0;
        prefix = prefix << 8 | letter;
    }
    return prefix;
}

fn keptFor(method: definition.Decoys.Method, rule: rules.Rule) decoy.Kept {
    return switch (method) {
        .none => .last,
        .@"enzyme-reverse" => .cleavage(decoy.cleavageOf(rule).?.side),
        .@"both-ends-reverse" => .both,
    };
}

const Slice = struct {
    min: u64,
    max: u64,
    first: usize = 0,
    last: usize = 0,
    whole: bool = true,
    low: u64 = 0,
    shift: u6 = 0,
    counts_start: usize = 0,
    spans: u64,
    residues: u64 = 0,
    sorted: bool = false,
    open: bool = false,
};

pub const Space = struct {
    allocator: std.mem.Allocator,
    definition: *const Definition,
    decoy_method: definition.Decoys.Method,
    policy: overlap.Policy,
    modifications: *const mods.Plan,
    kept: decoy.Kept,
    span_min: u64,
    span_max: u64,
    entry_min: u64,
    entry_max: u64,
    ends_used: u8,
    single_form: bool,
    anywhere_only: bool,
    layout: Layout,
    scratch: *spill.Scratch,
    proteins: ?spill.Spool = null,
    identifiers: ?spill.Spool = null,
    sealed: bool = false,
    residues: std.ArrayList(u8) = .empty,
    names: std.ArrayList(u8) = .empty,
    records: std.ArrayList(Record) = .empty,
    stored: usize = 0,
    inputs: u16 = 0,
    parts: InputParts = .{},
    counted: ?Holdings = null,
    plan_counts: Plan = .{},
    largest: u64 = 0,
    slices: std.ArrayList(Slice) = .empty,
    record_index: std.ArrayList(u32) = .empty,
    bins: []u64 = &.{},
    bin_residues: []u64 = &.{},
    part_counts: std.ArrayList(u64) = .empty,
    largest_arena: u64 = 0,
    binned: bool = false,
    planned: bool = false,
    forms_counted: bool = false,
    decoy_input: bool = false,
    tuning: Tuning,
    identifier: std.ArrayList(u8) = .empty,
    stopped: ?usize = null,
    file: ?*FileWriter = null,

    pub fn init(allocator: std.mem.Allocator, set: *const Definition, scratch: *spill.Scratch) !Space {
        return initTuned(allocator, set, scratch, .{});
    }

    fn initTuned(allocator: std.mem.Allocator, set: *const Definition, scratch: *spill.Scratch, tuning: Tuning) !Space {
        const decoys = set.decoys orelse DEFAULT_DECOYS;
        const policy = set.identity orelse DEFAULT_IDENTITY;
        if ((set.length.max orelse 0) > MAX_PEPTIDE_LEN) return error.LengthAboveLimit;
        try set.admits(decoys, policy);
        const modifications = &set.modifications;
        const window = set.mass orelse mass.Window{};
        const bounds = modifications.deltaBounds();
        const protein_ends = modifications.usesProteinEnds();
        const unbounded = std.math.maxInt(mass.Mass);
        const max = window.max orelse unbounded;
        var result: Space = .{
            .allocator = allocator,
            .definition = set,
            .decoy_method = decoys.method,
            .policy = policy,
            .modifications = modifications,
            .kept = keptFor(decoys.method, set.rule.rule),
            .span_min = window.min -| bounds.up,
            .span_max = if (window.max) |limit| limit +| bounds.down else unbounded,
            .entry_min = window.min,
            .entry_max = max,
            .ends_used = endsOf(protein_ends.n, protein_ends.c),
            .single_form = modifications.onlyResidueFixed(),
            .anywhere_only = modifications.anywhereOnly(),
            .layout = tuning.layout orelse if (scratch.place == .memory) .store else .arena,
            .tuning = tuning,
            .scratch = scratch,
        };
        if (result.layout == .arena) {
            result.proteins = try spill.Spool.init(allocator, scratch, SPOOL_BUFFER_BYTES);
            errdefer result.proteins.?.deinit();
            result.identifiers = try spill.Spool.init(allocator, scratch, SPOOL_BUFFER_BYTES);
        }
        return result;
    }

    pub fn deinit(self: *Space) void {
        if (self.proteins) |*spool| spool.deinit();
        if (self.identifiers) |*spool| spool.deinit();
        self.residues.deinit(self.allocator);
        self.names.deinit(self.allocator);
        self.records.deinit(self.allocator);
        self.parts.deinit(self.allocator);
        if (self.counted) |*counted| counted.deinit(self.allocator);
        self.slices.deinit(self.allocator);
        self.part_counts.deinit(self.allocator);
        self.record_index.deinit(self.allocator);
        self.allocator.free(self.bins);
        self.allocator.free(self.bin_residues);
        self.identifier.deinit(self.allocator);
    }

    pub fn add(self: *Space, reader: *fasta.Reader, role: fasta.Role) !void {
        if (self.planned or self.sealed) return error.AlreadyPlanned;
        if (role == .decoy and self.decoy_method != .none) return error.DecoyInputWithDecoys;
        if (role == .decoy) self.decoy_input = true;
        if (self.inputs == std.math.maxInt(u16)) return error.TooManyInputs;
        const input = self.inputs;
        self.inputs += 1;
        try self.parts.add(self.allocator, self.stored, role);
        while (try reader.next()) |protein| {
            if (self.definition.rejects(protein.sequence)) {
                self.plan_counts.records += 1;
                self.plan_counts.residues += protein.sequence.len;
                self.plan_counts.rejected += 1;
                continue;
            }
            if (self.stored == std.math.maxInt(u32)) return error.SpaceTooLarge;
            if (self.layout == .store and (protein.sequence.len > self.tuning.store_bytes - self.residues.items.len or protein.identifier.len > self.tuning.store_bytes - self.names.items.len)) try self.leaveStore();
            switch (self.layout) {
                .store => {
                    const offset = self.residues.items.len;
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
                .arena => try self.spoolProtein(protein.sequence, protein.identifier, input, protein.number, role),
            }
            if (self.file) |file| try file.record(protein.sequence, protein.identifier, protein.description, protein.number, role, input);
            self.stored += 1;
            self.plan_counts.records += 1;
            self.plan_counts.residues += protein.sequence.len;
        }
    }

    fn countsHoldings(self: *const Space) bool {
        return self.inputs > 1;
    }

    pub fn holdings(self: *const Space) ?Holdings {
        return self.counted;
    }

    fn keep(self: *Space, tally: *?InputTally) void {
        const found = if (tally.*) |*held| held else return;
        if (self.counted) |*before| before.deinit(self.allocator);
        self.counted = found.take(self.allocator);
        tally.* = null;
    }

    fn spoolProtein(self: *Space, residues: []const u8, identifier: []const u8, input: u16, number: u32, role: fasta.Role) !void {
        var stored: [PROTEIN_VALUE]u8 = undefined;
        stored[0] = @intFromEnum(role);
        std.mem.writeInt(u64, stored[1..9], proteinSum(residues, stored[0]), .little);
        _ = try self.proteins.?.add(&.{residues}, &.{&stored});
        var value: [7]u8 = undefined;
        std.mem.writeInt(u16, value[0..2], input, .little);
        std.mem.writeInt(u32, value[2..6], number, .little);
        value[6] = @intFromEnum(role);
        _ = try self.identifiers.?.add(&.{identifier}, &.{&value});
    }

    fn leaveStore(self: *Space) !void {
        self.proteins = try spill.Spool.init(self.allocator, self.scratch, SPOOL_BUFFER_BYTES);
        self.identifiers = try spill.Spool.init(self.allocator, self.scratch, SPOOL_BUFFER_BYTES);
        for (self.records.items, 0..) |stored, index| {
            const view = self.storedRecord(index);
            try self.spoolProtein(self.residues.items[stored.offset..self.recordEnd(index)], view.identifier, view.input, @intCast(view.ordinal), view.role);
        }
        self.residues.clearAndFree(self.allocator);
        self.names.clearAndFree(self.allocator);
        self.records.clearAndFree(self.allocator);
        self.layout = .arena;
    }

    fn seal(self: *Space) !void {
        if (self.sealed) return;
        self.sealed = true;
        if (self.proteins) |*spool| try spool.finish();
        if (self.identifiers) |*spool| try spool.finish();
    }

    fn record(self: *Space, index: usize) !RecordView {
        if (self.layout == .store) return self.storedRecord(index);
        try self.seal();
        const buffer = try self.allocator.alloc(u8, SPOOL_BUFFER_BYTES);
        defer self.allocator.free(buffer);
        var reader = try self.identifiers.?.reader(0, buffer);
        defer reader.deinit();
        var next_record: usize = 0;
        const found = try skipTo(&reader, &next_record, index);
        self.identifier.clearRetainingCapacity();
        try self.identifier.appendSlice(self.allocator, found.key);
        return identifierView(found.value, self.identifier.items);
    }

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

    fn recordEnd(self: *const Space, index: usize) u32 {
        const records = self.records.items;
        return if (index + 1 < records.len) records[index + 1].offset else @intCast(self.residues.items.len);
    }

    fn recordAt(self: *const Space, offset: u32) usize {
        const records = self.records.items;
        const block = offset >> RECORD_BLOCK_SHIFT;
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

    fn spansWithin(self: *const Space, min: u64, max: u64) digest.Spans {
        const sites: digest.Spans.Sites = if (self.file != null and self.definition.specificity == .none) .all else .bounding;
        var spans = digest.Spans.initWindow(self.allocator, self.definition, sites, .{ .min = min, .max = max });
        spans.length_limit = MAX_PEPTIDE_LEN;
        return spans;
    }

    pub fn plan(self: *Space) !Plan {
        return self.planWith(true);
    }

    fn countBins(self: *Space, count_forms: bool) !void {
        if (self.binned) return if (count_forms and !self.forms_counted) self.countForms();
        const allocator = self.allocator;
        try self.seal();
        if (self.layout == .store) try self.indexRecords();
        if (self.bins.len == 0) self.bins = try allocator.alloc(u64, BIN_COUNT);
        @memset(self.bins, 0);
        if (self.layout == .arena) {
            if (self.bin_residues.len == 0) self.bin_residues = try allocator.alloc(u64, BIN_COUNT);
            @memset(self.bin_residues, 0);
        }
        self.plan_counts = .{ .records = self.plan_counts.records, .residues = self.plan_counts.residues, .rejected = self.plan_counts.rejected };
        try self.countPass(true, count_forms);
        self.forms_counted = count_forms;
        self.binned = true;
    }

    pub fn counts(self: *Space) !Built {
        if (try PackedBuild.begin(self)) |begun| {
            var build = begun;
            defer build.deinit();
            if (build.counts()) |built| return built else |err| switch (err) {
                error.TooCrowded => {},
                else => |other| return other,
            }
        }
        var entries = try self.iterator();
        defer entries.deinit();
        return entries.finish();
    }

    fn planWith(self: *Space, count_forms: bool) !Plan {
        if (self.planned) {
            if (count_forms and !self.forms_counted) try self.countForms();
            return self.plan_counts;
        }
        const allocator = self.allocator;
        try self.countBins(count_forms);
        self.slices.clearRetainingCapacity();
        self.part_counts.clearRetainingCapacity();
        self.largest = 0;

        var current: ?Slice = null;
        for (self.bins, 0..) |count, bin| {
            if (count == 0) continue;
            const residues = if (self.layout == .arena) self.bin_residues[bin] else 0;
            if (binHigh(bin) - binLow(bin) < MAX_BUCKET_WIDTH and !self.crowded(count, residues)) {
                try self.pack(&current, .{ .min = binLow(bin), .max = binHigh(bin), .first = bin, .last = bin, .spans = count, .residues = residues });
                continue;
            }
            try self.flush(&current);
            const high = @min(binHigh(bin), self.span_max);
            var low = @max(binLow(bin), self.span_min);
            while (high - low >= MAX_BUCKET_WIDTH << WIDE_PART_BITS) : (low += MAX_BUCKET_WIDTH << WIDE_PART_BITS) {
                try self.slices.append(allocator, .{ .min = low, .max = low + (MAX_BUCKET_WIDTH << WIDE_PART_BITS) - 1, .open = true, .spans = 0 });
            }
            try self.slices.append(allocator, .{ .min = low, .max = high, .open = true, .spans = 0 });
        }
        try self.flush(&current);
        while (try self.divide()) {}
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
                const spooled = self.slices.items[self.spooledFrom(first)..end];
                const buffer = self.passBuffer(spooled.len);
                for (spooled) |slice| {
                    const bytes = arenaBytes(slice.spans, slice.residues);
                    if (bytes > buffer) self.plan_counts.scratch_bytes += bytes;
                }
                self.plan_counts.passes += 1;
                first = end;
            }
        }
        self.planned = true;
        return self.plan_counts;
    }

    fn passEnd(self: *const Space, first: usize) usize {
        const last = @min(first + self.tuning.pass_slices, self.slices.items.len);
        const budget = self.passBudget();
        const held = self.slices.items[first];
        var spooled: u64 = if (held.sorted) arenaBytes(held.spans, held.residues) else 0;
        var end = first + 1;
        while (end < last) : (end += 1) {
            const slice = self.slices.items[end];
            spooled += arenaBytes(slice.spans, slice.residues);
            if (spooled > budget) break;
        }
        return end;
    }

    fn spooledFrom(self: *const Space, first: usize) usize {
        return first + @intFromBool(!self.slices.items[first].sorted);
    }

    fn passBudget(self: *const Space) u64 {
        return @max(self.tuning.pass_bytes, PASS_SPOOL_FACTOR * (spoolWritten(self.proteins.?) + spoolWritten(self.identifiers.?)));
    }

    fn passBuffer(self: *const Space, spooled: usize) usize {
        return @min(self.tuning.spool_buffer, PASS_BUFFER_BYTES / @max(spooled, 1));
    }

    fn crowded(self: *const Space, spans: u64, residues: u64) bool {
        return spans > self.tuning.capacity or (self.layout == .arena and sliceBytes(spans, residues) > self.tuning.slice_bytes);
    }

    fn countPass(self: *Space, binned: bool, count_forms: bool) !void {
        const allocator = self.allocator;
        var spans = self.spansWithin(self.span_min, self.span_max);
        defer spans.deinit();
        var placer = mods.Placer.init(allocator, self.modifications);
        defer placer.deinit();
        var form_counter = if (self.definition.mass == null) mods.Counter.init(allocator, self.modifications, self.definition.length.min) else null;
        defer if (form_counter) |*prefix_sums| prefix_sums.deinit();
        const with_placer = count_forms and !self.single_form;
        var proteins = try ProteinReader.init(self);
        defer proteins.deinit();
        while (try proteins.next()) |stored| {
            errdefer |err| if (err == error.ProteinTooHeavy or err == error.RecordTooLarge or err == error.PeptideTooLong) {
                self.stopped = stored.index;
            };
            const protein = stored.residues;
            if (protein.len == 0) continue;
            try spans.prepare(protein);
            if (binned) self.plan_counts.skipped += spans.skipped();
            if (with_placer) {
                if (form_counter) |*prefix_sums| try prefix_sums.prepare(protein) else try placer.prepare(protein);
            }
            var counter = PlanCounter{
                .space = self,
                .spans = &spans,
                .placer = &placer,
                .form_counter = if (form_counter) |*prefix_sums| prefix_sums else null,
                .protein_len = protein.len,
                .histogram = if (binned) self.bins else null,
                .residue_histogram = if (binned and self.layout == .arena) self.bin_residues else null,
                .count_forms = count_forms,
            };
            try spans.forEach(&counter);
        }
    }

    fn countForms(self: *Space) !void {
        self.plan_counts.occurrences = 0;
        self.plan_counts.peptidoforms = 0;
        try self.countPass(false, true);
        self.forms_counted = true;
    }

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

    fn divide(self: *Space) !bool {
        const allocator = self.allocator;
        var division: Division = .{ .slots = try allocator.alloc(u16, BIN_COUNT) };
        defer division.deinit(allocator);
        @memset(division.slots, Division.NO_SLOT);
        var parts: usize = 0;
        for (self.slices.items) |slice| {
            if (!slice.open) continue;
            const range = Division.Range{ .low = slice.min, .high = slice.max, .shift = partShift(slice.min, slice.max), .start = parts };
            if (parts > 0 and (parts + range.parts() > self.tuning.divide_bins * PART_COUNT or division.ranges.items.len == Division.NO_SLOT)) break;
            const slot = &division.slots[binOf(range.low)];
            if (slot.* == Division.NO_SLOT) slot.* = @intCast(division.ranges.items.len);
            try division.ranges.append(allocator, range);
            parts += range.parts();
        }
        const ranges = division.ranges.items;
        if (ranges.len == 0) return false;
        division.counts = try allocator.alloc(u64, parts);
        @memset(division.counts, 0);
        division.residues = try allocator.alloc(u64, if (self.layout == .arena) parts else 0);
        @memset(division.residues, 0);
        try self.countParts(&division);

        var kept = self.slices;
        self.slices = .empty;
        defer kept.deinit(allocator);
        var next: usize = 0;
        for (kept.items) |slice| {
            if (!slice.open or next == ranges.len) {
                try self.slices.append(allocator, slice);
                continue;
            }
            const range = ranges[next];
            next += 1;
            const part_spans = division.counts[range.start..][0..range.parts()];
            const part_residues = if (self.layout == .arena) division.residues[range.start..][0..part_spans.len] else division.residues;
            try self.divideRange(range, part_spans, part_residues);
        }
        return true;
    }

    fn countParts(self: *Space, division: *const Division) !void {
        const ranges = division.ranges.items;
        var spans = self.spansWithin(ranges[0].low, ranges[ranges.len - 1].high);
        defer spans.deinit();
        var proteins = try ProteinReader.init(self);
        defer proteins.deinit();
        var counter = PartCounter{ .division = division };
        while (try proteins.next()) |stored| {
            if (stored.residues.len == 0) continue;
            try spans.prepare(stored.residues);
            try spans.forEach(&counter);
        }
    }

    fn divideRange(self: *Space, range: Division.Range, part_spans: []const u64, part_residues: []const u64) !void {
        const allocator = self.allocator;
        var current: ?Slice = null;
        for (part_spans, 0..) |count, part| {
            if (count == 0) continue;
            const low = range.low + (@as(u64, part) << range.shift);
            var slice = Slice{
                .min = low,
                .max = @min(range.high, low + ((@as(u64, 1) << range.shift) - 1)),
                .first = part,
                .last = part,
                .whole = false,
                .low = range.low,
                .shift = range.shift,
                .spans = count,
                .residues = if (part_residues.len == 0) 0 else part_residues[part],
            };
            if (!self.crowded(count, slice.residues)) {
                try self.pack(&current, slice);
                continue;
            }
            try self.flush(&current);
            if (range.shift > 0) {
                slice.open = true;
            } else if (self.layout == .arena) {
                slice.sorted = true;
            } else {
                slice.counts_start = self.part_counts.items.len;
                try self.part_counts.append(allocator, count);
            }
            try self.slices.append(allocator, slice);
        }
        try self.flush(&current);
    }

    fn pack(self: *Space, current: *?Slice, unit: Slice) !void {
        const allocator = self.allocator;
        if (current.*) |*slice| {
            if (!self.crowded(slice.spans + unit.spans, slice.residues + unit.residues)) {
                if (!slice.whole and self.layout == .store) {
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
            current.*.?.counts_start = self.part_counts.items.len;
            try self.part_counts.append(allocator, unit.spans);
        }
    }

    fn flush(self: *Space, current: *?Slice) !void {
        if (current.*) |slice| try self.slices.append(self.allocator, slice);
        current.* = null;
    }

    pub fn writeFile(self: *Space, file: *FileWriter) !Written {
        if (try PackedBuild.begin(self)) |begun| {
            var build = begun;
            defer build.deinit();
            if (build.writeRows(file)) |built| {
                return .{ .built = built, .identity = try file.finishRest(built) };
            } else |err| switch (err) {
                error.TooCrowded => {},
                else => |other| return other,
            }
        }
        var rows = try self.peptides();
        defer rows.deinit();
        file.chooseWidth(self.plan_counts.occurrences, self.tuning.wide_file);
        while (try rows.nextPeptide()) |found| try file.peptide(found);
        self.keep(&rows.tally);
        return .{ .built = rows.built, .identity = try file.finish(rows.built, self.inputs) };
    }

    fn peptides(self: *Space) !Iterator {
        var found = try self.iterator();
        found.mode = .peptides;
        return found;
    }

    pub fn iterator(self: *Space) !Iterator {
        _ = try self.planWith(false);
        const allocator = self.allocator;
        const starts = try allocator.alloc(u32, BIN_COUNT + 1);
        errdefer allocator.free(starts);
        const cursors = try allocator.alloc(u32, BIN_COUNT);
        errdefer allocator.free(cursors);
        const slice_of = try allocator.alloc(u32, if (self.layout == .arena) BIN_COUNT else 0);
        errdefer allocator.free(slice_of);
        const read_buffer = try allocator.alloc(u8, if (self.layout == .arena) SPOOL_BUFFER_BYTES else 0);
        errdefer allocator.free(read_buffer);
        const expander = mods.Placer.init(allocator, self.modifications);
        const planned = self.plan_counts;
        var parts = try self.parts.clone(allocator);
        errdefer parts.deinit(allocator);
        var tally: ?InputTally = if (self.countsHoldings()) try .init(allocator, self.inputs) else null;
        errdefer if (tally) |*held| held.deinit(allocator);
        if (self.layout == .store) for (parts.starts.items[0..parts.count()]) |*start| {
            start.* = if (start.* < self.records.items.len) self.records.items[@intCast(start.*)].offset else self.residues.items.len;
        };
        return .{
            .space = self,
            .built = .{ .records = planned.records, .residues = planned.residues, .skipped = planned.skipped, .rejected = planned.rejected },
            .parts = parts,
            .tally = tally,
            .starts = starts,
            .cursors = cursors,
            .slice_of = slice_of,
            .read_buffer = read_buffer,
            .placer = expander,
            .letter_spread = .of(self.modifications),
        };
    }
};

fn spanContext(spans: *const digest.Spans, span: anytype, protein_len: usize) mods.ProteinSpan {
    return .{
        .start = span.start,
        .end = span.end,
        .protein_n = digest.startsProtein(span.start, spans.options.initiator_start),
        .protein_c = span.end == protein_len,
    };
}

pub const Iterator = struct {
    space: *Space,
    built: Built = .{},
    items: std.ArrayList(Item) = .empty,
    starts: []u32,
    cursors: []u32,
    arena: std.ArrayList(u8) = .empty,
    slice_of: []u32,
    read_buffer: []u8,
    regions: ?spill.Regions = null,
    pass_first: usize = 0,
    pass_end: usize = 0,
    spooled_from: usize = 0,
    holders: std.ArrayList(Holder) = .empty,
    identifiers: std.ArrayList(u8) = .empty,
    mode: Mode = .entries,
    run_at: usize = 0,
    run_end: usize = 0,
    peptide_disk: DiskRun = undefined,
    placer: mods.Placer,
    letter_spread: ?mods.LetterSpread = null,
    spans: ?digest.Spans = null,
    runs: std.ArrayList(Run) = .empty,
    forms: std.ArrayList(Form) = .empty,
    emission: std.ArrayList(u32) = .empty,
    emit_at: usize = 0,
    emit_form: u32 = 0,
    order: std.ArrayList(u32) = .empty,
    pairs: std.ArrayList(KeyPair) = .empty,
    scratch: std.ArrayList(u8) = .empty,
    collision_target: usize = 0,
    next_slice: usize = 0,
    generation: usize = 0,
    current: Slice = .{ .min = 0, .max = 0, .spans = 0 },
    bucket: usize = 0,
    position: usize = 0,
    group_id: u64 = 0,
    group_base: u64 = 0,
    next_id: u64 = 0,
    pair_base: u64 = 0,
    form_limit: usize = 0,
    counted: usize = 0,
    sites_before: std.ArrayList(u32) = .empty,
    crowded: ?CrowdedMass = null,
    disk_runs: std.ArrayList(DiskRun) = .empty,
    parts: InputParts = .{},
    tally: ?InputTally = null,

    pub fn deinit(self: *Iterator) void {
        const allocator = self.space.allocator;
        self.items.deinit(allocator);
        allocator.free(self.starts);
        allocator.free(self.cursors);
        self.arena.deinit(allocator);
        allocator.free(self.slice_of);
        allocator.free(self.read_buffer);
        self.clearRegions();
        self.holders.deinit(allocator);
        self.identifiers.deinit(allocator);
        self.placer.deinit();
        if (self.spans) |*spans| spans.deinit();
        self.runs.deinit(allocator);
        self.forms.deinit(allocator);
        if (self.letter_spread) |*known| known.deinit(allocator);
        self.emission.deinit(allocator);
        self.order.deinit(allocator);
        self.pairs.deinit(allocator);
        self.scratch.deinit(allocator);
        self.sites_before.deinit(allocator);
        if (self.crowded) |*crowded| crowded.deinit();
        self.disk_runs.deinit(allocator);
        self.parts.deinit(allocator);
        if (self.tally) |*tally| tally.deinit(allocator);
    }

    pub fn next(self: *Iterator) !?Entry {
        if (self.emit_at == self.emission.items.len and !try self.refill()) return null;
        const peptide_run = &self.runs.items[self.emission.items[self.emit_at]];
        const form = self.emit_form;
        self.emit_form += 1;
        if (self.emit_form == peptide_run.forms_len) {
            self.emit_at += 1;
            self.emit_form = 0;
        }
        return self.entry(peptide_run, form);
    }

    pub fn finish(self: *Iterator) !Built {
        self.mode = .count;
        while (true) {
            self.emit_at = self.emission.items.len;
            if (!try self.refill()) break;
        }
        self.space.keep(&self.tally);
        return self.built;
    }

    fn sitesOf(self: *Iterator, spans: *const digest.Spans, len: usize) ![]const u32 {
        if (self.space.file == null) return &.{};
        return sitesBefore(self.space.allocator, &self.sites_before, spans.boundaries, len);
    }

    fn advanceSlice(self: *Iterator) !bool {
        if (self.next_slice == self.space.slices.items.len) return false;
        try self.buildSlice(self.next_slice);
        self.next_slice += 1;
        self.generation += 1;
        return true;
    }

    fn nextPeptide(self: *Iterator) !?Peptide {
        std.debug.assert(self.mode == .peptides);
        while (true) {
            if (self.crowded != null) {
                if (try self.nextCrowdedPeptide()) |found| return found;
                continue;
            }
            while (self.run_at < self.run_end) {
                const peptide_run = &self.runs.items[self.run_at];
                self.run_at += 1;
                if (peptide_run.forms_len == 0) continue;
                return self.groupPeptide(peptide_run);
            }
            if (self.position < self.items.items.len) {
                try self.buildGroup();
                self.run_at = 0;
                self.run_end = if (self.crowded == null) self.runs.items.len - self.order.items.len else 0;
            } else if (!try self.advanceSlice()) return null;
        }
    }

    fn groupPeptide(self: *Iterator, peptide_run: *const Run) Peptide {
        const items = self.items.items[peptide_run.start..][0..peptide_run.len];
        const collision = if (peptide_run.side == .target)
            peptide_run.partner != NO_PARTNER and self.runs.items[peptide_run.partner].collision
        else
            peptide_run.collision;
        const occurrences: Occurrences = .{ .items = items, .mask = peptide_run.ends_present, .count = items.len, .owner = self, .generation = self.generation };
        return .{
            .residues = self.residuesOf(peptide_run),
            .mass = self.group_base,
            .side = peptide_run.side,
            .ends = peptide_run.ends_present,
            .collision = collision,
            .occurrences = occurrences.iterator(),
            .count = items.len,
            .missed = items[0].missed,
            .forms = peptide_run.forms_len,
        };
    }

    fn startCrowdedPeptides(self: *Iterator) !void {
        const crowded = &self.crowded.?;
        try crowded.occurrences.finish();
        try crowded.flags.finish();
        crowded.disk = .{ .spool = &crowded.occurrences, .buffer = crowded.buffer(3) };
        crowded.run_reader = try crowded.runs.reader(0, crowded.buffer(0));
        crowded.flag_reader = try crowded.flags.reader(0, crowded.buffer(2));
        if (crowded.collisions) |*sorted| crowded.collision_reader = try sorted.reader();
    }

    fn nextCrowdedPeptide(self: *Iterator) !?Peptide {
        const crowded = &self.crowded.?;
        const generate = self.space.decoy_method != .none;
        while (try crowded.run_reader.?.next()) |stored| {
            const record = CrowdedRecord.parse(stored.value);
            const peptide_run = record.run;
            const side: fasta.Side = @enumFromInt(peptide_run.side);
            var collision = false;
            if (!generate and side == .decoy) {
                const flag = (try crowded.flag_reader.?.next()) orelse return error.PlanMismatch;
                collision = flag.value[0] != 0;
            }
            if (peptide_run.forms == 0) continue;
            if (generate and side == .target) {
                const found = (try crowded.collision_reader.?.next()) orelse return error.PlanMismatch;
                if (std.mem.readInt(u64, found.key[0..8], .big) != peptide_run.first) return error.PlanMismatch;
                collision = found.value[0] != 0;
            }
            self.scratch.clearRetainingCapacity();
            try self.scratch.appendSlice(self.space.allocator, record.residues);
            self.peptide_disk = .{ .offset = peptide_run.occurrence_offset, .count = peptide_run.occurrences, .by_ends = peptide_run.by_ends, .spreads = undefined, .reader = &crowded.disk };
            const first = try crowded.disk.read(peptide_run.occurrence_offset);
            const occurrences: Occurrences = .{ .items = &.{}, .mask = peptide_run.ends_present, .count = peptide_run.occurrences, .owner = self, .generation = self.generation, .disk = &self.peptide_disk };
            return .{
                .residues = self.scratch.items,
                .mass = self.group_base,
                .side = side,
                .ends = peptide_run.ends_present,
                .collision = collision,
                .occurrences = occurrences.iterator(),
                .count = peptide_run.occurrences,
                .missed = first.missed,
                .forms = peptide_run.forms,
            };
        }
        self.endCrowded();
        return null;
    }

    noinline fn refill(self: *Iterator) !bool {
        while (self.emit_at == self.emission.items.len) {
            if (self.crowded != null) {
                try self.nextCrowdedBatch();
                self.generation += 1;
            } else if (self.position < self.items.items.len) {
                try self.buildGroup();
            } else if (!try self.advanceSlice()) return false;
        }
        return true;
    }

    fn residuesOf(self: *const Iterator, peptide_run: *const Run) []const u8 {
        return self.scratch.items[peptide_run.offset..][0..peptide_run.residues_len];
    }

    fn entry(self: *const Iterator, peptide_run: *const Run, index: u32) Entry {
        if (self.crowded != null) return self.diskEntry(peptide_run, index);
        const items = self.items.items[peptide_run.start..][0..peptide_run.len];
        const occurrences: Occurrences = .{ .items = items, .mask = peptide_run.ends_present, .count = items.len, .owner = self, .generation = self.generation };
        if (peptide_run.single) {
            return .{
                .id = self.group_id + peptide_run.first,
                .side = peptide_run.side,
                .residues = self.residuesOf(peptide_run),
                .placement = .{},
                .mass = self.group_base,
                .pair = if (peptide_run.partner == NO_PARTNER) null else self.group_id + self.runs.items[peptide_run.partner].first,
                .collision = peptide_run.collision,
                .occurrences = occurrences,
            };
        }
        const form = &self.forms.items[peptide_run.forms_start + index];
        var held = occurrences;
        if (form.mask & peptide_run.ends_present != peptide_run.ends_present) {
            held.mask = form.mask;
            held.count = 0;
            for (items) |item| held.count += @intFromBool((form.mask >> @intCast(item.ends)) & 1 != 0);
        }
        return .{
            .id = self.group_id + peptide_run.first + index,
            .side = peptide_run.side,
            .residues = self.residuesOf(peptide_run),
            .placement = form.placement,
            .mass = form.mass,
            .pair = if (form.pair == NO_PAIR) null else self.pair_base + form.pair,
            .collision = peptide_run.collision,
            .occurrences = held,
        };
    }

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
        const allocator = self.space.allocator;
        switch (self.space.layout) {
            .store => {
                try self.items.ensureTotalCapacityPrecise(allocator, @intCast(self.space.largest));
                try self.collect(slice);
            },
            .arena => {
                if (index >= self.pass_end) self.release();
                try self.arena.ensureTotalCapacityPrecise(allocator, @intCast(self.space.largest_arena));
                if (index >= self.pass_end) try self.distribute(index) else try self.readRegion(index);
                try self.items.ensureTotalCapacityPrecise(allocator, @intCast(self.space.largest));
                try self.layArena(slice);
                if (self.mode == .entries) try self.nameRecords();
            },
        }
    }

    fn holder(self: *const Iterator, name: u32) RecordView {
        const found = self.holders.items[name];
        return .{ .input = found.input, .ordinal = found.ordinal, .identifier = self.identifiers.items[found.start..][0..found.len], .role = found.role };
    }

    fn release(self: *Iterator) void {
        inline for (.{ "items", "runs", "forms", "scratch", "emission", "order", "pairs", "holders", "identifiers" }) |name| {
            @field(self, name).clearAndFree(self.space.allocator);
        }
    }

    fn clearRegions(self: *Iterator) void {
        if (self.regions) |*regions| regions.deinit();
        self.regions = null;
    }

    fn collect(self: *Iterator, slice: Slice) !void {
        const space = self.space;
        const buckets = slice.last - slice.first + 1;
        var start: u32 = 0;
        for (0..buckets) |bucket| {
            self.starts[bucket] = start;
            self.cursors[bucket] = start;
            start += @intCast(if (slice.whole) space.bins[slice.first + bucket] else space.part_counts.items[slice.counts_start + bucket]);
        }
        self.starts[buckets] = start;
        self.items.items.len = start;
        const items = self.items.items;
        if (self.spans) |*spans| spans.deinit();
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
                .side = fasta.sideOf(stored.role),
                .initiator = spans.options.initiator_start,
                .sites_before = try self.sitesOf(spans, protein.len),
            };
            try spans.forEach(&collector);
        }
        for (0..buckets) |bucket| {
            if (self.cursors[bucket] != self.starts[bucket + 1]) return error.PlanMismatch;
            sortItems(items[self.starts[bucket]..self.starts[bucket + 1]], ItemOrder{ .residues = space.residues.items, .layout = .store });
        }
    }

    fn distribute(self: *Iterator, first: usize) !void {
        const space = self.space;
        const allocator = space.allocator;
        const slices = space.slices.items;
        const end = space.passEnd(first);
        self.clearRegions();
        const from = space.spooledFrom(first);
        const sizes = try allocator.alloc(u64, end - from);
        defer allocator.free(sizes);
        for (sizes, slices[from..end]) |*size, slice| size.* = arenaBytes(slice.spans, slice.residues);
        self.regions = try spill.Regions.init(allocator, space.scratch, sizes, space.passBuffer(sizes.len));
        self.pass_first = first;
        self.pass_end = end;
        self.spooled_from = from;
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
                .sites_before = try self.sitesOf(&spans, stored.residues.len),
            };
            try spans.forEach(&distributor);
        }
        if (!try self.regions.?.finish()) return error.PlanMismatch;
    }

    fn readRegion(self: *Iterator, index: usize) !void {
        const regions = &self.regions.?;
        const region = index - self.spooled_from;
        const len: usize = @intCast(regions.len(region));
        if (len > self.arena.capacity) return error.PlanMismatch;
        self.arena.items.len = len;
        try regions.read(region, self.arena.items);
    }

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
                .key = itemKey(@intCast(peptide_mass - bucketLow(slice, bucket)), fasta.sideOf(headerRole(arena, offset)), residues),
                .offset = @intCast(offset),
                .len = len,
                .ends = headerEnds(arena, offset),
                .missed = headerMissed(arena, offset),
            };
            self.cursors[bucket] += 1;
            at = offset + len;
        }
        for (0..buckets) |bucket| {
            if (self.cursors[bucket] != self.starts[bucket + 1]) return error.PlanMismatch;
            sortItems(items[self.starts[bucket]..self.starts[bucket + 1]], ItemOrder{ .residues = arena, .layout = .arena });
        }
    }

    fn nameRecords(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const arena = self.arena.items;
        self.holders.clearRetainingCapacity();
        self.identifiers.clearRetainingCapacity();
        var reader = try space.identifiers.?.reader(0, self.read_buffer);
        defer reader.deinit();
        var next_record: usize = 0;
        var last: usize = 0;
        var at: usize = 0;
        while (at < arena.len) {
            const offset = at + HEADER_BYTES;
            const index = headerRecord(arena, offset);
            if (self.holders.items.len == 0 or index != last) {
                const found = try skipTo(&reader, &next_record, index);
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

    fn buildGroup(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const store = if (self.space.layout == .arena) self.arena.items else self.space.residues.items;
        const items = self.items.items;
        const start = self.position;
        while (start >= self.starts[self.bucket + 1]) self.bucket += 1;
        const mass_low = items[start].massLow();
        const base = bucketLow(self.current, self.bucket) + mass_low;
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
        self.counted = 0;

        var room = space.tuning.group_bytes;
        const most_runs = 2 * @min(end - start, room / RUN_COST + 1);
        if (self.runs.capacity < most_runs) try self.runs.ensureTotalCapacity(allocator, most_runs);
        var index = start;
        var target_runs: usize = 0;
        while (index < end) {
            if (index + PREFETCH_DISTANCE < items.len) @prefetch(&store[items[index + PREFETCH_DISTANCE].offset], .{});
            const item = &items[index];
            var ends_present: u8 = @as(u8, 1) << @intCast(item.ends);
            var run_end = index + 1;
            while (run_end < end and samePeptide(store, item, &items[run_end])) : (run_end += 1) {
                ends_present |= @as(u8, 1) << @intCast(items[run_end].ends);
            }
            const cost = RUN_COST + 2 * @as(usize, item.len);
            if (cost > room) return self.buildCrowdedGroup(start, end);
            room -= cost;
            const offset = self.scratch.items.len;
            if (self.scratch.capacity - offset < item.len) try self.scratch.ensureUnusedCapacity(allocator, item.len);
            self.scratch.appendSliceAssumeCapacity(store[item.offset..][0..item.len]);
            self.runs.appendAssumeCapacity(.{
                .side = item.side(),
                .start = @intCast(index),
                .len = @intCast(run_end - index),
                .offset = @intCast(offset),
                .residues_len = item.len,
                .prefix = prefixOf(store[item.offset..][0..item.len]),
                .ends_present = ends_present,
            });
            target_runs += @intFromBool(item.side() == .target);
            index = run_end;
        }
        self.form_limit = @min(space.tuning.group_forms, room / FORM_COST);
        for (0..self.runs.items.len) |peptide_run| self.expand(@intCast(peptide_run), base) catch |err| switch (err) {
            error.GroupPastMemory => return self.buildCrowdedGroup(start, end),
            else => |other| return other,
        };
        try self.countOccurrences();
        const position = try self.placeGroup(target_runs);
        var target_forms: u64 = 0;
        for (self.runs.items[0..target_runs]) |peptide_run| target_forms += peptide_run.forms_len;
        self.finishGroup(position, target_forms, target_runs);
    }

    noinline fn addHoldings(self: *Iterator, tally: *InputTally) void {
        const arena = self.space.layout == .arena;
        const many = tally.many();
        var holders: u64 = 0;
        var before: ?*const Run = null;
        for (self.runs.items[0 .. self.runs.items.len - self.order.items.len]) |*peptide_run| {
            if (peptide_run.forms_len == 0) continue;
            if (before) |last| if (last.side != peptide_run.side or self.space.policy == .exact or self.foldedOrder(last, peptide_run) != .eq) {
                if (many) tally.endPeptide() else tally.add(&self.parts, holders, 1);
                holders = 0;
            };
            for (self.items.items[peptide_run.start..][0..peptide_run.len]) |*item| {
                const from = if (arena) headerRecord(self.arena.items, item.offset) else item.offset;
                if (many) tally.hold(&self.parts, self.parts.at(from)) else holders |= self.parts.holder(from);
            }
            before = peptide_run;
        }
        if (many) tally.endPeptide() else if (holders != 0) tally.add(&self.parts, holders, 1);
    }

    fn finishGroup(self: *Iterator, forms: u64, target_forms: u64, target_runs: usize) void {
        if (self.tally) |*tally| self.addHoldings(tally);
        self.next_id += forms;
        self.built.targets += target_forms;
        self.built.decoys += forms - target_forms;
        self.collision_target = 0;
        if (self.runs.items.len > target_runs) self.flagCollisions(target_runs);
    }

    fn placeGroup(self: *Iterator, target_runs: usize) !u32 {
        const space = self.space;
        if (space.decoy_method != .none) try self.generateDecoyRuns(target_runs);
        var position: u32 = 0;
        const item_runs = self.runs.items.len - self.order.items.len;
        if (self.emission.capacity < self.runs.items.len) try self.emission.ensureTotalCapacity(space.allocator, self.runs.items.len);
        for (0..item_runs) |peptide_run| self.place(@intCast(peptide_run), &position);
        if (space.decoy_method != .none) {
            for (self.order.items) |peptide_run| self.place(peptide_run, &position);
            if (self.mode == .entries) {
                for (self.order.items) |peptide_run| {
                    const decoy_run = &self.runs.items[peptide_run];
                    if (decoy_run.single) continue;
                    const source = self.runs.items[decoy_run.partner];
                    decoy_run.forms_start = @intCast(self.forms.items.len);
                    try self.mirrorForms(source, source.first, decoy_run.first);
                }
            }
        }
        return position;
    }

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
            if (self.scratch.capacity - self.scratch.items.len < source.residues_len) try self.scratch.ensureUnusedCapacity(allocator, source.residues_len);
            const out = self.scratch.addManyAsSliceAssumeCapacity(source.residues_len);
            decoy.peptideDecoy(out, self.scratch.items[source.offset..][0..source.residues_len], space.kept);
            var generated = source;
            generated.side = .decoy;
            generated.offset = @intCast(offset);
            generated.prefix = prefixOf(out);
            generated.partner = @intCast(target);
            self.runs.items[target].partner = @intCast(self.runs.items.len);
            self.order.appendAssumeCapacity(@intCast(self.runs.items.len));
            self.runs.appendAssumeCapacity(generated);
        }
        sortDecoyRuns(self.order.items, DecoyRunOrder{ .runs = self.runs.items, .store = self.scratch.items }, 0);
    }

    fn mirrorForms(self: *Iterator, source: Run, target_first: u64, decoy_first: u64) !void {
        const space = self.space;
        const allocator = space.allocator;
        const first = self.forms.items.len;
        if (space.anywhere_only and !source.wide and source.residues_len < KEY_SLOTS) {
            try self.pairs.resize(allocator, source.forms_len);
            const pairs = self.pairs.items;
            for (pairs, 0..) |*pair, at| {
                const target = &self.forms.items[source.forms_start + at];
                pair.* = .{ .key = mirroredKey(&target.placement, source.residues_len, space.kept), .target = @intCast(at) };
            }
            if (pairs.len > 1) spill.introsort(KeyPair, pairs, KeyPairOrder{});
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
            const mirrored = mirror(&target.placement, source.residues_len, space.kept);
            try self.forms.append(allocator, .{
                .placement = mirrored,
                .key = placementKey(&mirrored),
                .mass = target.mass,
                .mask = target.mask,
                .pair = at,
            });
        }
        const generated = self.forms.items[first..];
        if (generated.len > 1) spill.introsort(Form, generated, FormOrder{});
        for (generated, 0..) |*form, at| {
            self.forms.items[source.forms_start + form.pair].pair = decoy_first + at;
            form.pair += target_first;
        }
    }

    fn countOccurrences(self: *Iterator) error{CounterOverflow}!void {
        const counts = &self.built;
        for (self.runs.items) |*peptide_run| {
            if (peptide_run.forms_len == 0) continue;
            if (peptide_run.single) {
                counts.occurrences += peptide_run.len;
                counts.peptidoforms += peptide_run.len;
                continue;
            }
            if (self.space.ends_used == 0 or self.space.anywhere_only or self.heldEverywhere(peptide_run)) {
                counts.occurrences += peptide_run.len;
                const held = std.math.mul(u64, peptide_run.len, peptide_run.forms_len) catch return error.CounterOverflow;
                counts.peptidoforms = std.math.add(u64, counts.peptidoforms, held) catch return error.CounterOverflow;
                continue;
            }
            const forms = self.forms.items[peptide_run.forms_start..][0..peptide_run.forms_len];
            for (self.items.items[peptide_run.start..][0..peptide_run.len]) |item| {
                var held: u64 = 0;
                for (forms) |form| held += (form.mask >> @intCast(item.ends)) & 1;
                if (held == 0) continue;
                counts.occurrences += 1;
                counts.peptidoforms = std.math.add(u64, counts.peptidoforms, held) catch return error.CounterOverflow;
            }
        }
    }

    fn heldEverywhere(self: *const Iterator, peptide_run: *const Run) bool {
        for (self.forms.items[peptide_run.forms_start..][0..peptide_run.forms_len]) |form| {
            if (form.mask != peptide_run.ends_present) return false;
        }
        return true;
    }

    fn place(self: *Iterator, run_index: u32, position: *u32) void {
        const peptide_run = &self.runs.items[run_index];
        if (peptide_run.forms_len == 0) return;
        peptide_run.first = position.*;
        position.* += peptide_run.forms_len;
        self.emission.appendAssumeCapacity(run_index);
    }

    fn expand(self: *Iterator, run_index: u32, base: u64) !void {
        const space = self.space;
        const peptide_run = &self.runs.items[run_index];
        const residues = self.scratch.items[peptide_run.offset..][0..peptide_run.residues_len];
        if (!space.single_form and space.anywhere_only) counted: {
            if (self.mode != .entries) {
                if (self.letter_spread) |*known| if (try known.count(space.allocator, &self.placer, residues, base, space.entry_min, space.entry_max)) |found| {
                    if (!found.modifiable) break :counted;
                    return self.countRun(peptide_run, found.forms);
                };
            }
            try self.placer.selectPeptide(residues, false, false);
            if (self.placer.modifiable()) {
                if (self.mode != .entries) {
                    return self.countRun(peptide_run, try self.placer.countWithin(base, space.entry_min, space.entry_max));
                }
                const first = self.forms.items.len;
                peptide_run.forms_start = @intCast(first);
                var expansion = Expansion{ .iterator = self, .base = base, .min = space.entry_min, .max = space.entry_max, .mask = peptide_run.ends_present };
                try self.placer.forEach(&expansion);
                peptide_run.forms_len = @intCast(self.forms.items.len - first);
                peptide_run.wide = expansion.wide;
                return;
            }
        }
        if (space.single_form or space.anywhere_only) {
            if (base < space.entry_min or base > space.entry_max) return;
            peptide_run.single = true;
            peptide_run.forms_len = 1;
            return;
        }
        const first = self.forms.items.len;
        peptide_run.forms_start = @intCast(first);
        var expansion = Expansion{ .iterator = self, .base = base, .min = space.entry_min, .max = space.entry_max };
        for (0..4) |ends| {
            if ((peptide_run.ends_present >> @intCast(ends)) & 1 == 0) continue;
            try self.placer.selectPeptide(residues, ends & 1 != 0, ends & 2 != 0);
            expansion.mask = @as(u8, 1) << @intCast(ends);
            try self.placer.forEach(&expansion);
        }
        const forms = self.forms.items[first..];
        if (@popCount(peptide_run.ends_present) == 1 and self.placer.inCanonicalOrder()) {
            peptide_run.forms_len = @intCast(forms.len);
            return;
        }
        spill.introsort(Form, forms, FormOrder{});
        var kept: usize = 0;
        for (forms) |form| {
            if (kept > 0 and forms[kept - 1].key == form.key and mods.Placement.order(&forms[kept - 1].placement, &form.placement) == .eq) {
                forms[kept - 1].mask |= form.mask;
                continue;
            }
            forms[kept] = form;
            kept += 1;
        }
        self.forms.items.len = first + kept;
        peptide_run.forms_len = @intCast(kept);
    }

    fn countRun(self: *Iterator, peptide_run: *Run, forms: u64) error{GroupPastMemory}!void {
        self.counted += forms;
        if (self.counted > MAX_COUNTED_FORMS and self.crowded == null) return error.GroupPastMemory;
        peptide_run.forms_len = std.math.lossyCast(u32, forms);
    }

    inline fn formSlot(self: *Iterator) !*Form {
        if (self.forms.items.len == self.form_limit) try self.formsFull();
        if (self.forms.items.len == self.forms.capacity) try self.forms.ensureUnusedCapacity(self.space.allocator, 1);
        return self.forms.addOneAssumeCapacity();
    }

    noinline fn formsFull(self: *Iterator) !void {
        const crowded = if (self.crowded) |*crowded| crowded else return error.GroupPastMemory;
        const forms = &crowded.forms.?;
        if (!forms.spilled) {
            forms.spilled = true;
            forms.presorted = self.space.anywhere_only or (@popCount(self.runs.items[0].ends_present) == 1 and self.placer.inCanonicalOrder());
        }
        try forms.moveOut(self, self.forms.items);
        self.forms.items.len = 0;
    }

    fn heldForms(self: *const Iterator) usize {
        return @min(self.space.tuning.group_forms, @max(self.space.tuning.group_bytes / FORM_COST, 1));
    }

    noinline fn buildCrowded(self: *Iterator, index: usize) !void {
        const slice = self.space.slices.items[index];
        self.release();
        self.arena.clearAndFree(self.space.allocator);
        if (index >= self.pass_end) try self.distribute(index);
        try self.beginCrowded(slice.min);
        try self.sortCrowded(slice, index - self.spooled_from);
        try self.scanSorted(slice.spans);
        try self.finishCrowded();
    }

    noinline fn buildCrowdedGroup(self: *Iterator, start: usize, end: usize) !void {
        try self.beginCrowded(self.group_base);
        try self.scanItems(start, end);
        try self.finishCrowded();
    }

    fn beginCrowded(self: *Iterator, base: u64) !void {
        const space = self.space;
        self.group_id = self.next_id;
        self.pair_base = self.next_id;
        self.group_base = base;
        self.crowded = try CrowdedMass.init(space.allocator, space.scratch, space.tuning, self.mode);
    }

    fn finishCrowded(self: *Iterator) !void {
        const crowded = &self.crowded.?;
        if (crowded.emit) try self.nameCrowded();
        try self.expandCrowded();
        try self.pairCrowded();
        switch (self.mode) {
            .count => return self.endCrowded(),
            .peptides => return self.startCrowdedPeptides(),
            .entries => {},
        }
        try crowded.forms.?.startHandOut();
        try crowded.occurrences.finish();
        try crowded.decoy_runs.finish();
        try crowded.flags.finish();
        crowded.disk = .{ .spool = &crowded.occurrences, .buffer = crowded.buffer(3) };
        crowded.run_reader = try crowded.runs.reader(0, crowded.buffer(0));
        crowded.decoy_run_reader = try crowded.decoy_runs.reader(0, crowded.buffer(1));
        crowded.flag_reader = try crowded.flags.reader(0, crowded.buffer(2));
        if (crowded.decoy_firsts) |*firsts| crowded.first_reader = try firsts.reader();
    }

    fn sortCrowded(self: *Iterator, slice: Slice, region: usize) !void {
        const regions = &self.regions.?;
        const crowded = &self.crowded.?;
        const buffer = crowded.buffers;
        const len = regions.len(region);
        var read: u64 = 0;
        var held: usize = 0;
        while (read < len) {
            const take: usize = @intCast(@min(buffer.len - held, len - read));
            try regions.readPart(region, read, buffer[held..][0..take]);
            read += take;
            held += take;
            var at: usize = 0;
            while (held - at >= HEADER_BYTES) {
                const offset = at + HEADER_BYTES;
                const residues_len = headerLen(buffer, offset);
                if (held - offset < residues_len) break;
                if (headerMass(buffer, offset) != slice.min) return error.PlanMismatch;
                try sortSpan(&crowded.sorter, buffer, offset, residues_len);
                at = offset + residues_len;
            }
            std.mem.copyForwards(u8, buffer[0 .. held - at], buffer[at..held]);
            held -= at;
        }
        if (held != 0) return error.PlanMismatch;
    }

    fn scanSorted(self: *Iterator, spans: u64) !void {
        const crowded = &self.crowded.?;
        var sorted = try crowded.sorter.finish();
        defer sorted.deinit();
        var reader = try sorted.reader();
        defer reader.deinit();
        var scan = CrowdedScan{ .iterator = self, .names = crowded.newSorter() };
        defer scan.deinit();
        while (try reader.next()) |record| {
            const key = record.key;
            const len = (key.len - 10) / 2;
            try scan.add(key[0], key[2 + len ..][0..len], .{
                .record = std.mem.readInt(u32, key[2 * len + 2 ..][0..4], .big),
                .start = std.mem.readInt(u32, key[2 * len + 6 ..][0..4], .big),
                .len = @intCast(len),
                .ends = record.value[0] & 3,
                .role = @enumFromInt(record.value[0] >> 2),
                .missed = record.value[1],
            });
        }
        try scan.finish(spans);
    }

    fn scanItems(self: *Iterator, start: usize, end: usize) !void {
        const space = self.space;
        const arena = self.arena.items;
        var scan = CrowdedScan{ .iterator = self, .names = self.crowded.?.newSorter() };
        defer scan.deinit();
        for (self.items.items[start..end]) |*item| {
            var occurrence = DiskOccurrence{ .record = undefined, .start = undefined, .len = item.len, .ends = item.ends, .role = undefined, .missed = item.missed };
            if (space.layout == .arena) {
                occurrence.record = headerRecord(arena, item.offset);
                occurrence.start = headerStart(arena, item.offset);
                occurrence.role = if (self.mode == .entries) self.holders.items[headerName(arena, item.offset)].role else headerRole(arena, item.offset);
                try scan.add(@intFromEnum(item.side()), arena[item.offset..][0..item.len], occurrence);
            } else {
                const index = space.recordAt(item.offset);
                const stored = space.records.items[index];
                occurrence.record = @intCast(index);
                occurrence.start = item.offset - stored.offset;
                occurrence.role = stored.role;
                try scan.add(@intFromEnum(item.side()), space.residues.items[item.offset..][0..item.len], occurrence);
            }
        }
        try scan.finish(end - start);
    }

    fn nameCrowded(self: *Iterator) !void {
        const space = self.space;
        const crowded = &self.crowded.?;
        var by_record = crowded.names.?;
        crowded.names = null;
        defer by_record.deinit();
        var reader = try by_record.reader();
        defer reader.deinit();
        var identifiers: ?spill.SpoolReader = if (space.layout == .arena) try space.identifiers.?.reader(0, self.read_buffer) else null;
        defer if (identifiers) |*spooled| spooled.deinit();
        var by_run = crowded.newSorter();
        defer by_run.deinit();
        var next_record: usize = 0;
        var named: ?u32 = null;
        var found: std.ArrayList(u8) = .empty;
        defer found.deinit(space.allocator);
        while (try reader.next()) |record| {
            const index = std.mem.readInt(u32, record.key[0..4], .big);
            if (named != index) {
                found.clearRetainingCapacity();
                if (identifiers) |*spooled| {
                    const stored = try skipTo(spooled, &next_record, index);
                    try found.appendSlice(space.allocator, stored.value[0..7]);
                    try found.appendSlice(space.allocator, stored.key);
                } else {
                    const stored = space.storedRecord(index);
                    try found.appendSlice(space.allocator, &identifierValue(stored));
                    try found.appendSlice(space.allocator, stored.identifier);
                }
                named = index;
            }
            try by_run.add(&.{record.key[4..13]}, &.{found.items});
        }
        crowded.names = try by_run.finish();
    }

    fn expandCrowded(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const crowded = &self.crowded.?;
        try crowded.scanned.finish();
        var scanned = try crowded.scanned.reader(0, crowded.buffer(0));
        defer scanned.deinit();
        var names: ?spill.Reader = if (crowded.names) |*sorted| try sorted.reader() else null;
        defer if (names) |*reader| reader.deinit();
        crowded.forms = try CrowdedForms.init(allocator, space.scratch, space.tuning, crowded.emit);
        const generate = space.decoy_method != .none;
        var decoys = crowded.newSorter();
        defer decoys.deinit();
        var decoy_key: std.ArrayList(u8) = .empty;
        defer decoy_key.deinit(allocator);
        var held = CrowdedHolders{ .iterator = self };
        defer held.deinit();
        var position: u64 = 0;
        var run_index: u64 = 0;
        while (try scanned.next()) |stored| : (run_index += 1) {
            const record = CrowdedRecord.parse(stored.value);
            var peptide_run = record.run;
            const with_decoy = generate and peptide_run.side == @intFromEnum(fasta.Side.target);
            const found_forms = try self.expandCrowdedRun(&record, with_decoy);
            if (found_forms.count > 0) try held.add(&record);
            peptide_run.forms = found_forms.count;
            peptide_run.first = position;
            peptide_run.decoy_offset = found_forms.decoy_offset;
            position += found_forms.count;
            if (peptide_run.side == @intFromEnum(fasta.Side.target)) self.built.targets += found_forms.count else self.built.decoys += found_forms.count;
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
            try CrowdedRecord.write(allocator, &crowded.record, peptide_run, record.residues, &.{}, &.{}, crowded.spreads.items);
            _ = try crowded.runs.add(&.{}, &.{crowded.record.items});
            if (!with_decoy or found_forms.count == 0) continue;
            const decoy_forms = crowded.forms.?.decoy_forms.items;
            if (decoy_forms.len > 0) try CrowdedRecord.write(allocator, &crowded.record, peptide_run, record.residues, decoy_forms, &.{}, crowded.spreads.items);
            try decoy_key.resize(allocator, 2 * record.residues.len + 1);
            const raw = decoy_key.items[record.residues.len + 1 ..];
            decoy.peptideDecoy(raw, record.residues, space.kept);
            for (raw, decoy_key.items[0..record.residues.len]) |letter, *out| out.* = fasta.foldLetter(letter);
            decoy_key.items[record.residues.len] = 0;
            try decoys.add(&.{decoy_key.items}, &.{crowded.record.items});
        }
        held.end();
        crowded.item_forms = position;
        if (generate) crowded.decoy_order = try decoys.finish();
    }

    fn expandCrowdedRun(self: *Iterator, record: *const CrowdedRecord, with_decoy: bool) !RunForms {
        const allocator = self.space.allocator;
        const base = self.group_base;
        const held = &self.crowded.?.forms.?;
        self.runs.clearRetainingCapacity();
        self.scratch.clearRetainingCapacity();
        self.forms.clearRetainingCapacity();
        try self.scratch.appendSlice(allocator, record.residues);
        try self.runs.append(allocator, .{
            .side = @enumFromInt(record.run.side),
            .start = 0,
            .len = 0,
            .offset = 0,
            .residues_len = record.run.residues_len,
            .prefix = prefixOf(record.residues),
            .ends_present = record.run.ends_present,
        });
        held.begin(with_decoy);
        self.form_limit = self.heldForms();
        self.counted = 0;
        try self.expand(0, base);
        const peptide_run = &self.runs.items[0];
        if (!held.emit and (self.space.single_form or self.space.anywhere_only)) {
            held.found.count = if (self.counted > 0) self.counted else peptide_run.forms_len;
            held.found.by_ends = @splat(held.found.count);
        } else {
            if (peptide_run.single) {
                peptide_run.single = false;
                try self.forms.append(allocator, .{ .placement = .{}, .key = 0, .mass = base, .mask = peptide_run.ends_present });
            }
            if (held.spilled) {
                try held.moveOut(self, self.forms.items);
                try held.finishRun(self);
            } else {
                for (self.forms.items) |form| try held.keep(self, form);
                if (held.with_decoy and self.forms.items.len > 0) try self.keepDecoys();
            }
        }
        const found = held.found;
        const counts = &self.built;
        for (record.run.by_ends, found.by_ends) |occurrences, forms| {
            if (forms == 0) continue;
            counts.occurrences += occurrences;
            const peptidoforms = std.math.mul(u64, occurrences, forms) catch return error.CounterOverflow;
            counts.peptidoforms = std.math.add(u64, counts.peptidoforms, peptidoforms) catch return error.CounterOverflow;
        }
        return found;
    }

    fn keepDecoys(self: *Iterator) !void {
        const held = &self.crowded.?.forms.?;
        const targets = self.forms.items.len;
        var source = self.runs.items[0];
        source.forms_start = 0;
        source.forms_len = @intCast(targets);
        try self.mirrorForms(source, 0, 0);
        const sorted_along = targets <= DECOY_FORMS_ALONG;
        for (self.forms.items[targets..]) |decoy_form| {
            var bytes: [9 + FORM_BYTES]u8 = undefined;
            std.mem.writeInt(u64, bytes[1..9], decoy_form.pair, .little);
            const len = 8 + formBytes(bytes[9..], &decoy_form.placement, decoy_form.mass, decoy_form.mask).len;
            bytes[0] = @intCast(len);
            if (sorted_along) try held.decoy_forms.appendSlice(self.space.allocator, bytes[0 .. 1 + len]) else _ = try held.decoys.add(&.{}, &.{bytes[1..][0..len]});
        }
        for (self.forms.items[0..targets]) |target| {
            var rank: [8]u8 = undefined;
            std.mem.writeInt(u64, &rank, target.pair, .little);
            _ = try held.ranks.add(&.{}, &.{&rank});
        }
    }

    fn pairCrowded(self: *Iterator) !void {
        const space = self.space;
        const allocator = space.allocator;
        const crowded = &self.crowded.?;
        try crowded.runs.finish();
        const generate = space.decoy_method != .none;
        var targets = try crowded.runs.reader(0, crowded.buffer(0));
        defer targets.deinit();
        var by_decoy = crowded.decoy_order;
        crowded.decoy_order = null;
        defer if (by_decoy) |*sorted| sorted.deinit();
        var sorted_reader: ?spill.Reader = if (by_decoy) |*sorted| try sorted.reader() else null;
        defer if (sorted_reader) |*reader| reader.deinit();
        var inputs_reader: ?spill.SpoolReader = if (generate) null else try crowded.runs.reader(0, crowded.buffer(1));
        defer if (inputs_reader) |*reader| reader.deinit();
        var firsts = crowded.newSorter();
        defer firsts.deinit();
        var by_target = crowded.newSorter();
        defer by_target.deinit();
        var known = CrowdedTargets{ .reader = &targets, .exact = space.policy == .exact };
        var decoy_residues: std.ArrayList(u8) = .empty;
        defer decoy_residues.deinit(allocator);
        var position = crowded.item_forms;
        while (true) {
            const bytes = if (sorted_reader) |*reader| ((try reader.next()) orelse break).value else blk: {
                const stored = (try inputs_reader.?.next()) orelse break;
                break :blk stored.value;
            };
            const record = CrowdedRecord.parse(bytes);
            var peptide_run = record.run;
            if (!generate and peptide_run.side == @intFromEnum(fasta.Side.target)) continue;
            const residues = if (generate) blk: {
                try decoy_residues.resize(allocator, record.residues.len);
                decoy.peptideDecoy(decoy_residues.items, record.residues, space.kept);
                break :blk decoy_residues.items;
            } else record.residues;
            const collision = peptide_run.forms > 0 and try known.hold(residues);
            if (collision) self.built.collisions += peptide_run.forms;
            if (!generate) {
                if (crowded.emit or crowded.peptide_mode) _ = try crowded.flags.add(&.{}, &.{&.{@intFromBool(collision)}});
                continue;
            }
            self.built.decoys += peptide_run.forms;
            if (crowded.peptide_mode) {
                var key: [8]u8 = undefined;
                std.mem.writeInt(u64, &key, peptide_run.first, .big);
                try by_target.add(&.{&key}, &.{&.{@intFromBool(collision)}});
            }
            if (crowded.emit) {
                peptide_run.target_first = peptide_run.first;
                peptide_run.first = position;
                peptide_run.side = @intFromEnum(fasta.Side.decoy);
                peptide_run.collision = @intFromBool(collision);
                try CrowdedRecord.write(allocator, &crowded.record, peptide_run, residues, record.decoy_forms, &.{}, record.spreads);
                _ = try crowded.decoy_runs.add(&.{}, &.{crowded.record.items});
                var key: [8]u8 = undefined;
                std.mem.writeInt(u64, &key, peptide_run.target_first, .big);
                var value: [8]u8 = undefined;
                std.mem.writeInt(u64, &value, position, .little);
                try firsts.add(&.{&key}, &.{&value});
            }
            position += peptide_run.forms;
        }
        self.next_id += position;
        if (generate and crowded.emit) crowded.decoy_firsts = try firsts.finish();
        if (generate and crowded.peptide_mode) crowded.collisions = try by_target.finish();
    }

    noinline fn nextCrowdedBatch(self: *Iterator) !void {
        const allocator = self.space.allocator;
        const crowded = &self.crowded.?;
        const limit = self.heldForms();
        self.runs.clearRetainingCapacity();
        self.forms.clearRetainingCapacity();
        self.emission.clearRetainingCapacity();
        self.scratch.clearRetainingCapacity();
        self.disk_runs.clearRetainingCapacity();
        crowded.identifiers.clearRetainingCapacity();
        crowded.names_at.clearRetainingCapacity();
        self.emit_at = 0;
        self.emit_form = 0;
        self.group_id = self.pair_base + crowded.position;
        while (self.forms.items.len < limit and self.runs.items.len < BATCH_RUNS) {
            if (crowded.left == 0 and !try self.nextCrowdedRun()) break;
            const record = CrowdedRecord.parse(crowded.current.items);
            const peptide_run = record.run;
            const take: u32 = @intCast(@min(crowded.left, limit - self.forms.items.len));
            const disk_index: u32 = @intCast(self.disk_runs.items.len);
            var disk = DiskRun{ .offset = peptide_run.occurrence_offset, .count = peptide_run.occurrences, .by_ends = peptide_run.by_ends, .spreads = undefined, .reader = &crowded.disk };
            var walk = SpreadWalk{ .bytes = record.spreads };
            while (walk.next()) |found| {
                const spread = found.spread;
                disk.spreads[spread.mask] = .{
                    .records = spread.records,
                    .sources = sourcesFrom(spread.sources),
                    .first = .{ .record = spread.first_record, .start = spread.first_start, .end = spread.first_start + spread.first_len },
                    .holder = .{ .input = spread.input, .ordinal = spread.ordinal, .identifier = &.{}, .role = @enumFromInt(spread.role) },
                };
                try crowded.names_at.append(allocator, .{ .run = disk_index, .mask = spread.mask, .start = @intCast(crowded.identifiers.items.len), .len = @intCast(found.identifier.len) });
                try crowded.identifiers.appendSlice(allocator, found.identifier);
            }
            try self.disk_runs.append(allocator, disk);
            const offset = self.scratch.items.len;
            try self.scratch.appendSlice(allocator, record.residues);
            try self.forms.ensureUnusedCapacity(allocator, take);
            const forms_start = self.forms.items.len;
            for (0..take) |_| self.forms.appendAssumeCapacity(try self.readCrowdedForm(peptide_run));
            try self.emission.append(allocator, @intCast(self.runs.items.len));
            try self.runs.append(allocator, .{
                .side = @enumFromInt(peptide_run.side),
                .start = disk_index,
                .len = 0,
                .offset = @intCast(offset),
                .residues_len = peptide_run.residues_len,
                .prefix = prefixOf(record.residues),
                .ends_present = peptide_run.ends_present,
                .collision = peptide_run.collision != 0,
                .forms_start = @intCast(forms_start),
                .forms_len = take,
                .first = @intCast(forms_start),
            });
            crowded.left -= take;
            crowded.position += take;
        }
        for (crowded.names_at.items) |name| self.disk_runs.items[name.run].spreads[name.mask].holder.identifier = crowded.identifiers.items[name.start..][0..name.len];
        if (self.forms.items.len == 0) self.endCrowded();
    }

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
            var record = CrowdedRecord.parse(found.value);
            if (!crowded.decoy_stage and record.run.side == @intFromEnum(fasta.Side.decoy) and self.space.decoy_method == .none) {
                const flag = (try crowded.flag_reader.?.next()) orelse return error.PlanMismatch;
                record.run.collision = flag.value[0];
            }
            if (record.run.forms == 0) continue;
            try CrowdedRecord.write(allocator, &crowded.current, record.run, record.residues, record.decoy_forms, &.{}, record.spreads);
            crowded.decoy_forms_at = 0;
            crowded.left = record.run.forms;
            crowded.current_pair = NO_PAIR;
            if (crowded.decoy_stage) {
                crowded.current_pair = record.run.target_first;
                if (record.decoy_forms.len == 0) try crowded.forms.?.seekDecoys(record.run.decoy_offset);
            } else if (crowded.first_reader) |*reader| {
                if (record.run.side == @intFromEnum(fasta.Side.target)) {
                    const first = (try reader.next()) orelse return error.PlanMismatch;
                    if (std.mem.readInt(u64, first.key[0..8], .big) != record.run.first) return error.PlanMismatch;
                    crowded.current_pair = std.mem.readInt(u64, first.value[0..8], .little);
                }
            }
            return true;
        }
    }

    fn readCrowdedForm(self: *Iterator, peptide_run: CrowdedRun) !Form {
        const crowded = &self.crowded.?;
        const forms = &crowded.forms.?;
        if (crowded.decoy_stage) {
            const held = CrowdedRecord.parse(crowded.current.items).decoy_forms;
            const stored = if (held.len == 0) ((try forms.decoy_reader.?.next()) orelse return error.PlanMismatch).value else blk: {
                const start = crowded.decoy_forms_at + 1;
                crowded.decoy_forms_at = start + held[start - 1];
                break :blk held[start..crowded.decoy_forms_at];
            };
            var form = formFrom(stored[8..]);
            form.pair = peptide_run.target_first + std.mem.readInt(u64, stored[0..8], .little);
            return form;
        }
        var form = formFrom(((try forms.form_reader.?.next()) orelse return error.PlanMismatch).value);
        if (crowded.current_pair != NO_PAIR) {
            const rank = (try forms.rank_reader.?.next()) orelse return error.PlanMismatch;
            form.pair = crowded.current_pair + std.mem.readInt(u64, rank.value[0..8], .little);
        }
        return form;
    }

    noinline fn endCrowded(self: *Iterator) void {
        const crowded = &self.crowded.?;
        self.built.scratch_bytes += crowded.scratch.written - crowded.written_before;
        crowded.deinit();
        self.crowded = null;
        self.runs.clearRetainingCapacity();
        self.order.clearRetainingCapacity();
        self.forms.clearRetainingCapacity();
        self.emission.clearRetainingCapacity();
        self.disk_runs.clearRetainingCapacity();
    }

    fn diskEntry(self: *const Iterator, peptide_run: *const Run, index: u32) Entry {
        const form = &self.forms.items[peptide_run.forms_start + index];
        const disk = &self.disk_runs.items[peptide_run.start];
        var count: u64 = 0;
        for (disk.by_ends, 0..) |held, ends| count += if ((form.mask >> @intCast(ends)) & 1 != 0) held else 0;
        return .{
            .id = self.group_id + peptide_run.first + index,
            .side = peptide_run.side,
            .residues = self.residuesOf(peptide_run),
            .placement = form.placement,
            .mass = form.mass,
            .pair = if (form.pair == NO_PAIR) null else self.pair_base + form.pair,
            .collision = peptide_run.collision,
            .occurrences = .{ .items = &.{}, .mask = form.mask, .count = @intCast(count), .owner = self, .generation = self.generation, .disk = disk },
        };
    }

    fn flagCollisions(self: *Iterator, target_runs: usize) void {
        if (self.order.items.len > 0) {
            for (self.order.items) |peptide_run| self.flagCollision(peptide_run, target_runs);
        } else {
            for (target_runs..self.runs.items.len) |peptide_run| self.flagCollision(@intCast(peptide_run), target_runs);
        }
    }

    fn foldedOrder(self: *const Iterator, a: *const Run, b: *const Run) std.math.Order {
        if (a.prefix != b.prefix) return std.math.order(a.prefix, b.prefix);
        return overlap.orderFolded(self.residuesOf(a), self.residuesOf(b));
    }

    fn flagCollision(self: *Iterator, peptide_run: u32, target_runs: usize) void {
        const candidate = &self.runs.items[peptide_run];
        if (candidate.forms_len == 0) return;
        const exact = self.space.policy == .exact;
        while (self.collision_target < target_runs) : (self.collision_target += 1) {
            const target = &self.runs.items[self.collision_target];
            if (target.forms_len == 0) continue;
            var order = self.foldedOrder(target, candidate);
            if (order == .eq and exact) order = std.mem.order(u8, self.residuesOf(target), self.residuesOf(candidate));
            if (order == .lt) continue;
            if (order == .gt) return;
            candidate.collision = true;
            self.built.collisions += candidate.forms_len;
            return;
        }
    }
};

const Stored = struct {
    index: usize,
    residues: []const u8,
    role: fasta.Role,
};

const PROTEIN_VALUE = 9;

fn proteinSum(residues: []const u8, role: u8) u64 {
    return std.hash.XxHash3.hash(role, residues);
}

const ProteinReader = struct {
    space: *const Space,
    index: usize = 0,
    spooled: ?spill.SpoolReader = null,
    buffer: []u8 = &.{},

    fn init(space: *const Space) !ProteinReader {
        var reader = ProteinReader{ .space = space };
        if (space.layout == .arena) {
            reader.buffer = try space.allocator.alloc(u8, SPOOL_BUFFER_BYTES);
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
            if (found.value.len != PROTEIN_VALUE or std.mem.readInt(u64, found.value[1..9], .little) != proteinSum(found.key, found.value[0])) return self.space.scratch.damaged();
            return .{ .index = index, .residues = found.key, .role = @enumFromInt(found.value[0]) };
        }
        return .{ .index = index, .residues = self.space.sequence(index), .role = self.space.records.items[index].role };
    }
};

const PlanCounter = struct {
    space: *Space,
    spans: *const digest.Spans,
    placer: *mods.Placer,
    form_counter: ?*mods.Counter,
    protein_len: usize,
    histogram: ?[]u64,
    residue_histogram: ?[]u64,
    count_forms: bool,

    pub fn span(self: *PlanCounter, start: usize, end: usize, base: u64) !void {
        const space = self.space;
        if (end - start > MAX_PEPTIDE_LEN) return error.PeptideTooLong;
        if (self.histogram) |histogram| histogram[binOf(base)] += 1;
        if (self.residue_histogram) |residues| residues[binOf(base)] += end - start;
        if (!self.count_forms) return;
        const occurrence = digest.Span{ .start = start, .end = end, .missed = 0 };
        const forms: u64 = if (space.single_form) 1 else if (self.form_counter) |prefix_sums| (try prefix_sums.countSpan(spanContext(self.spans, occurrence, self.protein_len))).peptidoforms else blk: {
            try self.placer.select(spanContext(self.spans, occurrence, self.protein_len));
            break :blk try self.placer.countWithin(base, space.entry_min, space.entry_max);
        };
        if (forms == 0) return;
        space.plan_counts.occurrences += 1;
        space.plan_counts.peptidoforms = std.math.add(u64, space.plan_counts.peptidoforms, forms) catch return error.CounterOverflow;
    }
};

fn partShift(low: u64, high: u64) u6 {
    const most: u7 = if (high - low >= 1 << BIN_SHIFT) WIDE_PART_BITS else PART_BITS;
    const bits: u7 = 64 - @as(u7, @clz(high - low));
    return if (bits > most) @intCast(bits - most) else 0;
}

const Division = struct {
    slots: []u16,
    ranges: std.ArrayList(Range) = .empty,
    counts: []u64 = &.{},
    residues: []u64 = &.{},

    const NO_SLOT = std.math.maxInt(u16);

    const Range = struct {
        low: u64,
        high: u64,
        shift: u6,
        start: usize,

        fn parts(self: Range) usize {
            return @intCast(((self.high - self.low) >> self.shift) + 1);
        }
    };

    fn deinit(self: *Division, allocator: std.mem.Allocator) void {
        allocator.free(self.slots);
        self.ranges.deinit(allocator);
        allocator.free(self.counts);
        allocator.free(self.residues);
    }
};

const PartCounter = struct {
    division: *const Division,

    pub inline fn span(self: *PartCounter, start: usize, end: usize, base: u64) !void {
        const division = self.division;
        const ranges = division.ranges.items;
        var at: usize = division.slots[binOf(base)];
        if (at == Division.NO_SLOT) return;
        while (base > ranges[at].high) {
            at += 1;
            if (at == ranges.len) return;
        }
        const range = &ranges[at];
        if (base < range.low) return;
        const part = range.start + @as(usize, @intCast((base - range.low) >> range.shift));
        division.counts[part] += 1;
        if (division.residues.len != 0) division.residues[part] += end - start;
    }
};

const Collector = struct {
    iterator: *Iterator,
    slice: Slice,
    buckets: usize,
    offset: u32,
    protein: []const u8,
    side: fasta.Side,
    initiator: bool,
    sites_before: []const u32,

    pub inline fn span(self: *Collector, start: usize, end: usize, base: u64) !void {
        const iterator = self.iterator;
        const slice = self.slice;
        const bucket = bucketOf(slice, base);
        if (bucket >= self.buckets or iterator.cursors[bucket] == iterator.starts[bucket + 1]) return error.PlanMismatch;
        const protein_n = digest.startsProtein(start, self.initiator);
        const protein_c = end == self.protein.len;
        iterator.items.items[iterator.cursors[bucket]] = .{
            .key = itemKey(@intCast(base - bucketLow(slice, bucket)), self.side, self.protein[start..end]),
            .offset = self.offset + @as(u32, @intCast(start)),
            .len = @intCast(end - start),
            .ends = endsOf(protein_n, protein_c) & iterator.space.ends_used,
            .missed = missedIn(self.sites_before, start, end),
        };
        iterator.cursors[bucket] += 1;
    }
};

const Distributor = struct {
    iterator: *Iterator,
    slices: []const Slice,
    record: u32,
    protein: []const u8,
    role: fasta.Role,
    initiator: bool,
    sites_before: []const u32,

    pub inline fn span(self: *Distributor, start: usize, end: usize, base: u64) !void {
        const iterator = self.iterator;
        var at: usize = iterator.slice_of[binOf(base)];
        if (at & DIVIDED != 0) {
            at &= ~@as(usize, DIVIDED);
            while (at < iterator.pass_end and self.slices[at].max < base) at += 1;
        }
        if (at < iterator.pass_first or at >= iterator.pass_end or base < self.slices[at].min or base > self.slices[at].max) return error.PlanMismatch;
        const protein_n = digest.startsProtein(start, self.initiator);
        const protein_c = end == self.protein.len;
        const ends = endsOf(protein_n, protein_c) & iterator.space.ends_used;
        const missed = missedIn(self.sites_before, start, end);
        const residues = self.protein[start..end];
        const len = HEADER_BYTES + residues.len;
        const out = if (at < iterator.spooled_from) blk: {
            const arena = &iterator.arena;
            if (arena.unusedCapacitySlice().len < len) return error.PlanMismatch;
            arena.items.len += len;
            break :blk arena.items[arena.items.len - len ..];
        } else blk: {
            const regions = &iterator.regions.?;
            const region = at - iterator.spooled_from;
            if (len > regions.buffer_bytes) {
                var header: [HEADER_BYTES]u8 = undefined;
                writeHeader(&header, base, self.record, @intCast(start), @intCast(residues.len), ends, self.role, missed);
                try regions.append(region, &header);
                return regions.append(region, residues);
            }
            break :blk try regions.writable(region, len);
        };
        writeHeader(out[0..HEADER_BYTES], base, self.record, @intCast(start), @intCast(residues.len), ends, self.role, missed);
        @memcpy(out[HEADER_BYTES..], residues);
    }
};

const Mode = enum { entries, count, peptides };

const Run = struct {
    side: fasta.Side,
    start: u32,
    len: u32,
    offset: u32,
    residues_len: u16,
    prefix: u32,
    single: bool = false,
    ends_present: u8,
    collision: bool = false,
    forms_start: u32 = 0,
    forms_len: u32 = 0,
    partner: u32 = NO_PARTNER,
    first: u32 = 0,
    wide: bool = false,
};

const Form = struct {
    placement: mods.Placement,
    key: u64,
    mass: u64,
    mask: u8,
    pair: u64 = NO_PAIR,
};

const NO_PARTNER = std.math.maxInt(u32);
const NO_PAIR = std.math.maxInt(u64);

const RunForms = struct {
    count: u64 = 0,
    decoy_offset: u64 = 0,
    by_ends: [4]u64 = @splat(0),
};

const CrowdedForms = struct {
    allocator: std.mem.Allocator,
    scratch: *spill.Scratch,
    tuning: Tuning,
    emit: bool,
    forms: spill.Spool,
    decoys: spill.Spool,
    ranks: spill.Spool,
    ordering: ?spill.Sorter = null,
    mirrored: ?spill.Sorter = null,
    ranking: ?spill.Sorter = null,
    ordering_used: bool = false,
    mirrored_used: bool = false,
    found: RunForms = .{},
    spilled: bool = false,
    presorted: bool = true,
    with_decoy: bool = false,
    decoy_forms: std.ArrayList(u8) = .empty,
    buffers: []u8 = &.{},
    form_reader: ?spill.SpoolReader = null,
    rank_reader: ?spill.SpoolReader = null,
    decoy_reader: ?spill.SpoolReader = null,

    fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch, tuning: Tuning, emit: bool) !CrowdedForms {
        var forms = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer forms.deinit();
        var decoys = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        errdefer decoys.deinit();
        const ranks = try spill.Spool.init(allocator, scratch, tuning.spool_buffer);
        return .{ .allocator = allocator, .scratch = scratch, .tuning = tuning, .emit = emit, .forms = forms, .decoys = decoys, .ranks = ranks };
    }

    fn deinit(self: *CrowdedForms) void {
        if (self.form_reader) |*reader| reader.deinit();
        if (self.rank_reader) |*reader| reader.deinit();
        if (self.decoy_reader) |*reader| reader.deinit();
        if (self.ordering) |*ordering| ordering.deinit();
        if (self.mirrored) |*mirrored| mirrored.deinit();
        if (self.ranking) |*ranking| ranking.deinit();
        self.forms.deinit();
        self.decoys.deinit();
        self.ranks.deinit();
        self.decoy_forms.deinit(self.allocator);
        self.allocator.free(self.buffers);
    }

    fn begin(self: *CrowdedForms, with_decoy: bool) void {
        self.found = .{ .decoy_offset = self.decoys.len };
        self.spilled = false;
        self.ordering_used = false;
        self.mirrored_used = false;
        self.with_decoy = with_decoy and self.emit;
        self.decoy_forms.clearRetainingCapacity();
    }

    fn sorter(self: *CrowdedForms, slot: *?spill.Sorter) *spill.Sorter {
        if (slot.* == null) slot.* = .within(self.allocator, self.scratch, self.tuning.sort_bytes);
        return &slot.*.?;
    }

    fn moveOut(self: *CrowdedForms, iterator: *Iterator, forms: []const Form) !void {
        if (self.presorted) {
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

    fn keep(self: *CrowdedForms, iterator: *Iterator, form: Form) !void {
        const index = self.found.count;
        self.found.count += 1;
        for (&self.found.by_ends, 0..) |*held, ends| held.* += (form.mask >> @intCast(ends)) & 1;
        if (!self.emit) return;
        var bytes: [FORM_BYTES]u8 = undefined;
        _ = try self.forms.add(&.{}, &.{formBytes(&bytes, &form.placement, form.mass, form.mask)});
        if (!(self.spilled and self.with_decoy)) return;
        const peptide_run = iterator.runs.items[0];
        const decoy_placement = mirror(&form.placement, peptide_run.residues_len, iterator.space.kept);
        var key: [PLACEMENT_BYTES]u8 = undefined;
        var value: [17]u8 = undefined;
        std.mem.writeInt(u64, value[0..8], index, .little);
        std.mem.writeInt(u64, value[8..16], form.mass, .little);
        value[16] = form.mask;
        self.mirrored_used = true;
        try self.sorter(&self.mirrored).add(&.{placementBytes(&key, &decoy_placement)}, &.{&value});
    }

    fn finishRun(self: *CrowdedForms, iterator: *Iterator) !void {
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
                    if (mods.Placement.order(&kept.placement, &form.placement) == .eq) {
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

    fn startHandOut(self: *CrowdedForms) !void {
        try self.forms.finish();
        try self.decoys.finish();
        try self.ranks.finish();
        self.buffers = try self.allocator.alloc(u8, 3 * self.tuning.spool_buffer);
        const size = self.tuning.spool_buffer;
        self.form_reader = try self.forms.reader(0, self.buffers[0..size]);
        self.rank_reader = try self.ranks.reader(0, self.buffers[size..][0..size]);
    }

    fn seekDecoys(self: *CrowdedForms, offset: u64) !void {
        if (self.decoy_reader) |*reader| reader.deinit();
        self.decoy_reader = null;
        const size = self.tuning.spool_buffer;
        self.decoy_reader = try self.decoys.reader(offset, self.buffers[2 * size ..][0..size]);
    }
};

const PLACEMENT_BYTES = 3 * mods.Placement.CAPACITY;
const FORM_BYTES = 9 + PLACEMENT_BYTES;
const DECOY_FORMS_ALONG = 32;

fn placementBytes(out: *[PLACEMENT_BYTES]u8, placement_value: *const mods.Placement) []const u8 {
    for (placement_value.slots[0..placement_value.len], placement_value.ids[0..placement_value.len], 0..) |slot, id, at| {
        std.mem.writeInt(u16, out[3 * at ..][0..2], slot, .big);
        out[3 * at + 2] = @intFromEnum(id);
    }
    return out[0 .. 3 * placement_value.len];
}

fn placementFrom(bytes: []const u8) mods.Placement {
    var result: mods.Placement = .{};
    var at: usize = 0;
    while (at < bytes.len) : (at += 3) result.push(std.mem.readInt(u16, bytes[at..][0..2], .big), @enumFromInt(bytes[at + 2]));
    return result;
}

fn formBytes(out: []u8, placement_value: *const mods.Placement, form_mass: u64, mask: u8) []const u8 {
    std.mem.writeInt(u64, out[0..8], form_mass, .little);
    out[8] = mask;
    const marks = placementBytes(out[9..][0..PLACEMENT_BYTES], placement_value);
    return out[0 .. 9 + marks.len];
}

fn formFrom(bytes: []const u8) Form {
    const placement_value = placementFrom(bytes[9..]);
    return .{ .placement = placement_value, .key = placementKey(&placement_value), .mass = std.mem.readInt(u64, bytes[0..8], .little), .mask = bytes[8] };
}

const OCCURRENCE_RECORD = 14;

const BATCH_RUNS = 1024;

const DiskOccurrence = struct {
    record: u32,
    start: u32,
    len: u16,
    ends: u8,
    role: fasta.Role,
    missed: u8 = 0,

    fn bytes(self: DiskOccurrence, out: *[12]u8) []const u8 {
        std.mem.writeInt(u32, out[0..4], self.record, .little);
        std.mem.writeInt(u32, out[4..8], self.start, .little);
        std.mem.writeInt(u16, out[8..10], self.len, .little);
        out[10] = self.ends | @as(u8, @intFromEnum(self.role)) << 2;
        out[11] = self.missed;
        return out;
    }

    fn from(value: []const u8) DiskOccurrence {
        return .{
            .record = std.mem.readInt(u32, value[0..4], .little),
            .start = std.mem.readInt(u32, value[4..8], .little),
            .len = std.mem.readInt(u16, value[8..10], .little),
            .ends = value[10] & 3,
            .role = @enumFromInt(value[10] >> 2),
            .missed = value[11],
        };
    }
};

const DiskReader = struct {
    spool: *const spill.Spool,
    buffer: []u8,
    reader: ?spill.SpoolReader = null,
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

const DiskRun = struct {
    offset: u64,
    count: u64,
    by_ends: [4]u64,
    spreads: [16]Spread,
    reader: *DiskReader,
};

const CrowdedRun = extern struct {
    occurrence_offset: u64,
    occurrences: u64,
    by_ends: [4]u64,
    forms: u64 = 0,
    first: u64 = 0,
    decoy_offset: u64 = 0,
    target_first: u64 = 0,
    holders: u64,
    inputs: u32 = 0,
    residues_len: u16,
    decoy_forms_len: u16 = 0,
    side: u8,
    ends_present: u8,
    collision: u8 = 0,
};

const CrowdedHolders = struct {
    iterator: *Iterator,
    residues: std.ArrayList(u8) = .empty,
    side: u8 = 0,
    holders: u64 = 0,

    fn deinit(self: *CrowdedHolders) void {
        self.residues.deinit(self.iterator.space.allocator);
    }

    fn add(self: *CrowdedHolders, record: *const CrowdedRecord) !void {
        const tally = if (self.iterator.tally) |*tally| tally else return;
        const same = self.side == record.run.side and self.iterator.space.policy == .il and overlap.orderFolded(self.residues.items, record.residues) == .eq;
        if (!same) {
            self.end();
            self.side = record.run.side;
            self.residues.clearRetainingCapacity();
            try self.residues.appendSlice(self.iterator.space.allocator, record.residues);
        }
        self.holders |= record.run.holders;
        var inputs = std.mem.window(u8, record.inputs, 2, 2);
        if (record.inputs.len > 0) while (inputs.next()) |input| tally.hold(&self.iterator.space.parts, std.mem.readInt(u16, input[0..2], .little));
    }

    fn end(self: *CrowdedHolders) void {
        const tally = if (self.iterator.tally) |*tally| tally else return;
        if (self.holders != 0) tally.add(&self.iterator.space.parts, self.holders, 1);
        self.holders = 0;
        tally.endPeptide();
    }
};

const CrowdedSpread = extern struct {
    records: u64,
    first_record: u32,
    first_start: u32,
    ordinal: u32 = 0,
    input: u16 = 0,
    identifier_len: u32 = 0,
    first_len: u16,
    mask: u8,
    sources: u8,
    role: u8 = 0,
};

const CrowdedRecord = struct {
    run: CrowdedRun,
    residues: []const u8,
    decoy_forms: []const u8,
    inputs: []const u8,
    spreads: []const u8,

    fn parse(bytes: []const u8) CrowdedRecord {
        const peptide_run = std.mem.bytesToValue(CrowdedRun, bytes[0..@sizeOf(CrowdedRun)]);
        const tail = bytes[@sizeOf(CrowdedRun)..];
        const forms = peptide_run.residues_len + @as(usize, peptide_run.decoy_forms_len);
        return .{ .run = peptide_run, .residues = tail[0..peptide_run.residues_len], .decoy_forms = tail[peptide_run.residues_len..forms], .inputs = tail[forms..][0..peptide_run.inputs], .spreads = tail[forms + peptide_run.inputs ..] };
    }

    fn write(allocator: std.mem.Allocator, out: *std.ArrayList(u8), peptide_run: CrowdedRun, residues: []const u8, decoy_forms: []const u8, inputs: []const u8, spreads: []const u8) !void {
        var held = peptide_run;
        held.decoy_forms_len = @intCast(decoy_forms.len);
        held.inputs = @intCast(inputs.len);
        out.clearRetainingCapacity();
        try out.appendSlice(allocator, std.mem.asBytes(&held));
        try out.appendSlice(allocator, residues);
        try out.appendSlice(allocator, decoy_forms);
        try out.appendSlice(allocator, inputs);
        try out.appendSlice(allocator, spreads);
    }
};

const SpreadWalk = struct {
    bytes: []const u8,

    fn next(self: *SpreadWalk) ?struct { spread: CrowdedSpread, identifier: []const u8 } {
        if (self.bytes.len == 0) return null;
        const spread = std.mem.bytesToValue(CrowdedSpread, self.bytes[0..@sizeOf(CrowdedSpread)]);
        const identifier = self.bytes[@sizeOf(CrowdedSpread)..][0..spread.identifier_len];
        self.bytes = self.bytes[@sizeOf(CrowdedSpread) + spread.identifier_len ..];
        return .{ .spread = spread, .identifier = identifier };
    }
};

const CrowdedTargets = struct {
    reader: *spill.SpoolReader,
    exact: bool,
    at: ?CrowdedRecord = null,
    ended: bool = false,

    fn hold(self: *CrowdedTargets, residues: []const u8) !bool {
        while (true) {
            if (self.at == null) try self.advance();
            const target = self.at orelse return false;
            const order = if (self.exact) overlap.orderFoldedThenBytes(target.residues, residues) else overlap.orderFolded(target.residues, residues);
            if (order != .lt) return order == .eq;
            self.at = null;
        }
    }

    fn advance(self: *CrowdedTargets) !void {
        while (!self.ended) {
            const stored = (try self.reader.next()) orelse break;
            const record = CrowdedRecord.parse(stored.value);
            if (record.run.side != @intFromEnum(fasta.Side.target)) break;
            if (record.run.forms == 0) continue;
            self.at = record;
            return;
        }
        self.ended = true;
    }
};

fn sourcesFrom(bits: u8) std.EnumSet(fasta.Role) {
    var set: std.EnumSet(fasta.Role) = .{};
    for (std.enums.values(fasta.Role)) |role| {
        if ((bits >> @intFromEnum(role)) & 1 != 0) set.insert(role);
    }
    return set;
}

const RunScan = struct {
    side: u8 = 0,
    residues: std.ArrayList(u8) = .empty,
    offset: u64 = 0,
    count: u64 = 0,
    by_ends: [4]u64 = @splat(0),
    ends_present: u8 = 0,
    holders: u64 = 0,
    records: [16]u64 = @splat(0),
    sources: [16]u8 = @splat(0),
    last: [16]u32 = @splat(0),
    first: [16]DiskOccurrence = undefined,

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
};

const CrowdedScan = struct {
    iterator: *Iterator,
    names: spill.Sorter,
    run: RunScan = .{},
    inputs: std.ArrayList(u8) = .empty,
    last_run: []u64 = &.{},
    runs: u64 = 0,
    spans: u64 = 0,

    fn deinit(self: *CrowdedScan) void {
        const allocator = self.iterator.space.allocator;
        self.names.deinit();
        self.run.residues.deinit(allocator);
        self.inputs.deinit(allocator);
        allocator.free(self.last_run);
    }

    fn add(self: *CrowdedScan, side: u8, residues: []const u8, occurrence: DiskOccurrence) !void {
        const crowded = &self.iterator.crowded.?;
        if (self.run.count == 0 or side != self.run.side or !std.mem.eql(u8, residues, self.run.residues.items)) {
            try self.end();
            var held = self.run.residues;
            held.clearRetainingCapacity();
            self.run = .{ .side = side, .residues = held, .offset = crowded.occurrences.len };
            try self.run.residues.appendSlice(self.iterator.space.allocator, residues);
        }
        self.run.add(occurrence);
        if (self.iterator.tally) |*tally| {
            const parts = &self.iterator.space.parts;
            if (tally.many()) try self.holdInput(parts.at(occurrence.record)) else self.run.holders |= parts.holder(occurrence.record);
        }
        self.spans += 1;
        if (!crowded.emit and !crowded.peptide_mode) return;
        var bytes: [12]u8 = undefined;
        _ = try crowded.occurrences.add(&.{}, &.{occurrence.bytes(&bytes)});
    }

    fn holdInput(self: *CrowdedScan, input: usize) !void {
        const space = self.iterator.space;
        if (self.last_run.len == 0) {
            self.last_run = try space.allocator.alloc(u64, space.inputs);
            @memset(self.last_run, 0);
        }
        if (self.last_run[input] == self.runs + 1) return;
        self.last_run[input] = self.runs + 1;
        var bytes: [2]u8 = undefined;
        std.mem.writeInt(u16, &bytes, @intCast(input), .little);
        try self.inputs.appendSlice(space.allocator, &bytes);
    }

    fn end(self: *CrowdedScan) !void {
        const allocator = self.iterator.space.allocator;
        const crowded = &self.iterator.crowded.?;
        const found = &self.run;
        if (found.count == 0) return;
        crowded.spreads.clearRetainingCapacity();
        if (crowded.emit) {
            for (1..16) |mask| {
                if (mask & ~@as(usize, found.ends_present) != 0) continue;
                const first = found.first[mask];
                const spread = CrowdedSpread{ .records = found.records[mask], .first_record = first.record, .first_start = first.start, .first_len = first.len, .mask = @intCast(mask), .sources = found.sources[mask] };
                try crowded.spreads.appendSlice(allocator, std.mem.asBytes(&spread));
                var key: [13]u8 = undefined;
                std.mem.writeInt(u32, key[0..4], first.record, .big);
                std.mem.writeInt(u64, key[4..12], self.runs, .big);
                key[12] = @intCast(mask);
                try self.names.add(&.{&key}, &.{});
            }
        }
        const peptide_run = CrowdedRun{
            .occurrence_offset = found.offset,
            .occurrences = found.count,
            .by_ends = found.by_ends,
            .holders = found.holders,
            .residues_len = @intCast(found.residues.items.len),
            .side = found.side,
            .ends_present = found.ends_present,
        };
        try CrowdedRecord.write(allocator, &crowded.record, peptide_run, found.residues.items, &.{}, self.inputs.items, crowded.spreads.items);
        _ = try crowded.scanned.add(&.{}, &.{crowded.record.items});
        self.inputs.clearRetainingCapacity();
        self.runs += 1;
    }

    fn finish(self: *CrowdedScan, spans: u64) !void {
        try self.end();
        if (self.spans != spans) return error.PlanMismatch;
        const crowded = &self.iterator.crowded.?;
        if (crowded.emit) crowded.names = try self.names.finish();
    }
};

fn sortSpan(sorter: *spill.Sorter, arena: []const u8, offset: usize, len: usize) !void {
    const residues = arena[offset..][0..len];
    const key_len = 2 * len + 10;
    const room = try sorter.reserve(key_len + 2);
    room[0] = @intFromEnum(fasta.sideOf(headerRole(arena, offset)));
    for (residues, room[1..][0..len]) |letter, *out| out.* = fasta.foldLetter(letter);
    room[1 + len] = 0;
    @memcpy(room[2 + len ..][0..len], residues);
    std.mem.writeInt(u32, room[2 + 2 * len ..][0..4], headerRecord(arena, offset), .big);
    std.mem.writeInt(u32, room[6 + 2 * len ..][0..4], headerStart(arena, offset), .big);
    room[key_len] = arena[offset - 2];
    room[key_len + 1] = headerMissed(arena, offset);
    try sorter.commit(key_len, 2);
}

const CrowdedMass = struct {
    allocator: std.mem.Allocator,
    scratch: *spill.Scratch,
    tuning: Tuning,
    emit: bool,
    peptide_mode: bool,
    written_before: u64,
    sorter: spill.Sorter,
    occurrences: spill.Spool,
    scanned: spill.Spool,
    runs: spill.Spool,
    decoy_runs: spill.Spool,
    flags: spill.Spool,
    names: ?spill.Sorted = null,
    decoy_order: ?spill.Sorted = null,
    decoy_firsts: ?spill.Sorted = null,
    collisions: ?spill.Sorted = null,
    collision_reader: ?spill.Reader = null,
    buffers: []u8,
    record: std.ArrayList(u8) = .empty,
    spreads: std.ArrayList(u8) = .empty,
    disk: DiskReader,
    item_forms: u64 = 0,
    decoy_stage: bool = false,
    current: std.ArrayList(u8) = .empty,
    current_pair: u64 = NO_PAIR,
    decoy_forms_at: usize = 0,
    left: u64 = 0,
    position: u64 = 0,
    run_reader: ?spill.SpoolReader = null,
    decoy_run_reader: ?spill.SpoolReader = null,
    flag_reader: ?spill.SpoolReader = null,
    first_reader: ?spill.Reader = null,
    names_at: std.ArrayList(struct { run: u32, mask: u8, start: u32, len: u32 }) = .empty,
    identifiers: std.ArrayList(u8) = .empty,
    forms: ?CrowdedForms = null,

    fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch, tuning: Tuning, mode: Mode) !CrowdedMass {
        const written_before = scratch.written;
        var sorter = spill.Sorter.within(allocator, scratch, tuning.sort_bytes);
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
        const buffers = try allocator.alloc(u8, @max(4 * tuning.spool_buffer, HEADER_BYTES + MAX_PEPTIDE_LEN));
        return .{
            .allocator = allocator,
            .scratch = scratch,
            .tuning = tuning,
            .emit = mode == .entries,
            .peptide_mode = mode == .peptides,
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
        if (self.collision_reader) |*reader| reader.deinit();
        if (self.collisions) |*sorted| sorted.deinit();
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
        self.identifiers.deinit(self.allocator);
        if (self.forms) |*forms| forms.deinit();
    }

    fn buffer(self: *const CrowdedMass, index: usize) []u8 {
        const size = self.tuning.spool_buffer;
        return self.buffers[index * size ..][0..size];
    }

    fn newSorter(self: *const CrowdedMass) spill.Sorter {
        return .within(self.allocator, self.scratch, self.tuning.sort_bytes);
    }
};

const PREFETCH_DISTANCE = 16;

const KeyPair = struct { key: u64, target: u32 };

const KeyPairOrder = struct {
    pub fn lessThan(_: KeyPairOrder, a: *const KeyPair, b: *const KeyPair) bool {
        return a.key < b.key;
    }
};

fn decodeKey(key: u64) mods.Placement {
    var result: mods.Placement = .{};
    for (0..KEY_MARKS) |at| {
        const field: u32 = @intCast((key >> @intCast(15 * (KEY_MARKS - 1 - at))) & 0x7fff);
        if (field == 0) break;
        result.push((field >> 6) - 1, @enumFromInt(field & 0x3f));
    }
    return result;
}

fn mirroredKey(marks: *const mods.Placement, len: u32, kept: decoy.Kept) u64 {
    if (marks.len > KEY_MARKS) return WIDE_KEY;
    var slots: [KEY_MARKS]u32 = undefined;
    var ids: [KEY_MARKS]mods.Id = undefined;
    var count: usize = 0;
    const kept_first = kept != .last and marks.len > 0 and marks.slots[0] == 1;
    const kept_last = kept != .first and marks.len > @intFromBool(kept_first) and marks.slots[marks.len - 1] == len;
    if (kept_first) {
        slots[0] = 1;
        ids[0] = marks.ids[0];
        count = 1;
    }
    var index = marks.len - @intFromBool(kept_last);
    const low = @intFromBool(kept_first);
    while (index > low) {
        index -= 1;
        slots[count] = mirroredSlot(kept, marks.slots[index], len);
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

const Expansion = struct {
    iterator: *Iterator,
    base: u64,
    min: u64,
    max: u64,
    mask: u8 = 0,
    wide: bool = false,

    pub inline fn form(self: *Expansion, placer: *mods.Placer, delta: mass.Delta) !void {
        const total = @as(i128, self.base) + delta;
        if (total <= 0 or total < self.min or total > self.max) return;
        const marks = placer.placement();
        const key = placementKey(marks);
        self.wide = self.wide or key == WIDE_KEY;
        (try self.iterator.formSlot()).* = .{ .placement = marks.*, .key = key, .mass = @intCast(total), .mask = self.mask };
    }
};

fn sortItems(items: []Item, order: ItemOrder) void {
    if (items.len <= 32) return spill.introsort(Item, items, order);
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
    var tails_buffer: [spill.MAX_PARTS]u32 = undefined;
    const tails = tails_buffer[0..parts];
    spill.distribute(Item, items, tails, struct {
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

fn sortPeptides(items: []Item, order: ItemOrder, from: usize) void {
    if (items.len <= 32) return sortSameKey(items, order, 32);
    const depth = from + sharedResidues(items, order.residues, from);
    var tails: [27 * 2]u32 = undefined;
    spill.distribute(Item, items, &tails, struct {
        order: ItemOrder,
        depth: usize,
        pub fn of(self: @This(), item: Item) usize {
            return self.order.digit(item, self.depth);
        }
    }{ .order = order, .depth = depth });
    var start: u32 = 0;
    for (tails, 0..) |end, part| {
        if (end - start > 1) {
            if (part % 27 == 0) sortSameKey(items[start..end], order, 32) else sortPeptides(items[start..end], order, depth + 1);
        }
        start = end;
    }
}

fn sharedResidues(items: []const Item, store: []const u8, depth: usize) usize {
    const first = items[0];
    if (first.len <= depth) return 0;
    const head = store[first.offset + depth ..][0 .. first.len - depth];
    var shared = head.len;
    for (items[1..]) |item| {
        if (item.len <= depth) return 0;
        const rest = store[item.offset + depth ..][0..@min(shared, item.len - depth)];
        shared = std.mem.indexOfDiff(u8, head[0..shared], rest) orelse shared;
        if (shared == 0) return 0;
    }
    return shared;
}

fn sortSameKey(items: []Item, order: ItemOrder, budget: usize) void {
    if (items.len < 2) return;
    if (budget == 0) return spill.introsort(Item, items, order);
    const pivot = items[items.len / 2];
    const residues = order.residues[pivot.offset..][0..pivot.len];
    var less: usize = 0;
    var index: usize = 0;
    var greater = items.len;
    while (index < greater) {
        switch (overlap.orderFoldedThenBytes(order.residues[items[index].offset..][0..items[index].len], residues)) {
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
    spill.introsort(Item, items[less..greater], PlaceOrder{ .order = order });
    sortSameKey(items[0..less], order, budget - 1);
    sortSameKey(items[greater..], order, budget - 1);
}

const PlaceOrder = struct {
    order: ItemOrder,

    pub fn lessThan(self: PlaceOrder, a: *const Item, b: *const Item) bool {
        return self.order.place(a) < self.order.place(b);
    }
};

fn sortDecoyRuns(runs: []u32, order: DecoyRunOrder, depth: usize) void {
    if (runs.len <= 32) return spill.introsort(u32, runs, order);
    var tails: [27]u32 = undefined;
    spill.distribute(u32, runs, &tails, struct {
        order: DecoyRunOrder,
        depth: usize,
        pub fn of(self: @This(), peptide_run: u32) usize {
            return self.order.digit(peptide_run, self.depth);
        }
    }{ .order = order, .depth = depth });
    var start: u32 = 0;
    for (tails, 0..) |end, part| {
        if (end - start > 1) {
            if (part == 0) spill.introsort(u32, runs[start..end], order) else sortDecoyRuns(runs[start..end], order, depth + 1);
        }
        start = end;
    }
}

fn samePeptide(store: []const u8, a: *const Item, b: *const Item) bool {
    return a.prefixKey() == b.prefixKey() and a.len == b.len and std.mem.eql(u8, store[a.offset..][0..a.len], store[b.offset..][0..b.len]);
}

const ItemOrder = struct {
    residues: []const u8,
    layout: Layout,

    pub fn lessThan(self: ItemOrder, a: *const Item, b: *const Item) bool {
        if (a.key != b.key) return a.key < b.key;
        switch (overlap.orderFoldedThenBytes(self.residues[a.offset..][0..a.len], self.residues[b.offset..][0..b.len])) {
            .lt => return true,
            .gt => return false,
            .eq => return self.place(a) < self.place(b),
        }
    }

    fn place(self: ItemOrder, item: *const Item) u64 {
        return switch (self.layout) {
            .store => item.offset,
            .arena => headerPlace(self.residues, item.offset),
        };
    }

    fn digit(self: ItemOrder, item: Item, depth: usize) usize {
        const role = @as(usize, @intFromEnum(item.side())) * 27;
        if (depth >= item.len) return role;
        return role + fasta.foldLetter(self.residues[item.offset + depth]) - 'A' + 1;
    }
};

const DecoyRunOrder = struct {
    runs: []const Run,
    store: []const u8,

    fn residues(self: DecoyRunOrder, index: u32) []const u8 {
        const peptide_run = self.runs[index];
        return self.store[peptide_run.offset..][0..peptide_run.residues_len];
    }

    fn digit(self: DecoyRunOrder, index: u32, depth: usize) usize {
        const peptide_run = self.runs[index];
        if (depth >= peptide_run.residues_len) return 0;
        return fasta.foldLetter(self.store[peptide_run.offset + depth]) - 'A' + 1;
    }

    pub fn lessThan(self: DecoyRunOrder, a: *const u32, b: *const u32) bool {
        const x = self.runs[a.*].prefix;
        const y = self.runs[b.*].prefix;
        if (x != y) return x < y;
        return overlap.orderFoldedThenBytes(self.residues(a.*), self.residues(b.*)) == .lt;
    }
};

const FormOrder = struct {
    pub fn lessThan(_: FormOrder, a: *const Form, b: *const Form) bool {
        if (a.key != WIDE_KEY and b.key != WIDE_KEY) return a.key < b.key;
        return mods.Placement.order(&a.placement, &b.placement) == .lt;
    }
};

fn mirroredSlot(kept: decoy.Kept, slot: u32, len: u32) u32 {
    return @intCast(decoy.peptideReverse(kept, slot - 1, len) + 1);
}

fn mirror(source: *const mods.Placement, len: u32, kept: decoy.Kept) mods.Placement {
    var result: mods.Placement = .{};
    const slots = source.slots[0..source.len];
    var low: usize = 0;
    while (low < slots.len and slots[low] == 0) : (low += 1) result.push(0, source.ids[low]);
    var high = slots.len;
    while (high > low and slots[high - 1] == len + 1) high -= 1;
    if (kept != .last and high > low and slots[low] == 1) {
        result.push(1, source.ids[low]);
        low += 1;
    }
    var last: ?usize = null;
    if (kept != .first and high > low and slots[high - 1] == len) {
        last = high - 1;
        high -= 1;
    }
    var index = high;
    while (index > low) {
        index -= 1;
        result.push(mirroredSlot(kept, slots[index], len), source.ids[index]);
    }
    if (last) |mark| result.push(len, source.ids[mark]);
    for (slots[high + @intFromBool(last != null) ..], high + @intFromBool(last != null)..) |_, mark| result.push(len + 1, source.ids[mark]);
    return result;
}

fn placementKey(placement_value: *const mods.Placement) u64 {
    return packMarks(&placement_value.slots, &placement_value.ids, placement_value.len);
}

inline fn packMarks(slots: anytype, ids: anytype, len: usize) u64 {
    if (len > KEY_MARKS) return WIDE_KEY;
    var key: u64 = 0;
    for (0..KEY_MARKS) |index| {
        key <<= 15;
        if (index >= len) continue;
        if (slots[index] >= KEY_SLOTS) return WIDE_KEY;
        key |= (@as(u64, slots[index]) + 1) << 6 | @intFromEnum(ids[index]);
    }
    return key;
}

const WIDE_KEY = std.math.maxInt(u64);
const KEY_MARKS = 4;
const KEY_SLOTS = 511;

// --- Packed peptides ---

pub const PACKED_LETTERS = 63;
const PACKED_HELD_BYTES = 28 << 20;
const PACKED_REGION_SPANS = 1 << 19;
const PACKED_SPLIT_LIMIT = 1 << 16;
const PACKED_BUFFER_BYTES = 6 << 20;
const PACKED_SPLIT_BITS = 12;
const PACKED_SPLIT_TARGET = 256;
const PACKED_GROUPS = 4;
const PACKED_SAMPLES = 4;
const PACKED_AHEAD = 12;
const OUTER_BITS = 2;
const OUTER_SHIFT = 32 - OUTER_BITS;
const PLACE_MASK: u32 = (1 << OUTER_SHIFT) - 1;
const NO_REGION = std.math.maxInt(u16);

const PackedBuild = struct {
    space: *Space,
    stream: []u8,
    region_of: []u16,
    regions: std.ArrayList(PackedRegion),
    spans: u64,
    spooled: spill.Regions,
    place_bits: u6,
    length_bits: u6,
    parts: InputParts,
    sites: ?SiteMap,

    const PackedRegion = struct { low: u64, high: u64 = 0, spans: u64, sum: u64 = 0 };

    fn begin(space: *Space) !?PackedBuild {
        const tuning = space.tuning;
        if (!tuning.packed_peptides or space.layout != .arena or space.decoy_input) return null;
        const longest = space.definition.length.max orelse return null;
        if (longest > PACKED_LETTERS or mods.LetterSpread.of(space.modifications).groups.count > PACKED_GROUPS) return null;
        if (space.file) |file| if (tuning.wide_file or file.sites.count > SiteColumns.LANES) return null;
        const places = space.plan_counts.residues + 1;
        const stream_bytes = places / 8 * 5 + PACKED_LETTERS;
        if (stream_bytes > tuning.packed_held) return null;
        const place_bits: u6 = @intCast(std.math.log2_int_ceil(u64, places));
        const length_bits: u6 = @intCast(std.math.log2_int(usize, longest) + 1);
        const mass_bits: u7 = 64 - OUTER_BITS - @as(u7, length_bits) - place_bits;
        if (mass_bits <= BIN_SHIFT or place_bits > OUTER_SHIFT) return null;
        const widest = @as(u64, 1) << @intCast(@min(mass_bits, 32 + PACKED_SPLIT_BITS) - BIN_SHIFT);

        try space.countBins(false);
        const allocator = space.allocator;
        const region_of = try allocator.alloc(u16, LINEAR_BINS);
        errdefer allocator.free(region_of);
        @memset(region_of, NO_REGION);
        var regions: std.ArrayList(PackedRegion) = .empty;
        errdefer regions.deinit(allocator);
        const fits = for (space.bins, 0..) |spans, bin| {
            if (spans == 0) continue;
            if (bin >= LINEAR_BINS or spans > tuning.packed_region) break false;
            const open = if (regions.items.len > 0) &regions.items[regions.items.len - 1] else null;
            if (open == null or open.?.spans + spans > tuning.packed_region or bin - (open.?.low >> BIN_SHIFT) >= widest) {
                if (regions.items.len == NO_REGION) break false;
                try regions.append(allocator, .{ .low = binLow(bin), .spans = 0 });
            }
            const region = &regions.items[regions.items.len - 1];
            region.spans += spans;
            region.high = binHigh(bin);
            region_of[bin] = @intCast(regions.items.len - 1);
        } else true;
        var spans: u64 = 0;
        for (regions.items) |region| spans += region.spans;
        const held = stream_bytes + if (space.file != null) rowsHeld(places, space.stored, spans) else 0;
        const buffer_bytes = if (regions.items.len == 0) 0 else @min(PACKED_BUFFER_BYTES / regions.items.len, SLICE_SPOOL_BUFFER_BYTES) / 8 * 8;
        if (!fits or held > tuning.packed_held or buffer_bytes < 512) {
            regions.deinit(allocator);
            allocator.free(region_of);
            return null;
        }

        const stream = try allocator.alloc(u8, stream_bytes);
        errdefer allocator.free(stream);
        const sizes = try allocator.alloc(u64, regions.items.len);
        defer allocator.free(sizes);
        for (sizes, regions.items) |*size, region| size.* = region.spans * 8;
        var sites: ?SiteMap = if (space.file != null) try SiteMap.init(allocator, places) else null;
        errdefer if (sites) |*map| allocator.free(map.words);
        var parts = try space.parts.clone(allocator);
        errdefer parts.deinit(allocator);
        var spooled = try spill.Regions.init(allocator, space.scratch, sizes, buffer_bytes);
        errdefer spooled.deinit();
        try writeSpans(space, stream, region_of, regions.items, &spooled, place_bits, length_bits, &parts, if (sites) |*map| map else null);
        if (!try spooled.finish()) return error.PlanMismatch;
        for (regions.items, 0..) |region, index| if (spooled.len(index) != region.spans * 8) return error.PlanMismatch;
        return .{ .space = space, .stream = stream, .region_of = region_of, .regions = regions, .spans = spans, .spooled = spooled, .place_bits = place_bits, .length_bits = length_bits, .parts = parts, .sites = sites };
    }

    fn rowsHeld(places: u64, records: usize, spans: u64) u64 {
        return places / 8 + 8 * @as(u64, records) + spans / BUCKET_ROWS * 16;
    }

    fn deinit(self: *PackedBuild) void {
        const allocator = self.space.allocator;
        self.spooled.deinit();
        self.parts.deinit(allocator);
        if (self.sites) |*sites| allocator.free(sites.words);
        self.regions.deinit(allocator);
        allocator.free(self.region_of);
        allocator.free(self.stream);
    }

    fn writeSpans(space: *Space, stream: []u8, region_of: []const u16, regions: []PackedRegion, spooled: *spill.Regions, place_bits: u6, length_bits: u6, parts: *InputParts, sites: ?*SiteMap) !void {
        var spans = space.spansWithin(space.span_min, space.span_max);
        defer spans.deinit();
        var proteins = try ProteinReader.init(space);
        defer proteins.deinit();
        var letters = LetterWriter{ .out = stream };
        var sink = SpanWriter{ .region_of = region_of, .regions = regions, .spooled = spooled, .place_bits = place_bits, .length_bits = length_bits };
        var begun: usize = 0;
        while (try proteins.next()) |stored| {
            sink.first = letters.count;
            sink.len = stored.residues.len;
            while (begun < parts.count() and space.parts.starts.items[begun] <= stored.index) : (begun += 1) parts.starts.items[begun] = letters.count;
            for (stored.residues) |letter| letters.put(letter);
            if (stored.residues.len > 0) {
                try spans.prepare(stored.residues);
                sink.initiator = spans.options.initiator_start;
                try spans.forEach(&sink);
            }
            if (sites) |map| if (stored.residues.len > 0) map.add(sink.first, spans.sites());
        }
        letters.close();
        for (parts.starts.items[begun..parts.count()]) |*start| start.* = letters.count;
    }

    fn counts(self: *PackedBuild) !Built {
        return (try self.walk(NoRows{}, 0, self.regions.items.len, 1)).built;
    }

    fn writeRows(self: *PackedBuild, file: *FileWriter) !Built {
        const regions = self.regions.items;
        const spans = self.spans;
        const low = regions[0].low;
        const high = regions[regions.len - 1].high;
        var buckets = bucketsFor(spans, low, high);
        if (bucketsFor(@max(1, spans / 4 * 3), low, high).shift != buckets.shift) {
            const step = @max(1, regions.len / PACKED_SAMPLES);
            const sample = try self.walk(NoRows{}, step / 2, regions.len, step);
            buckets = bucketsFor(@max(1, @as(u64, @intCast(@as(u128, sample.peptides) * spans / @max(1, sample.spans)))), low, high);
        }
        if (self.space.tuning.packed_shift) |shift| buckets = .{ .first = low >> shift, .shift = shift, .count = (high >> shift) - (low >> shift) + 1 };
        try file.finishRecords(self.space.inputs);
        for ([_]bool{ false, true }) |again| {
            try file.beginPacked(buckets, again);
            const found = self.walk(FileRows{ .file = file }, 0, regions.len, 1) catch |err| {
                if (err == error.TooCrowded) try file.abandonRows();
                return err;
            };
            try file.flushPacked();
            buckets = bucketsFor(file.rows, file.least, file.most);
            if (file.rows == 0 or buckets.shift == file.buckets.shift) {
                file.buckets = buckets;
                return found.built;
            }
        }
        return error.PlanMismatch;
    }

    const Walked = struct { built: Built, peptides: u64, spans: u64 };

    fn walk(self: *PackedBuild, sink: anytype, first: usize, end: usize, step: usize) !Walked {
        const longest = self.space.definition.length.max.?;
        if (longest <= Packed(u64, false).LETTERS) return self.walkWith(Packed(u64, false), sink, first, end, step);
        if (longest <= Packed(u128, false).LETTERS) return self.walkWith(Packed(u128, false), sink, first, end, step);
        return self.walkWith(Packed(u128, true), sink, first, end, step);
    }

    fn walkWith(self: *PackedBuild, comptime Letters: type, sink: anytype, first: usize, end: usize, step: usize) !Walked {
        const space = self.space;
        const allocator = space.allocator;
        var most: u64 = 0;
        for (self.regions.items) |region| most = @max(most, region.spans);
        const read = try allocator.alloc(u64, @intCast(most));
        defer allocator.free(read);
        const split = try allocator.alloc(u64, @intCast(most));
        defer allocator.free(split);
        var masses = try Letters.Masses(@TypeOf(sink)).init(space, self.stream, &self.parts, if (self.sites) |*sites| sites else null, sink);
        defer masses.deinit();
        const planned = space.plan_counts;
        masses.built = .{ .records = planned.records, .residues = planned.residues, .skipped = planned.skipped, .rejected = planned.rejected };
        const heads = try allocator.alloc(u32, (1 << PACKED_SPLIT_BITS) + 2);
        defer allocator.free(heads);
        const outer_shift: u6 = self.place_bits;
        const length_shift: u6 = self.place_bits + OUTER_BITS;
        const mass_shift: u6 = length_shift + self.length_bits;
        const place_mask = (@as(u64, 1) << self.place_bits) - 1;
        var walked: u64 = 0;
        var index = first;
        while (index < end) : (index += step) {
            const region = self.regions.items[index];
            walked += region.spans;
            const spans = read[0..@intCast(region.spans)];
            try self.spooled.read(index, std.mem.sliceAsBytes(spans));
            var sum: u64 = 0;
            var top: u64 = 0;
            for (spans) |*span| {
                span.* = std.mem.littleToNative(u64, span.*);
                sum +%= spanSum(span.*);
                top = @max(top, span.* >> mass_shift);
            }
            if (sum != region.sum) return space.scratch.damaged();

            const width: u7 = 64 - @as(u7, @clz(top));
            const wanted: u7 = @min(PACKED_SPLIT_BITS, std.math.log2_int_ceil(u64, region.spans / PACKED_SPLIT_TARGET + 1));
            const down: u6 = @intCast(@min(32, width -| wanted));
            const splits: usize = @intCast((top >> down) + 1);
            if (splits + 1 > heads.len) return error.PlanMismatch;
            @memset(heads[0 .. splits + 1], 0);
            for (spans) |span| heads[@as(usize, @intCast(span >> mass_shift >> down)) + 1] += 1;
            var largest: usize = 0;
            for (1..splits + 1) |at| {
                largest = @max(largest, heads[at]);
                heads[at] += heads[at - 1];
            }
            if (largest > space.tuning.packed_split) return error.TooCrowded;
            try masses.reserve(largest);
            for (spans) |span| {
                const head = &heads[@intCast(span >> mass_shift >> down)];
                split[head.*] = span;
                head.* += 1;
            }
            var from: usize = 0;
            for (heads[0..splits], 0..) |to, at| {
                if (to == from) continue;
                const low = @as(u64, at) << down;
                const items = masses.items[0 .. to - from];
                for (split[from..to], items, from..) |span, *item, here| {
                    if (here + PACKED_AHEAD < to) @prefetch(&self.stream[@intCast((split[here + PACKED_AHEAD] & place_mask) * 5 / 8)], .{});
                    const len: usize = @intCast(span >> length_shift & (@as(u64, 1) << self.length_bits) - 1);
                    item.* = Letters.lettered(self.stream, span & place_mask, span >> outer_shift & (1 << OUTER_BITS) - 1, len, (span >> mass_shift) - low);
                }
                try masses.addSplit(items, region.low + low);
                from = to;
            }
        }
        return .{ .built = masses.finish(), .peptides = masses.peptides, .spans = walked };
    }
};

inline fn spanSum(span: u64) u64 {
    const product = (span ^ span >> 32) *% 0x9e3779b97f4a7c15;
    return product ^ product >> 32;
}

const LetterWriter = struct {
    out: []u8,
    count: u64 = 0,
    bits: u64 = 0,
    held: u6 = 0,
    used: usize = 0,

    inline fn put(self: *LetterWriter, letter: u8) void {
        self.bits = self.bits << 5 | (letter - 'A' + 1);
        self.held += 5;
        self.count += 1;
        if (self.held < 8) return;
        self.held -= 8;
        self.out[self.used] = @truncate(self.bits >> self.held);
        self.used += 1;
    }

    fn close(self: *LetterWriter) void {
        if (self.held > 0) {
            self.out[self.used] = @truncate(self.bits << (8 - self.held));
            self.used += 1;
        }
        @memset(self.out[self.used..], 0);
    }
};

const SpanWriter = struct {
    region_of: []const u16,
    regions: []PackedBuild.PackedRegion,
    spooled: *spill.Regions,
    place_bits: u6,
    length_bits: u6,
    first: u64 = 0,
    len: usize = 0,
    initiator: bool = false,

    pub inline fn span(self: *SpanWriter, start: usize, end: usize, base: u64) !void {
        const bin = base >> BIN_SHIFT;
        const index = if (bin < LINEAR_BINS) self.region_of[@intCast(bin)] else NO_REGION;
        if (index == NO_REGION or end - start > PACKED_LETTERS) return error.PlanMismatch;
        const region = &self.regions[index];
        const outer: u64 = endsOf(digest.startsProtein(start, self.initiator), end == self.len);
        const packed_span = (((base - region.low) << self.length_bits | (end - start)) << OUTER_BITS | outer) << self.place_bits | (self.first + start);
        std.mem.writeInt(u64, (try self.spooled.writable(index, 8))[0..8], packed_span, .little);
        region.sum +%= spanSum(packed_span);
    }
};

const SiteMap = struct {
    words: []u64,
    any: bool = false,

    fn init(allocator: std.mem.Allocator, places: u64) !SiteMap {
        const words = try allocator.alloc(u64, @intCast(places / 64 + 3));
        @memset(words, 0);
        return .{ .words = words };
    }

    fn add(self: *SiteMap, first: u64, sites: []const usize) void {
        for (sites) |site| self.words[@intCast((first + site) >> 6)] |= @as(u64, 1) << @intCast((first + site) & 63);
        if (sites.len > 0) self.any = true;
    }

    inline fn missed(self: *const SiteMap, place: u64, len: usize) u8 {
        if (!self.any) return 0;
        const from: usize = @intCast((place + 1) >> 6);
        const both = @as(u128, self.words[from + 1]) << 64 | self.words[from];
        return @popCount(@as(u64, @truncate(both >> @intCast((place + 1) & 63))) & (@as(u64, 1) << @intCast(len - 1)) - 1);
    }
};

const NoRows = struct {
    const writes = false;
};

const FileRows = struct {
    file: *FileWriter,

    const writes = true;
};

fn Packed(comptime Key: type, comptime long: bool) type {
    return struct {
        const LETTERS = @bitSizeOf(Key) / 5;
        const LONGEST = if (long) PACKED_LETTERS else LETTERS;
        const TOP = 5 * (LETTERS - 1);
        const HEAD = 4;
        const ONES = blk: {
            var every: Key = 0;
            for (0..LETTERS) |index| every |= @as(Key, 1) << (5 * index);
            break :blk every;
        };
        const Lettered = if (long)
            struct { folded: Key, place: u32, rest: u32, len: u32 }
        else
            struct { folded: Key, place: u32, rest: u32 };

        inline fn lettered(stream: []const u8, place: u64, outer: u64, len: usize, rest: u64) Lettered {
            const folded = foldedKey(at(stream, place, @min(len, LETTERS)));
            const placed: u32 = @intCast(outer << OUTER_SHIFT | place);
            if (long) return .{ .folded = folded, .place = placed, .rest = @intCast(rest), .len = @intCast(len) };
            return .{ .folded = folded, .place = placed, .rest = @intCast(rest) };
        }

        inline fn lenOf(item: *const Lettered) usize {
            return if (long) item.len else lengthOf(item.folded);
        }

        inline fn leadingMask(len: usize) Key {
            const all: Key = std.math.maxInt(Key) >> (@bitSizeOf(Key) - 5 * LETTERS);
            return if (len == LETTERS) all else all ^ all >> @intCast(5 * len);
        }

        inline fn at(stream: []const u8, placed: u64, len: usize) Key {
            const bit = (placed & PLACE_MASK) * 5;
            const byte: usize = @intCast(bit / 8);
            const shift: u3 = @intCast(bit % 8);
            const lead = std.mem.readInt(Key, stream[byte..][0..@sizeOf(Key)], .big) << shift;
            const next = stream[byte + @sizeOf(Key)] >> 1 >> (7 - shift);
            return (lead | next) >> (@bitSizeOf(Key) - 5 * LETTERS) & leadingMask(len);
        }

        inline fn lettersFrom(stream: []const u8, place: u64, len: usize, offset: usize) Key {
            return if (offset >= len) 0 else at(stream, place + offset, @min(len - offset, LETTERS));
        }

        inline fn foldedKey(key: Key) Key {
            const i = comptime 'I' - 'A' + 1;
            const l = comptime 'L' - 'A' + 1;
            const other = key ^ ONES * i;
            const is_i = ~(other | other >> 1 | other >> 2 | other >> 3 | other >> 4) & ONES;
            return key ^ is_i * (i ^ l);
        }

        inline fn lengthOf(key: Key) usize {
            return LETTERS - @as(usize, @ctz(key)) / 5;
        }

        inline fn reversed(key: Key, len: usize) Key {
            if (len == 0) return 0;
            const bits = @bitReverse(key) >> (@bitSizeOf(Key) - 5 * LETTERS);
            const letters = ((bits & ONES) << 4) | ((bits >> 4) & ONES) | ((bits & (ONES << 1)) << 2) | ((bits >> 2) & (ONES << 1)) | (bits & (ONES << 2));
            return letters << @intCast(5 * (LETTERS - len));
        }

        inline fn decoyOf(key: Key, len: usize, kept: decoy.Kept) Key {
            const first = leadingMask(1);
            switch (kept) {
                .both => {
                    if (len < 2) return key;
                    const ends = first | (@as(Key, 31) << @intCast(5 * (LETTERS - len)));
                    return (reversed(key, len) & ~ends) | (key & ends);
                },
                .last => {
                    const last = @as(Key, 31) << @intCast(5 * (LETTERS - len));
                    return reversed(key & ~last, len - 1) | (key & last);
                },
                .first => return (key & first) | reversed((key & ~first) << 5, len - 1) >> 5,
            }
        }

        inline fn longDecoyStart(stream: []const u8, place: u64, len: usize, kept: decoy.Kept) Key {
            const first = leadingMask(1);
            return switch (kept) {
                .both => (at(stream, place, 1) & first) | reversed(at(stream, place + len - LETTERS, LETTERS - 1), LETTERS - 1) >> 5,
                .last => reversed(at(stream, place + len - 1 - LETTERS, LETTERS), LETTERS),
                .first => (at(stream, place, 1) & first) | reversed(at(stream, place + len - LETTERS + 1, LETTERS - 1), LETTERS - 1) >> 5,
            };
        }

        fn spell(stream: []const u8, place: u64, out: []u8) void {
            for (out, 0..) |*letter, index| letter.* = @as(u8, @intCast(at(stream, place + index, 1) >> TOP)) + 'A' - 1;
        }

        fn Masses(comptime Sink: type) type {
            return struct {
                const Self = @This();

                space: *Space,
                stream: []const u8,
                parts: *const InputParts,
                sites: ?*const SiteMap,
                tally: ?InputTally,
                source: u8,
                by_holders: [256]u64 = @splat(0),
                sink: Sink,
                built: Built = .{},
                peptides: u64 = 0,
                items: []Lettered = &.{},
                spare: []Lettered = &.{},
                twins: []Twin = &.{},
                places: []u32 = &.{},
                merged: []Merged = &.{},
                filter: []u64 = &.{},
                tables: *Tables,
                known: mods.LetterSpread,
                placer: mods.Placer,
                learned: std.AutoHashMapUnmanaged(u64, [2]u32) = .empty,
                leaves: std.ArrayList(Leaf) = .empty,
                collected: std.ArrayList(Collected) = .empty,
                alike: bool,

                const Twin = if (long) struct { key: Key, place: u32, len: u32 } else struct { key: Key, place: u32 };
                const Merged = struct { folded: Key, forms: u64, slots: u64, signature: u64, holders: u64 = 1, from: u32, to: u32, len: u16, ends: u8, collision: bool = false };
                const LetterSums = struct { mass: u64 = 0, slots: u64 = 0 };
                const Forms = struct {
                    signature: u64 = NO_SIGNATURE,
                    low: u64 = 0,
                    high: u64 = 0,
                    count: u64 = 0,
                    by_ends: [4]u64 = @splat(0),
                    leaves: usize = MAX_LEAVES + 1,
                    deltas: [MAX_LEAVES]i64 = undefined,
                    each: [MAX_LEAVES]u32 = undefined,
                };
                const NO_SIGNATURE = std.math.maxInt(u64);
                const MAX_LEAVES = 10;
                const MAX_LEARNED = 1 << 16;
                const MAX_COLLECTED = 1 << 17;
                const Leaf = struct {
                    delta: i64,
                    forms: u64,
                    by_ends: [4]u64 = @splat(0),

                    fn admitted(self: *const Leaf) u64 {
                        return self.by_ends[0] +| self.by_ends[1] +| self.by_ends[2] +| self.by_ends[3];
                    }
                };
                const Collected = struct { delta: i64, ends: u8, placement: mods.Placement };
                const Tally = struct { peptide: *const Merged, peptides: u64 = 0, residues: u64 = 0 };
                const TALLIES = 16;
                const Edges = struct { first: [32]u8 = @splat(0), last: [32]u8 = @splat(0) };
                const Tables = struct { two_letters: [1024]LetterSums, edges: Edges, forms: [1024]Forms };

                fn init(space: *Space, stream: []const u8, parts: *const InputParts, sites: ?*const SiteMap, sink: Sink) !Self {
                    var tally: ?InputTally = if (space.countsHoldings()) try .init(space.allocator, space.inputs) else null;
                    errdefer if (tally) |*held| held.deinit(space.allocator);
                    const tables = try space.allocator.create(Tables);
                    const known: mods.LetterSpread = .of(space.modifications);
                    const residue_masses = &space.definition.residue_masses;
                    for (&tables.two_letters, 0..) |*pair, two| {
                        pair.* = .{};
                        for ([_]usize{ two >> 5, two & 31 }) |letter| {
                            if (letter < 1 or letter > 26) continue;
                            pair.mass += residue_masses.of(@intCast('A' + letter - 1));
                            for (known.groups.letters[0..known.groups.count], 0..) |members, index| {
                                if (members >> @intCast(letter - 1) & 1 != 0) pair.slots += @as(u64, 1) << @intCast(16 * index);
                            }
                        }
                    }
                    tables.edges = .{};
                    const plan = space.modifications;
                    for (1..27) |letter| {
                        const named = struct {
                            fn by(given: *const mods.Plan, rows: [2]usize, index: usize) bool {
                                for (rows) |row| if (given.fixed_residue[row][index] != 0 or given.variable_residue[row][index] != 0) return true;
                                return false;
                            }
                        }.by;
                        if (named(plan, .{ 1, 3 }, letter - 1)) tables.edges.first[letter] = @intCast(letter);
                        if (named(plan, .{ 2, 4 }, letter - 1)) tables.edges.last[letter] = @intCast(letter);
                    }
                    @memset(&tables.forms, .{});
                    const i = 'I' - 'A' + 1;
                    const l = 'L' - 'A' + 1;
                    const alike = std.meta.eql(tables.two_letters[i], tables.two_letters[l]) and tables.edges.first[i] + tables.edges.first[l] + tables.edges.last[i] + tables.edges.last[l] == 0;
                    return .{ .space = space, .stream = stream, .parts = parts, .sites = sites, .tally = tally, .source = parts.sources(1), .sink = sink, .tables = tables, .known = known, .placer = mods.Placer.init(space.allocator, space.modifications), .alike = alike };
                }

                fn deinit(self: *Self) void {
                    const allocator = self.space.allocator;
                    inline for (.{ "items", "spare", "twins", "places", "merged", "filter" }) |name| allocator.free(@field(self, name));
                    allocator.destroy(self.tables);
                    if (self.tally) |*tally| tally.deinit(allocator);
                    self.known.deinit(allocator);
                    self.placer.deinit();
                    self.learned.deinit(allocator);
                    self.leaves.deinit(allocator);
                    self.collected.deinit(allocator);
                }

                fn reserve(self: *Self, spans: usize) !void {
                    if (spans <= self.items.len) return;
                    const allocator = self.space.allocator;
                    const room = std.math.ceilPowerOfTwoAssert(usize, @max(spans, 1024));
                    inline for (.{ "items", "spare", "twins", "places", "merged", "filter" }) |name| {
                        allocator.free(@field(self, name));
                        @field(self, name) = &.{};
                    }
                    inline for (.{ "items", "spare", "twins", "places", "merged", "filter" }) |name| {
                        @field(self, name) = try allocator.alloc(std.meta.Elem(@TypeOf(@field(self, name))), room);
                    }
                }

                fn addSplit(self: *Self, items: []Lettered, low: u64) !void {
                    sortMasses(items, self.spare);
                    var from: usize = 0;
                    while (from < items.len) {
                        const rest = items[from].rest;
                        var to = from + 1;
                        while (to < items.len and items[to].rest == rest) to += 1;
                        try self.addMass(items[from..to], low + rest);
                        from = to;
                    }
                }

                fn addMass(self: *Self, items: []Lettered, base: u64) !void {
                    self.sort(items);
                    var peptides: usize = 0;
                    var from: usize = 0;
                    while (from < items.len) {
                        const folded = items[from].folded;
                        var to = from + 1;
                        while (to < items.len and items[to].folded == folded) to += 1;
                        if (to - from == 1) {
                            self.places[from] = items[from].place;
                            try self.addPeptide(&peptides, folded, lenOf(&items[from]), from, to, base);
                        } else try self.addTwins(&peptides, items[from..to], from, base);
                        from = to;
                    }
                    const merged = self.merged[0..peptides];
                    self.peptides += peptides;
                    if (self.space.decoy_method != .none and peptides > 0) try self.addDecoys(merged);
                    if (self.tally) |*tally| if (tally.many()) self.addInputs(merged, tally) else self.addHolders(merged);
                    if (Sink.writes) try self.writeMass(merged, base);
                }

                noinline fn addTwins(self: *Self, peptides: *usize, items: []const Lettered, first: usize, base: u64) !void {
                    const twins = self.twins[0..items.len];
                    for (items, twins) |*item, *twin| {
                        const len = lenOf(item);
                        const key = at(self.stream, item.place, @min(len, LETTERS));
                        twin.* = if (long) .{ .key = key, .place = item.place, .len = @intCast(len) } else .{ .key = key, .place = item.place };
                    }
                    if (twins.len > 48) std.sort.pdq(Twin, twins, self.stream, twinBefore) else for (1..twins.len) |index| {
                        const twin = twins[index];
                        var to = index;
                        while (to > 0 and twinBefore(self.stream, twin, twins[to - 1])) : (to -= 1) twins[to] = twins[to - 1];
                        twins[to] = twin;
                    }
                    var from: usize = 0;
                    while (from < twins.len) {
                        var to = from;
                        while (to < twins.len and sameLetters(self.stream, &twins[to], &twins[from])) : (to += 1) self.places[first + to] = twins[to].place;
                        const len = if (long) twins[from].len else lengthOf(twins[from].key);
                        try self.addPeptide(peptides, items[0].folded, len, first + from, first + to, base);
                        from = to;
                    }
                }

                fn twinBefore(stream: []const u8, a: Twin, b: Twin) bool {
                    if (long) {
                        const longer = @max(a.len, b.len);
                        inline for (.{ true, false }) |fold| {
                            if (!fold and a.key != b.key) return a.key < b.key;
                            var offset: usize = LETTERS;
                            while (offset < longer) : (offset += LETTERS) {
                                const x = lettersFrom(stream, a.place, a.len, offset);
                                const y = lettersFrom(stream, b.place, b.len, offset);
                                if (x == y) continue;
                                if (!fold) return x < y;
                                if (foldedKey(x) != foldedKey(y)) return foldedKey(x) < foldedKey(y);
                            }
                        }
                        return a.place & PLACE_MASK < b.place & PLACE_MASK;
                    }
                    return if (a.key != b.key) a.key < b.key else a.place & PLACE_MASK < b.place & PLACE_MASK;
                }

                inline fn sameLetters(stream: []const u8, a: *const Twin, b: *const Twin) bool {
                    if (a.key != b.key) return false;
                    if (!long) return true;
                    if (a.len != b.len) return false;
                    var offset: usize = LETTERS;
                    while (offset < a.len) : (offset += LETTERS) if (lettersFrom(stream, a.place, a.len, offset) != lettersFrom(stream, b.place, b.len, offset)) return false;
                    return true;
                }

                noinline fn addInputs(self: *Self, peptides: []Merged, tally: *InputTally) void {
                    const parts = self.parts;
                    for (peptides, 0..) |*peptide, index| {
                        if (index > 0 and !self.samePeptide(&peptides[index - 1], peptide)) tally.endPeptide();
                        var roles: u8 = 0;
                        for (self.places[peptide.from..peptide.to]) |placed| {
                            const input = parts.at(placed & PLACE_MASK);
                            roles |= @as(u8, 1) << @intCast(parts.roles.items[input]);
                            tally.hold(parts, input);
                        }
                        peptide.holders = roles;
                    }
                    tally.endPeptide();
                }

                inline fn samePeptide(self: *const Self, a: *const Merged, b: *const Merged) bool {
                    return self.space.policy == .il and a.folded == b.folded and (!long or self.restAlike(a, b));
                }

                inline fn sourcesOf(self: *const Self, peptide: *const Merged) u8 {
                    const tally = if (self.tally) |*tally| tally else return self.source;
                    return if (tally.many()) @intCast(peptide.holders) else self.parts.sources(peptide.holders);
                }

                noinline fn addHolders(self: *Self, peptides: []Merged) void {
                    const starts = self.parts.starts.items;
                    const places = self.places;
                    var holders: u64 = 0;
                    for (peptides, 0..) |*peptide, index| {
                        if (index > 0 and !self.samePeptide(&peptides[index - 1], peptide)) {
                            self.endHolders(holders);
                            holders = 0;
                        }
                        var own = InputParts.holderAt(starts, places[peptide.from] & PLACE_MASK);
                        for (places[peptide.from + 1 .. peptide.to]) |placed| own |= InputParts.holderAt(starts, placed & PLACE_MASK);
                        peptide.holders = own;
                        holders |= own;
                    }
                    if (holders != 0) self.endHolders(holders);
                }

                fn restAlike(self: *const Self, a: *const Merged, b: *const Merged) bool {
                    if (a.len != b.len) return false;
                    var offset: usize = LETTERS;
                    while (offset < a.len) : (offset += LETTERS) {
                        const x = lettersFrom(self.stream, self.places[a.from] & PLACE_MASK, a.len, offset);
                        const y = lettersFrom(self.stream, self.places[b.from] & PLACE_MASK, b.len, offset);
                        if (foldedKey(x) != foldedKey(y)) return false;
                    }
                    return true;
                }

                inline fn endHolders(self: *Self, holders: u64) void {
                    if (holders < self.by_holders.len) self.by_holders[@intCast(holders)] += 1 else self.tally.?.add(self.parts, holders, 1);
                }

                fn finish(self: *Self) Built {
                    if (self.tally) |*tally| for (self.by_holders[1..], 1..) |peptides, holders| {
                        if (peptides > 0) tally.add(self.parts, holders, peptides);
                    };
                    self.space.keep(&self.tally);
                    return self.built;
                }

                inline fn addPeptide(self: *Self, peptides: *usize, folded: Key, len: usize, from: usize, to: usize, base: u64) !void {
                    const place = self.places[from];
                    const letters = self.sumPeptide(folded, place, len);
                    if (letters.mass != base) return error.PlanMismatch;
                    const times: u64 = to - from;
                    var peptide: Merged = .{ .folded = folded, .forms = 0, .slots = letters.slots, .signature = letters.slots, .from = @intCast(from), .to = @intCast(to), .len = @intCast(len), .ends = 1 };
                    if (self.space.anywhere_only) {
                        const found = try self.formsOf(&peptide, base);
                        if (found.count == 0) return;
                        peptide.forms = found.count;
                        self.built.occurrences += times;
                        self.built.peptidoforms = try plus(self.built.peptidoforms, std.math.mul(u64, found.count, times) catch return error.CounterOverflow);
                    } else {
                        var at_ends: [4]u64 = @splat(0);
                        if (self.space.ends_used == 0) at_ends[0] = times else for (self.places[from..to]) |each| at_ends[each >> OUTER_SHIFT & self.space.ends_used] += 1;
                        peptide.ends = 0;
                        for (at_ends, 0..) |spans, ends| peptide.ends |= @as(u8, @intFromBool(spans > 0)) << @intCast(ends);
                        peptide.signature = self.signatureOf(&peptide, place, len);
                        const found = try self.formsOf(&peptide, base);
                        if (found.count == 0) return;
                        peptide.forms = found.count;
                        for (at_ends, found.by_ends) |spans, forms| {
                            if (spans == 0 or forms == 0) continue;
                            self.built.occurrences += spans;
                            self.built.peptidoforms = try plus(self.built.peptidoforms, std.math.mul(u64, forms, spans) catch return error.CounterOverflow);
                        }
                    }
                    self.built.targets = try plus(self.built.targets, peptide.forms);
                    self.merged[peptides.*] = peptide;
                    peptides.* += 1;
                }

                inline fn signatureOf(self: *const Self, peptide: *const Merged, place: u64, len: usize) u64 {
                    const slots = peptide.slots;
                    const counts = (slots & 63) | (slots >> 16 & 63) << 6 | (slots >> 32 & 63) << 12 | (slots >> 48) << 18;
                    const first = self.tables.edges.first[@intCast(at(self.stream, place, 1) >> TOP)];
                    const last = self.tables.edges.last[@intCast(at(self.stream, place + len - 1, 1) >> TOP)];
                    const alone: u64 = @intFromBool(len == 1);
                    return counts | @as(u64, peptide.ends) << 24 | @as(u64, first) << 28 | @as(u64, last) << 33 | alone << 38;
                }

                fn addDecoys(self: *Self, peptides: []Merged) !void {
                    if (peptides.len == 1) {
                        const peptide = &peptides[0];
                        self.built.decoys = try plus(self.built.decoys, peptide.forms);
                        if (self.decoyStart(peptide) == @as(u32, @intCast(peptide.folded >> HEAD_SHIFT))) try self.addDecoy(peptides, peptide);
                        return;
                    }
                    const words = std.math.ceilPowerOfTwoAssert(usize, peptides.len / 4 + 1);
                    const shift: u5 = @intCast(32 - 6 - @as(u7, @ctz(words)));
                    const filter = self.filter[0..words];
                    for (filter) |*word| word.* = 0;
                    for (peptides) |*peptide| {
                        const bit = mixed(@intCast(peptide.folded >> HEAD_SHIFT)) >> shift;
                        filter[bit >> 6] |= @as(u64, 1) << @intCast(bit & 63);
                    }
                    for (peptides) |*peptide| {
                        self.built.decoys = try plus(self.built.decoys, peptide.forms);
                        const bit = mixed(self.decoyStart(peptide)) >> shift;
                        if (filter[bit >> 6] >> @intCast(bit & 63) & 1 != 0) try self.addDecoy(peptides, peptide);
                    }
                }

                const HEAD_SHIFT = 5 * (LETTERS - HEAD);

                inline fn mixed(head: u32) u32 {
                    return head *% 0x9e3779b1;
                }

                inline fn decoyStart(self: *const Self, peptide: *const Merged) u32 {
                    const len: usize = peptide.len;
                    const key = peptide.folded;
                    if (len <= HEAD + 1) return @intCast(decoyOf(key, len, self.space.kept) >> HEAD_SHIFT);
                    const kept_last: usize = @intFromBool(self.space.kept != .first);
                    const until = len - kept_last;
                    const tail: u32 = if (long and len > LETTERS)
                        @intCast(foldedKey(at(self.stream, (self.places[peptide.from] & PLACE_MASK) + until - HEAD, HEAD)) >> HEAD_SHIFT)
                    else
                        @intCast(key >> @intCast(5 * (LETTERS - until)) & (1 << 5 * HEAD) - 1);
                    const back = (tail & 31) << 15 | (tail >> 5 & 31) << 10 | (tail >> 10 & 31) << 5 | tail >> 15;
                    if (self.space.kept == .last) return back;
                    return @as(u32, @intCast(key >> TOP)) << 15 | back >> 5;
                }

                noinline fn addDecoy(self: *Self, peptides: []const Merged, peptide: *Merged) !void {
                    const wanted = if (long and peptide.len > LETTERS)
                        foldedKey(longDecoyStart(self.stream, self.places[peptide.from] & PLACE_MASK, peptide.len, self.space.kept))
                    else
                        decoyOf(peptide.folded, peptide.len, self.space.kept);
                    if (!self.isTarget(peptides, peptide, wanted)) return;
                    peptide.collision = true;
                    self.built.collisions = try plus(self.built.collisions, peptide.forms);
                }

                noinline fn isTarget(self: *const Self, peptides: []const Merged, peptide: *const Merged, wanted: Key) bool {
                    var low: usize = 0;
                    var high = peptides.len;
                    while (low < high) {
                        const middle = low + (high - low) / 2;
                        if (peptides[middle].folded < wanted) low = middle + 1 else high = middle;
                    }
                    if (low == peptides.len or peptides[low].folded != wanted) return false;
                    const il = self.space.policy == .il;
                    if (il and peptide.len <= LETTERS and !long) return true;
                    var letters: [3][LONGEST]u8 = undefined;
                    const len: usize = peptide.len;
                    spell(self.stream, self.places[peptide.from], letters[0][0..len]);
                    decoy.peptideDecoy(letters[1][0..len], letters[0][0..len], self.space.kept);
                    while (low < peptides.len and peptides[low].folded == wanted) : (low += 1) {
                        if (peptides[low].len != len) continue;
                        spell(self.stream, self.places[peptides[low].from], letters[2][0..len]);
                        const same = for (letters[1][0..len], letters[2][0..len]) |a, b| {
                            if (a != b and !(il and fasta.foldLetter(a) == fasta.foldLetter(b))) break false;
                        } else true;
                        if (same) return true;
                    }
                    return false;
                }

                inline fn writeMass(self: *Self, peptides: []const Merged, base: u64) !void {
                    var tallies: [TALLIES]Tally = undefined;
                    var used: usize = 0;
                    if (peptides.len == 1) {
                        try self.writePeptide(&peptides[0], base);
                        return self.addForms(&.{ .peptide = &peptides[0], .peptides = 1, .residues = peptides[0].len }, base);
                    }
                    for (peptides) |*peptide| {
                        try self.writePeptide(peptide, base);
                        const tally = for (tallies[0..used]) |*tally| {
                            if (tally.peptide.signature == peptide.signature) break tally;
                        } else blk: {
                            if (used == TALLIES) {
                                for (&tallies) |*tally| try self.addForms(tally, base);
                                used = 0;
                            }
                            tallies[used] = .{ .peptide = peptide };
                            used += 1;
                            break :blk &tallies[used - 1];
                        };
                        tally.peptides += 1;
                        tally.residues += peptide.len;
                    }
                    for (tallies[0..used]) |*tally| try self.addForms(tally, base);
                }

                inline fn writePeptide(self: *Self, peptide: *const Merged, base: u64) !void {
                    const file = self.sink.file;
                    const spans = self.places[peptide.from..peptide.to];
                    var outer: u8 = 0;
                    for (spans) |placed| outer |= @intCast(placed >> OUTER_SHIFT);
                    const first = spans[0] & PLACE_MASK;
                    try file.packedRow(.{
                        .mass = base,
                        .place = first,
                        .len = peptide.len,
                        .flags = @bitCast(RowFlags{
                            .ends = @intCast(peptide.ends),
                            .collision = peptide.collision,
                            .repeated = spans.len > 1,
                            .starts_protein = outer & 1 != 0,
                            .ends_protein = outer & 2 != 0,
                        }),
                        .sources = self.sourcesOf(peptide),
                        .missed = self.sites.?.missed(first, peptide.len),
                        .slots = peptide.slots,
                        .forms = peptide.forms,
                    });
                    for (spans[1..]) |placed| try file.packedRepeat(placed & PLACE_MASK);
                }

                fn addForms(self: *Self, tally: *const Tally, base: u64) !void {
                    const file = self.sink.file;
                    if (file.replaying) return;
                    const space = self.space;
                    const signature = tally.peptide.signature;
                    const kept = &self.tables.forms[formsAt(signature)];
                    if (kept.signature == signature and kept.leaves <= MAX_LEAVES and base >= kept.low and base <= kept.high) {
                        for (kept.deltas[0..kept.leaves], kept.each[0..kept.leaves]) |delta, forms| {
                            const reached = base +% @as(u64, @bitCast(delta));
                            try file.form_bins.add(file.allocator, reached, forms * tally.peptides, forms * tally.residues);
                        }
                        return;
                    }
                    for (try self.leavesOf(tally.peptide)) |*leaf| {
                        const reached = @as(i128, base) + leaf.delta;
                        if (reached <= 0 or reached < space.entry_min or reached > space.entry_max) continue;
                        try file.form_bins.add(file.allocator, @intCast(reached), leaf.admitted() *| tally.peptides, leaf.admitted() *| tally.residues);
                    }
                }

                inline fn plus(sum: u64, more: u64) error{CounterOverflow}!u64 {
                    return std.math.add(u64, sum, more) catch error.CounterOverflow;
                }

                inline fn sumPeptide(self: *const Self, folded: Key, place: u64, len: usize) LetterSums {
                    var sum = self.sumLetters(if (self.alike) folded else at(self.stream, place, @min(len, LETTERS)));
                    sum.mass += mass.WATER;
                    if (long) {
                        var offset: usize = LETTERS;
                        while (offset < len) : (offset += LETTERS) {
                            const more = self.sumLetters(lettersFrom(self.stream, place, len, offset));
                            sum.mass += more.mass;
                            sum.slots += more.slots;
                        }
                    }
                    return sum;
                }

                inline fn sumLetters(self: *const Self, key: Key) LetterSums {
                    var sum: LetterSums = .{};
                    comptime var index = 0;
                    inline while (index < LETTERS) : (index += 2) {
                        const two = if (index + 1 < LETTERS) key >> (TOP - 5 - 5 * index) else key << 5;
                        const pair = &self.tables.two_letters[@as(usize, @intCast(two & 1023))];
                        sum.mass += pair.mass;
                        sum.slots += pair.slots;
                    }
                    return sum;
                }

                inline fn formsAt(signature: u64) usize {
                    return @intCast(signature *% 0x9e3779b97f4a7c15 >> 54);
                }

                inline fn formsOf(self: *Self, peptide: *const Merged, base: u64) !*const Forms {
                    const kept = &self.tables.forms[formsAt(peptide.signature)];
                    if (kept.signature == peptide.signature and base >= kept.low and base <= kept.high) return kept;
                    return self.formsAnew(peptide, base);
                }

                noinline fn formsAnew(self: *Self, peptide: *const Merged, base: u64) !*const Forms {
                    const space = self.space;
                    const leaves = try self.leavesOf(peptide);
                    var found: Forms = .{ .signature = peptide.signature, .low = base, .high = base };
                    for (leaves) |leaf| {
                        const reached = @as(i128, base) + leaf.delta;
                        if (reached <= 0 or reached < space.entry_min or reached > space.entry_max) continue;
                        found.count = try plus(found.count, leaf.forms);
                        for (&found.by_ends, leaf.by_ends) |*sum, forms| sum.* = try plus(sum.*, forms);
                    }
                    const bounds = space.modifications.deltaBounds();
                    const low = space.entry_min +| bounds.down;
                    const high = space.entry_max -| bounds.up;
                    if (base >= low and base <= high) {
                        found.low = low;
                        found.high = high;
                        if (leaves.len <= MAX_LEAVES) {
                            found.leaves = for (leaves, 0..) |*leaf, index| {
                                found.deltas[index] = leaf.delta;
                                found.each[index] = std.math.cast(u32, leaf.admitted()) orelse break MAX_LEAVES + 1;
                            } else leaves.len;
                        }
                    }
                    const kept = &self.tables.forms[formsAt(peptide.signature)];
                    kept.* = found;
                    return kept;
                }

                fn leavesOf(self: *Self, peptide: *const Merged) ![]const Leaf {
                    const range = self.learned.get(peptide.signature) orelse try self.learn(peptide);
                    return self.leaves.items[range[0]..][0..range[1]];
                }

                noinline fn learn(self: *Self, peptide: *const Merged) ![2]u32 {
                    const allocator = self.space.allocator;
                    if (self.leaves.items.len >= MAX_LEARNED) {
                        self.leaves.clearRetainingCapacity();
                        self.learned.clearRetainingCapacity();
                        @memset(&self.tables.forms, .{});
                    }
                    const from = self.leaves.items.len;
                    if (self.space.anywhere_only) {
                        const found = (try self.known.leavesOf(allocator, &self.placer, peptide.slots)) orelse blk: {
                            self.known.forget();
                            break :blk (try self.known.leavesOf(allocator, &self.placer, peptide.slots)) orelse return error.PlanMismatch;
                        };
                        for (found) |leaf| {
                            const forms = std.math.cast(u64, leaf.forms) orelse return error.CounterOverflow;
                            try self.leaves.append(allocator, .{ .delta = @intCast(leaf.delta), .forms = forms, .by_ends = .{ forms, 0, 0, 0 } });
                        }
                    } else try self.placeForms(peptide);
                    const range = [2]u32{ @intCast(from), @intCast(self.leaves.items.len - from) };
                    try self.learned.put(allocator, peptide.signature, range);
                    return range;
                }

                fn placeForms(self: *Self, peptide: *const Merged) !void {
                    const allocator = self.space.allocator;
                    var residues: [LONGEST]u8 = undefined;
                    spell(self.stream, self.places[peptide.from], residues[0..peptide.len]);
                    self.collected.clearRetainingCapacity();
                    const Gather = struct {
                        masses: *Self,
                        ends: u8,
                        pub fn form(gather: *@This(), placer: *mods.Placer, delta: mass.Delta) !void {
                            if (gather.masses.collected.items.len == MAX_COLLECTED) return error.TooCrowded;
                            try gather.masses.collected.append(gather.masses.space.allocator, .{ .delta = delta, .ends = gather.ends, .placement = placer.placement().* });
                        }
                    };
                    for (0..4) |ends| {
                        if (peptide.ends >> @intCast(ends) & 1 == 0) continue;
                        try self.placer.selectPeptide(residues[0..peptide.len], ends & 1 != 0, ends & 2 != 0);
                        var gather = Gather{ .masses = self, .ends = @intCast(ends) };
                        try self.placer.forEach(&gather);
                    }
                    std.sort.pdq(Collected, self.collected.items, {}, struct {
                        fn before(_: void, a: Collected, b: Collected) bool {
                            if (a.delta != b.delta) return a.delta < b.delta;
                            return mods.Placement.order(&a.placement, &b.placement) == .lt;
                        }
                    }.before);
                    for (self.collected.items, 0..) |*found, index| {
                        const before_it = if (index > 0) &self.collected.items[index - 1] else null;
                        if (before_it == null or before_it.?.delta != found.delta) try self.leaves.append(allocator, .{ .delta = found.delta, .forms = 0 });
                        const leaf = &self.leaves.items[self.leaves.items.len - 1];
                        leaf.by_ends[found.ends] += 1;
                        if (before_it == null or before_it.?.delta != found.delta or mods.Placement.order(&before_it.?.placement, &found.placement) != .eq) leaf.forms += 1;
                    }
                }

                fn sortMasses(items: []Lettered, spare_room: []Lettered) void {
                    if (items.len <= 16) return insertBy("rest", items);
                    var low = items[0].rest;
                    var high = low;
                    for (items) |*item| {
                        low = @min(low, item.rest);
                        high = @max(high, item.rest);
                    }
                    if (low == high) return;
                    const digit_bits: u6 = if (items.len > 1024) 11 else 8;
                    const down: u5 = @intCast((32 - @clz(high - low)) -| digit_bits);
                    var counts: [1 << 11]u32 = undefined;
                    const heads = counts[0 .. @as(usize, 1) << @intCast(digit_bits)];
                    clearHeads(heads);
                    for (items) |*item| heads[(item.rest - low) >> down] += 1;
                    var sum: u32 = 0;
                    for (heads) |*head| {
                        const here = head.*;
                        head.* = sum;
                        sum += here;
                    }
                    const spare = spare_room[0..items.len];
                    for (items) |*item| {
                        const head = &heads[(item.rest - low) >> down];
                        spare[head.*] = item.*;
                        head.* += 1;
                    }
                    @memcpy(items, spare);
                    if (down == 0) return;
                    var from: usize = 0;
                    for (heads) |to| {
                        const part = items[from..to];
                        if (part.len > 64) sortMasses(part, spare_room) else insertBy("rest", part);
                        from = to;
                    }
                }

                inline fn insertBy(comptime key: []const u8, items: []Lettered) void {
                    if (items.len < 2) return;
                    for (1..items.len) |index| {
                        const item = items[index];
                        if (@field(items[index - 1], key) <= @field(item, key)) continue;
                        var to = index;
                        while (to > 0 and @field(items[to - 1], key) > @field(item, key)) : (to -= 1) items[to] = items[to - 1];
                        items[to] = item;
                    }
                }

                fn sort(self: *Self, items: []Lettered) void {
                    if (items.len <= 24) return insertBy("folded", items);
                    if (items.len <= 256) self.bucket(1, items) else self.bucket(2, items);
                }

                inline fn bucket(self: *Self, comptime letters: usize, items: []Lettered) void {
                    var heads: [1 << 5 * letters]u32 = undefined;
                    clearHeads(&heads);
                    const shift = 5 * (LETTERS - letters);
                    for (items) |item| heads[@intCast(item.folded >> shift)] += 1;
                    var sum: u32 = 0;
                    for (&heads) |*head| {
                        const here = head.*;
                        head.* = sum;
                        sum += here;
                    }
                    const spare = self.spare[0..items.len];
                    for (items) |item| {
                        const head = &heads[@intCast(item.folded >> shift)];
                        spare[head.*] = item;
                        head.* += 1;
                    }
                    @memcpy(items, spare);
                    var from: usize = 0;
                    for (heads) |to| {
                        if (to - from > 48) std.sort.pdq(Lettered, items[from..to], {}, before) else insertBy("folded", items[from..to]);
                        from = to;
                    }
                }

                fn before(_: void, a: Lettered, b: Lettered) bool {
                    return a.folded < b.folded;
                }
            };
        }
    };
}

inline fn clearHeads(heads: []u32) void {
    const lanes = 16;
    std.debug.assert(heads.len % lanes == 0);
    var at: usize = 0;
    while (at < heads.len) : (at += lanes) {
        heads[at..][0..lanes].* = @as(@Vector(lanes, u32), @splat(0));
        asm volatile ("" ::: .{ .memory = true });
    }
}

// --- The space job ---

pub const Format = union(enum) {
    tsv,
    count,
    plan,
    mzpithos: mzpithos.Sink,

    pub const Name = std.meta.Tag(Format);
};

pub const Request = struct {
    inputs: *const streams.Inputs,
    definition: *const Definition,
    decoys: ?definition.Decoys.Method = null,
    identity: ?overlap.Policy = null,
    format: Format = .tsv,
    scratch: *spill.Scratch,
    holdings: ?*?Holdings = null,
};

pub const Summary = union(enum) { plan: Plan, built: Built, file: Written };

pub fn run(allocator: std.mem.Allocator, io: std.Io, request: Request, writer: *std.Io.Writer, failure: *Failure) !Summary {
    return runJob(allocator, io, request, writer, failure) catch |err| {
        if (err == error.ScratchFailed) request.scratch.describe(failure);
        return err;
    };
}

fn runJob(allocator: std.mem.Allocator, io: std.Io, request: Request, writer: *std.Io.Writer, failure: *Failure) !Summary {
    const job_inputs = request.inputs;
    if (job_inputs.standardInputCount() > 1) return error.RepeatedStandardInput;
    const given = request.definition;
    if ((request.decoys != null and given.decoys != null) or (request.identity != null and given.identity != null)) return error.StatedInDefinition;
    var set = given.*;
    try set.fill(if (request.decoys) |method| .{ .method = method } else DEFAULT_DECOYS, request.identity orelse DEFAULT_IDENTITY);
    if (set.decoys.?.method != .none) {
        for (job_inputs.items()) |input| {
            if (input.role == .decoy) return error.DecoyInputWithDecoys;
        }
    }
    var built = try Space.init(allocator, &set, request.scratch);
    defer built.deinit();
    var file: ?FileWriter = null;
    defer if (file) |*started| started.deinit();
    errdefer if (file) |*started| if (started.cause) |cause| {
        failure.* = .{ .cause = cause };
    };
    if (request.format == .mzpithos) file = try FileWriter.init(allocator, request.format.mzpithos, request.scratch, &set);
    if (file) |*started| built.file = started;
    for (job_inputs.items(), 0..) |input, index| {
        var opened = try if (file == null) streams.open(allocator, io, job_inputs, index, .strict, null, failure) else streams.openHashed(allocator, io, job_inputs, index, failure);
        defer opened.deinit();
        built.add(&opened.reader, input.role) catch |err| {
            failure.* = opened.stopped(err == error.RecordTooLarge or err == error.SpaceTooLarge);
            return err;
        };
        if (built.file) |started| try started.input(input.role, opened.contentHash() orelse return error.PlanMismatch);
    }
    const summary = writeOutput(&built, request.format, job_inputs, writer) catch |err| {
        if (built.stopped) |index| {
            const stored = built.record(index) catch return err;
            failure.* = .{ .path = job_inputs.items()[stored.input].path, .record = stored.ordinal, .identifier = .init(stored.identifier) };
        }
        return err;
    };
    if (request.holdings) |wanted| wanted.* = if (built.holdings()) |held| try held.clone(allocator) else null;
    return summary;
}

fn writeOutput(built: *Space, format: Format, inputs: *const streams.Inputs, writer: *std.Io.Writer) !Summary {
    if (built.file) |file| return .{ .file = try built.writeFile(file) };
    if (format == .plan) {
        const planned = try built.plan();
        try writeCounts(writer, planned, built.definition);
        return .{ .plan = planned };
    }
    if (format == .count) {
        const totals = try built.counts();
        try writeCounts(writer, totals, built.definition);
        if (built.holdings()) |held| try writeHoldings(writer, &held, inputs);
        return .{ .built = totals };
    }
    var entries = try built.iterator();
    defer entries.deinit();
    try writeTable(&entries, writer);
    return .{ .built = try entries.finish() };
}

fn writeCounts(writer: *std.Io.Writer, counts: anytype, set: *const Definition) !void {
    try writeCountFields(writer, counts, set);
    try writer.writeByte('\n');
}

fn writeCountFields(writer: *std.Io.Writer, counts: anytype, set: *const Definition) !void {
    try writer.print("records={d}\tresidues={d}\toccurrences={d}\tskipped={d}\tpeptidoforms={d}", .{
        counts.records, counts.residues, counts.occurrences, counts.skipped, counts.peptidoforms,
    });
    if (set.ambiguity == .reject) try writer.print("\trejected={d}", .{counts.rejected});
    if (@TypeOf(counts) == Built) try writer.print("\ttargets={d}\tdecoys={d}\tcollisions={d}", .{ counts.targets, counts.decoys, counts.collisions });
}

pub fn writeFileLine(writer: *std.Io.Writer, written: Written, set: *const Definition) std.Io.Writer.Error!void {
    try writeCountFields(writer, written.built, set);
    try writer.print("\tidentity={x:0>16}\n", .{written.identity});
}

pub fn writeHoldings(writer: *std.Io.Writer, holdings: *const Holdings, inputs: *const streams.Inputs) std.Io.Writer.Error!void {
    var roles: std.EnumSet(fasta.Role) = .{};
    for (inputs.items(), 0..) |input, index| {
        const held = holdings.inputs[index];
        try writer.print("input={d}\trole={s}\tpeptides={d}\tonly={d}\tpath=", .{ index, @tagName(input.role), held.peptides, held.only });
        try writePath(input.path, writer);
        try writer.writeByte('\n');
        roles.insert(input.role);
    }
    var each = roles.iterator();
    while (each.next()) |role| {
        const held = holdings.roles.get(role);
        try writer.print("role={s}\tpeptides={d}\tonly={d}\n", .{ @tagName(role), held.peptides, held.only });
    }
}

const TABLE_HEADER = "entry\trole\tpeptidoform\tmass\tpair\tcollision\trecords\toccurrences\tsources\tinput\trecord\tidentifier\tstart\tend\n";

fn writeTable(entries: *Iterator, writer: *std.Io.Writer) !void {
    var rows = TableRows{ .built = entries.space, .writer = writer };
    var last: ?Occurrences = null;
    while (try entries.next()) |entry| {
        if (last == null) try writeTableHead(entries.space, writer);
        if (last == null or !last.?.same(entry.occurrences)) {
            last = entry.occurrences;
            rows.hold(entry.occurrences.spread(), entry.occurrences.len());
        }
        try rows.write(entry);
    }
    if (last == null) try writeTableHead(entries.space, writer);
}

const TableRows = struct {
    built: *const Space,
    writer: *std.Io.Writer,
    spread: Spread = undefined,
    occurrences: usize = 0,
    tail: [TAIL_CAPACITY]u8 = undefined,
    tail_len: ?usize = null,

    fn hold(self: *TableRows, spread: Spread, occurrences: usize) void {
        self.spread = spread;
        self.occurrences = occurrences;
        self.tail_len = if (TAIL_FIELDS_BYTES + spread.holder.identifier.len <= self.tail.len) renderTail(spread, occurrences, &self.tail) else null;
    }

    fn write(self: *TableRows, entry: anytype) !void {
        if (self.tail_len) |len| {
            const bound = HEAD_FIELDS_BYTES + mods.peptidoformBound(self.built.modifications, entry.residues.len) + len;
            if (bound <= self.writer.buffer.len) {
                return self.writer.advance(renderRow(self.built, entry, self.tail[0..len], try self.writer.writableSliceGreedy(bound)));
            }
        }
        try writeRow(self.built, entry, self.spread, self.occurrences, self.writer);
    }
};

fn writeTableHead(built: *const Space, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try definition.writeLine(built.definition, writer);
    try writer.writeAll(TABLE_HEADER);
}

const HEAD_FIELDS_BYTES = 2 * tsv.MAX_DECIMAL_DIGITS + mass.MAX_DALTONS_TEXT + "\tdecoy\t".len + "\t\t".len + "\t1".len;
const TAIL_FIELDS_BYTES = 6 * tsv.MAX_DECIMAL_DIGITS + "target,contaminant,entrapment,decoy".len + "\t".len * 8 + "\n".len;
const TAIL_CAPACITY = 512;

fn renderRow(built: *const Space, entry: anytype, tail: []const u8, out: []u8) usize {
    var at = tsv.putDecimal(out, 0, entry.id);
    at = tsv.put(out, at, if (entry.side == .target) "\ttarget\t" else "\tdecoy\t");
    at += mods.renderPeptidoform(built.modifications, entry.residues, &entry.placement, out[at..]);
    out[at] = '\t';
    at += 1;
    at += mass.renderDaltons(entry.mass, out[at..]);
    out[at] = '\t';
    at += 1;
    if (entry.pair) |pair| at = tsv.putDecimal(out, at, pair);
    at = tsv.put(out, at, if (entry.side == .target) "\t" else if (entry.collision) "\t1" else "\t0");
    return tsv.put(out, at, tail);
}

fn renderTail(spread: Spread, occurrences: usize, out: []u8) usize {
    out[0] = '\t';
    var at = tsv.putDecimal(out, 1, spread.records);
    out[at] = '\t';
    at = tsv.putDecimal(out, at + 1, occurrences);
    out[at] = '\t';
    at = tsv.put(out, at + 1, SOURCE_TEXT[spread.sources.bits.mask]);
    const holder = spread.holder;
    out[at] = '\t';
    at = tsv.putDecimal(out, at + 1, holder.input);
    out[at] = '\t';
    at = tsv.putDecimal(out, at + 1, holder.ordinal);
    out[at] = '\t';
    at = tsv.put(out, at + 1, holder.identifier);
    out[at] = '\t';
    at = tsv.putDecimal(out, at + 1, spread.first.start);
    out[at] = '\t';
    at = tsv.putDecimal(out, at + 1, spread.first.end);
    out[at] = '\n';
    return at + 1;
}

const SOURCE_TEXT = blk: {
    const roles = std.enums.values(fasta.Role);
    var texts: [1 << roles.len][]const u8 = undefined;
    for (&texts, 0..) |*text, mask| {
        var joined: []const u8 = "";
        for (roles) |role| {
            var set: std.EnumSet(fasta.Role) = .{};
            set.bits.mask = mask;
            if (!set.contains(role)) continue;
            joined = if (joined.len == 0) @tagName(role) else joined ++ "," ++ @tagName(role);
        }
        text.* = joined;
    }
    break :blk texts;
};

fn writeRow(built: *const Space, entry: anytype, spread: Spread, occurrences: usize, writer: *std.Io.Writer) !void {
    try tsv.writeNumber(writer, entry.id);
    try writer.writeAll(if (entry.side == .target) "\ttarget\t" else "\tdecoy\t");
    try mods.writePeptidoform(built.modifications, entry.residues, &entry.placement, writer);
    try writer.writeByte('\t');
    try mass.formatDaltons(entry.mass, writer);
    try writer.writeByte('\t');
    if (entry.pair) |pair| try tsv.writeNumber(writer, pair);
    try writer.writeAll(if (entry.side == .target) "\t" else if (entry.collision) "\t1" else "\t0");
    try writer.writeByte('\t');
    try tsv.writeNumber(writer, spread.records);
    try writer.writeByte('\t');
    try tsv.writeNumber(writer, occurrences);
    try writer.writeByte('\t');
    try writer.writeAll(SOURCE_TEXT[spread.sources.bits.mask]);
    const holder = spread.holder;
    try writer.writeByte('\t');
    try tsv.writeNumber(writer, holder.input);
    try writer.writeByte('\t');
    try tsv.writeNumber(writer, holder.ordinal);
    try writer.writeByte('\t');
    try writer.writeAll(holder.identifier);
    try writer.writeByte('\t');
    try tsv.writeNumber(writer, spread.first.start);
    try writer.writeByte('\t');
    try tsv.writeNumber(writer, spread.first.end);
    try writer.writeByte('\n');
}

// --- File ---

pub const FILE_KIND = "zpx.space";
pub const FILE_KIND_VERSION: u32 = 3;
pub const FILE_KIND_VERSION_WIDE: u32 = 4;
const FILE_SECTIONS = 21;
const COLUMN_BATCH = 64 << 10;
const COLUMN_LOG = 4 << 10;
const BUCKET_ROWS = 512;
const META_FIELDS = 18;
const ROW_FIXED = 12;
const MAX_BUCKET_SHIFT = 32;
const FORM_SHIFT = 20;
const FORM_BINS = 1 << 14;

const FormBins = struct {
    shift: u6 = FORM_SHIFT,
    first: u64 = 0,
    bins: std.ArrayList(Bin) = .empty,

    const Bin = struct { forms: u64 = 0, residues: u64 = 0 };

    fn deinit(self: *FormBins, allocator: std.mem.Allocator) void {
        self.bins.deinit(allocator);
    }

    inline fn add(self: *FormBins, allocator: std.mem.Allocator, form_mass: u64, forms: u64, residues: u64) !void {
        const bin = form_mass >> self.shift;
        if (bin -% self.first < self.bins.items.len) {
            const at = &self.bins.items[@intCast(bin - self.first)];
            at.forms +|= forms;
            at.residues +|= residues;
            return;
        }
        return self.grow(allocator, form_mass, forms, residues);
    }

    noinline fn grow(self: *FormBins, allocator: std.mem.Allocator, form_mass: u64, forms: u64, residues: u64) !void {
        var bin = form_mass >> self.shift;
        if (self.bins.items.len == 0) self.first = bin;
        while (@max(self.first + self.bins.items.len, bin + 1) - @min(self.first, bin) > FORM_BINS) {
            self.coarsen();
            bin >>= 1;
        }
        if (bin < self.first) {
            const missing: usize = @intCast(self.first - bin);
            const kept = self.bins.items.len;
            try self.bins.resize(allocator, kept + missing);
            std.mem.copyBackwards(Bin, self.bins.items[missing..], self.bins.items[0..kept]);
            @memset(self.bins.items[0..missing], .{});
            self.first = bin;
        }
        while (self.first + self.bins.items.len <= bin) try self.bins.append(allocator, .{});
        const at = &self.bins.items[@intCast(bin - self.first)];
        at.forms +|= forms;
        at.residues +|= residues;
    }

    fn coarsen(self: *FormBins) void {
        const items = self.bins.items;
        const first = self.first >> 1;
        var into: usize = 0;
        var sum: Bin = .{};
        for (items, 0..) |value, at| {
            const target: usize = @intCast(((self.first + at) >> 1) - first);
            if (target != into) {
                items[into] = sum;
                sum = .{};
                into = target;
            }
            sum.forms +|= value.forms;
            sum.residues +|= value.residues;
        }
        items[into] = sum;
        self.bins.items.len = into + 1;
        self.first = first;
        self.shift += 1;
    }
};

pub const FileError = spill.Error || error{ SpaceFileTooLarge, PlanMismatch, WriteFailed };

pub const Written = struct { built: Built, identity: u64 };

const Column = struct {
    log: spill.Log,
    batch: []u8,
    used: usize = 0,

    fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) !Column {
        var log = try spill.Log.init(allocator, scratch, COLUMN_LOG);
        errdefer log.deinit();
        return .{ .log = log, .batch = try allocator.alloc(u8, COLUMN_BATCH) };
    }

    fn deinit(self: *Column, allocator: std.mem.Allocator) void {
        self.log.deinit();
        allocator.free(self.batch);
    }

    inline fn put(self: *Column, comptime T: type, value: T) spill.Error!void {
        if (self.used + @sizeOf(T) > self.batch.len) try self.flush();
        std.mem.writeInt(T, self.batch[self.used..][0..@sizeOf(T)], value, .little);
        self.used += @sizeOf(T);
    }

    inline fn words(self: *Column, low: u64, high: u64, count: usize) spill.Error!void {
        std.debug.assert(count <= 16);
        if (self.used + 16 > self.batch.len) try self.flush();
        std.mem.writeInt(u64, self.batch[self.used..][0..8], low, .little);
        std.mem.writeInt(u64, self.batch[self.used..][8..16], high, .little);
        self.used += count;
    }

    fn bytes(self: *Column, data: []const u8) spill.Error!void {
        if (self.used + data.len > self.batch.len) try self.flush();
        if (data.len > self.batch.len) return self.log.append(data);
        @memcpy(self.batch[self.used..][0..data.len], data);
        self.used += data.len;
    }

    fn len(self: *const Column) u64 {
        return self.log.len + self.used;
    }

    fn flush(self: *Column) spill.Error!void {
        if (self.used == 0) return;
        try self.log.append(self.batch[0..self.used]);
        self.used = 0;
    }
};

const ColumnName = enum { identifiers, identifier_ends, record_inputs, ordinals, descriptions, description_ends, masses, rows, missed, repeat_rows, repeat_starts };

const RECORD_ROLE: u8 = 3;
const RECORD_INITIATOR: u8 = 0x80;

const RowFlags = packed struct(u8) { ends: u4, collision: bool, repeated: bool, starts_protein: bool, ends_protein: bool };

const SiteColumns = struct {
    count: u8 = 0,
    column_of: [mods.MAX_DECLARATIONS]u8 = @splat(0),
    letters: [26]u32 = @splat(0),
    lanes: [256]u64 = @splat(0),

    const LANES = 8;

    fn of(plan: *const mods.Plan) SiteColumns {
        var result: SiteColumns = .{ .letters = plan.variable_residue[0] };
        var taken: u32 = 0;
        for (result.letters) |mask| taken |= mask;
        for (0..plan.variable_count) |entry| {
            if ((taken >> @intCast(entry)) & 1 == 0) continue;
            result.column_of[entry] = result.count;
            result.count += 1;
        }
        if (result.count <= LANES) for (result.letters, 'A'..) |letter_mask, letter| {
            var mask = letter_mask;
            while (mask != 0) : (mask &= mask - 1) result.lanes[letter] |= @as(u64, 1) << @intCast(8 * @as(u32, result.column_of[@ctz(mask)]));
        };
        return result;
    }

    fn inLanes(self: *const SiteColumns, residues: usize) bool {
        return self.count <= LANES and residues <= std.math.maxInt(u8);
    }

    fn laneSum(self: *const SiteColumns, residues: []const u8) u64 {
        std.debug.assert(self.inLanes(residues.len));
        var sum: u64 = 0;
        for (residues) |letter| sum += self.lanes[letter];
        return sum;
    }

    fn groupSum(self: *const SiteColumns, groups: *const mods.LetterGroups, slots: u64) u64 {
        var sum: u64 = 0;
        for (groups.letters[0..groups.count], 0..) |members, at| sum += ((slots >> @intCast(16 * at)) & 0xffff) * self.lanes['A' + @as(u8, @ctz(members))];
        return sum;
    }

    fn tally(self: *const SiteColumns, residues: []const u8, out: []u8) void {
        @memset(out, 0);
        for (residues) |letter| {
            if (letter < 'A' or letter > 'Z') continue;
            var mask = self.letters[letter - 'A'];
            while (mask != 0) : (mask &= mask - 1) {
                const column = self.column_of[@ctz(mask)];
                out[column] +|= 1;
            }
        }
    }
};

const RecordStarts = struct {
    lows: std.ArrayList(u32) = .empty,
    rises: std.ArrayList(u32) = .empty,

    fn deinit(self: *RecordStarts, allocator: std.mem.Allocator) void {
        self.lows.deinit(allocator);
        self.rises.deinit(allocator);
    }

    fn append(self: *RecordStarts, allocator: std.mem.Allocator, start: u64) error{OutOfMemory}!void {
        while (self.rises.items.len < start >> 32) try self.rises.append(allocator, @intCast(self.lows.items.len));
        try self.lows.append(allocator, @truncate(start));
    }

    inline fn len(self: *const RecordStarts) usize {
        return self.lows.items.len;
    }

    inline fn get(self: *const RecordStarts, index: usize) u64 {
        const low = self.lows.items[index];
        const rises = self.rises.items;
        if (rises.len == 0) return low;
        var high: u64 = 0;
        while (high < rises.len and rises[@intCast(high)] <= index) high += 1;
        return high << 32 | low;
    }
};

pub const FileWriter = struct {
    allocator: std.mem.Allocator,
    frame: mzpithos.Writer,
    columns: std.EnumArray(ColumnName, Column),
    record_starts: RecordStarts = .{},
    record_roles: std.ArrayList(u8) = .empty,
    residues: u64 = 0,
    wide: bool = false,
    initiator_met: bool,
    sites: SiteColumns,
    placer: mods.Placer,
    letter_spread: mods.LetterSpread,
    window_min: u64,
    window_max: u64,
    form_bins: FormBins = .{},
    held_forms: [4]u64 = @splat(0),
    input_roles: std.ArrayList(u8) = .empty,
    input_sizes: std.ArrayList(u64) = .empty,
    input_hashes: std.ArrayList(u64) = .empty,
    rows: u64 = 0,
    repeats: u64 = 0,
    least: u64 = 0,
    most: u64 = 0,
    records_done: bool = false,
    rows_begun: bool = false,
    replaying: bool = false,
    buckets: Buckets = .{ .first = 0, .shift = 0, .count = 0 },
    firsts: std.ArrayList(u64) = .empty,
    batch: []u8 = &.{},
    used: usize = 0,
    cause: ?anyerror = null,

    pub fn init(allocator: std.mem.Allocator, sink: mzpithos.Sink, scratch: *spill.Scratch, set: *const Definition) FileError!FileWriter {
        var frame = mzpithos.Writer.init(allocator, sink, .{ .kind = FILE_KIND, .kind_version = FILE_KIND_VERSION, .section_count = FILE_SECTIONS }) catch |err| return if (err == error.OutOfMemory) error.OutOfMemory else error.PlanMismatch;
        errdefer frame.deinit();
        var columns: std.EnumArray(ColumnName, Column) = undefined;
        var made: usize = 0;
        errdefer for (columns.values[0..made]) |*column| column.deinit(allocator);
        for (&columns.values) |*column| {
            column.* = try Column.init(allocator, scratch);
            made += 1;
        }
        const window = set.mass orelse mass.Window{};
        var result: FileWriter = .{
            .allocator = allocator,
            .frame = frame,
            .columns = columns,
            .initiator_met = set.initiator_met,
            .sites = .of(&set.modifications),
            .placer = mods.Placer.init(allocator, &set.modifications),
            .letter_spread = .of(&set.modifications),
            .window_min = window.min,
            .window_max = window.max orelse std.math.maxInt(mass.Mass),
        };
        errdefer result.placer.deinit();
        var text: std.Io.Writer.Allocating = .init(allocator);
        defer text.deinit();
        definition.write(set, &text.writer) catch return error.OutOfMemory;
        try result.section("definition", .bytes, 1, .none, text.written());
        try result.begin("record.residues.bytes", .bytes, 1, .random);
        return result;
    }

    fn begin(self: *FileWriter, name: []const u8, layout: mzpithos.Layout, width: u32, hint: mzpithos.Hint) FileError!void {
        self.frame.begin(name, layout, width, hint) catch |err| return frameFailed(&self.cause, err);
    }

    fn write(self: *FileWriter, bytes: []const u8) FileError!void {
        self.frame.write(bytes) catch |err| return frameFailed(&self.cause, err);
    }

    fn end(self: *FileWriter) FileError!void {
        self.frame.end() catch |err| return frameFailed(&self.cause, err);
    }

    fn section(self: *FileWriter, name: []const u8, layout: mzpithos.Layout, width: u32, hint: mzpithos.Hint, bytes: []const u8) FileError!void {
        self.frame.section(name, layout, width, hint, bytes) catch |err| return frameFailed(&self.cause, err);
    }

    pub fn deinit(self: *FileWriter) void {
        for (&self.columns.values) |*column| column.deinit(self.allocator);
        self.placer.deinit();
        self.letter_spread.deinit(self.allocator);
        self.form_bins.deinit(self.allocator);
        self.record_starts.deinit(self.allocator);
        self.record_roles.deinit(self.allocator);
        self.input_roles.deinit(self.allocator);
        self.input_sizes.deinit(self.allocator);
        self.input_hashes.deinit(self.allocator);
        self.firsts.deinit(self.allocator);
        self.allocator.free(self.batch);
        self.frame.deinit();
    }

    fn record(self: *FileWriter, sequence: []const u8, identifier: []const u8, description: []const u8, number: u32, role: fasta.Role, input_index: u16) FileError!void {
        try self.record_starts.append(self.allocator, self.residues);
        const initiator: u8 = if (digest.initiatorStart(self.initiator_met, sequence)) RECORD_INITIATOR else 0;
        try self.record_roles.append(self.allocator, @intFromEnum(role) | initiator);
        try self.write(sequence);
        self.residues += sequence.len;
        const identifiers = self.columns.getPtr(.identifiers);
        try identifiers.bytes(identifier);
        try self.columns.getPtr(.identifier_ends).put(u64, identifiers.len());
        try self.columns.getPtr(.record_inputs).put(u16, input_index);
        try self.columns.getPtr(.ordinals).put(u32, number);
        const descriptions = self.columns.getPtr(.descriptions);
        try descriptions.bytes(description);
        try self.columns.getPtr(.description_ends).put(u64, descriptions.len());
    }

    inline fn startOf(self: *const FileWriter, record_index: usize) u64 {
        return self.record_starts.get(record_index);
    }

    fn chooseWidth(self: *FileWriter, occurrences: u64, force_wide: bool) void {
        self.wide = force_wide or self.residues > std.math.maxInt(u32) or occurrences > std.math.maxInt(u32);
    }

    pub fn input(self: *FileWriter, role: fasta.Role, content: streams.ContentHash) FileError!void {
        try self.input_roles.append(self.allocator, @intFromEnum(role));
        try self.input_sizes.append(self.allocator, content.size);
        try self.input_hashes.append(self.allocator, content.hash());
    }

    fn peptide(self: *FileWriter, found: Peptide) FileError!void {
        if ((!self.wide and self.rows == std.math.maxInt(u32)) or found.forms > std.math.maxInt(u32)) return error.SpaceFileTooLarge;
        const row = self.rows;
        var each = found.occurrences;
        const first = (try @call(.always_inline, OccurrenceIterator.next, .{&each})) orelse return error.PlanMismatch;
        var held: Held = .{};
        self.hold(first, &held);
        var repeated = false;
        while (try @call(.always_inline, OccurrenceIterator.next, .{&each})) |occurrence| {
            if (!self.wide and self.repeats == std.math.maxInt(u32)) return error.SpaceFileTooLarge;
            repeated = true;
            self.hold(occurrence, &held);
            const repeat_start = self.startOf(occurrence.record) + occurrence.start;
            if (self.wide) {
                try self.columns.getPtr(.repeat_rows).put(u64, row);
                try self.columns.getPtr(.repeat_starts).put(u64, repeat_start);
            } else {
                try self.columns.getPtr(.repeat_rows).put(u32, @intCast(row));
                try self.columns.getPtr(.repeat_starts).put(u32, @intCast(repeat_start));
            }
            self.repeats += 1;
        }
        const flags = RowFlags{
            .ends = @truncate(found.ends),
            .collision = found.collision,
            .repeated = repeated,
            .starts_protein = held.outer & 1 != 0,
            .ends_protein = held.outer & 2 != 0,
        };
        var group_slots: ?u64 = null;
        if (found.side == .target) {
            const sink = FormSink{ .writer = self, .residues = found.residues.len };
            if (self.placer.anywhere_only) {
                group_slots = try self.letter_spread.spread(self.allocator, &self.placer, found.residues, found.mass, self.window_min, self.window_max, sink);
            } else for (0..4) |ends| {
                if ((found.ends >> @intCast(ends)) & 1 == 0) continue;
                self.placer.selectPeptide(found.residues, ends & 1 != 0, ends & 2 != 0) catch |err| switch (err) {
                    error.OutOfMemory => return error.OutOfMemory,
                    error.PeptideTooLong => return error.PlanMismatch,
                };
                try self.placer.spreadWithin(found.mass, self.window_min, self.window_max, sink);
            }
        }
        try self.columns.getPtr(.masses).put(u64, found.mass);
        const start = self.startOf(first.record) + first.start;
        const rows = self.columns.getPtr(.rows);
        const low = start & std.math.maxInt(u32);
        const fixed = low | @as(u64, @as(u16, @intCast(found.residues.len))) << 32 | @as(u64, @as(u8, @bitCast(flags))) << 48 | @as(u64, held.sources) << 56;
        if (self.sites.inLanes(found.residues.len)) {
            const counts = if (group_slots) |slots| self.sites.groupSum(&self.letter_spread.groups, slots) else self.sites.laneSum(found.residues);
            try rows.words(fixed, counts, 8 + self.sites.count);
        } else {
            var row_bytes: [ROW_FIXED - 4 + mods.MAX_DECLARATIONS]u8 = undefined;
            std.mem.writeInt(u64, row_bytes[0..8], fixed, .little);
            self.sites.tally(found.residues, row_bytes[8..][0..self.sites.count]);
            try rows.bytes(row_bytes[0 .. 8 + self.sites.count]);
        }
        if (self.wide) try rows.put(u32, @intCast(start >> 32));
        try self.columns.getPtr(.missed).put(u8, found.missed);
        for (0..4) |role| {
            if ((held.sources >> @intCast(role)) & 1 != 0) self.held_forms[role] +|= found.forms;
        }
        if (self.rows == 0) self.least = found.mass;
        self.most = found.mass;
        self.rows += 1;
    }

    const Held = struct { sources: u8 = 0, outer: u8 = 0 };

    const FormSink = struct {
        writer: *FileWriter,
        residues: usize,

        pub inline fn add(self: FormSink, form_mass: u64, forms: u128) error{OutOfMemory}!void {
            const residues = std.math.cast(u64, forms *| self.residues) orelse std.math.maxInt(u64);
            const count = std.math.cast(u64, forms) orelse std.math.maxInt(u64);
            try self.writer.form_bins.add(self.writer.allocator, form_mass, count, residues);
        }
    };

    inline fn hold(self: *const FileWriter, occurrence: Occurrence, held: *Held) void {
        const stored = self.record_roles.items[occurrence.record];
        held.sources |= @as(u8, 1) << @intCast(stored & RECORD_ROLE);
        const lows = self.record_starts.lows.items;
        const record_end: u32 = if (occurrence.record + 1 < lows.len) lows[occurrence.record + 1] else @truncate(self.residues);
        const begins = digest.startsProtein(occurrence.start, stored & RECORD_INITIATOR != 0);
        const closes = lows[occurrence.record] +% @as(u32, @truncate(occurrence.end)) == record_end;
        held.outer |= @as(u8, @intFromBool(begins)) | @as(u8, @intFromBool(closes)) << 1;
    }

    fn finishRecords(self: *FileWriter, inputs: u16) FileError!void {
        if (self.records_done) return;
        self.records_done = true;
        if (self.input_roles.items.len != inputs) return error.PlanMismatch;
        try self.end();
        const read_buffer = try self.allocator.alloc(u8, COLUMN_BATCH);
        defer self.allocator.free(read_buffer);

        try self.begin("record.residues.offsets", .offsets, 8, .none);
        var used: usize = 0;
        for (0..self.record_starts.len()) |record_index| {
            if (used + 8 > read_buffer.len) {
                try self.write(read_buffer[0..used]);
                used = 0;
            }
            std.mem.writeInt(u64, read_buffer[used..][0..8], self.startOf(record_index), .little);
            used += 8;
        }
        try self.write(read_buffer[0..used]);
        try self.write(&std.mem.toBytes(std.mem.nativeToLittle(u64, self.residues)));
        try self.end();
        try self.copyColumn(.identifiers, "record.identifier.bytes", .bytes, 1, .none, read_buffer);
        try self.begin("record.identifier.offsets", .offsets, 8, .none);
        try self.write(&([_]u8{0} ** 8));
        try self.streamColumn(.identifier_ends, read_buffer);
        try self.end();
        try self.begin("record.role", .unsigned, 1, .none);
        var roles = self.record_roles.items;
        while (roles.len > 0) {
            const take = @min(roles.len, read_buffer.len);
            for (roles[0..take], read_buffer[0..take]) |stored, *out| out.* = stored & RECORD_ROLE;
            try self.write(read_buffer[0..take]);
            roles = roles[take..];
        }
        try self.end();
        try self.copyColumn(.record_inputs, "record.input", .unsigned, 2, .none, read_buffer);
        try self.copyColumn(.ordinals, "record.ordinal", .unsigned, 4, .none, read_buffer);
        try self.copyColumn(.descriptions, "record.description.bytes", .bytes, 1, .none, read_buffer);
        try self.begin("record.description.offsets", .offsets, 8, .none);
        try self.write(&([_]u8{0} ** 8));
        try self.streamColumn(.description_ends, read_buffer);
        try self.end();
        try self.section("input.role", .unsigned, 1, .none, self.input_roles.items);
        try self.section("input.size", .unsigned, 8, .none, std.mem.sliceAsBytes(self.input_sizes.items));
        try self.section("input.hash", .unsigned, 8, .none, std.mem.sliceAsBytes(self.input_hashes.items));
    }

    fn rowWidth(self: *const FileWriter) u32 {
        return ROW_FIXED + self.sites.count + @as(u32, if (self.wide) 4 else 0);
    }

    fn beginRows(self: *FileWriter, buckets: Buckets) FileError!void {
        self.buckets = buckets;
        self.firsts.clearRetainingCapacity();
        try self.firsts.ensureTotalCapacity(self.allocator, @intCast(buckets.count + 1));
        if (self.rows_begun) {
            self.frame.restart() catch |err| return frameFailed(&self.cause, err);
        } else try self.begin("peptide.row", .records, self.rowWidth(), .random);
        self.rows_begun = true;
    }

    fn finish(self: *FileWriter, built: Built, inputs: u16) FileError!u64 {
        try self.finishRecords(inputs);
        try self.beginRows(bucketsFor(self.rows, self.least, self.most));
        const read_buffer = try self.allocator.alloc(u8, COLUMN_BATCH);
        defer self.allocator.free(read_buffer);
        try self.writeRows(read_buffer, &self.firsts, self.buckets);
        return self.finishRest(built);
    }

    fn finishRest(self: *FileWriter, built: Built) FileError!u64 {
        const buckets = self.buckets;
        const firsts = &self.firsts;
        const read_buffer = try self.allocator.alloc(u8, COLUMN_BATCH);
        defer self.allocator.free(read_buffer);
        while (firsts.items.len < buckets.count + 1) try firsts.append(self.allocator, self.rows);
        try self.end();
        try self.copyColumn(.missed, "peptide.missed", .unsigned, 1, .random, read_buffer);
        const index_width: u32 = if (self.wide) 8 else 4;
        try self.begin("peptide.bucket", .unsigned, index_width, .none);
        for (firsts.items) |first| {
            if (self.wide) try self.write(&std.mem.toBytes(std.mem.nativeToLittle(u64, first))) else try self.write(&std.mem.toBytes(std.mem.nativeToLittle(u32, @intCast(first))));
        }
        try self.end();
        inline for (.{ "form.bin.forms", "form.bin.residues" }, .{ "forms", "residues" }) |name, field| {
            try self.begin(name, .unsigned, 8, .none);
            var before: u64 = 0;
            try self.write(&std.mem.toBytes(std.mem.nativeToLittle(u64, before)));
            for (self.form_bins.bins.items) |bin| {
                before +|= @field(bin, field);
                try self.write(&std.mem.toBytes(std.mem.nativeToLittle(u64, before)));
            }
            try self.end();
        }
        try self.copyColumn(.repeat_rows, "repeat.peptide", .unsigned, index_width, .random, read_buffer);
        try self.copyColumn(.repeat_starts, "repeat.start", .unsigned, index_width, .random, read_buffer);

        const held = self.held_forms;
        const meta = [META_FIELDS]u64{ built.records, built.residues, built.rejected, built.skipped, built.occurrences, self.rows, built.peptidoforms, built.targets, built.decoys, built.collisions, buckets.first, buckets.shift, self.form_bins.first, self.form_bins.shift, held[0], held[1], held[2], held[3] };
        var meta_bytes: [META_FIELDS * 8]u8 = undefined;
        for (meta, 0..) |value, at| std.mem.writeInt(u64, meta_bytes[at * 8 ..][0..8], value, .little);
        try self.section("meta", .records, META_FIELDS * 8, .none, &meta_bytes);
        if (self.wide) self.frame.kind_version = FILE_KIND_VERSION_WIDE;
        return self.frame.finish() catch |err| return frameFailed(&self.cause, err);
    }

    fn beginPacked(self: *FileWriter, buckets: Buckets, again: bool) FileError!void {
        if (self.batch.len == 0) self.batch = try self.allocator.alloc(u8, COLUMN_BATCH + 8);
        self.used = 0;
        self.rows = 0;
        self.replaying = again;
        try self.beginRows(buckets);
    }

    const PackedRow = struct { mass: u64, place: u32, len: u16, flags: u8, sources: u8, missed: u8, slots: u64, forms: u64 };

    inline fn packedRow(self: *FileWriter, row: PackedRow) FileError!void {
        const bucket = row.mass >> self.buckets.shift;
        if (self.rows == 0) {
            self.least = row.mass;
            self.buckets.first = bucket;
        }
        while (self.firsts.items.len <= bucket - self.buckets.first) try self.firsts.append(self.allocator, self.rows);
        const width = ROW_FIXED + @as(usize, self.sites.count);
        if (self.used + width > COLUMN_BATCH) try self.flushPacked();
        const out = self.batch[self.used..][0 .. ROW_FIXED + 8];
        std.mem.writeInt(u32, out[0..4], @intCast(row.mass - (bucket << self.buckets.shift)), .little);
        std.mem.writeInt(u64, out[4..12], row.place | @as(u64, row.len) << 32 | @as(u64, row.flags) << 48 | @as(u64, row.sources) << 56, .little);
        std.mem.writeInt(u64, out[12..20], self.sites.groupSum(&self.letter_spread.groups, row.slots), .little);
        self.used += width;
        self.most = row.mass;
        self.rows += 1;
        if (self.replaying) return;
        try self.columns.getPtr(.missed).put(u8, row.missed);
        for (0..4) |role| {
            if ((row.sources >> @intCast(role)) & 1 != 0) self.held_forms[role] +|= row.forms;
        }
    }

    inline fn packedRepeat(self: *FileWriter, place: u32) FileError!void {
        if (self.replaying) return;
        try self.columns.getPtr(.repeat_rows).put(u32, @intCast(self.rows - 1));
        try self.columns.getPtr(.repeat_starts).put(u32, place);
        self.repeats += 1;
    }

    fn flushPacked(self: *FileWriter) FileError!void {
        try self.write(self.batch[0..self.used]);
        self.used = 0;
    }

    fn abandonRows(self: *FileWriter) FileError!void {
        for ([_]ColumnName{ .missed, .repeat_rows, .repeat_starts }) |name| {
            const column = self.columns.getPtr(name);
            const fresh = try Column.init(self.allocator, column.log.scratch);
            column.deinit(self.allocator);
            column.* = fresh;
        }
        self.form_bins.deinit(self.allocator);
        self.form_bins = .{};
        self.held_forms = @splat(0);
        self.rows = 0;
        self.repeats = 0;
        self.replaying = false;
    }

    fn writeRows(self: *FileWriter, read_buffer: []u8, firsts: *std.ArrayList(u64), buckets: Buckets) FileError!void {
        const masses = self.columns.getPtr(.masses);
        const rows = self.columns.getPtr(.rows);
        inline for (.{ masses, rows }) |column| {
            try column.flush();
            try column.log.finish();
        }
        const row_buffer = try self.allocator.alloc(u8, COLUMN_BATCH);
        defer self.allocator.free(row_buffer);
        var mass_reader = try masses.log.reader(read_buffer);
        defer mass_reader.deinit();
        var row_reader = try rows.log.reader(row_buffer);
        defer row_reader.deinit();
        const width: usize = self.rowWidth();
        const rest = width - 4;
        const batch = try self.allocator.alloc(u8, COLUMN_BATCH - COLUMN_BATCH % width);
        defer self.allocator.free(batch);
        var used: usize = 0;
        var row: u64 = 0;
        const mass_source = mass_reader.interface();
        const row_source = row_reader.interface();
        while (row < self.rows) {
            const mass_bytes = mass_source.peekGreedy(8) catch |err| switch (err) {
                error.EndOfStream => return error.PlanMismatch,
                error.ReadFailed => return mass_reader.scratchFailed(),
            };
            const row_bytes = row_source.peekGreedy(rest) catch |err| switch (err) {
                error.EndOfStream => return error.PlanMismatch,
                error.ReadFailed => return row_reader.scratchFailed(),
            };
            const count = @min(mass_bytes.len / 8, row_bytes.len / rest, self.rows - row);
            for (0..count) |at| {
                const peptide_mass = std.mem.readInt(u64, mass_bytes[at * 8 ..][0..8], .little);
                const bucket = (peptide_mass >> buckets.shift) - buckets.first;
                while (firsts.items.len <= bucket) firsts.appendAssumeCapacity(row + at);
                const floor = (buckets.first + bucket) << buckets.shift;
                if (used == batch.len) {
                    try self.write(batch[0..used]);
                    used = 0;
                }
                std.mem.writeInt(u32, batch[used..][0..4], @intCast(peptide_mass - floor), .little);
                @memcpy(batch[used + 4 ..][0..rest], row_bytes[at * rest ..][0..rest]);
                used += width;
            }
            mass_source.toss(count * 8);
            row_source.toss(count * rest);
            row += count;
        }
        try self.write(batch[0..used]);
    }

    fn copyColumn(self: *FileWriter, name: ColumnName, section_name: []const u8, layout: mzpithos.Layout, width: u32, hint: mzpithos.Hint, read_buffer: []u8) FileError!void {
        try self.begin(section_name, layout, width, hint);
        try self.streamColumn(name, read_buffer);
        try self.end();
    }

    fn streamColumn(self: *FileWriter, name: ColumnName, read_buffer: []u8) FileError!void {
        const column = self.columns.getPtr(name);
        try column.flush();
        try column.log.finish();
        var reader = try column.log.reader(read_buffer);
        defer reader.deinit();
        const source = reader.interface();
        while (true) {
            const data = source.peekGreedy(1) catch |err| switch (err) {
                error.EndOfStream => break,
                error.ReadFailed => return reader.scratchFailed(),
            };
            try self.write(data);
            source.toss(data.len);
        }
    }
};

fn frameFailed(cause: *?anyerror, err: mzpithos.WriteError) FileError {
    return switch (err) {
        error.OutOfMemory => error.OutOfMemory,
        error.FileTooLarge => error.SpaceFileTooLarge,
        error.InvalidName, error.InvalidWidth, error.InvalidSectionAlign, error.SectionOutOfTurn, error.SectionCount, error.RepeatedName, error.PartialElement, error.BitmapBits => error.PlanMismatch,
        else => |system| {
            cause.* = system;
            return error.WriteFailed;
        },
    };
}

const Buckets = struct { first: u64, shift: u6, count: u64 };

fn bucketsFor(rows: u64, least: u64, most: u64) Buckets {
    if (rows == 0) return .{ .first = 0, .shift = 0, .count = 0 };
    var shift: u6 = MAX_BUCKET_SHIFT;
    while (true) : (shift -= 1) {
        const count: u128 = @as(u128, most >> shift) - (least >> shift) + 1;
        if (rows <= BUCKET_ROWS * count or shift == 0) return .{ .first = least >> shift, .shift = shift, .count = @intCast(count) };
    }
}

// --- File reader ---

pub const FileOpenError = mzpithos.OpenError || error{ NotSpaceFile, BadSpaceFile, WideSpaceFile, NarrowSpaceFile };

pub const FileRow = struct {
    residues: []const u8,
    mass: u64,
    start: u64,
    ends: u8,
    collision: bool,
    repeated: bool,
    starts_protein: bool,
    ends_protein: bool,
    sources: std.EnumSet(fasta.Role),
    missed: u8,
    sites: []const u8,
};

pub const FileRecord = struct {
    input: u16,
    ordinal: u32,
    identifier: []const u8,
    description: []const u8,
    role: fasta.Role,
    residues: []const u8,

    pub fn gene(self: FileRecord) ?[]const u8 {
        var words = std.mem.tokenizeScalar(u8, self.description, ' ');
        while (words.next()) |word| {
            if (std.mem.startsWith(u8, word, "GN=") and word.len > 3) return word[3..];
        }
        return null;
    }
};

pub const RowRange = struct { start: usize, end: usize };

pub const MassRange = struct { low: u64, high: u64 };

pub const PartCost = struct {
    per_form: u64 = 0,
    per_residue: u64 = 1,

    fn of(self: PartCost, forms: u64, residues: u64) u128 {
        return @as(u128, forms) * self.per_form + @as(u128, residues) * self.per_residue;
    }
};

const INDEX_WIDTH = std.math.maxInt(u32);

const FILE_LAYOUT = [FILE_SECTIONS]struct { []const u8, mzpithos.Layout, u32 }{
    .{ "definition", .bytes, 1 },                  .{ "record.residues.bytes", .bytes, 1 },
    .{ "record.residues.offsets", .offsets, 8 },   .{ "record.identifier.bytes", .bytes, 1 },
    .{ "record.identifier.offsets", .offsets, 8 }, .{ "record.role", .unsigned, 1 },
    .{ "record.input", .unsigned, 2 },             .{ "record.ordinal", .unsigned, 4 },
    .{ "record.description.bytes", .bytes, 1 },    .{ "record.description.offsets", .offsets, 8 },
    .{ "input.role", .unsigned, 1 },               .{ "input.size", .unsigned, 8 },
    .{ "input.hash", .unsigned, 8 },               .{ "peptide.row", .records, 0 },
    .{ "peptide.missed", .unsigned, 1 },           .{ "peptide.bucket", .unsigned, INDEX_WIDTH },
    .{ "form.bin.forms", .unsigned, 8 },           .{ "form.bin.residues", .unsigned, 8 },
    .{ "repeat.peptide", .unsigned, INDEX_WIDTH }, .{ "repeat.start", .unsigned, INDEX_WIDTH },
    .{ "meta", .records, META_FIELDS * 8 },
};

const Section = enum(u32) { definition, residues, record_offsets, identifiers, identifier_offsets, record_roles, record_inputs, record_ordinals, descriptions, description_offsets, input_roles, input_sizes, input_hashes, rows, missed, buckets, form_forms, form_residues, repeat_rows, repeat_starts, meta };

const Mapping = struct { file: streams.Mapped, io: std.Io };

fn sectionColumn(frame: mzpithos.File, diagnostic: *mzpithos.Diagnostic, comptime T: type, section: Section) error{BadSpaceFile}![]const T {
    const index = @intFromEnum(section);
    return frame.column(T, index) catch refuse(diagnostic, index, mzpithos.HEADER_BYTES + @as(u64, index) * mzpithos.ENTRY_BYTES);
}

fn offsetsEnd(frame: mzpithos.File, diagnostic: *mzpithos.Diagnostic, section: Section, offsets: []const i64, end: usize) error{BadSpaceFile}!void {
    const found = frame.entry(@intFromEnum(section));
    if (offsets[0] != 0) return refuse(diagnostic, @intFromEnum(section), found.offset);
    if (offsets[offsets.len - 1] != @as(i64, @intCast(end))) return refuse(diagnostic, @intFromEnum(section), found.offset + found.length - 8);
}

fn refuse(diagnostic: *mzpithos.Diagnostic, section: ?u32, offset: u64) error{BadSpaceFile} {
    diagnostic.* = .{ .section = section, .offset = offset };
    return error.BadSpaceFile;
}

// --- File entries ---

pub const FileEntry = struct {
    id: u64,
    side: fasta.Side,
    residues: []const u8,
    placement: mods.Placement,
    mass: u64,
    base: u64,
    pair: ?u64,
    collision: bool,
    row: usize,
    rank: u32,
    mask: u8,
};

const PREFETCH_ROWS = 8;

const FileSpread = struct { spread: Spread, occurrences: usize };

// --- File candidates ---

pub const FileCandidate = struct {
    row: usize,
    decoy: bool,
    residues: []const u8,
    mass: u64,
    sites: []const u8,
    ends: u8,
    starts_protein: bool,
    ends_protein: bool,
    collision: bool,
    sources: std.EnumSet(fasta.Role),
};

// --- File peptidoforms ---

pub const FilePeptidoform = struct {
    row: usize,
    rank: u32,
    decoy: bool,
    side: fasta.Side,
    residues: []const u8,
    placement: mods.Placement,
    mass: u64,
    collision: bool,

    pub fn key(self: FilePeptidoform) FileKey {
        return .{ .row = self.row, .rank = self.rank, .decoy = self.decoy };
    }
};

pub const FileKey = struct {
    row: u64,
    rank: u32,
    decoy: bool,

    pub fn pair(self: FileKey) FileKey {
        return .{ .row = self.row, .rank = self.rank, .decoy = !self.decoy };
    }
};

const SiteNeed = struct { sites: u64 = 0, ends: u8 = ALL_ENDS, marks: u8 = 1 };

const ALL_ENDS: u8 = 0x0f;
const N_ENDS: u8 = 0x0a;
const C_ENDS: u8 = 0x0c;

const SiteNeeds = struct {
    deltas: std.AutoArrayHashMapUnmanaged(i128, std.ArrayList(SiteNeed)) = .empty,
    listed: usize = 0,

    const LIMIT = 64;
    const HIGH_BITS: u64 = 0x8080808080808080;
    const Shifts = [SiteColumns.LANES]mass.Delta;

    fn of(allocator: std.mem.Allocator, plan: *const mods.Plan, columns: *const SiteColumns) error{OutOfMemory}!?SiteNeeds {
        if (columns.count > SiteColumns.LANES) return null;
        for (plan.fixed_group) |id| if (id != 0) return null;
        for (plan.fixed_residue[1..], plan.variable_residue[1..]) |fixed_row, variable_row| {
            for (fixed_row, variable_row) |id, mask| if (id != 0 or mask != 0) return null;
        }
        var known: [SiteColumns.LANES]?mass.Delta = @splat(null);
        for (plan.variable_residue[0], plan.fixed_residue[0]) |mask, fixed| {
            if (mask == 0) continue;
            if (@popCount(mask) > 1) return null;
            const id = @ctz(mask);
            const displaced = if (fixed != 0) plan.modification(.fixed(fixed - 1)).delta else 0;
            const shift = plan.modification(.variable(id)).delta - displaced;
            const column = &known[columns.column_of[id]];
            if (column.* != null and column.*.? != shift) return null;
            column.* = shift;
        }
        var shifts: Shifts = @splat(0);
        for (shifts[0..columns.count], known[0..columns.count]) |*shift, found| shift.* = found.?;
        var result: SiteNeeds = .{};
        errdefer result.deinit(allocator);
        const at_n = plan.variable_group[0] | plan.variable_group[2];
        const at_c = plan.variable_group[1] | plan.variable_group[3];
        var n_choice: ?u5 = null;
        while (true) {
            var c_choice: ?u5 = null;
            while (true) {
                if (!try result.list(allocator, plan, columns, &shifts, n_choice, c_choice)) {
                    result.deinit(allocator);
                    return null;
                }
                c_choice = after(at_c, c_choice) orelse break;
            }
            n_choice = after(at_n, n_choice) orelse break;
        }
        return result;
    }

    fn after(ids: u32, choice: ?u5) ?u5 {
        const rest = if (choice) |id| ids & ~((@as(u32, 2) << id) -% 1) else ids;
        return if (rest == 0) null else @intCast(@ctz(rest));
    }

    fn list(self: *SiteNeeds, allocator: std.mem.Allocator, plan: *const mods.Plan, columns: *const SiteColumns, shifts: *const Shifts, n_choice: ?u5, c_choice: ?u5) error{OutOfMemory}!bool {
        var limits: [mods.MAX_DECLARATIONS]u8 = undefined;
        for (0..plan.variable_count) |id| limits[id] = plan.modification(.variable(id)).cap orelse plan.max_variable;
        var ends = ALL_ENDS;
        var fixed_part: i128 = 0;
        var left: u32 = plan.max_variable;
        for ([_]?u5{ n_choice, c_choice }, [_]u32{ plan.variable_group[0], plan.variable_group[1] }, [_]u8{ N_ENDS, C_ENDS }) |choice, everywhere, protein_ends| {
            const id = choice orelse continue;
            if (left == 0 or limits[id] == 0) return true;
            left -= 1;
            limits[id] -= 1;
            fixed_part += plan.modification(.variable(id)).delta;
            if ((everywhere >> id) & 1 == 0) ends &= protein_ends;
        }
        var column_limits: [SiteColumns.LANES]u8 = @splat(0);
        for (plan.variable_residue[0]) |mask| {
            if (mask != 0) column_limits[columns.column_of[@ctz(mask)]] = limits[@ctz(mask)];
        }
        var counts: [SiteColumns.LANES]u8 = @splat(0);
        var total: u32 = 0;
        while (true) {
            if (self.listed == LIMIT) return false;
            var delta = fixed_part;
            for (counts[0..columns.count], shifts[0..columns.count]) |count, shift| delta += @as(i128, count) * shift;
            const found = try self.deltas.getOrPutValue(allocator, delta, .empty);
            try found.value_ptr.append(allocator, .{ .sites = std.mem.readInt(u64, &counts, .little), .ends = ends, .marks = @intCast(plan.max_variable - left + total) });
            self.listed += 1;
            var column: usize = 0;
            while (column < columns.count) : (column += 1) {
                if (total < left and counts[column] < column_limits[column]) {
                    counts[column] += 1;
                    total += 1;
                    break;
                }
                total -= counts[column];
                counts[column] = 0;
            } else return true;
        }
    }

    fn deinit(self: *SiteNeeds, allocator: std.mem.Allocator) void {
        for (self.deltas.values()) |*needs| needs.deinit(allocator);
        self.deltas.deinit(allocator);
    }

    inline fn hold(sites: u64, ends: u8, needs: []const SiteNeed) bool {
        for (needs) |need| {
            if ((((sites | HIGH_BITS) - need.sites) | sites) & HIGH_BITS == HIGH_BITS and ends & need.ends != 0) return true;
        }
        return false;
    }

    fn onlyUnmodified(needs: []const SiteNeed) bool {
        return needs.len == 1 and needs[0].marks == 0;
    }
};

fn peptidoformBefore(a: *const FileEntry, b: *const FileEntry) bool {
    if (a.mass != b.mass) return a.mass < b.mass;
    return a.row < b.row;
}

const narrow = FileLayout(false);
pub const wide = FileLayout(true);
pub const FileReader = narrow.Reader;
pub const FileOccurrences = narrow.OccurrenceList;
pub const FileEntries = narrow.Entries;
pub const FileCandidates = narrow.Candidates;
pub const FileKeys = narrow.Keys;
pub const FilePeptidoforms = narrow.Peptidoforms;

fn FileLayout(comptime wide_rows: bool) type {
    return struct {
        const Index = if (wide_rows) u64 else u32;
        const KIND_VERSION = if (wide_rows) FILE_KIND_VERSION_WIDE else FILE_KIND_VERSION;
        const OTHER_KIND_VERSION = if (wide_rows) FILE_KIND_VERSION else FILE_KIND_VERSION_WIDE;
        const OTHER_LAYOUT = if (wide_rows) error.NarrowSpaceFile else error.WideSpaceFile;
        const ROW_TAIL = if (wide_rows) 4 else 0;

        pub const Reader = struct {
            allocator: std.mem.Allocator,
            set: Definition,
            frame: mzpithos.File,
            mapped: ?Mapping = null,
            file_backed: bool = false,
            diagnostic: mzpithos.Diagnostic = .{},
            letter_pages: std.DynamicBitSetUnmanaged = .{},
            residues: []const u8,
            record_offsets: []const i64,
            identifiers: []const u8,
            identifier_offsets: []const i64,
            record_roles: []const u8,
            record_inputs: []const u16,
            record_ordinals: []const u32,
            descriptions: []const u8,
            description_offsets: []const i64,
            input_roles: []const u8,
            input_sizes: []const u64,
            input_hashes: []const u64,
            row_bytes: []const u8,
            row_width: usize,
            row_count: usize,
            max_length: usize = mods.MAX_PEPTIDE_LEN,
            missed: []const u8,
            site_columns: SiteColumns,
            buckets: []const Index,
            form_forms: []const u64,
            form_residues: []const u64,
            repeat_rows: []const Index,
            repeat_starts: []const Index,
            counts: Built,
            first: u64,
            shift: u6,
            form_first: u64,
            form_shift: u6,
            decoy_method: definition.Decoys.Method,
            kept: decoy.Kept,

            pub fn openPath(allocator: std.mem.Allocator, io: std.Io, path: []const u8, diagnostic: *mzpithos.Diagnostic) (FileOpenError || streams.Mapped.OpenError)!Reader {
                var mapped = try streams.Mapped.open(io, path);
                errdefer mapped.deinit(io);
                var reader = try openMapped(allocator, mapped.bytes(), diagnostic);
                reader.mapped = .{ .file = mapped, .io = io };
                return reader;
            }

            pub fn openMapped(allocator: std.mem.Allocator, bytes: []align(std.heap.page_size_min) const u8, diagnostic: *mzpithos.Diagnostic) FileOpenError!Reader {
                var reader = try open(allocator, bytes, diagnostic);
                reader.file_backed = true;
                return reader;
            }

            pub fn open(allocator: std.mem.Allocator, bytes: []align(mzpithos.SMALL_ALIGN) const u8, diagnostic: *mzpithos.Diagnostic) FileOpenError!Reader {
                const frame = try mzpithos.open(allocator, bytes, diagnostic);
                if (!std.mem.eql(u8, mzpithos.nameText(&frame.kind), FILE_KIND)) return error.NotSpaceFile;
                if (frame.kind_version != KIND_VERSION) return if (frame.kind_version == OTHER_KIND_VERSION) OTHER_LAYOUT else error.NotSpaceFile;
                if (frame.section_count != FILE_SECTIONS or frame.part_count != 1 or frame.parent_count != 0) return refuse(diagnostic, null, 60);
                for (FILE_LAYOUT, 0..) |want, position| {
                    const index: u32 = @intCast(position);
                    const found = frame.entry(index);
                    const width: u32 = if (want[2] == INDEX_WIDTH) @sizeOf(Index) else want[2];
                    if (!std.mem.eql(u8, mzpithos.nameText(&found.name), want[0]) or found.layout != want[1] or (width != 0 and found.width != width) or found.merge != 0) {
                        return refuse(diagnostic, index, mzpithos.HEADER_BYTES + @as(u64, index) * mzpithos.ENTRY_BYTES);
                    }
                }
                const meta_bytes = frame.sectionBytes(@intFromEnum(Section.meta));
                if (meta_bytes.len != META_FIELDS * 8) return refuse(diagnostic, @intFromEnum(Section.meta), frame.entry(@intFromEnum(Section.meta)).offset);
                var meta: [META_FIELDS]u64 = undefined;
                for (&meta, 0..) |*value, at| value.* = std.mem.readInt(u64, meta_bytes[at * 8 ..][0..8], .little);
                var reader: Reader = .{
                    .allocator = allocator,
                    .set = undefined,
                    .frame = frame,
                    .residues = frame.sectionBytes(@intFromEnum(Section.residues)),
                    .record_offsets = try sectionColumn(frame, diagnostic, i64, .record_offsets),
                    .identifiers = frame.sectionBytes(@intFromEnum(Section.identifiers)),
                    .identifier_offsets = try sectionColumn(frame, diagnostic, i64, .identifier_offsets),
                    .record_roles = try sectionColumn(frame, diagnostic, u8, .record_roles),
                    .record_inputs = try sectionColumn(frame, diagnostic, u16, .record_inputs),
                    .record_ordinals = try sectionColumn(frame, diagnostic, u32, .record_ordinals),
                    .descriptions = frame.sectionBytes(@intFromEnum(Section.descriptions)),
                    .description_offsets = try sectionColumn(frame, diagnostic, i64, .description_offsets),
                    .input_roles = try sectionColumn(frame, diagnostic, u8, .input_roles),
                    .input_sizes = try sectionColumn(frame, diagnostic, u64, .input_sizes),
                    .input_hashes = try sectionColumn(frame, diagnostic, u64, .input_hashes),
                    .row_bytes = frame.sectionBytes(@intFromEnum(Section.rows)),
                    .row_width = frame.entry(@intFromEnum(Section.rows)).width,
                    .row_count = 0,
                    .missed = try sectionColumn(frame, diagnostic, u8, .missed),
                    .site_columns = .{},
                    .buckets = try sectionColumn(frame, diagnostic, Index, .buckets),
                    .form_forms = try sectionColumn(frame, diagnostic, u64, .form_forms),
                    .form_residues = try sectionColumn(frame, diagnostic, u64, .form_residues),
                    .repeat_rows = try sectionColumn(frame, diagnostic, Index, .repeat_rows),
                    .repeat_starts = try sectionColumn(frame, diagnostic, Index, .repeat_starts),
                    .counts = .{ .records = meta[0], .residues = meta[1], .rejected = meta[2], .skipped = meta[3], .occurrences = meta[4], .peptidoforms = meta[6], .targets = meta[7], .decoys = meta[8], .collisions = meta[9] },
                    .first = meta[10],
                    .shift = 0,
                    .form_first = meta[12],
                    .form_shift = 0,
                    .decoy_method = .none,
                    .kept = .last,
                };
                const definition_bytes = frame.sectionBytes(@intFromEnum(Section.definition));
                reader.set = definition.parse(allocator, definition_bytes, null) catch |err| switch (err) {
                    error.OutOfMemory => return error.OutOfMemory,
                    else => return refuse(diagnostic, @intFromEnum(Section.definition), frame.entry(@intFromEnum(Section.definition)).offset),
                };
                errdefer reader.set.deinit();
                const decoys = reader.set.decoys orelse DEFAULT_DECOYS;
                reader.set.admits(decoys, reader.set.identity orelse DEFAULT_IDENTITY) catch return refuse(diagnostic, @intFromEnum(Section.definition), frame.entry(@intFromEnum(Section.definition)).offset);
                reader.decoy_method = decoys.method;
                reader.kept = keptFor(decoys.method, reader.set.rule.rule);
                reader.site_columns = .of(&reader.set.modifications);
                reader.max_length = @min(reader.set.length.max orelse mods.MAX_PEPTIDE_LEN, mods.MAX_PEPTIDE_LEN);
                const records = reader.record_roles.len;
                const rows_at = frame.entry(@intFromEnum(Section.rows)).offset;
                if (reader.row_width != ROW_FIXED + ROW_TAIL + reader.site_columns.count or reader.row_bytes.len % reader.row_width != 0) return refuse(diagnostic, @intFromEnum(Section.rows), rows_at);
                const rows = reader.row_bytes.len / reader.row_width;
                reader.row_count = rows;
                const meta_at = frame.entry(@intFromEnum(Section.meta)).offset;
                if (reader.record_offsets.len != records + 1 or reader.identifier_offsets.len != records + 1 or reader.description_offsets.len != records + 1 or reader.record_inputs.len != records or reader.record_ordinals.len != records) return refuse(diagnostic, @intFromEnum(Section.record_roles), frame.entry(@intFromEnum(Section.record_roles)).offset);
                if (reader.input_sizes.len != reader.input_roles.len or reader.input_hashes.len != reader.input_roles.len) return refuse(diagnostic, @intFromEnum(Section.input_roles), frame.entry(@intFromEnum(Section.input_roles)).offset);
                if (reader.missed.len != rows) return refuse(diagnostic, @intFromEnum(Section.missed), frame.entry(@intFromEnum(Section.missed)).offset);
                if (reader.repeat_starts.len != reader.repeat_rows.len) return refuse(diagnostic, @intFromEnum(Section.repeat_rows), frame.entry(@intFromEnum(Section.repeat_rows)).offset);
                if (meta[5] != rows or meta[2] > meta[0] or meta[0] - meta[2] != records or meta[1] < reader.residues.len) return refuse(diagnostic, @intFromEnum(Section.meta), meta_at);
                if (meta[4] < rows or meta[4] > @as(u64, rows) + reader.repeat_rows.len) return refuse(diagnostic, @intFromEnum(Section.meta), meta_at + 32);
                try offsetsEnd(frame, diagnostic, .record_offsets, reader.record_offsets, reader.residues.len);
                try offsetsEnd(frame, diagnostic, .identifier_offsets, reader.identifier_offsets, reader.identifiers.len);
                try offsetsEnd(frame, diagnostic, .description_offsets, reader.description_offsets, reader.descriptions.len);
                if (meta[11] > MAX_BUCKET_SHIFT) return refuse(diagnostic, @intFromEnum(Section.meta), meta_at + 88);
                reader.shift = @intCast(meta[11]);
                if (reader.buckets.len == 0) return refuse(diagnostic, @intFromEnum(Section.buckets), frame.entry(@intFromEnum(Section.buckets)).offset);
                const bucket_count = reader.buckets.len - 1;
                if ((@as(u128, reader.first) + bucket_count) << reader.shift > @as(u128, 1) << 64) return refuse(diagnostic, @intFromEnum(Section.meta), meta_at + 80);
                if (rows == 0 and (reader.first != 0 or reader.shift != 0 or bucket_count != 0)) return refuse(diagnostic, @intFromEnum(Section.meta), meta_at + 80);
                const buckets_at = frame.entry(@intFromEnum(Section.buckets)).offset;
                if (reader.buckets[0] != 0 or reader.buckets[bucket_count] != rows) return refuse(diagnostic, @intFromEnum(Section.buckets), buckets_at);
                for (reader.buckets[1..], reader.buckets[0..bucket_count], 1..) |later, earlier, at| {
                    if (later < earlier) return refuse(diagnostic, @intFromEnum(Section.buckets), buckets_at + @sizeOf(Index) * at);
                }
                if (meta[13] < FORM_SHIFT or meta[13] > 63) return refuse(diagnostic, @intFromEnum(Section.meta), meta_at + 104);
                reader.form_shift = @intCast(meta[13]);
                const form_bins = reader.form_residues.len -| 1;
                if (reader.form_forms.len != reader.form_residues.len) return refuse(diagnostic, @intFromEnum(Section.form_forms), frame.entry(@intFromEnum(Section.form_forms)).offset);
                for ([_]Section{ .form_forms, .form_residues }, [_][]const u64{ reader.form_forms, reader.form_residues }) |section, cumulative| {
                    const at = frame.entry(@intFromEnum(section)).offset;
                    if (cumulative.len == 0 or cumulative[0] != 0 or form_bins > FORM_BINS) return refuse(diagnostic, @intFromEnum(section), at);
                    for (cumulative[1..], cumulative[0..form_bins], 1..) |later, earlier, entry| {
                        if (later < earlier) return refuse(diagnostic, @intFromEnum(section), at + 8 * entry);
                    }
                }
                if ((@as(u128, reader.form_first) + form_bins) << reader.form_shift > @as(u128, 1) << 64) return refuse(diagnostic, @intFromEnum(Section.meta), meta_at + 96);
                if (form_bins == 0 and reader.form_first != 0) return refuse(diagnostic, @intFromEnum(Section.meta), meta_at + 96);
                reader.letter_pages = try .initEmpty(allocator, (reader.residues.len + LETTER_PAGE - 1) / LETTER_PAGE);
                return reader;
            }

            pub fn deinit(self: *Reader) void {
                self.letter_pages.deinit(self.allocator);
                self.set.deinit();
                if (self.mapped) |*mapping| mapping.file.deinit(mapping.io);
            }

            pub fn rowCount(self: *const Reader) usize {
                return self.row_count;
            }

            inline fn rowBytes(self: *const Reader, index: usize) *const [ROW_FIXED]u8 {
                return self.row_bytes[index * self.row_width ..][0..ROW_FIXED];
            }

            inline fn massOffset(self: *const Reader, index: usize) u32 {
                return std.mem.readInt(u32, self.rowBytes(index)[0..4], .little);
            }

            pub inline fn rowStart(self: *const Reader, index: usize) Index {
                const low = std.mem.readInt(u32, self.rowBytes(index)[4..8], .little);
                if (!wide_rows) return low;
                return @as(u64, std.mem.readInt(u32, self.row_bytes[(index + 1) * self.row_width - 4 ..][0..4], .little)) << 32 | low;
            }

            pub inline fn rowLength(self: *const Reader, index: usize) u16 {
                return std.mem.readInt(u16, self.rowBytes(index)[8..10], .little);
            }

            pub inline fn rowFlags(self: *const Reader, index: usize) u8 {
                return self.rowBytes(index)[10];
            }

            inline fn flagsOf(self: *const Reader, index: usize) RowFlags {
                return @bitCast(self.rowFlags(index));
            }

            pub inline fn rowCollision(self: *const Reader, index: usize) bool {
                return self.flagsOf(index).collision;
            }

            pub inline fn rowStartsProtein(self: *const Reader, index: usize) bool {
                return self.flagsOf(index).starts_protein;
            }

            pub inline fn rowEndsProtein(self: *const Reader, index: usize) bool {
                return self.flagsOf(index).ends_protein;
            }

            pub inline fn rowSources(self: *const Reader, index: usize) u8 {
                return self.rowBytes(index)[11];
            }

            inline fn prefetchResidues(self: *const Reader, index: usize) void {
                @prefetch(self.residues.ptr + @min(@as(usize, @intCast(self.rowStart(index))), self.residues.len), .{});
            }

            inline fn siteWord(self: *const Reader, index: usize) u64 {
                const count = self.site_columns.count;
                if (count == 0) return 0;
                const last = index * self.row_width + ROW_FIXED + count;
                return std.mem.readInt(u64, self.row_bytes[last - 8 ..][0..8], .little) >> @intCast(8 * (8 - @as(u32, count)));
            }

            pub inline fn rowMissed(self: *const Reader, index: usize) u8 {
                return self.missed[index];
            }

            pub inline fn rowSites(self: *const Reader, index: usize) []const u8 {
                return self.row_bytes[index * self.row_width + ROW_FIXED ..][0..self.site_columns.count];
            }

            pub fn rowMass(self: *const Reader, index: usize) u64 {
                return self.massIn(index, self.bucketOf(index));
            }

            pub fn massRange(self: *const Reader) ?MassRange {
                if (self.row_count == 0) return null;
                return .{ .low = self.rowMass(0), .high = self.rowMass(self.row_count - 1) };
            }

            pub fn formMassRange(self: *const Reader) ?MassRange {
                const base = self.massRange() orelse return null;
                const bounds = self.set.modifications.deltaBounds();
                const bounded = self.set.mass orelse mass.Window{};
                return .{ .low = @max(base.low -| bounds.down, bounded.min), .high = @min(base.high +| bounds.up, bounded.max orelse std.math.maxInt(u64)) };
            }

            fn bucketOf(self: *const Reader, index: usize) usize {
                var low: usize = 0;
                var high: usize = self.buckets.len - 1;
                while (low + 1 < high) {
                    const middle = low + (high - low) / 2;
                    if (self.buckets[middle] <= index) low = middle else high = middle;
                }
                return low;
            }

            inline fn bucketFrom(self: *const Reader, index: usize, hint: usize) usize {
                var bucket = hint;
                while (self.buckets[bucket + 1] <= index) bucket += 1;
                return bucket;
            }

            inline fn massIn(self: *const Reader, index: usize, bucket: usize) u64 {
                return ((self.first + bucket) << self.shift) + self.massOffset(index);
            }

            pub fn identity(self: *const Reader) u64 {
                return self.frame.identity;
            }

            pub fn release(self: *const Reader) void {
                if (self.file_backed) streams.releasePages(self.frame.bytes);
            }

            pub fn writeTable(self: *Reader, io: std.Io, writer: *std.Io.Writer) !void {
                var entries = try Entries.init(self.allocator, io, self, .{ .start = 0, .end = self.rowCount() });
                defer entries.deinit();
                try entries.writeTable(writer);
            }

            pub fn parts(self: *const Reader, edges: []u64, cost: PartCost) void {
                if (edges.len == 0) return;
                const count = edges.len - 1;
                const last = self.form_residues.len - 1;
                const total = cost.of(self.form_forms[last], self.form_residues[last]);
                var bin: usize = 0;
                for (edges, 0..) |*edge, part| {
                    if (part == 0 or part == count) {
                        edge.* = if (part == 0) 0 else std.math.maxInt(u64);
                        continue;
                    }
                    const want = total * part / count;
                    while (bin < last and cost.of(self.form_forms[bin], self.form_residues[bin]) < want) bin += 1;
                    edge.* = @intCast(@min((@as(u128, self.form_first) + bin) << self.form_shift, std.math.maxInt(u64)));
                }
            }

            pub fn accession(self: *const Reader, id: mods.Id) ?u16 {
                const unimod = self.set.modifications.modification(id).record orelse return null;
                return unimod.accession();
            }

            pub fn writeCountLine(self: *const Reader, writer: *std.Io.Writer) std.Io.Writer.Error!void {
                try writeCounts(writer, self.counts, &self.set);
            }

            pub fn holdings(self: *Reader, allocator: std.mem.Allocator) error{ BadSpaceFile, OutOfMemory }!?Holdings {
                if (self.input_roles.len < 2) return null;
                var begun = try self.inputParts(allocator);
                defer begun.deinit(allocator);
                var tally = try InputTally.init(allocator, self.input_roles.len);
                errdefer tally.deinit(allocator);
                const many = tally.many();
                var holders: u64 = 0;
                var repeat_at: usize = 0;
                for (0..self.row_count) |index| {
                    if (index > 0 and !try self.samePeptide(index - 1, index)) {
                        if (many) tally.endPeptide() else tally.add(&begun, holders, 1);
                        holders = 0;
                    }
                    var place: u64 = self.rowStart(index);
                    while (true) : (repeat_at += 1) {
                        if (many) tally.hold(&begun, begun.at(place)) else holders |= begun.holder(place);
                        if (repeat_at == self.repeat_rows.len or self.repeat_rows[repeat_at] > index) break;
                        place = self.repeat_starts[repeat_at];
                    }
                }
                if (many) tally.endPeptide() else if (holders != 0) tally.add(&begun, holders, 1);
                return tally.take(allocator);
            }

            fn inputParts(self: *Reader, allocator: std.mem.Allocator) error{ BadSpaceFile, OutOfMemory }!InputParts {
                var begun: InputParts = .{};
                errdefer begun.deinit(allocator);
                var from: u64 = 0;
                for (self.record_inputs, 0..) |input, index| {
                    if (input >= self.input_roles.len or input + 1 < begun.count()) return self.failAt(.record_inputs, index * 2);
                    if (input < begun.count()) continue;
                    const start = std.math.cast(u64, self.record_offsets[index]) orelse return self.failAt(.record_offsets, index * 8);
                    if (start < from) return self.failAt(.record_offsets, index * 8);
                    from = start;
                    while (begun.count() <= input) try self.addPart(allocator, &begun, start);
                }
                while (begun.count() < self.input_roles.len) try self.addPart(allocator, &begun, self.residues.len);
                return begun;
            }

            fn addPart(self: *Reader, allocator: std.mem.Allocator, begun: *InputParts, start: u64) error{ BadSpaceFile, OutOfMemory }!void {
                const input = begun.count();
                const role = std.enums.fromInt(fasta.Role, self.input_roles[input]) orelse return self.failAt(.input_roles, input);
                try begun.add(allocator, start, role);
            }

            pub fn peptideSources(self: *Reader, index: usize) error{BadSpaceFile}!std.EnumSet(fasta.Role) {
                std.debug.assert(index < self.row_count);
                var first = index;
                while (first > 0 and try self.samePeptide(first - 1, first)) first -= 1;
                var bits: u8 = 0;
                var at = first;
                while (true) : (at += 1) {
                    const sources = self.rowSources(at);
                    if (sources == 0 or sources & 0xf0 != 0) return self.failAt(.rows, at * self.row_width + 11);
                    bits |= sources;
                    if (at + 1 == self.row_count or !try self.samePeptide(at, at + 1)) return sourcesFrom(bits);
                }
            }

            fn samePeptide(self: *Reader, a: usize, b: usize) error{BadSpaceFile}!bool {
                if ((self.set.identity orelse DEFAULT_IDENTITY) == .exact) return false;
                if (self.massOffset(a) != self.massOffset(b) or self.rowLength(a) != self.rowLength(b)) return false;
                if ((self.rowSources(a) ^ self.rowSources(b)) >> @intFromEnum(fasta.Role.decoy) & 1 != 0) return false;
                return overlap.orderFolded(try self.rowResidues(a), try self.rowResidues(b)) == .eq;
            }

            pub fn window(self: *const Reader, low: u64, high: u64) RowRange {
                const start = self.firstAtLeast(low, false);
                if (high < low) return .{ .start = start, .end = start };
                return .{ .start = start, .end = @max(start, self.firstAtLeast(high, true)) };
            }

            fn firstAtLeast(self: *const Reader, key: u64, past: bool) usize {
                const rows = self.row_count;
                if (rows == 0) return 0;
                const bucket_raw = key >> self.shift;
                if (bucket_raw < self.first) return 0;
                const bucket = bucket_raw - self.first;
                if (bucket >= self.buckets.len - 1) return rows;
                const offset = key - (bucket_raw << self.shift);
                var low: usize = @intCast(self.buckets[bucket]);
                var high: usize = @intCast(self.buckets[bucket + 1]);
                while (low < high) {
                    const middle = low + (high - low) / 2;
                    const found = self.massOffset(middle);
                    const below = if (past) found <= offset else found < offset;
                    if (below) low = middle + 1 else high = middle;
                }
                return low;
            }

            pub fn verify(self: *Reader) (mzpithos.VerifyError || error{BadSpaceFile})!void {
                try mzpithos.verify(self.frame, &self.diagnostic);
                if (self.buckets.len > 1) {
                    for (0..self.buckets.len - 1) |bucket| {
                        const low = self.buckets[bucket];
                        const high = self.buckets[bucket + 1];
                        for (@as(usize, @intCast(low))..@as(usize, @intCast(high))) |index| {
                            const offset = self.massOffset(index);
                            if (index > low and offset < self.massOffset(index - 1)) return self.failAt(.rows, index * self.row_width);
                            if (@as(u64, offset) >> self.shift != 0) return self.failAt(.rows, index * self.row_width);
                        }
                    }
                }
                const index_width = @sizeOf(Index);
                for (0..self.repeat_rows.len) |at| {
                    const repeat_row = self.repeat_rows[at];
                    if (repeat_row >= self.row_count or !self.flagsOf(@intCast(repeat_row)).repeated) return self.failAt(.repeat_rows, at * index_width);
                    if (at > 0 and repeat_row < self.repeat_rows[at - 1]) return self.failAt(.repeat_rows, at * index_width);
                }
                for (0..self.repeat_rows.len) |at| {
                    const repeat_row = self.repeat_rows[at];
                    const start = self.repeat_starts[at];
                    const run_starts = at == 0 or repeat_row != self.repeat_rows[at - 1];
                    const before = if (run_starts) self.rowStart(@intCast(repeat_row)) else self.repeat_starts[at - 1];
                    if (start <= before) return self.failAt(.repeat_starts, at * index_width);
                }
                for (0..self.row_count) |index| {
                    var held = try self.occurrences(index, try self.row(index));
                    while (try held.next()) |_| {}
                }
                for (0..self.record_roles.len) |index| _ = try self.record(index);
            }

            pub fn row(self: *Reader, index: usize) error{BadSpaceFile}!FileRow {
                return self.rowIn(index, self.bucketOf(index), true, true);
            }

            inline fn rowIn(self: *Reader, index: usize, bucket: usize, comptime checked: bool, comptime with_missed: bool) error{BadSpaceFile}!FileRow {
                std.debug.assert(index < self.row_count);
                const start = self.rowStart(index);
                const fields = self.rowBytes(index)[8..12];
                const length = std.mem.readInt(u16, fields[0..2], .little);
                const flags: RowFlags = @bitCast(fields[2]);
                const sources = fields[3];
                const at = index * self.row_width;
                if (checked) {
                    try self.checkSpan(at, start, length);
                    if (flags.ends == 0) return self.failAt(.rows, at + 10);
                    if (sources & 0xf0 != 0 or sources == 0) return self.failAt(.rows, at + 11);
                    try self.letters(start, length);
                }
                var roles: std.EnumSet(fasta.Role) = .{};
                roles.bits.mask = @intCast(sources);
                return .{
                    .residues = self.residues[start..][0..length],
                    .mass = self.massIn(index, bucket),
                    .start = start,
                    .ends = flags.ends,
                    .collision = flags.collision,
                    .repeated = flags.repeated,
                    .starts_protein = flags.starts_protein,
                    .ends_protein = flags.ends_protein,
                    .sources = roles,
                    .missed = if (with_missed) self.missed[index] else 0,
                    .sites = self.row_bytes[at + ROW_FIXED ..][0..self.site_columns.count],
                };
            }

            inline fn checkSpan(self: *Reader, at: usize, start: Index, length: u32) error{BadSpaceFile}!void {
                if (length == 0 or length > self.max_length) return self.failAt(.rows, at + 8);
                if (start > self.residues.len or length > self.residues.len - start) return self.failAt(.rows, at + 4);
            }

            pub fn rowResidues(self: *Reader, index: usize) error{BadSpaceFile}![]const u8 {
                std.debug.assert(index < self.row_count);
                const start = self.rowStart(index);
                const length = self.rowLength(index);
                const at = index * self.row_width;
                try self.checkSpan(at, start, length);
                try self.letters(@intCast(start), length);
                return self.residues[@intCast(start)..][0..length];
            }

            pub fn occurrences(self: *Reader, index: usize, found: FileRow) error{BadSpaceFile}!OccurrenceList {
                return self.occurrencesOf(index, @intCast(found.start), @intCast(found.residues.len), found.repeated);
            }

            pub fn occurrencesAt(self: *Reader, index: usize) error{BadSpaceFile}!OccurrenceList {
                std.debug.assert(index < self.row_count);
                const start = self.rowStart(index);
                const length = self.rowLength(index);
                const flags = self.flagsOf(index);
                const at = index * self.row_width;
                try self.checkSpan(at, start, length);
                if (flags.ends == 0) return self.failAt(.rows, at + 10);
                return self.occurrencesOf(index, start, length, flags.repeated);
            }

            fn occurrencesOf(self: *Reader, index: usize, start: Index, length: u32, repeated: bool) error{BadSpaceFile}!OccurrenceList {
                std.debug.assert(index < self.row_count);
                var repeat_at = self.repeat_rows.len;
                if (repeated) {
                    var low: usize = 0;
                    var high: usize = self.repeat_rows.len;
                    while (low < high) {
                        const middle = low + (high - low) / 2;
                        if (self.repeat_rows[middle] < index) low = middle + 1 else high = middle;
                    }
                    if (low == self.repeat_rows.len or self.repeat_rows[low] != index) return self.failAt(.rows, index * self.row_width + 10);
                    repeat_at = low;
                }
                return .{ .reader = self, .index = index, .length = length, .first = start, .repeat_at = repeat_at };
            }

            pub fn record(self: *Reader, index: usize) error{BadSpaceFile}!FileRecord {
                std.debug.assert(index < self.record_roles.len);
                const start = self.record_offsets[index];
                const end = self.record_offsets[index + 1];
                if (start < 0 or start > end or end > self.residues.len) return self.failAt(.record_offsets, index * 8);
                try self.letters(@intCast(start), @intCast(end - start));
                const name_start = self.identifier_offsets[index];
                const name_end = self.identifier_offsets[index + 1];
                if (name_start < 0 or name_start > name_end or name_end > self.identifiers.len) return self.failAt(.identifier_offsets, index * 8);
                const text_start = self.description_offsets[index];
                const text_end = self.description_offsets[index + 1];
                if (text_start < 0 or text_start > text_end or text_end > self.descriptions.len) return self.failAt(.description_offsets, index * 8);
                const role = std.enums.fromInt(fasta.Role, self.record_roles[index]) orelse return self.failAt(.record_roles, index);
                const input_index = self.record_inputs[index];
                if (input_index >= self.input_roles.len) return self.failAt(.record_inputs, index * 2);
                return .{
                    .input = input_index,
                    .ordinal = self.record_ordinals[index],
                    .identifier = self.identifiers[@intCast(name_start)..@intCast(name_end)],
                    .description = self.descriptions[@intCast(text_start)..@intCast(text_end)],
                    .role = role,
                    .residues = self.residues[@intCast(start)..@intCast(end)],
                };
            }

            pub fn decoyBound(self: *const Reader) usize {
                return self.max_length;
            }

            pub fn decoyResidues(self: *const Reader, found: FileRow, out: []u8) ?[]u8 {
                if (self.decoy_method == .none) return null;
                decoy.peptideDecoy(out[0..found.residues.len], found.residues, self.kept);
                return out[0..found.residues.len];
            }

            pub fn decoyResiduesAt(self: *Reader, index: usize, out: []u8) error{BadSpaceFile}!?[]u8 {
                if (self.decoy_method == .none) return null;
                const residues = try self.rowResidues(index);
                decoy.peptideDecoy(out[0..residues.len], residues, self.kept);
                return out[0..residues.len];
            }

            fn recordAt(self: *Reader, start_at: u64, length: u32) error{BadSpaceFile}!Occurrence {
                const offset = std.math.cast(i64, start_at) orelse return self.failAt(.record_offsets, 0);
                var low: usize = 0;
                var high: usize = self.record_offsets.len - 1;
                while (low < high) {
                    const middle = low + (high - low + 1) / 2;
                    if (self.record_offsets[middle] <= offset) low = middle else high = middle - 1;
                }
                while (low + 1 < self.record_offsets.len and self.record_offsets[low + 1] <= offset) low += 1;
                if (low + 1 >= self.record_offsets.len or self.record_offsets[low] < 0 or offset + length > self.record_offsets[low + 1]) return self.failAt(.record_offsets, low * 8);
                const start: u64 = @intCast(offset - self.record_offsets[low]);
                return .{ .record = low, .start = @intCast(start), .end = @intCast(start + length) };
            }

            const LETTER_PAGE = 4096;

            fn letters(self: *Reader, start: usize, length: usize) error{BadSpaceFile}!void {
                if (length == 0) return;
                const page = start / LETTER_PAGE;
                if (page == (start + length - 1) / LETTER_PAGE and self.letter_pages.isSet(page)) return;
                return self.scanLetters(start, length);
            }

            noinline fn scanLetters(self: *Reader, start: usize, length: usize) error{BadSpaceFile}!void {
                const last = (start + length - 1) / LETTER_PAGE;
                var page = start / LETTER_PAGE;
                while (page <= last) : (page += 1) {
                    if (self.letter_pages.isSet(page)) continue;
                    const bytes = self.residues[page * LETTER_PAGE .. @min((page + 1) * LETTER_PAGE, self.residues.len)];
                    if (!allLetters(bytes)) return self.failAt(.residues, page * LETTER_PAGE + firstNonLetter(bytes).?);
                    self.letter_pages.set(page);
                }
            }

            fn firstNonLetter(bytes: []const u8) ?usize {
                for (bytes, 0..) |byte, at| {
                    if (byte -% 'A' >= 26) return at;
                }
                return null;
            }

            fn allLetters(bytes: []const u8) bool {
                const Lanes = @Vector(16, u8);
                const a: Lanes = @splat('A');
                if (bytes.len >= 16) {
                    var top: Lanes = @splat(0);
                    var at: usize = 0;
                    while (at + 16 < bytes.len) : (at += 16) top = @max(top, @as(Lanes, bytes[at..][0..16].*) -% a);
                    top = @max(top, @as(Lanes, bytes[bytes.len - 16 ..][0..16].*) -% a);
                    return @reduce(.Max, top) < 26;
                }
                if (bytes.len >= 8) {
                    const ends: [16]u8 = bytes[0..8].* ++ bytes[bytes.len - 8 ..][0..8].*;
                    return @reduce(.Max, @as(Lanes, ends) -% a) < 26;
                }
                var top: u8 = 0;
                for (bytes) |byte| top = @max(top, byte -% 'A');
                return top < 26;
            }

            fn failAt(self: *Reader, section: Section, within: u64) error{BadSpaceFile} {
                const index = @intFromEnum(section);
                self.diagnostic = .{ .section = index, .offset = self.frame.entry(index).offset + within };
                return error.BadSpaceFile;
            }
        };

        pub const OccurrenceList = struct {
            reader: *Reader,
            index: usize,
            length: u32,
            first: ?Index,
            repeat_at: usize,

            pub fn next(self: *OccurrenceList) error{BadSpaceFile}!?Occurrence {
                const reader = self.reader;
                if (self.first) |start| {
                    self.first = null;
                    return try reader.recordAt(start, self.length);
                }
                if (self.repeat_at >= reader.repeat_rows.len or reader.repeat_rows[self.repeat_at] != self.index) return null;
                const at = self.repeat_at;
                self.repeat_at += 1;
                const start = reader.repeat_starts[at];
                if (start + self.length > reader.residues.len) return reader.failAt(.repeat_starts, at * @sizeOf(Index));
                return try reader.recordAt(start, self.length);
            }
        };

        pub const Entries = struct {
            reader: *Reader,
            space: *Space,
            scratch: *spill.Scratch,
            groups: Iterator,
            row: usize,
            end: usize,
            bucket: usize = 0,

            pub fn init(allocator: std.mem.Allocator, io: std.Io, reader: *Reader, rows: RowRange) !Entries {
                const scratch = try allocator.create(spill.Scratch);
                errdefer allocator.destroy(scratch);
                scratch.* = spill.Scratch.init(allocator, io, .memory);
                errdefer scratch.deinit();
                const space = try allocator.create(Space);
                errdefer allocator.destroy(space);
                space.* = try Space.init(allocator, &reader.set, scratch);
                errdefer space.deinit();
                var result: Entries = .{
                    .reader = reader,
                    .space = space,
                    .scratch = scratch,
                    .groups = .{
                        .space = space,
                        .items = .empty,
                        .starts = &.{},
                        .cursors = &.{},
                        .arena = .empty,
                        .slice_of = &.{},
                        .read_buffer = &.{},
                        .placer = mods.Placer.init(allocator, space.modifications),
                        .form_limit = std.math.maxInt(usize),
                    },
                    .row = 0,
                    .end = 0,
                };
                result.seek(rows);
                return result;
            }

            pub fn deinit(self: *Entries) void {
                const allocator = self.space.allocator;
                self.groups.deinit();
                self.space.deinit();
                allocator.destroy(self.space);
                self.scratch.deinit();
                allocator.destroy(self.scratch);
            }

            pub fn seek(self: *Entries, rows: RowRange) void {
                const groups = &self.groups;
                self.row = @min(rows.start, self.reader.rowCount());
                self.end = @min(@max(rows.start, rows.end), self.reader.rowCount());
                self.bucket = if (rows.start < self.reader.rowCount()) self.reader.bucketOf(rows.start) else 0;
                groups.emission.clearRetainingCapacity();
                groups.emit_at = 0;
                groups.emit_form = 0;
                groups.next_id = 0;
            }

            pub fn next(self: *Entries) !?FileEntry {
                const place = (try self.nextPlace()) orelse return null;
                return self.entryOf(place.run, place.rank);
            }

            fn nextOfDelta(self: *Entries, delta: i128) !?FileEntry {
                while (try self.nextPlace()) |place| {
                    const groups = &self.groups;
                    const peptide_run = &groups.runs.items[place.run];
                    const form_mass = if (peptide_run.single) groups.group_base else groups.forms.items[peptide_run.forms_start + place.rank].mass;
                    if (@as(i128, form_mass) - groups.group_base == delta) return self.entryOf(place.run, place.rank);
                }
                return null;
            }

            fn nextPlace(self: *Entries) !?struct { run: u32, rank: u32 } {
                const groups = &self.groups;
                while (groups.emit_at == groups.emission.items.len) {
                    if (self.row >= self.end) return null;
                    try self.loadGroup();
                }
                const run_index = groups.emission.items[groups.emit_at];
                const rank = groups.emit_form;
                groups.emit_form += 1;
                if (groups.emit_form == groups.runs.items[run_index].forms_len) {
                    groups.emit_at += 1;
                    groups.emit_form = 0;
                }
                return .{ .run = run_index, .rank = rank };
            }

            fn entryOf(self: *const Entries, run_index: u32, rank: u32) FileEntry {
                const groups = &self.groups;
                const peptide_run = &groups.runs.items[run_index];
                const residues = groups.residuesOf(peptide_run);
                const collision = peptide_run.side == .decoy and peptide_run.collision;
                if (peptide_run.single) return .{
                    .id = groups.group_id + peptide_run.first,
                    .side = peptide_run.side,
                    .residues = residues,
                    .placement = .{},
                    .mass = groups.group_base,
                    .base = groups.group_base,
                    .pair = if (peptide_run.partner == NO_PARTNER) null else groups.group_id + groups.runs.items[peptide_run.partner].first,
                    .collision = collision,
                    .row = peptide_run.start,
                    .rank = 0,
                    .mask = peptide_run.ends_present,
                };
                const form = &groups.forms.items[peptide_run.forms_start + rank];
                return .{
                    .id = groups.group_id + peptide_run.first + rank,
                    .side = peptide_run.side,
                    .residues = residues,
                    .placement = form.placement,
                    .mass = form.mass,
                    .base = groups.group_base,
                    .pair = if (form.pair == NO_PAIR) null else groups.pair_base + form.pair,
                    .collision = collision,
                    .row = peptide_run.start,
                    .rank = rank,
                    .mask = form.mask & peptide_run.ends_present,
                };
            }

            fn loadGroup(self: *Entries) !void {
                const reader = self.reader;
                const groups = &self.groups;
                const allocator = self.space.allocator;
                const start = self.row;
                const bucket = reader.bucketFrom(start, self.bucket);
                self.bucket = bucket;
                const group_offset = reader.massOffset(start);
                const base = reader.massIn(start, bucket);
                const bucket_end = @min(self.end, reader.buckets[bucket + 1]);
                var end = start + 1;
                while (end < bucket_end and reader.massOffset(end) == group_offset) end += 1;
                self.row = end;
                groups.runs.clearRetainingCapacity();
                groups.forms.clearRetainingCapacity();
                groups.emission.clearRetainingCapacity();
                groups.scratch.clearRetainingCapacity();
                groups.emit_at = 0;
                groups.emit_form = 0;
                groups.group_id = groups.next_id;
                groups.group_base = base;
                groups.pair_base = groups.next_id;
                if (groups.runs.capacity < 2 * (end - start)) try groups.runs.ensureTotalCapacity(allocator, 2 * (end - start));
                var target_runs: usize = 0;
                for (start..end) |index| {
                    const found = try reader.rowIn(index, bucket, true, false);
                    const side: fasta.Side = if (found.sources.contains(.decoy)) .decoy else .target;
                    if (side == .target and target_runs < groups.runs.items.len) return reader.failAt(.rows, index * reader.row_width + 11);
                    const offset = groups.scratch.items.len;
                    try groups.scratch.appendSlice(allocator, found.residues);
                    groups.runs.appendAssumeCapacity(.{
                        .side = side,
                        .start = @intCast(index),
                        .len = 0,
                        .offset = @intCast(offset),
                        .residues_len = @intCast(found.residues.len),
                        .prefix = prefixOf(found.residues),
                        .ends_present = found.ends,
                        .collision = found.collision,
                    });
                    target_runs += @intFromBool(side == .target);
                }
                for (0..groups.runs.items.len) |peptide_run| try groups.expand(@intCast(peptide_run), base);
                groups.next_id += try groups.placeGroup(target_runs);
            }

            fn spread(self: *Entries, found: FileEntry) error{BadSpaceFile}!FileSpread {
                const reader = self.reader;
                const space = self.space;
                var each = try reader.occurrences(found.row, try reader.row(found.row));
                var result: FileSpread = .{ .spread = .{ .records = 0, .sources = .{}, .first = undefined, .holder = undefined }, .occurrences = 0 };
                var last: usize = 0;
                while (try each.next()) |occurrence| {
                    const holder = try reader.record(occurrence.record);
                    const protein_n = digest.startsProtein(occurrence.start, digest.initiatorStart(space.definition.initiator_met, holder.residues));
                    const ends = endsOf(protein_n, occurrence.end == holder.residues.len) & space.ends_used;
                    if ((found.mask >> @intCast(ends)) & 1 == 0) continue;
                    result.occurrences += 1;
                    if (result.spread.records != 0 and occurrence.record == last) continue;
                    if (result.spread.records == 0) {
                        result.spread.first = occurrence;
                        result.spread.holder = .{ .input = holder.input, .ordinal = holder.ordinal, .identifier = holder.identifier, .role = holder.role };
                    }
                    last = occurrence.record;
                    result.spread.records += 1;
                    result.spread.sources.insert(holder.role);
                }
                if (result.occurrences == 0) return reader.failAt(.rows, found.row * reader.row_width + 10);
                return result;
            }

            fn writeTable(self: *Entries, writer: *std.Io.Writer) !void {
                try writeTableHead(self.space, writer);
                var rows = TableRows{ .built = self.space, .writer = writer };
                var last: ?struct { usize, u8 } = null;
                while (try self.next()) |entry| {
                    const same = if (last) |seen| seen[0] == entry.row and seen[1] == entry.mask else false;
                    if (!same) {
                        last = .{ entry.row, entry.mask };
                        const held = try self.spread(entry);
                        rows.hold(held.spread, held.occurrences);
                    }
                    try rows.write(entry);
                }
            }
        };

        pub const Candidates = struct {
            reader: *Reader,
            row: usize,
            end: usize,
            pending: ?usize = null,
            bucket: usize = 0,
            decoy_residues: []u8,

            pub fn init(reader: *Reader, low: u64, high: u64, buffer: []u8) Candidates {
                std.debug.assert(reader.decoy_method == .none or buffer.len >= reader.decoyBound());
                var result: Candidates = .{ .reader = reader, .row = 0, .end = 0, .decoy_residues = buffer };
                result.reset(low, high);
                return result;
            }

            fn reset(self: *Candidates, low: u64, high: u64) void {
                const rows = self.reader.window(low, high);
                self.row = rows.start;
                self.end = rows.end;
                self.pending = null;
                self.bucket = if (rows.start < rows.end) self.reader.bucketOf(rows.start) else 0;
            }

            pub inline fn next(self: *Candidates) error{BadSpaceFile}!?FileCandidate {
                if (self.pending) |index| {
                    self.pending = null;
                    const found = try self.reader.rowIn(index, self.bucket, false, false);
                    var generated = candidateOf(index, found);
                    generated.decoy = true;
                    generated.residues = self.reader.decoyResidues(found, self.decoy_residues).?;
                    return generated;
                }
                if (self.row >= self.end) return null;
                const index = self.row;
                self.row += 1;
                if (index + PREFETCH_ROWS < self.end) self.reader.prefetchResidues(index + PREFETCH_ROWS);
                self.bucket = self.reader.bucketFrom(index, self.bucket);
                const found = try self.reader.rowIn(index, self.bucket, true, false);
                if (!found.sources.contains(.decoy) and self.reader.decoy_method != .none) self.pending = index;
                return candidateOf(index, found);
            }

            inline fn candidateOf(index: usize, found: FileRow) FileCandidate {
                return .{
                    .row = index,
                    .decoy = false,
                    .residues = found.residues,
                    .mass = found.mass,
                    .sites = found.sites,
                    .ends = found.ends,
                    .starts_protein = found.starts_protein,
                    .ends_protein = found.ends_protein,
                    .collision = found.collision,
                    .sources = found.sources,
                };
            }
        };

        pub const Keys = struct {
            entries: Entries,
            decoy_residues: std.ArrayList(u8) = .empty,

            pub fn init(allocator: std.mem.Allocator, io: std.Io, reader: *Reader) !Keys {
                return .{ .entries = try targetSide(allocator, io, reader, .{ .start = 0, .end = 0 }) };
            }

            pub fn deinit(self: *Keys) void {
                self.decoy_residues.deinit(self.entries.space.allocator);
                self.entries.deinit();
            }

            pub fn get(self: *Keys, wanted: FileKey) !?FilePeptidoform {
                const reader = self.entries.reader;
                if (wanted.row >= reader.rowCount()) return null;
                self.entries.seek(.{ .start = wanted.row, .end = @as(usize, wanted.row) + 1 });
                while (try self.entries.next()) |entry| {
                    if (entry.rank != wanted.rank) continue;
                    if (!wanted.decoy) return Peptidoforms.give(&entry, false);
                    if (reader.decoy_method == .none or entry.side == .decoy) return null;
                    const found = try generatedDecoy(&self.entries, &self.decoy_residues, &entry);
                    return Peptidoforms.give(&found, true);
                }
                return null;
            }
        };

        const DeltaLane = struct {
            entries: Entries,
            delta: i128,
            needs: ?[]const SiteNeed = null,
            rows: RowRange = .{ .start = 0, .end = 0 },
            head: ?FileEntry = null,
            decoy: ?FileEntry = null,
            decoy_residues: std.ArrayList(u8) = .empty,

            fn deinit(self: *DeltaLane) void {
                self.decoy_residues.deinit(self.entries.space.allocator);
                self.entries.deinit();
            }

            fn nextHeld(self: *DeltaLane, needs: []const SiteNeed) !?FileEntry {
                const reader = self.entries.reader;
                const unmodified = SiteNeeds.onlyUnmodified(needs);
                while (true) {
                    if (!unmodified) {
                        if (try self.entries.nextOfDelta(self.delta)) |entry| return entry;
                    }
                    const row = while (self.rows.start < self.rows.end) {
                        const row = self.rows.start;
                        self.rows.start += 1;
                        if (unmodified or SiteNeeds.hold(reader.siteWord(row), reader.rowFlags(row), needs)) break row;
                    } else return null;
                    if (unmodified) {
                        if (row + PREFETCH_ROWS < self.rows.end) reader.prefetchResidues(row + PREFETCH_ROWS);
                        return try unmodifiedEntry(&self.entries, row);
                    }
                    self.entries.row = row;
                    self.entries.end = row + 1;
                }
            }

            fn advance(self: *DeltaLane, generated: bool) !void {
                self.head = null;
                self.decoy = null;
                self.head = if (self.needs) |needs| try self.nextHeld(needs) else try self.entries.nextOfDelta(self.delta);
                const entry = if (self.head) |*found| found else return;
                if (generated and entry.side == .target) self.decoy = try generatedDecoy(&self.entries, &self.decoy_residues, entry);
            }
        };

        inline fn unmodifiedEntry(entries: *Entries, row: usize) error{BadSpaceFile}!FileEntry {
            const reader = entries.reader;
            entries.bucket = reader.bucketFrom(row, entries.bucket);
            const found = try reader.rowIn(row, entries.bucket, true, false);
            const side: fasta.Side = if (found.sources.contains(.decoy)) .decoy else .target;
            return .{
                .id = 0,
                .side = side,
                .residues = found.residues,
                .placement = .{},
                .mass = found.mass,
                .base = found.mass,
                .pair = null,
                .collision = side == .decoy and found.collision,
                .row = row,
                .rank = 0,
                .mask = found.ends,
            };
        }

        fn generatedDecoy(entries: *const Entries, buffer: *std.ArrayList(u8), target: *const FileEntry) !FileEntry {
            const space = entries.space;
            try buffer.resize(space.allocator, target.residues.len);
            decoy.peptideDecoy(buffer.items, target.residues, space.kept);
            return .{
                .id = target.id,
                .side = .decoy,
                .residues = buffer.items,
                .placement = mirror(&target.placement, @intCast(target.residues.len), space.kept),
                .mass = target.mass,
                .base = target.base,
                .pair = target.pair,
                .collision = entries.reader.flagsOf(target.row).collision,
                .row = target.row,
                .rank = target.rank,
                .mask = target.mask,
            };
        }

        fn targetSide(allocator: std.mem.Allocator, io: std.Io, reader: *Reader, rows: RowRange) !Entries {
            var entries = try Entries.init(allocator, io, reader, rows);
            entries.space.decoy_method = .none;
            return entries;
        }

        fn baseRows(reader: *const Reader, low: i128, high: i128) RowRange {
            const from: u64 = @intCast(std.math.clamp(low, 0, std.math.maxInt(u64)));
            const to: u64 = @intCast(std.math.clamp(high, 0, std.math.maxInt(u64)));
            if (to <= from) {
                const at = reader.firstAtLeast(from, false);
                return .{ .start = at, .end = at };
            }
            return reader.window(from, to - 1);
        }

        pub const Peptidoforms = struct {
            allocator: std.mem.Allocator,
            needs: ?SiteNeeds,
            lanes: std.ArrayList(DeltaLane) = .empty,
            generated: bool,
            pending: ?usize = null,
            stale: ?usize = null,

            pub fn init(allocator: std.mem.Allocator, io: std.Io, reader: *Reader, low: u64, high: u64) !Peptidoforms {
                const plan = &reader.set.modifications;
                var result: Peptidoforms = .{ .allocator = allocator, .needs = try SiteNeeds.of(allocator, plan, &reader.site_columns), .generated = reader.decoy_method != .none };
                errdefer result.deinit();
                if (result.needs) |*needs| {
                    const window = reader.set.mass orelse mass.Window{};
                    const from = @max(low, window.min);
                    const to = if (window.max) |most| @min(high, most +| 1) else high;
                    if (to > from) for (needs.deltas.keys(), needs.deltas.values()) |delta, *held| try result.addLane(io, reader, from, to, delta, held.items);
                    return result;
                }
                var deltas: std.AutoArrayHashMapUnmanaged(i128, void) = .empty;
                defer deltas.deinit(allocator);
                {
                    const bounds = plan.deltaBounds();
                    var entries = try targetSide(allocator, io, reader, baseRows(reader, @as(i128, low) - bounds.up, @as(i128, high) + bounds.down));
                    defer entries.deinit();
                    while (try entries.next()) |entry| {
                        if (entry.mass >= low and entry.mass < high) try deltas.put(allocator, @as(i128, entry.mass) - entry.base, {});
                    }
                }
                for (deltas.keys()) |delta| try result.addLane(io, reader, low, high, delta, null);
                return result;
            }

            fn addLane(self: *Peptidoforms, io: std.Io, reader: *Reader, low: u64, high: u64, delta: i128, needs: ?[]const SiteNeed) !void {
                const rows = baseRows(reader, @as(i128, low) - delta, @as(i128, high) - delta);
                if (rows.start == rows.end) return;
                try self.lanes.ensureUnusedCapacity(self.allocator, 1);
                var lane: DeltaLane = .{ .entries = try targetSide(self.allocator, io, reader, rows), .delta = delta, .needs = needs, .rows = rows };
                errdefer lane.deinit();
                if (needs != null) lane.entries.end = lane.entries.row;
                try lane.advance(self.generated);
                if (lane.head == null) lane.deinit() else self.lanes.appendAssumeCapacity(lane);
            }

            pub fn deinit(self: *Peptidoforms) void {
                for (self.lanes.items) |*lane| lane.deinit();
                self.lanes.deinit(self.allocator);
                if (self.needs) |*needs| needs.deinit(self.allocator);
            }

            pub fn next(self: *Peptidoforms) !?FilePeptidoform {
                if (self.stale) |index| {
                    self.stale = null;
                    try self.lanes.items[index].advance(self.generated);
                }
                if (self.pending) |index| {
                    self.pending = null;
                    self.stale = index;
                    if (self.lanes.items[index].decoy) |*found| return give(found, true);
                }
                var least: ?*const FileEntry = null;
                var chosen: usize = 0;
                for (self.lanes.items, 0..) |*lane, index| {
                    const head = if (lane.head) |*found| found else continue;
                    if (least) |best| {
                        if (!peptidoformBefore(head, best)) continue;
                    }
                    least = head;
                    chosen = index;
                }
                const head = least orelse return null;
                if (self.lanes.items[chosen].decoy != null) self.pending = chosen else self.stale = chosen;
                return give(head, false);
            }

            fn give(found: *const FileEntry, generated: bool) FilePeptidoform {
                return .{
                    .row = found.row,
                    .rank = found.rank,
                    .decoy = generated,
                    .side = found.side,
                    .residues = found.residues,
                    .placement = found.placement,
                    .mass = found.mass,
                    .collision = found.collision,
                };
            }
        };
    };
}

// --- Tests ---

test "[unit] - [space file]: site counts decide a form's delta only when each modification adds one delta, shares no residue, and needs none at an end" {
    const allocator = std.testing.allocator;
    const Case = struct { fixed: []const []const u8 = &.{}, variable: []const []const u8, limit: usize, combinations: ?usize };
    const cases = [_]Case{
        .{ .variable = &.{}, .limit = 0, .combinations = 1 },
        .{ .variable = &.{"[Oxidation]@M"}, .limit = 3, .combinations = 4 },
        .{ .fixed = &.{"[Carbamidomethyl]@C"}, .variable = &.{ "[Oxidation]@M", "[Phospho]@S,T,Y" }, .limit = 3, .combinations = 10 },
        .{ .variable = &.{ "[Oxidation]@M^1", "[Phospho]@S,T,Y" }, .limit = 3, .combinations = 7 },
        .{ .fixed = &.{"[Carbamidomethyl]@C"}, .variable = &.{"[Nethylmaleimide]@C"}, .limit = 2, .combinations = 3 },
        .{ .fixed = &.{"[Carbamidomethyl]@C"}, .variable = &.{"[Oxidation]@M,C"}, .limit = 2, .combinations = null },
        .{ .variable = &.{ "[Oxidation]@M", "[Carbamidomethyl]@M" }, .limit = 1, .combinations = null },
        .{ .variable = &.{"[Acetyl]@Protein-N-term"}, .limit = 1, .combinations = 2 },
        .{ .variable = &.{ "[Acetyl]@Protein-N-term,K", "[Oxidation]@M" }, .limit = 2, .combinations = 9 },
        .{ .variable = &.{ "[Acetyl]@N-term,K^1", "[Amidated]@C-term" }, .limit = 3, .combinations = 6 },
        .{ .variable = &.{"[Gln->pyro-Glu]@N-term:Q"}, .limit = 1, .combinations = null },
        .{ .fixed = &.{"[TMT6plex]@N-term"}, .variable = &.{"[Oxidation]@M"}, .limit = 1, .combinations = null },
        .{ .variable = &.{ "[Oxidation]@M", "[Phospho]@S", "[Deamidated]@N", "[Methyl]@K" }, .limit = 5, .combinations = null },
    };
    for (cases) |case| {
        var plan: mods.Plan = .{};
        for (case.fixed) |text| try plan.add(.fixed, text);
        for (case.variable) |text| try plan.add(.variable, text);
        try plan.finish(if (case.variable.len > 0) case.limit else null, false);
        var needs = try SiteNeeds.of(allocator, &plan, &SiteColumns.of(&plan));
        defer if (needs) |*found| found.deinit(allocator);
        var listed: usize = 0;
        if (needs) |*found| for (found.deltas.values()) |held| {
            listed += held.items.len;
        };
        try std.testing.expectEqual(case.combinations orelse 0, listed);
        try std.testing.expectEqual(case.combinations != null, needs != null);
        if (needs) |*found| for (found.deltas.keys(), found.deltas.values()) |delta, held| {
            try std.testing.expectEqual(delta == 0, SiteNeeds.onlyUnmodified(held.items));
        };
    }
    try std.testing.expect(SiteNeeds.hold(0x02ff, 1, &.{.{ .sites = 0x0201 }}));
    try std.testing.expect(SiteNeeds.hold(0x0080, 1, &.{ .{ .sites = 0x0100 }, .{ .sites = 0x0005 } }));
    try std.testing.expect(!SiteNeeds.hold(0x0104, 1, &.{ .{ .sites = 0x0200 }, .{ .sites = 0x0005 } }));
    try std.testing.expect(SiteNeeds.hold(0, 0x09, &.{.{ .ends = N_ENDS & C_ENDS }}));
    try std.testing.expect(!SiteNeeds.hold(0, 0x15, &.{.{ .ends = N_ENDS }}));
}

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

fn sortByComparison(items: []Item, order: ItemOrder) void {
    std.mem.sort(Item, items, order, struct {
        fn lessThan(o: ItemOrder, a: Item, b: Item) bool {
            return o.lessThan(&a, &b);
        }
    }.lessThan);
}

test "[property] - [search space]: occurrences of one key sort as by comparison" {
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
    sortByComparison(&expected, order);
    for ([_]usize{ 32, 1, 0 }) |budget| {
        var actual = items;
        sortSameKey(&actual, order, budget);
        for (expected, actual) |want, got| try std.testing.expectEqual(want.offset, got.offset);
    }
}

test "[property] - [search space]: occurrences of one key, many copies of peptides sharing long prefixes, sort through the radix as by comparison" {
    var prng = std.Random.DefaultPrng.init(0x5aed);
    const random = prng.random();
    var store: [400 * 40]u8 = undefined;
    var items: [400]Item = undefined;
    for (0..60) |_| {
        var stem: [32]u8 = undefined;
        const stem_len = 4 + random.uintLessThan(usize, stem.len - 3);
        for (stem[0..stem_len]) |*letter| letter.* = "ACDEGILK"[random.uintLessThan(usize, 8)];
        var peptides: [5][40]u8 = undefined;
        var lengths: [5]usize = undefined;
        for (&peptides, &lengths) |*peptide, *len| {
            const kept = if (random.uintLessThan(usize, 4) == 0) 4 + random.uintLessThan(usize, stem_len - 3) else stem_len;
            const tail = random.uintLessThan(usize, 7);
            @memcpy(peptide[0..kept], stem[0..kept]);
            for (peptide[kept..][0..tail]) |*letter| letter.* = "IL"[random.uintLessThan(usize, 2)];
            len.* = kept + tail;
        }
        const count = 33 + random.uintLessThan(usize, items.len - 32);
        var at: usize = 0;
        for (items[0..count]) |*item| {
            const pick = random.uintLessThan(usize, peptides.len);
            const residues = peptides[pick][0..lengths[pick]];
            @memcpy(store[at..][0..residues.len], residues);
            item.* = .{ .key = itemKey(5, .target, residues[0..4]), .offset = @intCast(at), .len = @intCast(residues.len), .ends = 0 };
            at += residues.len;
        }
        random.shuffle(Item, items[0..count]);
        const order = ItemOrder{ .residues = store[0..at], .layout = .store };
        var expected = items;
        sortByComparison(expected[0..count], order);
        sortItems(items[0..count], order);
        for (expected[0..count], items[0..count]) |want, got| try std.testing.expectEqual(want.offset, got.offset);
    }
}

test "[property] - [search space]: placement keys order as placements, and mirroring reverses the kept residues' marks" {
    var prng = std.Random.DefaultPrng.init(0x9ace);
    const random = prng.random();
    var placements: [64]mods.Placement = undefined;
    for (0..2000) |_| {
        const len: u32 = 1 + random.uintLessThan(u32, 12);
        for (&placements) |*one| {
            one.* = .{};
            var slot: u32 = 0;
            while (one.len < 6) {
                slot += random.uintLessThan(u32, 5);
                if (slot > len + 1) break;
                one.push(slot, @enumFromInt(random.uintLessThan(u8, 40)));
                slot += 1;
            }
        }
        for (placements[0..63], placements[1..]) |*a, *b| {
            const want = mods.Placement.order(a, b);
            const ka = placementKey(a);
            const kb = placementKey(b);
            if (ka != WIDE_KEY and kb != WIDE_KEY) try std.testing.expectEqual(want, std.math.order(ka, kb));
            for ([_]decoy.Kept{ .last, .first, .both }) |kept| {
                var want_mirror: mods.Placement = .{};
                var moved: [8]struct { u32, u8 } = undefined;
                for (a.slots[0..a.len], a.ids[0..a.len], 0..) |slot, id, at| {
                    const to: u32 = if (slot == 0 or slot == len + 1) slot else @intCast(decoy.peptideReverse(kept, slot - 1, len) + 1);
                    moved[at] = .{ to, @intFromEnum(id) };
                }
                std.mem.sort(struct { u32, u8 }, moved[0..a.len], {}, struct {
                    pub fn lessThan(_: void, x: struct { u32, u8 }, y: struct { u32, u8 }) bool {
                        return x[0] < y[0];
                    }
                }.lessThan);
                for (moved[0..a.len]) |mark| want_mirror.push(mark[0], @enumFromInt(mark[1]));
                const got = mirror(a, len, kept);
                try std.testing.expectEqual(mods.Placement.order(&want_mirror, &got), .eq);
            }
        }
    }
}

test "[property] - [search space]: packed keys decode to their placements and mirror as placements do" {
    var prng = std.Random.DefaultPrng.init(0xdec0);
    const random = prng.random();
    for (0..20000) |_| {
        const len: u32 = 1 + random.uintLessThan(u32, 40);
        var marks: mods.Placement = .{};
        var slot: u32 = 1;
        while (marks.len < 4 and slot <= len) {
            if (random.boolean()) marks.push(slot, @enumFromInt(random.uintLessThan(u8, 32)));
            slot += 1 + random.uintLessThan(u32, 4);
        }
        const key = placementKey(&marks);
        try std.testing.expectEqual(.eq, mods.Placement.order(&marks, &decodeKey(key)));
        for ([_]decoy.Kept{ .last, .first, .both }) |kept| {
            const mirrored = mirror(&marks, len, kept);
            try std.testing.expectEqual(placementKey(&mirrored), mirroredKey(&marks, len, kept));
        }
    }
}

fn addText(built: *Space, allocator: std.mem.Allocator, text: []const u8, role: fasta.Role) !void {
    var source = std.Io.Reader.fixed(text);
    var reader = fasta.Reader.init(allocator, &source, 0, .strict);
    defer reader.deinit();
    try built.add(&reader, role);
}

const TestInput = struct { role: fasta.Role, text: []const u8 };

const TestSpace = struct {
    scratch: spill.Scratch,
    built: Space,

    fn open(self: *TestSpace, allocator: std.mem.Allocator, settings: *const Definition, test_inputs: []const TestInput, parent: ?[]const u8, tuning: Tuning) !void {
        self.scratch = spill.Scratch.init(allocator, std.testing.io, if (parent) |path| .{ .disk = path } else .memory);
        errdefer self.scratch.deinit();
        self.built = try Space.initTuned(allocator, settings, &self.scratch, tuning);
        errdefer self.built.deinit();
        for (test_inputs) |input| try addText(&self.built, allocator, input.text, input.role);
    }

    fn deinit(self: *TestSpace) void {
        self.built.deinit();
        self.scratch.deinit();
    }

    fn expectScratch(self: *const TestSpace, counts: Built) !void {
        if (self.scratch.place == .disk) try std.testing.expectEqual(self.built.plan_counts.scratch_bytes + counts.scratch_bytes, self.scratch.written);
    }
};

fn testSpace(allocator: std.mem.Allocator, settings: *const Definition, test_inputs: []const TestInput, parent: ?[]const u8, tuning: Tuning) ![]u8 {
    var made: TestSpace = undefined;
    try made.open(allocator, settings, test_inputs, parent, tuning);
    defer made.deinit();
    const built = &made.built;
    var out: std.Io.Writer.Allocating = .init(allocator);
    errdefer out.deinit();
    const writer = &out.writer;
    var entries = try built.iterator();
    defer entries.deinit();
    while (try entries.next()) |entry| {
        try writer.print("{d} {s} ", .{ entry.id, @tagName(entry.side) });
        try mods.writePeptidoform(built.modifications, entry.residues, &entry.placement, writer);
        try writer.print(" {d} {?d} {d}", .{ entry.mass, entry.pair, @intFromBool(entry.collision) });
        var each = entry.occurrences.iterator();
        while (try each.next()) |occurrence| try writer.print(" {d}:{d}-{d}", .{ occurrence.record, occurrence.start, occurrence.end });
        const spread = entry.occurrences.spread();
        try writer.print(" | {d} {d}:{d}-{d} {s} {d} {d}", .{ spread.records, spread.first.record, spread.first.start, spread.first.end, spread.holder.identifier, spread.holder.input, spread.holder.ordinal });
        for (std.enums.values(fasta.Role)) |role| {
            if (spread.sources.contains(role)) try writer.print(" {s}", .{@tagName(role)});
        }
        try writer.writeByte('\n');
    }
    const counts = try entries.finish();
    try writer.print("{d} {d} {d} {d} {d}\n", .{ counts.occurrences, counts.peptidoforms, counts.targets, counts.decoys, counts.collisions });
    try made.expectScratch(counts);
    return out.toOwnedSlice();
}

fn testFile(allocator: std.mem.Allocator, settings: *const Definition, test_inputs: []const TestInput, parent: ?[]const u8, tuning: Tuning) ![]u8 {
    var scratch = spill.Scratch.init(allocator, std.testing.io, if (parent) |path| .{ .disk = path } else .memory);
    defer scratch.deinit();
    var built = try Space.initTuned(allocator, settings, &scratch, tuning);
    defer built.deinit();
    var bytes: mzpithos.Bytes = .empty;
    defer bytes.deinit(allocator);
    var file = try FileWriter.init(allocator, .{ .memory = &bytes }, &scratch, settings);
    defer file.deinit();
    built.file = &file;
    for (test_inputs) |input| {
        try addText(&built, allocator, input.text, input.role);
        var content: streams.ContentHash = .{};
        content.update(input.text);
        try file.input(input.role, content);
    }
    const written = try built.writeFile(&file);
    var diagnostic: mzpithos.Diagnostic = .{};
    const opened = try mzpithos.open(allocator, bytes.items, &diagnostic);
    try mzpithos.verify(opened, &diagnostic);
    try std.testing.expectEqual(written.identity, opened.identity);
    return allocator.dupe(u8, bytes.items);
}

const LeakCheck = std.heap.DebugAllocator(.{ .stack_trace_frames = 0 });

fn expectNoLeak(checked: *LeakCheck) void {
    if (checked.deinit() == .leak) @panic("the test leaked memory");
}

fn expectTuningsAgree(settings: *const Definition, test_inputs: []const TestInput, tunings: []const Tuning, turn: ?usize) !void {
    var checked: LeakCheck = .init;
    defer expectNoLeak(&checked);
    const allocator = checked.allocator();
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    const expected = try testSpace(allocator, settings, test_inputs, null, .{});
    defer allocator.free(expected);
    const expected_file = try testFile(allocator, settings, test_inputs, null, .{});
    defer allocator.free(expected_file);
    for ([_]?[]const u8{ null, parent }, 0..) |place, at| for (tunings, 0..) |tuning, index| {
        if (turn) |first| if ((first + index) % 2 != at) continue;
        const actual = try testSpace(allocator, settings, test_inputs, place, tuning);
        defer allocator.free(actual);
        try std.testing.expectEqualStrings(expected, actual);
        var sliced = tuning;
        sliced.packed_peptides = false;
        const actual_file = try testFile(allocator, settings, test_inputs, place, sliced);
        defer allocator.free(actual_file);
        try std.testing.expectEqualSlices(u8, expected_file, actual_file);
    };
}

fn appendRandomRecords(allocator: std.mem.Allocator, random: std.Random, text: *std.ArrayList(u8), input: usize, records: usize, alphabet: []const u8) !void {
    for (0..records) |record| {
        try text.print(allocator, ">i{d}r{d}\n", .{ input, record });
        for (0..12 + random.uintLessThan(usize, 20)) |_| try text.append(allocator, alphabet[random.uintLessThan(usize, alphabet.len)]);
        try text.append(allocator, '\n');
    }
}

test "[property] - [search space]: every slice size, pass size, and layout gives the same listings and file bytes" {
    var prng = std.Random.DefaultPrng.init(0x51ce);
    const random = prng.random();
    const plan = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y" },
        .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
    };
    const plan_limit = 2;
    const tunings = [_]Tuning{
        .{ .layout = .arena },
        .{ .capacity = 3 },
        .{ .layout = .arena, .capacity = 8, .pass_slices = 1 },
        .{ .layout = .arena, .capacity = 8, .spool_buffer = 64 },
        .{ .capacity = 3, .divide_bins = 1 },
        .{ .layout = .arena, .capacity = 8, .divide_bins = 2 },
        .{ .layout = .arena, .slice_bytes = 4000, .spool_buffer = 64 },
        .{ .store_bytes = 200, .capacity = 8 },
    };
    for (0..4) |trial| {
        var texts: [2]std.ArrayList(u8) = .{ .empty, .empty };
        defer for (&texts) |*text| text.deinit(std.testing.allocator);
        for (&texts, 0..) |*text, input| {
            try appendRandomRecords(std.testing.allocator, random, text, input, 3 + random.uintLessThan(usize, 4), "MSTYKRPCAGLIE");
        }
        const test_inputs = [_]TestInput{ .{ .role = .target, .text = texts[0].items }, .{ .role = .contaminant, .text = texts[1].items } };
        const settings = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .specificity = if (trial % 2 == 0) .semi else .full,
            .missed = 2,
            .modifications = &plan,
            .max_variable = plan_limit,
        }, null);
        try expectTuningsAgree(&settings, &test_inputs, &tunings, trial / 2);
    }
}

test "[unit] - [space file]: record starts keep their low words and the records where the high word rises" {
    const allocator = std.testing.allocator;
    var starts: RecordStarts = .{};
    defer starts.deinit(allocator);
    const four_gib: u64 = 1 << 32;
    const given = [_]u64{ 0, 5, four_gib - 1, four_gib, four_gib + 7, 2 * four_gib - 2, 2 * four_gib + 1, 2 * four_gib + 1, 4 * four_gib + 9 };
    for (given) |start| try starts.append(allocator, start);
    try std.testing.expectEqual(given.len, starts.len());
    for (given, 0..) |start, index| try std.testing.expectEqual(start, starts.get(index));
    try std.testing.expectEqual(@as(usize, 4), starts.rises.items.len);
}

test "[property] - [space file]: a wide file reads back as the narrow file of the same space, row by row, and each refuses the other's kind" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x3b1d);
    const random = prng.random();
    const plan = [_]definition.Declaration{
        .{ .kind = .variable, .text = "[Oxidation]@M" },
        .{ .kind = .variable, .text = "[Phospho]@S,T,Y" },
        .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" },
    };
    for (0..6) |trial| {
        var texts: [2]std.ArrayList(u8) = .{ .empty, .empty };
        defer for (&texts) |*text| text.deinit(allocator);
        for (&texts, 0..) |*text, input| {
            try appendRandomRecords(allocator, random, text, input, 3 + random.uintLessThan(usize, 4), "MSTYKRPCAGLIE");
            if (trial % 3 == 0) {
                const len = @min(texts[0].items.len, 60);
                try text.ensureUnusedCapacity(allocator, len);
                text.appendSliceAssumeCapacity(texts[0].items[0..len]);
            }
        }
        const test_inputs = [_]TestInput{ .{ .role = .target, .text = texts[0].items }, .{ .role = .contaminant, .text = texts[1].items } };
        const settings = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .specificity = if (trial % 2 == 0) .semi else .full,
            .missed = 2,
            .modifications = &plan,
            .max_variable = 2,
        }, null);
        const narrow_file = try testFile(allocator, &settings, &test_inputs, null, .{});
        defer allocator.free(narrow_file);
        const wide_file = try testFile(allocator, &settings, &test_inputs, null, .{ .wide_file = true });
        defer allocator.free(wide_file);
        const narrow_bytes = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), narrow_file.len);
        defer allocator.free(narrow_bytes);
        @memcpy(narrow_bytes, narrow_file);
        const wide_bytes = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), wide_file.len);
        defer allocator.free(wide_bytes);
        @memcpy(wide_bytes, wide_file);
        var diagnostic: mzpithos.Diagnostic = .{};
        var narrow_reader = try FileReader.open(allocator, narrow_bytes, &diagnostic);
        defer narrow_reader.deinit();
        var wide_reader = try wide.Reader.open(allocator, wide_bytes, &diagnostic);
        defer wide_reader.deinit();
        try std.testing.expectError(error.WideSpaceFile, FileReader.open(allocator, wide_bytes, &diagnostic));
        try std.testing.expectError(error.NarrowSpaceFile, wide.Reader.open(allocator, narrow_bytes, &diagnostic));
        try std.testing.expectEqual(FILE_KIND_VERSION_WIDE, wide_reader.frame.kind_version);
        try wide_reader.verify();
        try std.testing.expectEqual(narrow_reader.rowCount(), wide_reader.rowCount());
        for (0..narrow_reader.rowCount()) |index| {
            try std.testing.expectEqualDeep(try narrow_reader.row(index), try wide_reader.row(index));
            try std.testing.expectEqual(@as(u64, narrow_reader.rowStart(index)), wide_reader.rowStart(index));
            var narrow_found = try narrow_reader.occurrencesAt(index);
            var wide_found = try wide_reader.occurrencesAt(index);
            while (try narrow_found.next()) |occurrence| try std.testing.expectEqual(occurrence, (try wide_found.next()).?);
            try std.testing.expectEqual(@as(?Occurrence, null), try wide_found.next());
        }
        for (0..narrow_reader.record_roles.len) |index| try std.testing.expectEqualDeep(try narrow_reader.record(index), try wide_reader.record(index));
        var narrow_table: std.Io.Writer.Allocating = .init(allocator);
        defer narrow_table.deinit();
        var wide_table: std.Io.Writer.Allocating = .init(allocator);
        defer wide_table.deinit();
        try narrow_reader.writeTable(std.testing.io, &narrow_table.writer);
        try wide_reader.writeTable(std.testing.io, &wide_table.writer);
        try std.testing.expectEqualStrings(narrow_table.written(), wide_table.written());
    }
}

fn testCounts(allocator: std.mem.Allocator, settings: *const Definition, test_inputs: []const TestInput, tuning: Tuning) ![5]u64 {
    var made: TestSpace = undefined;
    try made.open(allocator, settings, test_inputs, null, tuning);
    defer made.deinit();
    const built = &made.built;
    var entries = try built.iterator();
    defer entries.deinit();
    const counts = try entries.finish();
    return .{ counts.occurrences, counts.peptidoforms, counts.targets, counts.decoys, counts.collisions };
}

const PackedCase = struct {
    settings: Definition,
    texts: [3]std.ArrayList(u8) = @splat(.empty),
    inputs: [3]TestInput = undefined,
    len: usize = 1,

    const VARIABLE = [_][]const u8{ "[Oxidation]@M", "[Phospho]@S,T,Y", "[Deamidated]@N,Q^1", "[Ammonia-loss]@N", "[Dioxidation]@M,C", "[Methyl]@L", "[Acetyl]@Protein-N-term,K", "[Formyl]@Protein-N-term", "[Carbamyl]@N-term,K", "[Amidated]@Protein-C-term^1", "[Gln->pyro-Glu]@N-term:Q", "[Ethyl]@C-term:K,R" };
    const FIXED = [_][]const u8{ "[Carbamidomethyl]@C", "[TMT6plex]@N-term,K", "[Label:18O(1)]@C-term" };

    fn init(allocator: std.mem.Allocator, random: std.Random) !PackedCase {
        var declared: std.ArrayList(definition.Declaration) = .empty;
        for (FIXED) |text| if (random.uintLessThan(u8, 5) < 2) try declared.append(allocator, .{ .kind = .fixed, .text = text });
        var variable = false;
        for (VARIABLE) |text| if (random.uintLessThan(u8, 4) == 0) {
            try declared.append(allocator, .{ .kind = .variable, .text = text });
            variable = true;
        };
        const reach = ([_]usize{ 12, 25, 26, PACKED_LETTERS })[random.uintLessThan(usize, 4)];
        const least = 1 + random.uintLessThan(usize, @min(reach, 14));
        const longest = @min(reach, least + random.uintAtMost(usize, reach - least));
        const low = random.uintLessThan(u64, 1500) * mass.PER_DALTON;
        const specificity: digest.Specificity = switch (random.uintLessThan(u8, 4)) {
            0 => .full,
            1 => .semi,
            else => .none,
        };
        var fields: definition.Fields = .{
            .rule = try rules.resolve(([_][]const u8{ "trypsin", "asp-n", "lys-c" })[random.uintLessThan(usize, 3)]),
            .specificity = specificity,
            .missed = if (specificity == .none) null else random.uintLessThan(usize, 3),
            .length = .{ .min = least, .max = longest },
            .initiator_met = random.boolean(),
            .ambiguity = if (random.boolean()) .skip else .reject,
            .mass = if (random.boolean()) null else .{ .min = low, .max = low + random.uintLessThan(u64, 2000) * mass.PER_DALTON },
            .modifications = declared.items,
            .max_variable = if (variable) random.uintAtMost(usize, 3) else null,
            .decoys = .{ .method = random.enumValue(definition.Decoys.Method) },
            .identity = if (random.boolean()) .il else .exact,
        };
        var result: PackedCase = .{
            .settings = definition.init(fields, null) catch |err| switch (err) {
                error.IlMassMismatch => blk: {
                    fields.identity = .exact;
                    break :blk try definition.init(fields, null);
                },
                else => return err,
            },
        };
        result.len = 1 + random.uintLessThan(usize, 3);
        const supplied = result.settings.decoys.?.method == .none and random.boolean();
        const roles = [_]fasta.Role{ .target, if (supplied) .decoy else .contaminant, .entrapment };
        for (0..result.len) |input| {
            try appendRandomRecords(allocator, random, &result.texts[input], input, 1 + random.uintLessThan(usize, 5), if (random.boolean()) "MSTYKRPCAGLIENQDXU" else "ILK");
            result.inputs[input] = .{ .role = roles[input], .text = result.texts[input].items };
        }
        return result;
    }

    fn space(self: *const PackedCase, allocator: std.mem.Allocator, scratch: *spill.Scratch, tuning: Tuning) !Space {
        var arena = tuning;
        arena.layout = .arena;
        var built = try Space.initTuned(allocator, &self.settings, scratch, arena);
        errdefer built.deinit();
        for (self.inputs[0..self.len]) |input| try addText(&built, allocator, input.text, input.role);
        return built;
    }

    fn file(self: *const PackedCase, allocator: std.mem.Allocator, tuning: Tuning) ![]u8 {
        var arena = tuning;
        arena.layout = .arena;
        return testFile(allocator, &self.settings, self.inputs[0..self.len], null, arena);
    }

    fn counts(self: *const PackedCase, allocator: std.mem.Allocator, tuning: Tuning) !Built {
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var built = try self.space(allocator, &scratch, tuning);
        defer built.deinit();
        return built.counts();
    }
};

test "[property] - [packed peptides]: letters, order, folding, and decoys agree with the plain functions at every length and place" {
    var prng = std.Random.DefaultPrng.init(0x5b175);
    const random = prng.random();
    var residues: [400]u8 = undefined;
    for (&residues) |*letter| letter.* = 'A' + random.uintLessThan(u8, 26);
    for (0..40) |at| residues[random.uintLessThan(usize, residues.len)] = "IL"[at % 2];
    var stream: [residues.len * 5 / 8 + 1 + 2 * PACKED_LETTERS]u8 = undefined;
    var writer = LetterWriter{ .out = &stream };
    for (residues) |letter| writer.put(letter);
    writer.close();
    inline for (.{ Packed(u64, false), Packed(u128, false), Packed(u128, true) }, .{ u64, u128, u128 }) |Letters, Key| {
        const spell = struct {
            fn of(key: Key, out: *[PACKED_LETTERS]u8) []const u8 {
                const len = Letters.lengthOf(key);
                for (out[0..len], 0..) |*letter, index| letter.* = 'A' - 1 + @as(u8, @intCast(key >> @intCast(5 * (Letters.LETTERS - 1 - index)) & 31));
                return out[0..len];
            }
        }.of;
        var text: [PACKED_LETTERS]u8 = undefined;
        for (1..Letters.LETTERS + 1) |len| {
            var before: ?struct { key: Key, residues: []const u8 } = null;
            for (0..residues.len - len + 1) |place| {
                const plain = residues[place..][0..len];
                const key = Letters.at(&stream, place, len);
                try std.testing.expectEqualStrings(plain, spell(key, &text));
                if (before) |other| try std.testing.expectEqual(std.mem.order(u8, other.residues, plain), std.math.order(other.key, key));
                before = .{ .key = key, .residues = plain };
                var wanted: [PACKED_LETTERS]u8 = undefined;
                for (plain, wanted[0..len]) |letter, *out| out.* = if (letter == 'I') 'L' else letter;
                try std.testing.expectEqualStrings(wanted[0..len], spell(Letters.foldedKey(key), &text));
                for (std.enums.values(decoy.Kept)) |kept| {
                    decoy.peptideDecoy(wanted[0..len], plain, kept);
                    try std.testing.expectEqualStrings(wanted[0..len], spell(Letters.decoyOf(key, len, kept), &text));
                }
            }
        }
        for (Letters.LETTERS + 1..Letters.LONGEST + 1) |len| for (0..residues.len - len + 1) |place| {
            const plain = residues[place..][0..len];
            var made: [PACKED_LETTERS]u8 = undefined;
            Letters.spell(&stream, place, made[0..len]);
            try std.testing.expectEqualStrings(plain, made[0..len]);
            var offset: usize = 0;
            while (offset < len + Letters.LETTERS) : (offset += Letters.LETTERS) {
                try std.testing.expectEqualStrings(plain[@min(offset, len)..@min(offset + Letters.LETTERS, len)], spell(Letters.lettersFrom(&stream, place, len, offset), &text));
            }
            for (std.enums.values(decoy.Kept)) |kept| {
                decoy.peptideDecoy(made[0..len], plain, kept);
                try std.testing.expectEqualStrings(made[0..Letters.LETTERS], spell(Letters.longDecoyStart(&stream, place, len, kept), &text));
            }
        };
    }
}

test "[property] - [packed peptides]: every count and file byte equals the sliced build's, whatever the regions, and when a limit gives the build up" {
    var prng = std.Random.DefaultPrng.init(0x9acced);
    const random = prng.random();
    var checked: LeakCheck = .init;
    defer expectNoLeak(&checked);
    const allocator = checked.allocator();
    var taken: usize = 0;
    var given_up: usize = 0;
    var crowded: usize = 0;
    for (0..50) |trial| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const case = try PackedCase.init(arena.allocator(), random);
        const sliced = try case.counts(allocator, .{ .packed_peptides = false });
        const with_file = trial % 4 == 0;
        const sliced_file: []u8 = if (with_file) try case.file(allocator, .{ .packed_peptides = false }) else &.{};
        defer allocator.free(sliced_file);
        const tunings = [_]Tuning{ .{}, .{ .packed_region = 40 }, .{ .packed_region = 1 << 12, .packed_split = 6 }, .{ .packed_region = 60, .packed_split = 30 }, .{ .packed_shift = 28 }, .{ .packed_held = 200 } };
        for (tunings) |tuning| {
            if (with_file) {
                const file = try case.file(allocator, tuning);
                defer allocator.free(file);
                try std.testing.expectEqualSlices(u8, sliced_file, file);
            }
            var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
            defer scratch.deinit();
            var built = try case.space(allocator, &scratch, tuning);
            defer built.deinit();
            const begun = try PackedBuild.begin(&built);
            try std.testing.expect(begun == null or !built.decoy_input);
            var build = begun orelse {
                try std.testing.expectEqual(sliced, try case.counts(allocator, tuning));
                given_up += 1;
                continue;
            };
            defer {
                const planned = built.plan() catch unreachable;
                std.debug.assert(planned.occurrences == sliced.occurrences and planned.peptidoforms == sliced.peptidoforms);
            }
            defer build.deinit();
            if (build.counts()) |found| {
                try std.testing.expectEqual(sliced, found);
                taken += 1;
            } else |err| {
                try std.testing.expectEqual(error.TooCrowded, err);
                try std.testing.expectEqual(sliced, try case.counts(allocator, tuning));
                given_up += 1;
                crowded += 1;
            }
        }
    }
    try std.testing.expect(taken > 125 and given_up > 20 and crowded > 7);
}

fn expectHoldings(allocator: std.mem.Allocator, case: *const PackedCase, found: ?Holdings) !void {
    return expectHoldingsOf(allocator, &case.settings, case.inputs[0..case.len], found);
}

fn expectHoldingsOf(allocator: std.mem.Allocator, settings: *const Definition, inputs: []const TestInput, found: ?Holdings) !void {
    if (inputs.len == 1) return std.testing.expectEqual(null, found);
    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const held = arena.allocator();
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var built = try Space.initTuned(allocator, settings, &scratch, .{ .layout = .arena, .packed_peptides = false });
    defer built.deinit();
    for (inputs) |input| try addText(&built, allocator, input.text, input.role);
    var holders: std.StringArrayHashMapUnmanaged(std.DynamicBitSetUnmanaged) = .empty;
    const inputs_of = try held.alloc(usize, built.stored);
    for (inputs_of, 0..) |*input, index| input.* = (try built.record(@intCast(index))).input;
    var entries = try built.iterator();
    defer entries.deinit();
    while (try entries.next()) |entry| {
        if (entry.side == .decoy and built.decoy_method != .none) continue;
        const key = try held.alloc(u8, entry.residues.len + 1);
        key[0] = @intFromEnum(entry.side);
        for (key[1..], entry.residues) |*out, letter| out.* = if (built.policy == .il and letter == 'I') 'L' else letter;
        const slot = try holders.getOrPut(held, key);
        if (!slot.found_existing) slot.value_ptr.* = try .initEmpty(held, inputs.len);
        var each = entry.occurrences.iterator();
        while (try each.next()) |occurrence| slot.value_ptr.set(inputs_of[occurrence.record]);
    }
    const counts = try held.alloc(Holding, inputs.len);
    @memset(counts, .{});
    var by_role: std.EnumArray(fasta.Role, Holding) = .initFill(.{});
    for (holders.values()) |set| {
        var roles: std.EnumSet(fasta.Role) = .{};
        var each = set.iterator(.{});
        while (each.next()) |input| {
            roles.insert(inputs[input].role);
            counts[input].peptides += 1;
            counts[input].only += @intFromBool(set.count() == 1);
        }
        for (std.enums.values(fasta.Role)) |role| if (roles.contains(role)) {
            by_role.getPtr(role).peptides += 1;
            by_role.getPtr(role).only += @intFromBool(roles.count() == 1);
        };
    }
    try std.testing.expectEqualSlices(Holding, counts, found.?.inputs);
    try std.testing.expectEqual(by_role, found.?.roles);
}

fn expectSourcesByRecount(allocator: std.mem.Allocator, reader: *FileReader, policy: overlap.Policy) !void {
    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const keys = try arena.allocator().alloc([]u8, reader.rowCount());
    var holders: std.StringArrayHashMapUnmanaged(std.EnumSet(fasta.Role)) = .empty;
    for (keys, 0..) |*key, index| {
        const row = try reader.row(index);
        key.* = try arena.allocator().alloc(u8, row.residues.len + 1);
        key.*[0] = @intFromBool(row.sources.contains(.decoy));
        for (key.*[1..], row.residues) |*out, letter| out.* = if (policy == .il and letter == 'I') 'L' else letter;
        const slot = try holders.getOrPutValue(arena.allocator(), key.*, .{});
        slot.value_ptr.setUnion(row.sources);
    }
    for (keys, 0..) |key, index| try std.testing.expectEqual(holders.get(key).?, try reader.peptideSources(index));
}

test "[edge] - [peptides by input]: peptides of one mass that part only after 25 residues are told apart, but for I and L" {
    const allocator = std.testing.allocator;
    const start = "PEPTIDEKLIMNWRPEPTIDEKLIMNWR";
    for ([_]overlap.Policy{ .il, .exact }) |policy| {
        var case: PackedCase = .{ .settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none, .length = .{ .min = 40, .max = 40 }, .identity = policy }, null), .len = 3 };
        case.inputs = .{
            .{ .role = .target, .text = ">a\n" ++ start ++ "AGILMNQRSTVW\n" },
            .{ .role = .contaminant, .text = ">b\n" ++ start ++ "AGLIMNQRSTVW\n" },
            .{ .role = .entrapment, .text = ">c\n" ++ start ++ "GAILMNQRSTVW\n>d\n" ++ start ++ "AGILMNQRSTVW\n" },
        };
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var built = try case.space(allocator, &scratch, .{});
        defer built.deinit();
        _ = try built.counts();
        const holdings = built.holdings().?;
        try expectHoldings(allocator, &case, holdings);
        try std.testing.expectEqual(Holding{ .peptides = 1, .only = @intFromBool(policy == .exact) }, holdings.inputs[1]);
        try std.testing.expectEqual(Holding{ .peptides = 2, .only = 1 }, holdings.inputs[2]);
    }
}

test "[property] - [peptides by input]: one input gives no counts, and any number past the bits of a word is counted in every build" {
    var prng = std.Random.DefaultPrng.init(0x401e);
    const random = prng.random();
    const allocator = std.testing.allocator;
    for ([_]usize{ 1, 2, 64, 65, 130, 1000 }) |count| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const supplied = random.boolean();
        const settings = try definition.init(.{
            .rule = try rules.resolve("no-cleavage"),
            .specificity = .none,
            .length = .{ .min = 2, .max = 4 },
            .decoys = .{ .method = if (supplied) .none else .@"enzyme-reverse" },
            .identity = if (random.boolean()) .il else .exact,
        }, null);
        const inputs = try arena.allocator().alloc(TestInput, count);
        for (inputs, 0..) |*input, index| {
            var text: std.ArrayList(u8) = .empty;
            for (0..random.uintLessThan(usize, 3)) |record| {
                try text.print(arena.allocator(), ">r{d}\n", .{record});
                for (0..random.uintLessThan(usize, 9)) |_| try text.append(arena.allocator(), "AILKGSTV"[random.uintLessThan(usize, 8)]);
                try text.append(arena.allocator(), '\n');
            }
            const roles = [_]fasta.Role{ .target, .contaminant, .entrapment, if (supplied) .decoy else .entrapment };
            input.* = .{ .role = roles[index * roles.len / count], .text = text.items };
        }
        for ([_]Tuning{ .{ .layout = .arena }, .{ .layout = .arena, .packed_peptides = false }, .{ .layout = .store }, .{ .layout = .arena, .packed_peptides = false, .capacity = 3, .group_forms = 2, .sort_bytes = 1024, .spool_buffer = 64 } }) |tuning| {
            var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
            defer scratch.deinit();
            var built = try Space.initTuned(allocator, &settings, &scratch, tuning);
            defer built.deinit();
            for (inputs) |input| try addText(&built, allocator, input.text, input.role);
            _ = try built.counts();
            try expectHoldingsOf(allocator, &settings, inputs, built.holdings());
        }
        for ([_]Tuning{ .{ .layout = .arena }, .{ .layout = .arena, .packed_peptides = false } }) |tuning| {
            const bytes = try testFile(allocator, &settings, inputs, null, tuning);
            defer allocator.free(bytes);
            const aligned = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), bytes.len);
            defer allocator.free(aligned);
            @memcpy(aligned, bytes);
            var diagnostic: mzpithos.Diagnostic = .{};
            var reader = try FileReader.open(allocator, aligned, &diagnostic);
            defer reader.deinit();
            var held = try reader.holdings(allocator);
            defer if (held) |*found| found.deinit(allocator);
            try expectHoldingsOf(allocator, &settings, inputs, held);
            try expectSourcesByRecount(allocator, &reader, settings.identity.?);
        }
    }
}

test "[integration] - [space file]: a file of more records than one batch of offsets holds gives each record back" {
    const allocator = std.testing.allocator;
    const records = COLUMN_BATCH / 8 + 3;
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    for (0..records) |record| try text.print(allocator, ">r{d}\n{s}K\n", .{ record, "AGSV"[0 .. record % 5] });
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    const bytes = try testFile(allocator, &settings, &.{.{ .role = .target, .text = text.items }}, null, .{});
    defer allocator.free(bytes);
    const held = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), bytes.len);
    defer allocator.free(held);
    @memcpy(held, bytes);
    var diagnostic: mzpithos.Diagnostic = .{};
    var reader = try FileReader.open(allocator, held, &diagnostic);
    defer reader.deinit();
    try std.testing.expectEqual(records, reader.record_roles.len);
    var name: [16]u8 = undefined;
    for (0..records) |index| {
        const found = try reader.record(index);
        try std.testing.expectEqualStrings(try std.fmt.bufPrint(&name, "r{d}", .{index}), found.identifier);
        try std.testing.expectEqualStrings("AGSV"[0 .. index % 5], found.residues[0 .. found.residues.len - 1]);
    }
}

test "[property] - [peptides by input]: what each input and role holds, and holds alone, equals a plain recount in every build" {
    var prng = std.Random.DefaultPrng.init(0x401d);
    const random = prng.random();
    var checked: LeakCheck = .init;
    defer expectNoLeak(&checked);
    const allocator = checked.allocator();
    var shared: u64 = 0;
    var alone: u64 = 0;
    for (0..40) |trial| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const case = try PackedCase.init(arena.allocator(), random);
        for ([_]Tuning{ .{ .packed_peptides = false }, .{}, .{ .packed_peptides = false, .capacity = 3, .group_forms = 2, .sort_bytes = 1024, .spool_buffer = 64 }, .{ .packed_region = 40 } }) |tuning| {
            var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
            defer scratch.deinit();
            var built = try case.space(allocator, &scratch, tuning);
            defer built.deinit();
            _ = try built.counts();
            try expectHoldings(allocator, &case, built.holdings());
            if (built.holdings()) |found| for (found.inputs) |input| {
                shared += input.peptides - input.only;
                alone += input.only;
            };
        }
        if (trial % 3 == 0) for ([_]Tuning{ .{ .packed_peptides = false }, .{} }) |tuning| {
            const bytes = try case.file(allocator, tuning);
            defer allocator.free(bytes);
            const aligned = try allocator.alignedAlloc(u8, .fromByteUnits(mzpithos.SMALL_ALIGN), bytes.len);
            defer allocator.free(aligned);
            @memcpy(aligned, bytes);
            var diagnostic: mzpithos.Diagnostic = .{};
            var reader = try FileReader.open(allocator, aligned, &diagnostic);
            defer reader.deinit();
            var held = try reader.holdings(allocator);
            defer if (held) |*found| found.deinit(allocator);
            try expectHoldings(allocator, &case, held);
            try expectSourcesByRecount(allocator, &reader, case.settings.identity.?);
        };
    }
    try std.testing.expect(shared > 500 and alone > 5000);
}

test "[failure] - [packed peptides]: spans that come back from scratch changed, and letters changed in memory, stop the build" {
    var prng = std.Random.DefaultPrng.init(0xbadb17);
    const random = prng.random();
    const allocator = std.testing.allocator;
    var spans_changed: usize = 0;
    var spans_traded: usize = 0;
    var letters_changed: usize = 0;
    for (0..120) |trial| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const case = try PackedCase.init(arena.allocator(), random);
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var built = try case.space(allocator, &scratch, .{});
        defer built.deinit();
        var build = (try PackedBuild.begin(&built)) orelse continue;
        defer build.deinit();
        const spans = build.spooled.buffers;
        const letters: usize = @intCast(built.plan_counts.residues * 5);
        if (spans.len == 0) continue;
        if (trial % 2 == 0) {
            const first = random.uintLessThan(usize, spans.len);
            const second = (first + 8 * random.uintLessThan(usize, spans.len / 8)) % spans.len;
            const differing = spans[first] ^ spans[second];
            if (trial % 4 == 0 and differing != 0) {
                const bit = differing & -%differing;
                spans[first] ^= bit;
                spans[second] ^= bit;
                spans_traded += 1;
            } else for (0..1 + random.uintLessThan(usize, 3)) |_| spans[random.uintLessThan(usize, spans.len)] ^= @as(u8, 1) << random.int(u3);
            if (build.counts()) |_| {
                return error.TestUnexpectedResult;
            } else |err| try std.testing.expectEqual(error.ScratchFailed, err);
            try std.testing.expectEqual(error.ChecksumMismatch, scratch.cause.?);
            spans_changed += 1;
        } else {
            const bit = random.uintLessThan(usize, letters);
            const before = (try case.counts(allocator, .{ .packed_peptides = false }));
            build.stream[bit / 8] ^= @as(u8, 0x80) >> @intCast(bit % 8);
            if (build.counts()) |found| {
                try std.testing.expectEqual(before, found);
            } else |err| {
                try std.testing.expectEqual(error.PlanMismatch, err);
                letters_changed += 1;
            }
        }
    }
    try std.testing.expect(spans_changed > 30 and spans_traded > 12 and letters_changed > 18);
}

fn packedText(allocator: std.mem.Allocator, fields: definition.Fields, text: []const u8, place: spill.Place) !struct { taken: bool, counts: Built } {
    const settings = try definition.init(fields, null);
    var results: [2]Built = undefined;
    var taken = false;
    for (&results, [_]bool{ false, true }) |*result, packed_peptides| {
        var scratch = spill.Scratch.init(allocator, std.testing.io, place);
        defer scratch.deinit();
        var built = try Space.initTuned(allocator, &settings, &scratch, .{ .layout = .arena, .packed_peptides = packed_peptides });
        defer built.deinit();
        try addText(&built, allocator, text, .target);
        if (packed_peptides) if (try PackedBuild.begin(&built)) |build| {
            var made = build;
            defer made.deinit();
            _ = try made.counts();
            taken = true;
        };
        result.* = try built.counts();
    }
    try std.testing.expectEqual(results[0], results[1]);
    const test_inputs = [_]TestInput{.{ .role = .target, .text = text }};
    const sliced = try testFile(allocator, &settings, &test_inputs, null, .{ .layout = .arena, .packed_peptides = false });
    defer allocator.free(sliced);
    const written = try testFile(allocator, &settings, &test_inputs, null, .{ .layout = .arena });
    defer allocator.free(written);
    try std.testing.expectEqualSlices(u8, sliced, written);
    return .{ .taken = taken, .counts = results[1] };
}

const SAME_START = blk: {
    const start = "PEPTIDEKLIMNWRPEPTIDEKLIMNWR";
    var text: []const u8 = "";
    for ([_][]const u8{ "WVTSRQNMLIGA", "AGILMNQRSTVW", "AGLIMNQRSTVW", "WVTSRQNMILGA", "AGILMNQRSTVW", "AGLIMNQRSTWV", "AGLIMNQRSTVW", "GAILMNQRSTVW" }) |tail| text = text ++ ">p\n" ++ start ++ tail ++ "\n";
    break :blk text;
};

test "[property] - [packed peptides]: masses sort in every size and crowd, and nothing but their order changes" {
    var prng = std.Random.DefaultPrng.init(0x50f7);
    const random = prng.random();
    const Letters = Packed(u64, false);
    const allocator = std.testing.allocator;
    const items = try allocator.alloc(Letters.Lettered, 6000);
    defer allocator.free(items);
    const spare = try allocator.alloc(Letters.Lettered, items.len);
    defer allocator.free(spare);
    const seen = try allocator.alloc(bool, items.len);
    defer allocator.free(seen);
    for (0..300) |trial| {
        const some = items[0 .. ([_]usize{ 16, 64, 300, 1100, items.len })[trial % 5] - random.uintLessThan(usize, 16)];
        const spread: u5 = random.int(u5);
        const crowds = [_]u32{ random.int(u32), random.int(u32) >> spread, random.int(u32) >> spread };
        const crowded = random.uintLessThan(u8, 101);
        const near: u5 = random.int(u5);
        for (some, 0..) |*item, index| {
            const at = crowds[random.uintLessThan(usize, 3)];
            const rest = if (random.uintLessThan(u8, 100) < crowded) at ^ random.int(u32) >> near >> 1 else random.int(u32) >> spread;
            item.* = .{ .folded = rest, .place = @intCast(index), .rest = rest };
        }
        Letters.Masses(NoRows).sortMasses(some, spare);
        @memset(seen[0..some.len], false);
        for (some, 0..) |item, index| {
            try std.testing.expect(index == 0 or some[index - 1].rest <= item.rest);
            try std.testing.expect(!seen[item.place] and item.folded == item.rest);
            seen[item.place] = true;
        }
    }
}

test "[edge] - [packed peptides]: a build holds no more than it may, the rows' buckets counted in full" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0xb0dce7);
    const random = prng.random();
    for (0..20_000) |_| {
        const spans = random.int(u64) >> random.intRangeAtMost(u6, 24, 63);
        const rows = @max(1, spans - random.uintAtMost(u64, spans) / 2 * random.int(u1));
        const least = random.int(u64) >> random.intRangeAtMost(u6, 20, 40);
        const most = least + (random.int(u64) >> random.intRangeAtMost(u6, 20, 63));
        const buckets = bucketsFor(rows, least, most);
        if (buckets.shift < MAX_BUCKET_SHIFT) try std.testing.expect(buckets.count * 8 <= PackedBuild.rowsHeld(0, 0, @max(rows, spans)) + 32);
    }
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none, .length = .{ .min = 1, .max = 20 } }, null);
    const text = ">a\n" ++ "PEPTIDEKLIMNWRACDFGH" ** 40 ++ "\n>b\nMKWVTFISLL\n";
    const residues = 811;
    const spans = 781 * 20 + 190 + 55;
    const stream = residues / 8 * 5 + PACKED_LETTERS;
    for ([_]bool{ false, true }) |with_file| {
        const needed = stream + if (with_file) PackedBuild.rowsHeld(residues, 2, spans) else 0;
        for ([_]usize{ needed - 1, needed }) |held| {
            var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
            defer scratch.deinit();
            var built = try Space.initTuned(allocator, &settings, &scratch, .{ .layout = .arena, .packed_held = held });
            defer built.deinit();
            var bytes: mzpithos.Bytes = .empty;
            defer bytes.deinit(allocator);
            var file = try FileWriter.init(allocator, .{ .memory = &bytes }, &scratch, &settings);
            defer file.deinit();
            if (with_file) built.file = &file;
            try addText(&built, allocator, text, .target);
            var begun = try PackedBuild.begin(&built);
            defer if (begun) |*build| build.deinit();
            try std.testing.expectEqual(held == needed, begun != null);
        }
    }
}

test "[edge] - [packed peptides]: the limits of the lengths, the masses, and the letters choose the build, and either counts alike" {
    const allocator = std.testing.allocator;
    const none = try rules.resolve("no-cleavage");
    const every = ">a\nACDEFGHIKLMNPQRSTVWYUOBJXZAACDEFGHIKLMNPQRSTVWYLLLLIIIILLLL\n>b\nWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW\n>c\nIKILKLIKI\n>d\nM\n";
    const long = "W" ** 60;
    const Case = struct { least: usize, longest: ?usize, text: []const u8 = every, declared: []const definition.Declaration = &.{}, limit: ?usize = null, taken: bool = true, holds: []const u8 = "" };
    const cases = [_]Case{
        .{ .least = 1, .longest = 1 },
        .{ .least = 1, .longest = 2 },
        .{ .least = 1, .longest = 12 },
        .{ .least = 12, .longest = 12 },
        .{ .least = 1, .longest = 13 },
        .{ .least = 1, .longest = 25 },
        .{ .least = 25, .longest = 25 },
        .{ .least = 1, .longest = 26 },
        .{ .least = 24, .longest = 27 },
        .{ .least = 1, .longest = 63 },
        .{ .least = 50, .longest = 50, .text = ">w\n" ++ "PEPTIDEKLIMNWR" ** 9 ++ "\n>v\n" ++ "PEPTLDEKILMNWR" ** 9 ++ "\n" },
        .{ .holds = "peptides of one mass that part after 25 letters", .least = 40, .longest = 40, .text = SAME_START },
        .{ .holds = "one residue that is both ends", .least = 1, .longest = 3, .text = ">a\nKKGKKK\n", .limit = 2, .declared = &.{ .{ .kind = .variable, .text = "[Carbamyl]@N-term:K" }, .{ .kind = .variable, .text = "[Ethyl]@C-term:K" } } },
        .{ .holds = "one mass with 0 to 17 N, each weighing two G", .least = 17, .longest = 34, .text = ">a\n" ++ "N" ** 20 ++ "G" ** 44 ++ "\n", .limit = 1, .declared = &.{.{ .kind = .variable, .text = "[Deamidated]@N" }} },
        .{ .least = 1, .longest = 64, .taken = false },
        .{ .least = 8, .longest = null, .taken = false },
        .{ .least = 1, .longest = 25, .text = "", .taken = false },
        .{ .least = 1, .longest = 25, .text = ">x\nXXXXXBBBZZZ\n", .taken = false },
        .{ .least = 1, .longest = 25, .text = ">x\nPEPTIDE\n" },
        .{ .holds = "residues of 2.6 kDa", .least = 1, .longest = 25, .text = ">x\nCCGCACCCKC\n>y\n" ++ long, .declared = &.{.{ .kind = .fixed, .text = "[+2500]@C" }} },
        .{ .holds = "residues of 5.1 kDa, in the widest regions", .least = 1, .longest = 25, .text = ">x\n" ++ "GCA" ** 12 ++ "\n>y\n" ++ long, .declared = &.{.{ .kind = .fixed, .text = "[+5000]@C" }} },
        .{ .holds = "masses past the bins of equal width", .least = 1, .longest = 25, .text = ">x\nCCGCACCCKC\n", .declared = &.{.{ .kind = .fixed, .text = "[+60000]@C" }}, .taken = false },
        .{ .holds = "a residue that weighs almost nothing", .least = 1, .longest = 25, .declared = &.{.{ .kind = .fixed, .text = "[-57.021]@G" }} },
        .{ .holds = "five groups of letters", .least = 1, .longest = 9, .limit = 2, .declared = &.{ .{ .kind = .variable, .text = "[Oxidation]@M" }, .{ .kind = .variable, .text = "[Phospho]@S" }, .{ .kind = .variable, .text = "[Methyl]@K" }, .{ .kind = .variable, .text = "[Deamidated]@N" }, .{ .kind = .variable, .text = "[Ammonia-loss]@Q" } }, .taken = false },
        .{ .least = 1, .longest = 9, .limit = 1, .declared = &.{.{ .kind = .variable, .text = "[Acetyl]@Protein-N-term" }} },
        .{ .least = 1, .longest = 30, .limit = 3, .declared = &.{ .{ .kind = .variable, .text = "[Acetyl]@Protein-N-term,K" }, .{ .kind = .variable, .text = "[Amidated]@Protein-C-term" }, .{ .kind = .fixed, .text = "[TMT6plex]@N-term" } } },
    };
    for (cases, 0..) |case, at| {
        for ([_]definition.Decoys.Method{ .none, .@"both-ends-reverse" }) |method| {
            const found = packedText(allocator, .{
                .rule = none,
                .specificity = .none,
                .length = .{ .min = case.least, .max = case.longest },
                .modifications = case.declared,
                .max_variable = case.limit,
                .decoys = .{ .method = method },
            }, case.text, .memory) catch |err| {
                std.debug.print("case {d} {s}\n", .{ at, case.holds });
                return err;
            };
            if (found.taken != case.taken) {
                std.debug.print("case {d} {s}, taken: {}\n", .{ at, case.holds, found.taken });
                return error.TestUnexpectedResult;
            }
        }
    }
}

test "[failure] - [packed peptides]: a scratch file changed or cut short on disk stops the build, naming scratch" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    var prng = std.Random.DefaultPrng.init(0xd15c);
    const random = prng.random();
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    try text.appendSlice(allocator, ">p\n");
    for (0..40_000) |_| try text.append(allocator, "ACDEFGHIKLMNPQRSTVWY"[random.uintLessThan(usize, 20)]);
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none, .length = .{ .min = 8, .max = 12 }, .decoys = .{ .method = .@"both-ends-reverse" } }, null);
    for (0..3) |damage| {
        var scratch = spill.Scratch.init(allocator, io, .{ .disk = parent });
        defer scratch.deinit();
        var built = try Space.init(allocator, &settings, &scratch);
        defer built.deinit();
        try addText(&built, allocator, text.items, .target);
        var build = (try PackedBuild.begin(&built)).?;
        defer build.deinit();
        const file = build.spooled.file.?;
        const size = try file.length(io);
        try std.testing.expect(size > 1 << 20);
        switch (damage) {
            0 => {},
            1 => {
                var byte: [1]u8 = undefined;
                const at = random.uintLessThan(u64, size);
                _ = try file.readPositionalAll(io, &byte, at);
                byte[0] ^= 0x10;
                try file.writePositionalAll(io, &byte, at);
            },
            else => try file.setLength(io, size - 4096),
        }
        if (damage == 0) {
            _ = try build.counts();
            continue;
        }
        try std.testing.expectError(error.ScratchFailed, build.counts());
        try std.testing.expectEqual(if (damage == 1) error.ChecksumMismatch else error.EndOfStream, scratch.cause.?);
    }
}

test "[failure] - [search space]: a protein that comes back from scratch changed stops either build" {
    var prng = std.Random.DefaultPrng.init(0x9e7);
    const random = prng.random();
    const allocator = std.testing.allocator;
    var stopped: usize = 0;
    for (0..80) |_| {
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        const case = try PackedCase.init(arena.allocator(), random);
        for ([_]bool{ false, true }) |packed_peptides| {
            var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
            defer scratch.deinit();
            var built = try case.space(allocator, &scratch, .{ .packed_peptides = packed_peptides });
            defer built.deinit();
            try built.seal();
            const used: usize = @intCast(built.proteins.?.len);
            if (used == 0) continue;
            built.proteins.?.buffer[random.uintLessThan(usize, used)] ^= @as(u8, 1) << random.int(u3);
            try std.testing.expectError(error.ScratchFailed, built.counts());
            stopped += 1;
        }
    }
    try std.testing.expect(stopped > 100);
}

test "[failure] - [packed peptides]: a failed allocation anywhere leaves nothing behind" {
    var prng = std.Random.DefaultPrng.init(0xa110c);
    const random = prng.random();
    for (0..4) |_| {
        var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
        defer arena.deinit();
        const case = try PackedCase.init(arena.allocator(), random);
        try std.testing.checkAllAllocationFailures(std.testing.allocator, struct {
            fn build(allocator: std.mem.Allocator, given: *const PackedCase) !void {
                _ = try given.counts(allocator, .{});
            }
        }.build, .{&case});
    }
}

test "[property] - [search space]: groups past the forms memory holds, built again on scratch, give the same entries and counts" {
    var prng = std.Random.DefaultPrng.init(0x6a46);
    const random = prng.random();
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
    const tunings = [_]Tuning{
        .{ .group_forms = 1, .sort_bytes = 4096, .spool_buffer = 4096 },
        .{ .layout = .arena, .group_forms = 2, .sort_bytes = 512, .spool_buffer = 64 },
        .{ .group_bytes = 1, .sort_bytes = 4096, .spool_buffer = 4096 },
        .{ .layout = .arena, .capacity = 12, .group_bytes = 3 * (RUN_COST + 2 * 8 + FORM_COST), .spool_buffer = 64 },
    };
    for (0..6) |trial| {
        var texts: [2]std.ArrayList(u8) = .{ .empty, .empty };
        defer for (&texts) |*text| text.deinit(std.testing.allocator);
        for (&texts, 0..) |*text, input| {
            try appendRandomRecords(std.testing.allocator, random, text, input, 2 + random.uintLessThan(usize, 3), "MSTYKRQNCAGLIE");
        }
        const decoy_input = trial % 3 == 2;
        const test_inputs = [_]TestInput{ .{ .role = .target, .text = texts[0].items }, .{ .role = if (decoy_input) .decoy else .contaminant, .text = texts[1].items } };
        const settings = try definition.init(.{
            .rule = try rules.resolve("trypsin"),
            .specificity = if (trial % 2 == 0) .semi else .full,
            .missed = 2,
            .modifications = if (trial % 4 < 2) &anywhere else &ends,
            .max_variable = if (trial % 4 < 2) anywhere_limit else ends_limit,
            .mass = if (trial % 3 == 1) .{ .min = 700 * mass.PER_DALTON, .max = 1500 * mass.PER_DALTON } else null,
            .decoys = .{ .method = if (decoy_input) .none else if (trial % 7 < 3) .@"both-ends-reverse" else .@"enzyme-reverse" },
            .identity = if (trial % 5 < 2) .exact else .il,
        }, null);
        try expectTuningsAgree(&settings, &test_inputs, &tunings, trial / 2);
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
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(std.testing.allocator);
    for ([_]usize{ 600, 700 }, 0..) |len, record| {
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
    }, 0);
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var built = try Space.initTuned(std.testing.allocator, &settings, &scratch, .{ .capacity = 7 });
    defer built.deinit();
    try addText(&built, std.testing.allocator, text.items, .target);
    _ = try built.plan();
    var divided: usize = 0;
    for (built.slices.items) |slice| divided += @intFromBool(!slice.whole);
    try std.testing.expect(divided > 0);
}

test "[property] - [search space]: one exact peptide mass past a slice, sorted on scratch or held whole, gives the same entries" {
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none }, null);
    const inputs_one = [_]TestInput{.{ .role = .target, .text = ">r\n" ++ "A" ** 64 ++ "\n" }};
    try expectTuningsAgree(&settings, &inputs_one, &.{
        .{ .layout = .arena, .slice_bytes = 40 * 40 },
        .{ .slice_bytes = 40 * 40 },
        .{ .layout = .arena, .slice_bytes = 40 * 40, .pass_slices = 2, .spool_buffer = 64 },
        .{ .layout = .arena, .slice_bytes = 40 * 40, .pass_bytes = 40 * 40, .spool_buffer = 64 },
        .{ .layout = .arena, .slice_bytes = 40 * 40, .pass_slices = 3, .pass_bytes = 2 * 40 * 40, .spool_buffer = 64 },
        .{ .capacity = 10 },
        .{ .layout = .arena, .capacity = 10 },
        .{ .layout = .arena, .capacity = 10, .sort_bytes = 1024, .spool_buffer = 64, .group_forms = 1 },
    }, 0);
}

test "[property] - [search space]: occurrences that compare the same give the same spread, across crowded batches" {
    const allocator = std.testing.allocator;
    const plan = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .modifications = &plan, .max_variable = 1 }, null);
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    var record: usize = 0;
    for ("MAGS") |a| for ("MAGS") |b| for ("MAGS") |c| for ("MAGS") |d| {
        const peptide = [4]u8{ a, b, c, d };
        var sorted = peptide;
        std.mem.sort(u8, &sorted, {}, std.sort.asc(u8));
        if (!std.mem.eql(u8, &sorted, "AGMS")) continue;
        try text.writer.print(">{s}{d}\n{s}\n", .{ ("x" ** 9)[0 .. record % 9 + 1], record, &peptide });
        record += 1;
    };
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    var reused: usize = 0;
    for ([_]usize{ 1, 2, 3, 5, 8 }) |group_forms| {
        var scratch = spill.Scratch.init(allocator, std.testing.io, .{ .disk = parent });
        defer scratch.deinit();
        var built = try Space.initTuned(allocator, &settings, &scratch, .{ .layout = .arena, .capacity = 2, .sort_bytes = 1024, .spool_buffer = 64, .group_forms = group_forms });
        defer built.deinit();
        try addText(&built, allocator, text.written(), .target);
        var entries = try built.iterator();
        defer entries.deinit();
        var cached: Spread = undefined;
        var last: ?Occurrences = null;
        var crowded: usize = 0;
        while (try entries.next()) |entry| {
            if (entry.occurrences.disk != null) crowded += 1;
            const fresh = entry.occurrences.spread();
            if (last == null or !last.?.same(entry.occurrences)) {
                cached = fresh;
                last = entry.occurrences;
                continue;
            }
            reused += 1;
            try std.testing.expectEqual(fresh.records, cached.records);
            try std.testing.expectEqual(fresh.first, cached.first);
            try std.testing.expectEqual(fresh.sources, cached.sources);
            try std.testing.expectEqual(fresh.holder.input, cached.holder.input);
            try std.testing.expectEqual(fresh.holder.ordinal, cached.holder.ordinal);
            try std.testing.expectEqualStrings(fresh.holder.identifier, cached.holder.identifier);
        }
        _ = try entries.finish();
        try std.testing.expect(crowded > 0);
    }
    try std.testing.expect(reused > 0);
}

test "[property] - [search space]: a pass spools at most the larger of its byte budget and twice the spooled proteins" {
    const allocator = std.testing.allocator;
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none }, null);
    const text = ">r\n" ++ "A" ** 64 ++ "\n";
    for ([_]u64{ 0, 40 * 40, 2 * 40 * 40 }) |pass_bytes| {
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var built = try Space.initTuned(allocator, &settings, &scratch, .{ .layout = .arena, .slice_bytes = 40 * 40, .pass_bytes = pass_bytes });
        defer built.deinit();
        try addText(&built, allocator, text, .target);
        const counts = try built.plan();
        const budget = @max(pass_bytes, PASS_SPOOL_FACTOR * (spoolWritten(built.proteins.?) + spoolWritten(built.identifiers.?)));
        try std.testing.expectEqual(budget, built.passBudget());
        const slices = built.slices.items;
        var first: usize = 0;
        var passes: usize = 0;
        while (first < slices.len) : (passes += 1) {
            const end = built.passEnd(first);
            try std.testing.expect(end > first);
            var spooled: u64 = 0;
            for (slices[built.spooledFrom(first)..end]) |slice| spooled += arenaBytes(slice.spans, slice.residues);
            try std.testing.expect(spooled <= budget or end == first + 1);
            first = end;
        }
        try std.testing.expectEqual(counts.passes, passes);
        try std.testing.expect(passes > 1);
    }
}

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
    try addText(&built, allocator, text.items, .target);
    _ = try built.plan();
    var divided: usize = 0;
    for (built.slices.items) |slice| divided += @intFromBool(!slice.whole);
    try std.testing.expectEqual(@as(usize, 2), divided);
    var entries = try built.iterator();
    defer entries.deinit();
    while (try entries.next()) |_| {}
}

fn buildCrowdedMass(allocator: std.mem.Allocator, layout: Layout) !void {
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    const settings = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none }, null);
    var built = try Space.initTuned(allocator, &settings, &scratch, .{ .capacity = 5, .sort_bytes = 1024, .spool_buffer = 64, .layout = layout });
    defer built.deinit();
    try addText(&built, allocator, ">r\n" ++ "A" ** 12 ++ "\n", .target);
    var entries = try built.iterator();
    defer entries.deinit();
    var occurrences: usize = 0;
    while (try entries.next()) |entry| {
        var each = entry.occurrences.iterator();
        while (try each.next()) |_| occurrences += 1;
    }
    try std.testing.expectEqual(@as(usize, 2 * 78), occurrences);
}

fn buildManyForms(allocator: std.mem.Allocator, layout: Layout) !void {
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
    try addText(&built, allocator, ">a\nMSTYKSTMK\n>b\nMSTYK\n", .target);
    var entries = try built.iterator();
    defer entries.deinit();
    var count: usize = 0;
    while (try entries.next()) |_| count += 1;
    try std.testing.expect(count > 20);
}

const HeldBytes = struct {
    child: std.mem.Allocator,
    held: usize = 0,
    most: usize = 0,

    fn allocator(self: *HeldBytes) std.mem.Allocator {
        return .{ .ptr = self, .vtable = &.{ .alloc = alloc, .resize = resize, .remap = remap, .free = free } };
    }

    fn change(self: *HeldBytes, before: usize, after: usize) void {
        self.held = self.held - before + after;
        self.most = @max(self.most, self.held);
    }

    fn alloc(context: *anyopaque, len: usize, alignment: std.mem.Alignment, address: usize) ?[*]u8 {
        const self: *HeldBytes = @ptrCast(@alignCast(context));
        const found = self.child.rawAlloc(len, alignment, address) orelse return null;
        self.change(0, len);
        return found;
    }

    fn resize(context: *anyopaque, memory: []u8, alignment: std.mem.Alignment, len: usize, address: usize) bool {
        const self: *HeldBytes = @ptrCast(@alignCast(context));
        if (!self.child.rawResize(memory, alignment, len, address)) return false;
        self.change(memory.len, len);
        return true;
    }

    fn remap(context: *anyopaque, memory: []u8, alignment: std.mem.Alignment, len: usize, address: usize) ?[*]u8 {
        const self: *HeldBytes = @ptrCast(@alignCast(context));
        const found = self.child.rawRemap(memory, alignment, len, address) orelse return null;
        self.change(memory.len, len);
        return found;
    }

    fn free(context: *anyopaque, memory: []u8, alignment: std.mem.Alignment, address: usize) void {
        const self: *HeldBytes = @ptrCast(@alignCast(context));
        self.child.rawFree(memory, alignment, address);
        self.change(memory.len, 0);
    }
};

test "[property] - [search space]: a build holds the same few MiB however many peptides share a mass" {
    var checked: LeakCheck = .init;
    defer expectNoLeak(&checked);
    const allocator = checked.allocator();
    const plan = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const set = try definition.init(.{ .rule = try rules.resolve("no-cleavage"), .specificity = .none, .length = .{ .min = 8, .max = 12 }, .modifications = &plan, .max_variable = 1 }, null);
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    const place = try std.fmt.allocPrint(allocator, ".zig-cache/tmp/{s}", .{tmp.sub_path});
    defer allocator.free(place);
    var prng = std.Random.DefaultPrng.init(4);
    for ([_][]const u8{ "K", "ILM" }, [_]usize{ 300, 120 }) |letters, proteins| {
        var text: std.ArrayList(u8) = .empty;
        defer text.deinit(allocator);
        for (0..proteins) |record| {
            try text.print(allocator, ">r{d}\n", .{record});
            for (0..100) |_| try text.append(allocator, letters[prng.random().uintLessThan(usize, letters.len)]);
            try text.append(allocator, '\n');
        }
        for ([_]Mode{ .count, .entries }) |mode| {
            var counted = HeldBytes{ .child = allocator };
            var scratch = spill.Scratch.init(counted.allocator(), std.testing.io, .{ .disk = place });
            defer scratch.deinit();
            var built = try Space.initTuned(counted.allocator(), &set, &scratch, .{ .slice_bytes = 32 << 10, .group_bytes = 32 << 10, .sort_bytes = 64 << 10, .spool_buffer = 1 << 10, .divide_bins = 2, .pass_slices = 4 });
            defer built.deinit();
            try addText(&built, counted.allocator(), text.items, .target);
            var entries = try built.iterator();
            defer entries.deinit();
            entries.mode = mode;
            switch (mode) {
                .count => _ = try entries.finish(),
                .peptides => unreachable,
                .entries => while (try entries.next()) |_| {},
            }
            try std.testing.expect(counted.most < 4 << 20);
        }
    }
}

test "[edge] - [search space]: a peptide of more than 2^32 forms is counted without making them" {
    const allocator = std.testing.allocator;
    const plan = [_]definition.Declaration{.{ .kind = .variable, .text = "[Oxidation]@M" }};
    const set = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &plan, .max_variable = 5 }, null);
    var forms: u64 = 0;
    var chosen: u64 = 1;
    for (0..6) |marks| {
        if (marks > 0) chosen = chosen * (250 - (marks - 1)) / marks;
        forms += chosen;
    }
    try std.testing.expect(forms > 1 << 32);
    for ([_]Layout{ .store, .arena }) |layout| {
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var built = try Space.initTuned(allocator, &set, &scratch, .{ .layout = layout });
        defer built.deinit();
        try addText(&built, allocator, ">a\n" ++ "M" ** 250 ++ "K\n>b\n" ++ "M" ** 250 ++ "K\n", .target);
        const found = try built.counts();
        try std.testing.expectEqual(forms, found.targets);
        try std.testing.expectEqual(forms, found.decoys);
        try std.testing.expectEqual(2 * forms, found.peptidoforms);
        try std.testing.expectEqual(@as(u64, 2), found.occurrences);
        var entries = try built.peptides();
        defer entries.deinit();
        try std.testing.expectEqual(forms, (try entries.nextPeptide()).?.forms);
        try std.testing.expectEqual(null, try entries.nextPeptide());
    }
}

test "[failure] - [search space]: forms on scratch that end before the plan's count stop the build" {
    const allocator = std.testing.allocator;
    const plan = [_]definition.Declaration{ .{ .kind = .variable, .text = "[Oxidation]@M" }, .{ .kind = .variable, .text = "[Phospho]@S,T,Y" } };
    const settings = try definition.init(.{ .rule = try rules.resolve("trypsin"), .modifications = &plan, .max_variable = 3 }, null);
    for ([_]enum { forms, ranks, decoys }{ .forms, .ranks, .decoys }) |short| {
        var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var built = try Space.initTuned(allocator, &settings, &scratch, .{ .group_forms = 2, .sort_bytes = 1024, .spool_buffer = 64 });
        defer built.deinit();
        try addText(&built, allocator, ">a\nMSTYMSTYK\n", .target);
        var entries = try built.iterator();
        defer entries.deinit();
        const reader = while (try entries.next()) |_| {
            const crowded = if (entries.crowded) |*found| found else continue;
            const forms = &crowded.forms.?;
            const wanted = switch (short) {
                .forms => &forms.form_reader,
                .ranks => &forms.rank_reader,
                .decoys => &forms.decoy_reader,
            };
            if (wanted.*) |*found| if (crowded.left > 2) break found;
        } else return error.TestUnexpectedResult;
        reader.cursor.fixed.end = reader.cursor.fixed.seek;
        const drained: anyerror!void = while (entries.next()) |entry| {
            if (entry == null) break;
        } else |err| err;
        try std.testing.expectError(error.PlanMismatch, drained);
    }
}

test "[failure] - [search space]: a plan and build failing at any allocation free what they made" {
    var checked: LeakCheck = .init;
    defer expectNoLeak(&checked);
    try std.testing.checkAllAllocationFailures(checked.allocator(), planCrowded, .{.store});
    try std.testing.checkAllAllocationFailures(checked.allocator(), buildCrowdedMass, .{.arena});
    try std.testing.checkAllAllocationFailures(checked.allocator(), buildManyForms, .{.arena});
}

test "[property] - [search space job]: the table writes each row as a field at a time would, past the tail cache too" {
    const allocator = std.testing.allocator;
    const set = try definition.init(.{
        .rule = try rules.resolve("trypsin"),
        .missed = 2,
        .modifications = &.{ .{ .kind = .variable, .text = "[Oxidation]@M" }, .{ .kind = .fixed, .text = "[Carbamidomethyl]@C" } },
        .max_variable = 2,
    }, null);
    var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var built = try Space.init(allocator, &set, &scratch);
    defer built.deinit();
    const long_name = "long" ** (TAIL_CAPACITY / 4);
    try addText(&built, allocator, ">sp|P00001|ALPHA_HUMAN\nMCPEPTIDEKAAMKLLCGRSTYK\n>" ++ long_name ++ "\nAAMKLLCGRPEPTIDEKMWMR\n", .target);
    try addText(&built, allocator, ">contaminant_with_a_long_identifier_that_runs_on_and_on_and_on\nMKCLLAGEPK\n", .contaminant);
    try addText(&built, allocator, ">trap\nPEPTIDEKMCMR\n", .entrapment);

    const table = try allocator.alloc(u8, 1 << 20);
    defer allocator.free(table);
    var writer = std.Io.Writer.fixed(table);
    {
        var entries = try built.iterator();
        defer entries.deinit();
        try writeTable(&entries, &writer);
    }
    var fields: std.Io.Writer.Allocating = .init(allocator);
    defer fields.deinit();
    try writeTableHead(&built, &fields.writer);
    {
        var entries = try built.iterator();
        defer entries.deinit();
        while (try entries.next()) |entry| try writeRow(&built, entry, entry.occurrences.spread(), entry.occurrences.len(), &fields.writer);
    }
    try std.testing.expectEqualStrings(fields.written(), writer.buffered());
    try std.testing.expect(std.mem.indexOf(u8, writer.buffered(), "\t" ++ long_name ++ "\t") != null);
}

test "[property] - [space file]: a row's letter check finds every byte outside A to Z, at any length and place" {
    var bytes: [40]u8 = undefined;
    for (0..bytes.len + 1) |length| {
        for (bytes[0..length], 0..) |*byte, at| byte.* = 'A' + @as(u8, @intCast(at % 26));
        try std.testing.expect(FileReader.allLetters(bytes[0..length]));
        for (0..length) |at| {
            const kept = bytes[at];
            for (0..256) |value| {
                bytes[at] = @intCast(value);
                const letter = value >= 'A' and value <= 'Z';
                try std.testing.expectEqual(letter, FileReader.allLetters(bytes[0..length]));
            }
            bytes[at] = kept;
        }
    }
}

test "[property] - [space file]: form bins in any order equal one binning at the least shift that fits" {
    var prng = std.Random.DefaultPrng.init(0xb1a5);
    const random = prng.random();
    for (0..40) |trial| {
        var bins: FormBins = .{};
        defer bins.deinit(std.testing.allocator);
        const spread_bits: u6 = @intCast(20 + trial % 36);
        const low = random.uintLessThan(u64, 1 << 40);
        var masses: [300]u64 = undefined;
        for (&masses) |*value| value.* = low + random.uintLessThan(u64, @as(u64, 1) << spread_bits);
        random.shuffle(u64, &masses);
        for (masses, 0..) |value, at| try bins.add(std.testing.allocator, value, 1, at % 7 + 1);
        var least: u64 = std.math.maxInt(u64);
        var most: u64 = 0;
        for (masses) |value| {
            least = @min(least, value);
            most = @max(most, value);
        }
        var shift: u6 = FORM_SHIFT;
        while ((most >> shift) - (least >> shift) + 1 > FORM_BINS) shift += 1;
        try std.testing.expectEqual(shift, bins.shift);
        try std.testing.expectEqual(least >> shift, bins.first);
        try std.testing.expectEqual((most >> shift) - (least >> shift) + 1, bins.bins.items.len);
        const want = try std.testing.allocator.alloc(FormBins.Bin, bins.bins.items.len);
        defer std.testing.allocator.free(want);
        @memset(want, .{});
        for (masses, 0..) |value, at| {
            const bin = &want[@intCast((value >> shift) - bins.first)];
            bin.forms += 1;
            bin.residues += at % 7 + 1;
        }
        try std.testing.expectEqualSlices(FormBins.Bin, want, bins.bins.items);
    }
}
