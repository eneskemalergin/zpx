//! What the decoy and check reports compare across a whole job: the peptides of each group, every
//! record stored once and digested under a set definition and compared as sorted sets
//! (`identity`), and the records whose identifier or sequence repeats an earlier one's.

const std = @import("std");

const digest = @import("digest");
const identity = @import("identity");
const inputs = @import("inputs");
const mass = @import("mass");
const sort = @import("sort");
const spill = @import("spill");

/// Per-group counts kept besides the overlap with the `records` section.
pub const RecordCounts = struct {
    /// Spans before deduplication.
    occurrences: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    /// Distinct peptides found in two or more records of the group; repeats within one record
    /// count once.
    shared: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
};

/// Takes every record a job reads or writes and compares their peptides under one set definition:
/// `add` each record, then `finish` once. It holds every added residue and 8 bytes per peptide
/// occurrence; duplicates spill to the scratch place.
pub const Analysis = struct {
    allocator: std.mem.Allocator,
    spans: digest.Spans,
    /// Residue masses with the definition's fixed modifications, for the peptides' masses.
    residue_masses: mass.Residues,
    /// With the `records` section, `finish` also fills it: occurrences and shared peptides per
    /// group.
    records: ?RecordCounts = null,
    residues: identity.Store,
    peptides: std.enums.EnumArray(inputs.Role, [BUCKETS]SpanChunks) = .initFill(@splat(.{})),
    /// Each record's first residue in the store, ascending, with the `records` section: the
    /// owners of shared peptides.
    record_starts: std.ArrayList(u32) = .empty,
    /// With the `duplicates` section: duplicate identifiers and sequences.
    duplicates: ?Duplicates = null,

    /// What an analysis counts besides the overlap: `decoy` needs `duplicates`, `check` needs
    /// `records`.
    pub const Sections = struct { duplicates: bool = false, records: bool = false };

    /// Spills to `scratch`. `residue_masses` holds the definition's fixed modifications on
    /// residues anywhere (`mods.Plan.residues`).
    pub fn init(allocator: std.mem.Allocator, set: digest.SpanSet, residue_masses: mass.Residues, scratch: *spill.Scratch, sections: Sections) !Analysis {
        var span_set = set;
        span_set.residues = residue_masses;
        return .{
            .allocator = allocator,
            .spans = try digest.Spans.init(allocator, span_set, .bounding),
            .residue_masses = residue_masses,
            .residues = .init(allocator),
            .records = if (sections.records) .{} else null,
            .duplicates = if (sections.duplicates) Duplicates.init(allocator, scratch) else null,
        };
    }

    pub fn deinit(self: *Analysis) void {
        self.spans.deinit();
        self.residues.deinit();
        for (&self.peptides.values) |*group| {
            for (group) |*chunks| chunks.deinit(self.allocator);
        }
        if (self.duplicates) |*duplicates| duplicates.deinit();
        self.record_starts.deinit(self.allocator);
    }

    /// Adds one written record: its name (`prefix` and `identifier`), its sequence, and the
    /// peptides of the sequence under the definition, grouped by `role`. Every decoy joins the
    /// decoy group: generated ones, decoy inputs, and tagged records passed through.
    pub fn add(self: *Analysis, role: inputs.Role, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
        if (self.duplicates) |*duplicates| try duplicates.add(prefix, identifier, sequence);
        const offset = try self.residues.append(sequence);
        if (self.records != null) try self.record_starts.append(self.allocator, offset);
        const stored = self.residues.residues.items[offset..][0..sequence.len];
        // A record the set rejects has no peptides; it still counts for duplicates.
        if (self.spans.set.rejects(stored)) return;
        try self.spans.prepare(stored);
        var cursor = try self.spans.cursor();
        const lists = self.peptides.getPtr(role);
        while (cursor.next()) |window| {
            const first = stored[window.start];
            const bucket: usize = if (first == 'I') 'L' - 'A' else first - 'A';
            try lists[bucket].append(self.allocator, .{ .offset = offset + @as(u32, @intCast(window.start)), .len = @intCast(window.end - window.start) });
        }
    }

    /// Compares the groups bucket by bucket. Each bucket's group is sorted once, under I = L then
    /// bytes, which answers the exact and the I = L questions together; the target side is a
    /// merge of its groups (or the one group that has peptides). Each side's masses are collected
    /// over the buckets and sorted once for the distance.
    pub fn finish(self: *Analysis) !Overlap {
        const allocator = self.allocator;
        const residues = self.residues.residues.items;
        var result: Overlap = .{};
        var lengths: [2]std.ArrayList(usize) = .{ .empty, .empty };
        defer for (&lengths) |*list| list.deinit(allocator);
        var masses: [2]std.ArrayList(mass.Mass) = .{ .empty, .empty };
        defer for (&masses) |*list| list.deinit(allocator);
        const record_starts = self.record_starts.items;
        var entrapment_known: usize = 0;
        var entrapment_all: usize = 0;
        var entrapment_shared: usize = 0;
        // The entrapment ratio needs the known peptides of every bucket, but only with entrapment.
        var any_entrapment = false;
        for (self.peptides.get(.entrapment)) |chunks| any_entrapment = any_entrapment or chunks.count() > 0;

        for (0..BUCKETS) |bucket| {
            var sets: std.enums.EnumArray(inputs.Role, identity.PeptideSet) = undefined;
            var made: usize = 0;
            defer for (sets.values[0..made]) |*set| set.deinit();
            for (std.enums.values(inputs.Role), &sets.values) |role, *set| {
                const spans = try self.peptides.getPtr(role)[bucket].take(allocator);
                defer allocator.free(spans);
                if (self.records) |*records| {
                    set.* = try identity.PeptideSet.initCounting(allocator, residues, spans, .exact, record_starts);
                    records.occurrences.getPtr(role).* += spans.len;
                    for (set.counts) |owners| records.shared.getPtr(role).* += @intFromBool(owners >= 2);
                } else {
                    set.* = try identity.PeptideSet.init(allocator, residues, spans, .exact);
                }
                made += 1;
            }
            const targets, const contaminants, const entrapment, const decoys = .{ sets.getPtr(.target), sets.getPtr(.contaminant), sets.getPtr(.entrapment), sets.getPtr(.decoy) };
            result.peptides.targets += targets.count();
            result.peptides.contaminants += contaminants.count();
            result.peptides.entrapment += entrapment.count();
            result.peptides.decoys += decoys.count();

            var merged = try mergeNonEmpty(allocator, &.{ targets, contaminants, entrapment });
            defer merged.deinit();
            const target_side = merged.set();
            result.target_side += target_side.count();
            result.decoys += decoys.count();
            result.shared_exact += target_side.countShared(decoys);
            try addLengths(allocator, &lengths[0], target_side);
            try addLengths(allocator, &lengths[1], decoys);
            try addMasses(allocator, &masses[0], target_side, self.residue_masses);
            try addMasses(allocator, &masses[1], decoys, self.residue_masses);
            result.shared_il += target_side.countSharedIl(decoys);
            if (any_entrapment) {
                var known_merged = try mergeNonEmpty(allocator, &.{ targets, contaminants });
                defer known_merged.deinit();
                const known = known_merged.set();
                entrapment_known += known.ilCount();
                entrapment_all += entrapment.ilCount();
                entrapment_shared += entrapment.countSharedIl(known);
            }
        }

        result.unique_ratio = .of(ratio(result.decoys, result.target_side));
        result.length_distance = .of(lengthDistance(lengths[0].items, lengths[1].items, result.target_side, result.decoys));
        for (&masses) |*list| try sortMasses(allocator, list.items);
        result.mass_distance = .of(massDistance(masses[0].items, masses[1].items));
        if (any_entrapment) {
            result.entrapment_shared_il = entrapment_shared;
            result.entrapment_ratio = .of(ratio(entrapment_all - entrapment_shared, entrapment_known));
        }
        return result;
    }

    /// The duplicates section; needs the `duplicates` section.
    pub fn duplicateCounts(self: *Analysis) !DuplicateCounts {
        var result = try self.duplicates.?.finish(0);
        defer result.deinit(self.allocator);
        return .{ .identifiers = result.identifiers, .sequences = result.sequences };
    }
};

/// A duplicated identifier or sequence: the identifier, or the identifier of the first record
/// holding the sequence, and how many records hold it.
pub const Example = struct {
    identifier: []const u8,
    records: u32,
};

/// Records whose identifier, or whose sequence, equals an earlier record's, counted in fixed
/// memory through `spill`: identifiers and sequences are sorted, and each run of equal keys counts
/// beyond its first. Disk use is one copy of every identifier and sequence.
pub const Duplicates = struct {
    allocator: std.mem.Allocator,
    names: spill.Sorter,
    /// Keyed by sequence, a zero byte, the record number (big-endian), then the identifier: equal
    /// sequences sort together in input order, the first record's identifier in its key.
    /// Sequences hold only letters, so the zero byte ends the sequence.
    sequences: spill.Sorter,
    records: u64 = 0,

    pub fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) Duplicates {
        return .{ .allocator = allocator, .names = .init(allocator, scratch), .sequences = .init(allocator, scratch) };
    }

    pub fn deinit(self: *Duplicates) void {
        self.names.deinit();
        self.sequences.deinit();
    }

    /// Adds one record. Its identifier is `prefix` followed by `identifier`, as a decoy's tag
    /// written in front of its target's identifier.
    pub fn add(self: *Duplicates, prefix: []const u8, identifier: []const u8, sequence: []const u8) spill.Error!void {
        try self.names.addParts(&.{ prefix, identifier });
        var record: [9]u8 = undefined;
        record[0] = 0;
        std.mem.writeInt(u64, record[1..9], self.records, .big);
        try self.sequences.addParts(&.{ sequence, &record, prefix, identifier });
        self.records += 1;
    }

    pub const Result = struct {
        identifiers: u64 = 0,
        sequences: u64 = 0,
        /// The first duplicated identifiers and sequences, in byte order; owned.
        identifier_examples: []Example = &.{},
        sequence_examples: []Example = &.{},

        pub fn deinit(self: *Result, allocator: std.mem.Allocator) void {
            for (self.identifier_examples) |example| allocator.free(example.identifier);
            for (self.sequence_examples) |example| allocator.free(example.identifier);
            allocator.free(self.identifier_examples);
            allocator.free(self.sequence_examples);
        }
    };

    /// The counts, and up to `max_examples` examples of each kind.
    pub fn finish(self: *Duplicates, max_examples: usize) spill.Error!Result {
        var result: Result = .{};
        errdefer result.deinit(self.allocator);
        var identifier_examples: std.ArrayList(Example) = .empty;
        defer identifier_examples.deinit(self.allocator);
        var sequence_examples: std.ArrayList(Example) = .empty;
        defer sequence_examples.deinit(self.allocator);
        result.identifiers = try countRuns(self.allocator, &self.names, max_examples, &identifier_examples, false);
        result.sequences = try countRuns(self.allocator, &self.sequences, max_examples, &sequence_examples, true);
        result.identifier_examples = try identifier_examples.toOwnedSlice(self.allocator);
        result.sequence_examples = try sequence_examples.toOwnedSlice(self.allocator);
        return result;
    }

    /// Counts keys beyond the first of each run of equal keys, listing the first runs of two or
    /// more. With `sequence_keys`, keys compare up to their zero byte, and an example is labeled by
    /// the identifier at the end of its first key.
    fn countRuns(allocator: std.mem.Allocator, sorter: *spill.Sorter, max_examples: usize, examples: *std.ArrayList(Example), sequence_keys: bool) spill.Error!u64 {
        var merger = try sorter.finish();
        defer merger.deinit();
        var group: std.ArrayList(u8) = .empty;
        defer group.deinit(allocator);
        var label: std.ArrayList(u8) = .empty;
        defer label.deinit(allocator);
        var size: u32 = 0;
        var duplicates: u64 = 0;
        while (true) {
            const record = try merger.next();
            const key: ?[]const u8 = if (record) |found| (if (sequence_keys) found[0..std.mem.indexOfScalar(u8, found, 0).?] else found) else null;
            if (key != null and size > 0 and std.mem.eql(u8, key.?, group.items)) {
                size += 1;
                continue;
            }
            if (size >= 2) {
                duplicates += size - 1;
                if (examples.items.len < max_examples) {
                    const text = try allocator.dupe(u8, if (sequence_keys) label.items else group.items);
                    errdefer allocator.free(text);
                    try examples.append(allocator, .{ .identifier = text, .records = size });
                }
            }
            const found = record orelse return duplicates;
            group.clearRetainingCapacity();
            try group.appendSlice(allocator, key.?);
            if (sequence_keys) {
                label.clearRetainingCapacity();
                try label.appendSlice(allocator, found[key.?.len + 9 ..]);
            }
            size = 1;
        }
    }
};

/// A ratio or distance written with six decimals.
pub const Fixed = struct {
    value: f64,

    pub fn of(value: f64) Fixed {
        return .{ .value = value };
    }

    pub fn jsonStringify(self: Fixed, writer: anytype) !void {
        try writer.print("{d:.6}", .{self.value});
    }
};

/// The overlap section. The target side is the targets, contaminants, and entrapment; the decoys
/// are every decoy, generated or read. `shared_exact` and `shared_il` count target-side peptides
/// also among the decoys, exactly and under I = L; `unique_ratio` is distinct decoy peptides over
/// distinct target-side ones; `length_distance` is the total variation distance between their
/// length distributions, and `mass_distance` the Kolmogorov-Smirnov statistic between their
/// masses. With entrapment, `entrapment_shared_il` counts entrapment peptides also among the
/// targets and contaminants under I = L, and `entrapment_ratio` is the other entrapment peptides
/// over those known ones.
pub const Overlap = struct {
    /// Distinct peptides per group, exact.
    peptides: struct { targets: usize = 0, contaminants: usize = 0, entrapment: usize = 0, decoys: usize = 0 } = .{},
    target_side: usize = 0,
    decoys: usize = 0,
    shared_exact: usize = 0,
    shared_il: usize = 0,
    unique_ratio: Fixed = .of(0),
    length_distance: Fixed = .of(0),
    mass_distance: Fixed = .of(0),
    entrapment_shared_il: ?usize = null,
    entrapment_ratio: ?Fixed = null,
    /// Filled by `Analysis.duplicateCounts`, which `finish` leaves to the caller that reports it.
    duplicates: DuplicateCounts = .{},
};

/// How many records repeat an earlier record's identifier, and its sequence.
pub const DuplicateCounts = struct { identifiers: usize = 0, sequences: usize = 0 };

/// Peptides are kept per group and per bucket, the bucket being the first letter with I read as
/// L: equal peptides, exact or under I = L, always share a bucket, so each bucket is compared on
/// its own and freed, and only one bucket's sets exist at a time.
const BUCKETS = 26;

/// Spans in fixed chunks of eight pages, so collecting never copies, and the chunks come from
/// the page allocator, so a finished bucket's memory goes back to the system at once instead of
/// into a general allocator's free lists.
const SpanChunks = struct {
    chunks: std.ArrayList(*[chunk_len]identity.Span) = .empty,
    /// Spans in the last chunk.
    fill: usize = chunk_len,

    const chunk_len = 4096;

    const chunk_allocator = std.heap.page_allocator;

    fn append(self: *SpanChunks, allocator: std.mem.Allocator, span: identity.Span) !void {
        if (self.fill == chunk_len) {
            const chunk = try chunk_allocator.create([chunk_len]identity.Span);
            errdefer chunk_allocator.destroy(chunk);
            try self.chunks.append(allocator, chunk);
            self.fill = 0;
        }
        self.chunks.items[self.chunks.items.len - 1][self.fill] = span;
        self.fill += 1;
    }

    fn count(self: *const SpanChunks) usize {
        if (self.chunks.items.len == 0) return 0;
        return (self.chunks.items.len - 1) * chunk_len + self.fill;
    }

    /// Moves every span into one array, freeing the chunks.
    fn take(self: *SpanChunks, allocator: std.mem.Allocator) ![]identity.Span {
        const spans = try allocator.alloc(identity.Span, self.count());
        var at: usize = 0;
        for (self.chunks.items, 0..) |chunk, index| {
            const used = if (index + 1 == self.chunks.items.len) self.fill else chunk_len;
            @memcpy(spans[at..][0..used], chunk[0..used]);
            at += used;
        }
        self.deinit(allocator);
        return spans;
    }

    fn deinit(self: *SpanChunks, allocator: std.mem.Allocator) void {
        for (self.chunks.items) |chunk| chunk_allocator.destroy(chunk);
        self.chunks.deinit(allocator);
        self.* = .{};
    }
};

/// A merge of the sets that have peptides, borrowing the set when only one has.
const Merged = struct {
    owned: ?identity.PeptideSet,
    borrowed: ?*const identity.PeptideSet,

    fn set(self: *const Merged) *const identity.PeptideSet {
        return if (self.owned) |*owned| owned else self.borrowed.?;
    }

    fn deinit(self: *Merged) void {
        if (self.owned) |*owned| owned.deinit();
    }
};

fn mergeNonEmpty(allocator: std.mem.Allocator, sets: []const *const identity.PeptideSet) !Merged {
    var nonempty: [8]*const identity.PeptideSet = undefined;
    var count: usize = 0;
    for (sets) |set| {
        if (set.count() == 0) continue;
        nonempty[count] = set;
        count += 1;
    }
    if (count <= 1) return .{ .owned = null, .borrowed = if (count == 1) nonempty[0] else sets[0] };
    return .{ .owned = try identity.PeptideSet.merge(allocator, nonempty[0..count]), .borrowed = null };
}

fn addLengths(allocator: std.mem.Allocator, counts: *std.ArrayList(usize), set: *const identity.PeptideSet) !void {
    for (0..set.count()) |index| {
        const len = set.peptide(index).len;
        if (len >= counts.items.len) try counts.appendNTimes(allocator, 0, len + 1 - counts.items.len);
        counts.items[len] += 1;
    }
}

fn ratio(numerator: usize, denominator: usize) f64 {
    if (denominator == 0) return 0;
    return @as(f64, @floatFromInt(numerator)) / @as(f64, @floatFromInt(denominator));
}

/// Total variation distance between two length distributions given as counts by length.
fn lengthDistance(a: []const usize, b: []const usize, total_a: usize, total_b: usize) f64 {
    if (total_a == 0 or total_b == 0) return 0;
    const na: f64 = @floatFromInt(total_a);
    const nb: f64 = @floatFromInt(total_b);
    var total: f64 = 0;
    for (0..@max(a.len, b.len)) |len| {
        const in_a: f64 = @floatFromInt(if (len < a.len) a[len] else 0);
        const in_b: f64 = @floatFromInt(if (len < b.len) b[len] else 0);
        total += @abs(in_a / na - in_b / nb);
    }
    return total / 2;
}

/// The two-sample Kolmogorov-Smirnov statistic between two mass multisets, each sorted
/// ascending.
fn massDistance(a: []const mass.Mass, b: []const mass.Mass) f64 {
    if (a.len == 0 or b.len == 0) return 0;
    var below_a: usize = 0;
    var below_b: usize = 0;
    var largest: f64 = 0;
    while (below_a < a.len and below_b < b.len) {
        const value = @min(a[below_a], b[below_b]);
        while (below_a < a.len and a[below_a] == value) below_a += 1;
        while (below_b < b.len and b[below_b] == value) below_b += 1;
        largest = @max(largest, @abs(@as(f64, @floatFromInt(below_a)) / @as(f64, @floatFromInt(a.len)) - @as(f64, @floatFromInt(below_b)) / @as(f64, @floatFromInt(b.len))));
    }
    return largest;
}

/// Appends the neutral masses of the set's peptides that have one. Peptides are summed in store
/// order, so the residues are read from front to back.
fn addMasses(allocator: std.mem.Allocator, masses: *std.ArrayList(mass.Mass), set: *const identity.PeptideSet, table: mass.Residues) !void {
    const spans = try set.distinctSpans(allocator);
    defer allocator.free(spans);
    try sortByOffset(allocator, spans);
    try masses.ensureUnusedCapacity(allocator, spans.len);
    peptides: for (spans) |span| {
        var total = mass.WATER;
        for (set.residues[span.offset..][0..span.len]) |byte| {
            const residue_mass = table.masses[byte - 'A'];
            if (residue_mass == 0) continue :peptides;
            total += residue_mass;
        }
        masses.appendAssumeCapacity(total);
    }
}

/// Spans by increasing offset, a byte of it at a time.
fn sortByOffset(allocator: std.mem.Allocator, spans: []identity.Span) !void {
    try sort.radixAlloc(allocator, identity.Span, 8, spans, struct {
        fn of(span: identity.Span) u32 {
            return span.offset;
        }
    }.of);
}

/// Ascending, sixteen bits at a time.
fn sortMasses(allocator: std.mem.Allocator, values: []u64) !void {
    try sort.radixAlloc(allocator, u64, 16, values, struct {
        fn of(value: u64) u64 {
            return value;
        }
    }.of);
}
