//! The decoy report's overlap and duplicate sections: every record of the database written is
//! stored once and digested under a set definition, and the peptides of each group are compared
//! as sorted sets (`identity`).

const std = @import("std");

const digest = @import("digest");
const identity = @import("identity");
const mass = @import("mass");

/// Peptide groups: the target side by role, and every decoy (generated, decoy inputs, and
/// tagged records passed through).
pub const Group = enum { targets, contaminants, entrapment, decoys };

/// Peptides are kept per group and per bucket, the bucket being the first letter with I read as
/// L: equal peptides, exact or under I = L, always share a bucket, so each bucket is compared on
/// its own and freed, and only one bucket's sets exist at a time.
const buckets = 26;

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

/// Per-group counts kept besides the overlap when `Analysis.records` is set.
pub const RecordCounts = struct {
    /// Spans before deduplication.
    occurrences: [4]usize = @splat(0),
    /// Distinct peptides found in two or more records of the group; repeats within one record
    /// count once.
    shared: [4]usize = @splat(0),
};

pub const Analysis = struct {
    allocator: std.mem.Allocator,
    spans: digest.Spans,
    /// When set, `finish` also fills it: occurrences and shared peptides per group.
    records: ?RecordCounts = null,
    residues: identity.Store,
    peptides: [4][buckets]SpanChunks = @splat(@splat(.{})),
    /// Every record's sequence, for duplicate sequences.
    sequences: std.ArrayList(identity.Span) = .empty,
    names: identity.Store,
    name_spans: std.ArrayList(identity.Span) = .empty,

    pub fn init(allocator: std.mem.Allocator, set: digest.SpanSet) !Analysis {
        return .{
            .allocator = allocator,
            .spans = try digest.Spans.init(allocator, set),
            .residues = .init(allocator),
            .names = .init(allocator),
        };
    }

    pub fn deinit(self: *Analysis) void {
        self.spans.deinit();
        self.residues.deinit();
        for (&self.peptides) |*group| {
            for (group) |*chunks| chunks.deinit(self.allocator);
        }
        self.sequences.deinit(self.allocator);
        self.names.deinit();
        self.name_spans.deinit(self.allocator);
    }

    /// Adds one written record: its name (`prefix` and `identifier`), its sequence, and the
    /// peptides of the sequence under the definition.
    pub fn add(self: *Analysis, group: Group, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
        const name_start = try self.names.append(prefix);
        _ = try self.names.append(identifier);
        try self.name_spans.append(self.allocator, .{ .offset = name_start, .len = @intCast(prefix.len + identifier.len) });

        const offset = try self.residues.append(sequence);
        try self.sequences.append(self.allocator, .{ .offset = offset, .len = @intCast(sequence.len) });
        const stored = self.residues.residues.items[offset..][0..sequence.len];
        try self.spans.prepare(stored);
        var cursor = try self.spans.cursor();
        const lists = &self.peptides[@intFromEnum(group)];
        while (cursor.next()) |window| {
            const first = stored[window.start];
            const bucket: usize = if (first == 'I') 'L' - 'A' else first - 'A';
            try lists[bucket].append(self.allocator, .{ .offset = offset + @as(u32, @intCast(window.start)), .len = @intCast(window.end - window.start) });
        }
    }

    /// Compares the groups bucket by bucket. Each bucket's group is sorted once, under I = L then
    /// bytes, which answers the exact and the I = L questions together; the target side is a
    /// merge of its groups (or the one group that has peptides). Masses are kept per bucket in
    /// order and merged once for the distance.
    pub fn finish(self: *Analysis) !Overlap {
        const allocator = self.allocator;
        const residues = self.residues.residues.items;
        var result: Overlap = .{};
        var lengths: [2]std.ArrayList(usize) = .{ .empty, .empty };
        defer for (&lengths) |*list| list.deinit(allocator);
        var masses: [2][buckets][]mass.Mass = @splat(@splat(&.{}));
        defer for (masses) |side| {
            for (side) |list| allocator.free(list);
        };
        // Each record's first residue in the store, ascending: the owners of shared peptides.
        const record_starts = try allocator.alloc(u32, if (self.records != null) self.sequences.items.len else 0);
        defer allocator.free(record_starts);
        for (record_starts, self.sequences.items[0..record_starts.len]) |*start, span| start.* = span.offset;
        var entrapment_known: usize = 0;
        var entrapment_all: usize = 0;
        var entrapment_shared: usize = 0;
        // The entrapment ratio needs the known peptides of every bucket, but only with entrapment.
        var any_entrapment = false;
        for (self.peptides[@intFromEnum(Group.entrapment)]) |chunks| any_entrapment = any_entrapment or chunks.count() > 0;

        for (0..buckets) |bucket| {
            var sets: [4]identity.PeptideSet = undefined;
            var made: usize = 0;
            defer for (sets[0..made]) |*set| set.deinit();
            for (0..4) |group| {
                const spans = try self.peptides[group][bucket].take(allocator);
                defer allocator.free(spans);
                if (self.records) |*records| {
                    sets[group] = try identity.PeptideSet.initCounting(allocator, residues, spans, .il_then_exact, record_starts);
                    records.occurrences[group] += spans.len;
                    for (sets[group].counts) |owners| records.shared[group] += @intFromBool(owners >= 2);
                } else {
                    sets[group] = try identity.PeptideSet.init(allocator, residues, spans, .il_then_exact);
                }
                made += 1;
            }
            const targets, const contaminants, const entrapment, const decoys = .{ &sets[0], &sets[1], &sets[2], &sets[3] };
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
            masses[0][bucket] = try massesOf(allocator, target_side);
            masses[1][bucket] = try massesOf(allocator, decoys);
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
        result.mass_distance = .of(massDistance(&masses[0], &masses[1]));
        if (any_entrapment) {
            result.entrapment_shared_il = entrapment_shared;
            result.entrapment_ratio = .of(ratio(entrapment_all - entrapment_shared, entrapment_known));
        }

        var sequences = try identity.PeptideSet.init(allocator, residues, self.sequences.items, .exact);
        defer sequences.deinit();
        var names = try identity.PeptideSet.init(allocator, self.names.residues.items, self.name_spans.items, .exact);
        defer names.deinit();
        result.duplicates = .{
            .identifiers = self.name_spans.items.len - names.count(),
            .sequences = self.sequences.items.len - sequences.count(),
        };
        return result;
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
    duplicates: struct { identifiers: usize = 0, sequences: usize = 0 } = .{},
};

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

/// The two-sample Kolmogorov-Smirnov statistic between two mass multisets, each given as sorted
/// runs (one per bucket), merged here through a small heap per side without one large copy.
fn massDistance(a: *const [buckets][]mass.Mass, b: *const [buckets][]mass.Mass) f64 {
    var side_a = RunMerge.init(a);
    var side_b = RunMerge.init(b);
    const na = side_a.total;
    const nb = side_b.total;
    if (na == 0 or nb == 0) return 0;
    var below_a: usize = 0;
    var below_b: usize = 0;
    var largest: f64 = 0;
    while (below_a < na and below_b < nb) {
        const value = @min(side_a.peek(), side_b.peek());
        below_a += side_a.takeEqual(value);
        below_b += side_b.takeEqual(value);
        largest = @max(largest, @abs(@as(f64, @floatFromInt(below_a)) / @as(f64, @floatFromInt(na)) - @as(f64, @floatFromInt(below_b)) / @as(f64, @floatFromInt(nb))));
    }
    return largest;
}

/// The merge of sorted runs in ascending order: a binary min-heap of the runs' next values.
const RunMerge = struct {
    runs: *const [buckets][]mass.Mass,
    heads: [buckets]usize = @splat(0),
    /// Run numbers ordered as a heap on their next value; only runs with values left.
    heap: [buckets]u8 = undefined,
    len: usize = 0,
    total: usize = 0,

    fn init(runs: *const [buckets][]mass.Mass) RunMerge {
        var merge = RunMerge{ .runs = runs };
        for (runs, 0..) |run, index| {
            merge.total += run.len;
            if (run.len == 0) continue;
            merge.heap[merge.len] = @intCast(index);
            merge.len += 1;
            merge.siftUp(merge.len - 1);
        }
        return merge;
    }

    fn value(self: *const RunMerge, run: u8) mass.Mass {
        return self.runs[run][self.heads[run]];
    }

    fn peek(self: *const RunMerge) mass.Mass {
        return self.value(self.heap[0]);
    }

    /// Takes every next value equal to `target`; returns how many.
    fn takeEqual(self: *RunMerge, target: mass.Mass) usize {
        var taken: usize = 0;
        while (self.len > 0 and self.peek() == target) {
            const run = self.heap[0];
            while (self.heads[run] < self.runs[run].len and self.runs[run][self.heads[run]] == target) : (self.heads[run] += 1) taken += 1;
            if (self.heads[run] == self.runs[run].len) {
                self.len -= 1;
                self.heap[0] = self.heap[self.len];
            }
            if (self.len > 0) self.siftDown(0);
        }
        return taken;
    }

    fn siftUp(self: *RunMerge, start: usize) void {
        var child = start;
        while (child > 0) {
            const parent = (child - 1) / 2;
            if (self.value(self.heap[parent]) <= self.value(self.heap[child])) return;
            std.mem.swap(u8, &self.heap[parent], &self.heap[child]);
            child = parent;
        }
    }

    fn siftDown(self: *RunMerge, start: usize) void {
        var parent = start;
        while (true) {
            var least = parent;
            for ([_]usize{ 2 * parent + 1, 2 * parent + 2 }) |child| {
                if (child < self.len and self.value(self.heap[child]) < self.value(self.heap[least])) least = child;
            }
            if (least == parent) return;
            std.mem.swap(u8, &self.heap[parent], &self.heap[least]);
            parent = least;
        }
    }
};

/// Neutral masses of the set's peptides that have one, ascending. Peptides are summed in store
/// order, so the residues are read from front to back.
fn massesOf(allocator: std.mem.Allocator, set: *const identity.PeptideSet) ![]mass.Mass {
    const table = mass.Residues.standard();
    const spans = try set.distinctSpans(allocator);
    defer allocator.free(spans);
    try sortByOffset(allocator, spans);
    var masses: std.ArrayList(mass.Mass) = .empty;
    errdefer masses.deinit(allocator);
    try masses.ensureTotalCapacity(allocator, spans.len);
    peptides: for (spans) |span| {
        var total = mass.water;
        for (set.residues[span.offset..][0..span.len]) |byte| {
            const residue_mass = table.masses[byte - 'A'];
            if (residue_mass == 0) continue :peptides;
            total += residue_mass;
        }
        masses.appendAssumeCapacity(total);
    }
    try radixSort(allocator, masses.items);
    return masses.toOwnedSlice(allocator);
}

/// Spans by increasing offset: a least-significant-digit radix sort on the 32-bit offset.
fn sortByOffset(allocator: std.mem.Allocator, spans: []identity.Span) !void {
    const scratch = try allocator.alloc(identity.Span, spans.len);
    defer allocator.free(scratch);
    var from = spans;
    var to = scratch;
    for (0..4) |digit| {
        const shift: u5 = @intCast(digit * 8);
        var counts: [256]usize = @splat(0);
        for (from) |span| counts[@as(u8, @truncate(span.offset >> shift))] += 1;
        if (std.mem.indexOfScalar(usize, &counts, from.len) != null) continue;
        var total: usize = 0;
        for (&counts) |*count| {
            const here = count.*;
            count.* = total;
            total += here;
        }
        for (from) |span| {
            const bucket = @as(u8, @truncate(span.offset >> shift));
            to[counts[bucket]] = span;
            counts[bucket] += 1;
        }
        std.mem.swap([]identity.Span, &from, &to);
    }
    if (from.ptr != spans.ptr) @memcpy(spans, from);
}

/// Ascending, by 16-bit digits from the least significant, skipping digits every value shares.
fn radixSort(allocator: std.mem.Allocator, values: []u64) !void {
    const scratch = try allocator.alloc(u64, values.len);
    defer allocator.free(scratch);
    if (values.len == 0) return;
    const counts = try allocator.alloc(u32, 1 << 16);
    defer allocator.free(counts);
    var from = values;
    var to = scratch;
    for (0..4) |digit| {
        const shift: u6 = @intCast(digit * 16);
        @memset(counts, 0);
        for (from) |value| counts[@as(u16, @truncate(value >> shift))] += 1;
        if (counts[@as(u16, @truncate(from[0] >> shift))] == from.len) continue;
        var total: u32 = 0;
        for (counts) |*count| {
            const here = count.*;
            count.* = total;
            total += here;
        }
        for (from) |value| {
            const bucket = @as(u16, @truncate(value >> shift));
            to[counts[bucket]] = value;
            counts[bucket] += 1;
        }
        std.mem.swap([]u64, &from, &to);
    }
    if (from.ptr != values.ptr) @memcpy(values, from);
}
