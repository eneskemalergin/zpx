//! The peptide sections of the decoy and check reports, and the decoy report's duplicates: every
//! record is stored once and digested under a set definition, and the peptides of each group are
//! compared as sorted sets (`identity`).

const std = @import("std");

const digest = @import("digest");
const identity = @import("identity");
const mass = @import("mass");
const sort = @import("sort");
const spill = @import("spill");

const InputRole = @import("decoy.zig").InputRole;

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

/// Per-group counts kept besides the overlap with the `records` section.
pub const RecordCounts = struct {
    /// Spans before deduplication.
    occurrences: std.enums.EnumArray(InputRole, usize) = .initFill(0),
    /// Distinct peptides found in two or more records of the group; repeats within one record
    /// count once.
    shared: std.enums.EnumArray(InputRole, usize) = .initFill(0),
};

pub const Analysis = struct {
    allocator: std.mem.Allocator,
    spans: digest.Spans,
    /// Residue masses with the definition's fixed modifications, for the peptides' masses.
    residue_masses: mass.Residues,
    /// With the `records` section, `finish` also fills it: occurrences and shared peptides per
    /// group.
    records: ?RecordCounts = null,
    residues: identity.Store,
    peptides: std.enums.EnumArray(InputRole, [buckets]SpanChunks) = .initFill(@splat(.{})),
    /// Each record's first residue in the store, ascending, with the `records` section: the
    /// owners of shared peptides.
    record_starts: std.ArrayList(u32) = .empty,
    /// With the `duplicates` section: duplicate identifiers and sequences.
    duplicates: ?identity.Duplicates = null,

    /// What an analysis counts besides the overlap: `decoy` needs `duplicates`, `check` needs
    /// `records`.
    pub const Sections = struct { duplicates: bool = false, records: bool = false };

    /// Spills to `scratch`. `residue_masses` holds the definition's fixed modifications on
    /// residues anywhere (`mods.Plan.residues`).
    pub fn init(allocator: std.mem.Allocator, set: digest.SpanSet, residue_masses: mass.Residues, scratch: *spill.Scratch, sections: Sections) !Analysis {
        var span_set = set;
        if (span_set.mass) |*window| window.residues = residue_masses;
        return .{
            .allocator = allocator,
            .spans = try digest.Spans.init(allocator, span_set, .bounding),
            .residue_masses = residue_masses,
            .residues = .init(allocator),
            .records = if (sections.records) .{} else null,
            .duplicates = if (sections.duplicates) identity.Duplicates.init(allocator, scratch) else null,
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
    pub fn add(self: *Analysis, role: InputRole, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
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

        for (0..buckets) |bucket| {
            var sets: std.enums.EnumArray(InputRole, identity.PeptideSet) = undefined;
            var made: usize = 0;
            defer for (sets.values[0..made]) |*set| set.deinit();
            for (std.enums.values(InputRole), &sets.values) |role, *set| {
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
    /// Filled by `Analysis.duplicateCounts`, which `finish` leaves to the caller that reports it.
    duplicates: DuplicateCounts = .{},
};

/// How many records repeat an earlier record's identifier, and its sequence.
pub const DuplicateCounts = struct { identifiers: usize = 0, sequences: usize = 0 };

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
        var total = mass.water;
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
