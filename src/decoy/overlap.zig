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

pub const Analysis = struct {
    allocator: std.mem.Allocator,
    spans: digest.Spans,
    residues: identity.Store,
    peptides: std.enums.EnumArray(Group, std.ArrayList(identity.Span)),
    /// Every record's sequence, for duplicate sequences.
    sequences: std.ArrayList(identity.Span) = .empty,
    names: identity.Store,
    name_spans: std.ArrayList(identity.Span) = .empty,

    pub fn init(allocator: std.mem.Allocator, set: digest.SpanSet) !Analysis {
        return .{
            .allocator = allocator,
            .spans = try digest.Spans.init(allocator, set),
            .residues = .init(allocator),
            .peptides = .initFill(.empty),
            .names = .init(allocator),
        };
    }

    pub fn deinit(self: *Analysis) void {
        self.spans.deinit();
        self.residues.deinit();
        for (&self.peptides.values) |*list| list.deinit(self.allocator);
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
        const list = self.peptides.getPtr(group);
        while (cursor.next()) |window| {
            try list.append(self.allocator, .{ .offset = offset + @as(u32, @intCast(window.start)), .len = @intCast(window.end - window.start) });
        }
    }

    /// Compares the groups. Each group is sorted once; the target side is a merge of its groups,
    /// and the I = L sets re-key only distinct peptides. Releases the occurrences as it goes.
    pub fn finish(self: *Analysis) !Overlap {
        const allocator = self.allocator;
        const residues = self.residues.residues.items;
        var result: Overlap = .{};
        var sets: [4]identity.PeptideSet = undefined;
        var made: usize = 0;
        defer for (sets[0..made]) |*set| set.deinit();
        for (std.enums.values(Group), 0..) |group, index| {
            const list = self.peptides.getPtr(group);
            sets[index] = try identity.PeptideSet.init(allocator, residues, list.items, .exact);
            made += 1;
            list.clearAndFree(allocator);
        }
        const targets, const contaminants, const entrapment, const decoys = .{ &sets[0], &sets[1], &sets[2], &sets[3] };
        result.peptides = .{ .targets = targets.count(), .contaminants = contaminants.count(), .entrapment = entrapment.count(), .decoys = decoys.count() };

        var target_side = try identity.PeptideSet.merge(allocator, &.{ targets, contaminants, entrapment });
        defer target_side.deinit();
        result.target_side = target_side.count();
        result.decoys = decoys.count();
        result.shared_exact = target_side.countShared(decoys);
        result.unique_ratio = .of(ratio(decoys.count(), target_side.count()));
        result.length_distance = .of(try lengthDistance(allocator, &target_side, decoys));
        result.mass_distance = .of(try massDistance(allocator, &target_side, decoys));
        {
            var target_side_il = try relabel(allocator, &target_side);
            defer target_side_il.deinit();
            var decoys_il = try relabel(allocator, decoys);
            defer decoys_il.deinit();
            result.shared_il = target_side_il.countShared(&decoys_il);
        }
        if (entrapment.count() > 0) {
            var known = try identity.PeptideSet.merge(allocator, &.{ targets, contaminants });
            defer known.deinit();
            var known_il = try relabel(allocator, &known);
            defer known_il.deinit();
            var entrapment_il = try relabel(allocator, entrapment);
            defer entrapment_il.deinit();
            const shared = entrapment_il.countShared(&known_il);
            result.entrapment_shared_il = shared;
            result.entrapment_ratio = .of(ratio(entrapment_il.count() - shared, known_il.count()));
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

/// The same peptides as a set under I = L.
fn relabel(allocator: std.mem.Allocator, set: *const identity.PeptideSet) !identity.PeptideSet {
    const spans = try set.distinctSpans(allocator);
    defer allocator.free(spans);
    return identity.PeptideSet.init(allocator, set.residues, spans, .il);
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

/// Total variation distance between the length distributions of two sets.
fn lengthDistance(allocator: std.mem.Allocator, a: *const identity.PeptideSet, b: *const identity.PeptideSet) !f64 {
    if (a.count() == 0 or b.count() == 0) return 0;
    var longest: usize = 0;
    for (0..a.count()) |index| longest = @max(longest, a.peptide(index).len);
    for (0..b.count()) |index| longest = @max(longest, b.peptide(index).len);
    const counts = try allocator.alloc([2]usize, longest + 1);
    defer allocator.free(counts);
    @memset(counts, .{ 0, 0 });
    for (0..a.count()) |index| counts[a.peptide(index).len][0] += 1;
    for (0..b.count()) |index| counts[b.peptide(index).len][1] += 1;
    const na: f64 = @floatFromInt(a.count());
    const nb: f64 = @floatFromInt(b.count());
    var total: f64 = 0;
    for (counts) |pair| total += @abs(@as(f64, @floatFromInt(pair[0])) / na - @as(f64, @floatFromInt(pair[1])) / nb);
    return total / 2;
}

/// The two-sample Kolmogorov-Smirnov statistic between the neutral masses of two sets, over the
/// peptides that have a mass (no B, J, X, or Z).
fn massDistance(allocator: std.mem.Allocator, a: *const identity.PeptideSet, b: *const identity.PeptideSet) !f64 {
    const masses_a = try massesOf(allocator, a);
    defer allocator.free(masses_a);
    const masses_b = try massesOf(allocator, b);
    defer allocator.free(masses_b);
    if (masses_a.len == 0 or masses_b.len == 0) return 0;
    const na: f64 = @floatFromInt(masses_a.len);
    const nb: f64 = @floatFromInt(masses_b.len);
    var i: usize = 0;
    var j: usize = 0;
    var largest: f64 = 0;
    while (i < masses_a.len and j < masses_b.len) {
        const value = @min(masses_a[i], masses_b[j]);
        while (i < masses_a.len and masses_a[i] == value) i += 1;
        while (j < masses_b.len and masses_b[j] == value) j += 1;
        largest = @max(largest, @abs(@as(f64, @floatFromInt(i)) / na - @as(f64, @floatFromInt(j)) / nb));
    }
    return largest;
}

/// Neutral masses of the set's peptides that have one, ascending.
fn massesOf(allocator: std.mem.Allocator, set: *const identity.PeptideSet) ![]mass.Mass {
    const table = mass.Residues.standard();
    var masses: std.ArrayList(mass.Mass) = .empty;
    errdefer masses.deinit(allocator);
    try masses.ensureTotalCapacity(allocator, set.count());
    peptides: for (0..set.count()) |index| {
        var total = mass.water;
        for (set.peptide(index)) |byte| {
            const residue_mass = table.masses[byte - 'A'];
            if (residue_mass == 0) continue :peptides;
            total += residue_mass;
        }
        masses.appendAssumeCapacity(total);
    }
    try radixSort(allocator, masses.items);
    return masses.toOwnedSlice(allocator);
}

/// Ascending, by bytes from the least significant, skipping bytes every value shares.
fn radixSort(allocator: std.mem.Allocator, values: []u64) !void {
    const scratch = try allocator.alloc(u64, values.len);
    defer allocator.free(scratch);
    var from = values;
    var to = scratch;
    for (0..8) |digit| {
        const shift: u6 = @intCast(digit * 8);
        var counts: [256]usize = @splat(0);
        for (from) |value| counts[@as(u8, @truncate(value >> shift))] += 1;
        if (std.mem.indexOfScalar(usize, &counts, from.len) != null) continue;
        var total: usize = 0;
        for (&counts) |*count| {
            const here = count.*;
            count.* = total;
            total += here;
        }
        for (from) |value| {
            const bucket = @as(u8, @truncate(value >> shift));
            to[counts[bucket]] = value;
            counts[bucket] += 1;
        }
        std.mem.swap([]u64, &from, &to);
    }
    if (from.ptr != values.ptr) @memcpy(values, from);
}
