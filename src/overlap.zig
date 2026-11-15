//! What the decoy and check reports compare across a whole job: the peptides of each role, every
//! record digested under a set definition and its peptide occurrences sorted on the scratch place
//! by the keys of `identity`, and the records whose identifier or sequence repeats an earlier
//! one's.

const std = @import("std");

const digest = @import("digest");
const identity = @import("identity");
const inputs = @import("inputs");
const mass = @import("mass");
const spill = @import("spill");

/// Takes every record a job reads or writes and compares their peptides under one set definition:
/// `add` each record, then `finish` once. Every peptide occurrence is sorted on the scratch place,
/// in memory set by constants, and one pass over the sorted occurrences counts the section;
/// duplicates spill there too.
pub const Analysis = struct {
    allocator: std.mem.Allocator,
    spans: digest.Spans,
    /// Every peptide occurrence: keyed by the peptide's key (`identity.writeKey`), valued by its
    /// role and its record's number, big-endian, so the occurrences of one peptide in one role
    /// come together, in record order.
    occurrences: spill.Sorter,
    /// Records added so far: the next record's number.
    records: u64 = 0,
    /// With the `duplicates` section: duplicate identifiers and sequences.
    duplicates: ?Duplicates = null,

    /// What an analysis counts besides the peptides: `decoy` needs `duplicates`; `check` counts
    /// them on its own.
    pub const Sections = struct { duplicates: bool = false };

    /// Spills to `scratch`. `residue_masses` holds the definition's fixed modifications on
    /// residues anywhere (`mods.Plan.residues`), for its mass window.
    pub fn init(allocator: std.mem.Allocator, set: digest.SpanSet, residue_masses: mass.Residues, scratch: *spill.Scratch, sections: Sections) !Analysis {
        var span_set = set;
        span_set.residues = residue_masses;
        return .{
            .allocator = allocator,
            .spans = try digest.Spans.init(allocator, span_set, .bounding),
            .occurrences = .init(allocator, scratch),
            .duplicates = if (sections.duplicates) Duplicates.init(allocator, scratch) else null,
        };
    }

    pub fn deinit(self: *Analysis) void {
        self.spans.deinit();
        self.occurrences.deinit();
        if (self.duplicates) |*duplicates| duplicates.deinit();
    }

    /// Adds one written record: its name (`prefix` and `identifier`), its sequence, and the
    /// peptides of the sequence under the definition, grouped by `role`. Every decoy joins the
    /// decoy group: generated ones, decoy inputs, and tagged records passed through.
    pub fn add(self: *Analysis, role: inputs.Role, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
        if (self.duplicates) |*duplicates| try duplicates.add(prefix, identifier, sequence);
        var value: [VALUE_LEN]u8 = undefined;
        value[0] = @intFromEnum(role);
        std.mem.writeInt(u40, value[1..VALUE_LEN], @intCast(self.records), .big);
        self.records += 1;
        // A record the set rejects has no peptides; it still counts for duplicates.
        if (self.spans.set.rejects(sequence)) return;
        try self.spans.prepare(sequence);
        var cursor = try self.spans.cursor();
        while (cursor.next()) |window| {
            const peptide = sequence[window.start..window.end];
            const room = try self.occurrences.reserve(identity.keyBytes(peptide.len) + VALUE_LEN);
            const key_len = identity.writeKey(room, peptide).len;
            room[key_len..][0..VALUE_LEN].* = value;
            try self.occurrences.commit(key_len, VALUE_LEN);
        }
    }

    /// Counts the section in one pass over the sorted occurrences: each peptide, exactly, within
    /// each group of peptides equal under I = L.
    pub fn finish(self: *Analysis) !Peptides {
        const allocator = self.allocator;
        var sorted = try self.occurrences.finish();
        defer sorted.deinit();
        var reader = try sorted.reader();
        defer reader.deinit();
        var counter: Counter = .{ .allocator = allocator };
        defer counter.deinit();
        while (try reader.next()) |record| try counter.add(record);
        try counter.endGroup();
        return counter.result();
    }

    /// The duplicates section; needs the `duplicates` section.
    pub fn duplicateCounts(self: *Analysis) !DuplicateCounts {
        var result = try self.duplicates.?.finish(0);
        defer result.deinit(self.allocator);
        return .{ .identifiers = result.identifiers, .sequences = result.sequences };
    }
};

/// An occurrence's value: its role, then its record's number in 40 bits.
const VALUE_LEN = 6;

const TARGET_SIDE: u8 = 1 << @intFromEnum(inputs.Role.target) | 1 << @intFromEnum(inputs.Role.contaminant) | 1 << @intFromEnum(inputs.Role.entrapment);
const KNOWN: u8 = 1 << @intFromEnum(inputs.Role.target) | 1 << @intFromEnum(inputs.Role.contaminant);
const DECOY: u8 = 1 << @intFromEnum(inputs.Role.decoy);
const ENTRAPMENT: u8 = 1 << @intFromEnum(inputs.Role.entrapment);

/// Counts sorted occurrences: a peptide ends where its key changes, and a group of peptides equal
/// under I = L where the key's compared bytes under I = L change.
const Counter = struct {
    allocator: std.mem.Allocator,
    occurrences: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    distinct: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    shared: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    lengths: [2]std.ArrayList(usize) = .{ .empty, .empty },
    target_side: usize = 0,
    decoys: usize = 0,
    collisions_exact: usize = 0,
    collisions_il: usize = 0,
    entrapment_known: usize = 0,
    entrapment_all: usize = 0,
    entrapment_shared: usize = 0,
    /// The current peptide's key and the length of its compared bytes under I = L, its roles, and
    /// per role how many of its records were seen (counted up to two) and the last of them.
    key: std.ArrayList(u8) = .empty,
    il_len: usize = 0,
    started: bool = false,
    roles: u8 = 0,
    records: [4]u8 = @splat(0),
    last_record: [4][VALUE_LEN - 1]u8 = undefined,
    /// The roles of the current group under I = L.
    group_roles: u8 = 0,

    fn deinit(self: *Counter) void {
        for (&self.lengths) |*list| list.deinit(self.allocator);
        self.key.deinit(self.allocator);
    }

    fn add(self: *Counter, record: spill.Record) !void {
        const same_peptide = self.started and std.mem.eql(u8, record.key, self.key.items);
        if (!same_peptide) {
            // Residues hold no zero byte, so a key with its zero where the current one has it, and
            // the same bytes before, has the same residues under I = L.
            const il_len = self.il_len;
            const same_group = self.started and record.key.len >= il_len and record.key[il_len - 1] == 0 and std.mem.eql(u8, record.key[0..il_len], self.key.items[0..il_len]);
            if (self.started) {
                try self.endPeptide();
                if (!same_group) self.endIlGroup();
            }
            if (!same_group) self.il_len = identity.comparedLen(record.key, .il);
            self.started = true;
            try self.key.resize(self.allocator, record.key.len);
            copy(self.key.items, record.key);
        }
        const role = record.value[0];
        self.occurrences.values[role] += 1;
        const bit = @as(u8, 1) << @intCast(role);
        const number = record.value[1..VALUE_LEN];
        if (self.roles & bit == 0) {
            self.roles |= bit;
            self.records[role] = 1;
            self.last_record[role] = number.*;
        } else if (self.records[role] == 1 and !std.mem.eql(u8, &self.last_record[role], number)) {
            self.records[role] = 2;
        }
    }

    /// Counts the current peptide.
    fn endPeptide(self: *Counter) !void {
        const len = self.il_len - 1;
        for (0..4) |role| {
            if (self.roles & (@as(u8, 1) << @intCast(role)) == 0) continue;
            self.distinct.values[role] += 1;
            self.shared.values[role] += @intFromBool(self.records[role] >= 2);
        }
        const target_side = self.roles & TARGET_SIDE != 0;
        const decoy = self.roles & DECOY != 0;
        if (target_side) try countLength(self.allocator, &self.lengths[0], len);
        if (decoy) try countLength(self.allocator, &self.lengths[1], len);
        self.target_side += @intFromBool(target_side);
        self.decoys += @intFromBool(decoy);
        self.collisions_exact += @intFromBool(target_side and decoy);
        self.group_roles |= self.roles;
        self.roles = 0;
    }

    /// Counts the current group of peptides equal under I = L.
    fn endIlGroup(self: *Counter) void {
        const roles = self.group_roles;
        self.collisions_il += @intFromBool(roles & TARGET_SIDE != 0 and roles & DECOY != 0);
        self.entrapment_known += @intFromBool(roles & KNOWN != 0);
        self.entrapment_all += @intFromBool(roles & ENTRAPMENT != 0);
        self.entrapment_shared += @intFromBool(roles & ENTRAPMENT != 0 and roles & KNOWN != 0);
        self.group_roles = 0;
    }

    /// Counts the last peptide and group.
    fn endGroup(self: *Counter) !void {
        if (!self.started) return;
        try self.endPeptide();
        self.endIlGroup();
    }

    fn result(self: *const Counter) Peptides {
        var unique = self.distinct;
        for (&unique.values, self.shared.values) |*out, both| out.* -= both;
        var found: Peptides = .{
            .occurrences = .of(self.occurrences),
            .distinct = .of(self.distinct),
            .shared = .of(self.shared),
            .unique = .of(unique),
            .target_side = self.target_side,
            .decoys = self.decoys,
            .collisions_exact = self.collisions_exact,
            .collisions_il = self.collisions_il,
            .distinct_ratio = .of(ratio(self.decoys, self.target_side)),
            .length_distance = .of(lengthDistance(self.lengths[0].items, self.lengths[1].items, self.target_side, self.decoys)),
        };
        if (self.occurrences.get(.entrapment) > 0) {
            found.entrapment_known_il = self.entrapment_shared;
            found.entrapment_ratio = .of(ratio(self.entrapment_all - self.entrapment_shared, self.entrapment_known));
        }
        return found;
    }
};

/// Copies a key into `dest`, which has its length, eight bytes at a time, the last word
/// overlapping the one before: a key is too short to repay a call to `memcpy`.
fn copy(dest: []u8, source: []const u8) void {
    if (source.len < 8) {
        for (dest, source) |*into, byte| into.* = byte;
        return;
    }
    var at: usize = 0;
    while (at + 8 <= source.len) : (at += 8) dest[at..][0..8].* = source[at..][0..8].*;
    if (at < source.len) dest[source.len - 8 ..][0..8].* = source[source.len - 8 ..][0..8].*;
}

fn countLength(allocator: std.mem.Allocator, counts: *std.ArrayList(usize), len: usize) !void {
    if (len >= counts.items.len) try counts.appendNTimes(allocator, 0, len + 1 - counts.items.len);
    counts.items[len] += 1;
}

/// A duplicated identifier or sequence: the identifier, or the identifier of the first record
/// holding the sequence, and how many records hold it.
pub const Example = struct {
    identifier: []const u8,
    records: u32,
};

/// Records whose identifier, or whose sequence, equals an earlier record's, counted in fixed
/// memory through `spill`: identifiers and sequences are sorted, and each group of equal keys
/// counts beyond its first. Disk use is one copy of every identifier and sequence.
pub const Duplicates = struct {
    allocator: std.mem.Allocator,
    names: spill.Sorter,
    /// Keyed by sequence, valued by the record number (big-endian) and the identifier: equal
    /// sequences sort together in input order, the first record's identifier first.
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
        try self.names.add(&.{ prefix, identifier }, &.{});
        var record: [8]u8 = undefined;
        std.mem.writeInt(u64, &record, self.records, .big);
        try self.sequences.add(&.{sequence}, &.{ &record, prefix, identifier });
        self.records += 1;
    }

    /// Adds record `record`, numbered across every input, to the identifiers when `kinds` has
    /// `KIND_IDENTIFIER` and to the sequences when it has `KIND_SEQUENCE`: the records a hashed
    /// first read named as candidates, so that equal keys still sort in input order.
    pub fn addAt(self: *Duplicates, record: u64, kinds: u8, prefix: []const u8, identifier: []const u8, sequence: []const u8) spill.Error!void {
        if (kinds & KIND_IDENTIFIER != 0) try self.names.add(&.{ prefix, identifier }, &.{});
        if (kinds & KIND_SEQUENCE != 0) {
            var number: [8]u8 = undefined;
            std.mem.writeInt(u64, &number, record, .big);
            try self.sequences.add(&.{sequence}, &.{ &number, prefix, identifier });
        }
    }

    pub const KIND_IDENTIFIER: u8 = 1;
    pub const KIND_SEQUENCE: u8 = 2;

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
        result.identifiers = try countGroups(self.allocator, &self.names, max_examples, &identifier_examples, false);
        result.sequences = try countGroups(self.allocator, &self.sequences, max_examples, &sequence_examples, true);
        result.identifier_examples = try identifier_examples.toOwnedSlice(self.allocator);
        result.sequence_examples = try sequence_examples.toOwnedSlice(self.allocator);
        return result;
    }

    /// Counts records beyond the first of each group of equal keys, listing the first groups of
    /// two or more: by their key, or with `by_identifier`, by the identifier in their first
    /// record's value.
    fn countGroups(allocator: std.mem.Allocator, sorter: *spill.Sorter, max_examples: usize, examples: *std.ArrayList(Example), by_identifier: bool) spill.Error!u64 {
        var sorted = try sorter.finish();
        defer sorted.deinit();
        var reader = try sorted.reader();
        defer reader.deinit();
        var groups = spill.Groups(spill.wholeKey).init(allocator, &reader);
        defer groups.deinit();
        var label: std.ArrayList(u8) = .empty;
        defer label.deinit(allocator);
        var duplicates: u64 = 0;
        while (try groups.nextGroup()) {
            const first = (try groups.next()).?;
            var size: u32 = 1;
            const listed = examples.items.len < max_examples;
            if (listed and by_identifier) {
                label.clearRetainingCapacity();
                try label.appendSlice(allocator, first.value[8..]);
            }
            while (try groups.next()) |_| size += 1;
            if (size < 2) continue;
            duplicates += size - 1;
            if (listed) {
                const text = try allocator.dupe(u8, if (by_identifier) label.items else groups.key.items);
                errdefer allocator.free(text);
                try examples.append(allocator, .{ .identifier = text, .records = size });
            }
        }
        return duplicates;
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

/// The peptide section of the decoy and check reports, one layout in both. Per role (`ByRole`):
/// `occurrences`, spans before deduplication; `distinct` peptides; `shared`, distinct peptides
/// found in two or more of the role's records; `unique`, distinct less shared. The target side is
/// the targets, contaminants, and entrapment; the decoys are every decoy, generated or read.
/// `collisions_exact` and `collisions_il` count target-side peptides also among the decoys,
/// exactly and under I = L; `distinct_ratio` is distinct decoy peptides over distinct target-side
/// ones; `length_distance` is the total variation distance between their length distributions.
/// With entrapment, `entrapment_known_il` counts entrapment peptides also among the targets and
/// contaminants under I = L, and `entrapment_ratio` is the other entrapment peptides over those
/// known ones; both are null without entrapment.
pub const Peptides = struct {
    occurrences: ByRole = .{},
    distinct: ByRole = .{},
    shared: ByRole = .{},
    unique: ByRole = .{},
    target_side: usize = 0,
    decoys: usize = 0,
    collisions_exact: usize = 0,
    collisions_il: usize = 0,
    distinct_ratio: Fixed = .of(0),
    length_distance: Fixed = .of(0),
    entrapment_known_il: ?usize = null,
    entrapment_ratio: ?Fixed = null,
};

/// Counts by role, written with the roles' names.
pub const ByRole = struct {
    target: usize = 0,
    contaminant: usize = 0,
    entrapment: usize = 0,
    decoy: usize = 0,

    pub fn of(values: std.enums.EnumArray(inputs.Role, usize)) ByRole {
        return .{ .target = values.get(.target), .contaminant = values.get(.contaminant), .entrapment = values.get(.entrapment), .decoy = values.get(.decoy) };
    }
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
