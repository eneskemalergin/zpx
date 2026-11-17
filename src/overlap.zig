//! What the decoy and check reports compare across a whole job: the peptides of each role, every
//! record digested under a set definition and its distinct peptides grouped exactly in a
//! `spill.Tally`, and the records whose identifier or sequence repeats an earlier one's.

const std = @import("std");

const Definition = @import("definition").Definition;
const digest = @import("digest");
const identity = @import("identity");
const inputs = @import("inputs");
const residue = @import("residue");
const spill = @import("spill");

/// Takes every record a job reads or writes and compares their peptides under one set definition:
/// `add` each record, then `finish` once. Equal peptides are grouped exactly in a `spill.Tally`
/// keyed by their residues and hashed on them under I = L, so the peptides of one group under
/// I = L come out together; memory is set by constants, and what outgrows it goes to the scratch
/// place. Duplicates are tallied there too.
pub const Analysis = struct {
    allocator: std.mem.Allocator,
    spans: digest.Spans,
    /// Every distinct peptide, with the roles of the records holding it.
    peptides: spill.Tally(PeptideState, peptideHash),
    /// Spans before deduplication, per role.
    occurrences: std.enums.EnumArray(inputs.Role, usize) = .initFill(0),
    /// Records added so far: the next record's number.
    records: u64 = 0,
    /// With the `duplicates` section: duplicate identifiers and sequences.
    duplicates: ?Repeats = null,

    /// What an analysis counts besides the peptides: `decoy` needs `duplicates`; `check` counts
    /// them on its own.
    pub const Sections = struct { duplicates: bool = false };

    /// The peptide table's memory.
    pub const PEPTIDE_TABLE_BYTES = 16 << 20;

    /// The peptides of `set`, which must outlive the analysis. Spills to `scratch`.
    pub fn init(allocator: std.mem.Allocator, set: *const Definition, scratch: *spill.Scratch, sections: Sections) Analysis {
        return .{
            .allocator = allocator,
            .spans = digest.Spans.init(allocator, set, .bounding),
            .peptides = .init(allocator, scratch, PEPTIDE_TABLE_BYTES),
            .duplicates = if (sections.duplicates) Repeats.init(allocator, scratch) else null,
        };
    }

    /// The set definition the records are digested under.
    pub fn definition(self: *const Analysis) *const Definition {
        return self.spans.definition;
    }

    pub fn deinit(self: *Analysis) void {
        self.spans.deinit();
        self.peptides.deinit();
        if (self.duplicates) |*duplicates| duplicates.deinit();
    }

    /// Adds one written record: its name (`prefix` and `identifier`), its sequence, and the
    /// peptides of the sequence under the definition, grouped by `role`. Every decoy joins the
    /// decoy group: generated ones, decoy inputs, and tagged records passed through.
    pub fn add(self: *Analysis, role: inputs.Role, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
        if (self.duplicates) |*duplicates| try duplicates.add(prefix, identifier, sequence);
        const record = self.records;
        if (record >= 1 << 40) return error.InputTooLarge;
        self.records += 1;
        // A record the set rejects has no peptides; it still counts for duplicates.
        if (self.spans.definition.rejects(sequence)) return;
        try self.spans.prepare(sequence);
        const state = PeptideState.init(role, record);
        const count = self.occurrences.getPtr(role);
        var cursor = try self.spans.cursor();
        while (cursor.next()) |window| {
            const peptide = sequence[window.start..window.end];
            count.* += 1;
            try self.peptides.add(peptide, state);
        }
    }

    /// Counts the section, a partition of distinct peptides at a time: each peptide, exactly,
    /// within each group of peptides equal under I = L.
    pub fn finish(self: *Analysis) !Peptides {
        var counter: Counter = .{ .allocator = self.allocator, .occurrences = self.occurrences };
        defer counter.deinit();
        try self.peptides.finish(&counter, Counter.visit);
        return counter.result();
    }

    /// The duplicates section; needs the `duplicates` section.
    pub fn duplicateCounts(self: *Analysis) !DuplicateCounts {
        return self.duplicates.?.finish();
    }
};

/// The hash of a peptide's residues under I = L: equal for every peptide of one group.
fn peptideHash(peptide: []const u8) u64 {
    var folded: [FOLD_CHUNK]u8 = undefined;
    if (peptide.len <= FOLD_CHUNK) return std.hash.Wyhash.hash(0, fold(&folded, peptide));
    var hasher = std.hash.Wyhash.init(0);
    var at: usize = 0;
    while (at < peptide.len) : (at += FOLD_CHUNK) hasher.update(fold(&folded, peptide[at..@min(at + FOLD_CHUNK, peptide.len)]));
    return hasher.final();
}

const FOLD_CHUNK = 64;

/// `letters` with I read as L, in `out`, eight at a time.
fn fold(out: *[FOLD_CHUNK]u8, letters: []const u8) []const u8 {
    var at: usize = 0;
    while (at + 8 <= letters.len) : (at += 8) {
        std.mem.writeInt(u64, out[at..][0..8], residue.foldWord(std.mem.readInt(u64, letters[at..][0..8], .little)), .little);
    }
    for (letters[at..], out[at..letters.len]) |letter, *into| into.* = residue.foldLetter(letter);
    return out[0..letters.len];
}

/// A distinct peptide's roles: the roles of the records holding it, per role the last such
/// record, and the roles in which two or more records hold it. Merging a later state in input
/// order is exact: a role present on both sides is shared when either side was, or else when
/// their records differ, since a side that is not shared holds one record.
const PeptideState = struct {
    roles: u8 = 0,
    shared: u8 = 0,
    /// Each role's record in 5 bytes, little-endian; a role absent leaves its bytes unused.
    records: [4][5]u8 = undefined,

    fn init(role: inputs.Role, record: u64) PeptideState {
        var state: PeptideState = .{ .roles = @as(u8, 1) << @intFromEnum(role) };
        std.mem.writeInt(u40, &state.records[@intFromEnum(role)], @intCast(record), .little);
        return state;
    }

    pub fn merge(self: *PeptideState, later: PeptideState) void {
        var differ: u8 = 0;
        inline for (0..4) |role| {
            const bit: u8 = 1 << role;
            if (later.roles & bit != 0) {
                if (self.roles & bit != 0 and !std.mem.eql(u8, &self.records[role], &later.records[role])) differ |= bit;
                self.records[role] = later.records[role];
            }
        }
        self.shared |= later.shared | differ;
        self.roles |= later.roles;
    }

    /// The roles, the shared roles, then each present role's record in 5 bytes, little-endian.
    pub fn encodedLen(self: PeptideState) usize {
        return 2 + 5 * @as(usize, @popCount(self.roles));
    }

    pub fn encode(self: PeptideState, out: []u8) void {
        out[0] = self.roles;
        out[1] = self.shared;
        var at: usize = 2;
        inline for (0..4) |role| {
            if (self.roles & (1 << role) != 0) {
                out[at..][0..5].* = self.records[role];
                at += 5;
            }
        }
    }

    pub fn decode(bytes: []const u8) PeptideState {
        var state: PeptideState = .{ .roles = bytes[0], .shared = bytes[1] };
        var at: usize = 2;
        inline for (0..4) |role| {
            if (state.roles & (1 << role) != 0) {
                state.records[role] = bytes[at..][0..5].*;
                at += 5;
            }
        }
        return state;
    }
};

const TARGET_SIDE: u8 = 1 << @intFromEnum(inputs.Role.target) | 1 << @intFromEnum(inputs.Role.contaminant) | 1 << @intFromEnum(inputs.Role.entrapment);
const KNOWN: u8 = 1 << @intFromEnum(inputs.Role.target) | 1 << @intFromEnum(inputs.Role.contaminant);
const DECOY: u8 = 1 << @intFromEnum(inputs.Role.decoy);
const ENTRAPMENT: u8 = 1 << @intFromEnum(inputs.Role.entrapment);

/// Counts distinct peptides as the tally hands them out, the peptides of one hash at a time: the
/// peptides of one group under I = L share their hash.
const Counter = struct {
    allocator: std.mem.Allocator,
    occurrences: std.enums.EnumArray(inputs.Role, usize),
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
    /// The peptides of one hash, in byte order, when there are several.
    sorted: std.ArrayList(Entry) = .empty,
    /// The roles of each group under I = L handed out in parts, by its residues under I = L.
    parts: std.StringHashMapUnmanaged(u8) = .empty,

    const Entry = spill.Tally(PeptideState, peptideHash).Entry;

    fn deinit(self: *Counter) void {
        for (&self.lengths) |*list| list.deinit(self.allocator);
        self.sorted.deinit(self.allocator);
        var keys = self.parts.keyIterator();
        while (keys.next()) |key| self.allocator.free(key.*);
        self.parts.deinit(self.allocator);
    }

    fn visit(self: *Counter, peptides: []const Entry, keys: []const u8, whole: bool) spill.Error!void {
        if (!whole) return self.visitPart(peptides, keys);
        if (peptides.len == 1) {
            try self.countPeptide(peptides[0].state, peptides[0].key_len);
            self.endIlGroup(peptides[0].state.roles);
            return;
        }
        // Peptides of one hash in order under I = L: those of one group come together.
        self.sorted.clearRetainingCapacity();
        try self.sorted.appendSlice(self.allocator, peptides);
        std.sort.insertion(Entry, self.sorted.items, keys, foldedLess);
        var group_roles: u8 = 0;
        var group: []const u8 = &.{};
        for (self.sorted.items) |entry| {
            const peptide = entry.key(keys);
            if (group.len > 0 and identity.orderFolded(peptide, group) != .eq) {
                self.endIlGroup(group_roles);
                group_roles = 0;
            }
            group = peptide;
            try self.countPeptide(entry.state, peptide.len);
            group_roles |= entry.state.roles;
        }
        self.endIlGroup(group_roles);
    }

    /// Counts peptides of a group under I = L larger than the tally's table, which it hands out
    /// a part at a time: each peptide is counted, and its roles join its group's, which `result`
    /// counts once every part is in.
    fn visitPart(self: *Counter, peptides: []const Entry, keys: []const u8) spill.Error!void {
        for (peptides) |entry| {
            const peptide = entry.key(keys);
            try self.countPeptide(entry.state, peptide.len);
            var folded: std.ArrayList(u8) = .empty;
            defer folded.deinit(self.allocator);
            try folded.resize(self.allocator, peptide.len);
            for (folded.items, peptide) |*into, letter| into.* = residue.foldLetter(letter);
            const found = try self.parts.getOrPut(self.allocator, folded.items);
            if (!found.found_existing) {
                found.key_ptr.* = try folded.toOwnedSlice(self.allocator);
                found.value_ptr.* = 0;
            }
            found.value_ptr.* |= entry.state.roles;
        }
    }

    fn foldedLess(keys: []const u8, a: Entry, b: Entry) bool {
        return identity.orderFolded(a.key(keys), b.key(keys)) == .lt;
    }

    /// Counts one distinct peptide of `len` residues.
    fn countPeptide(self: *Counter, state: PeptideState, len: usize) !void {
        inline for (0..4) |role| {
            const bit: u8 = 1 << role;
            if (state.roles & bit != 0) {
                self.distinct.values[role] += 1;
                self.shared.values[role] += @intFromBool(state.shared & bit != 0);
            }
        }
        const target_side = state.roles & TARGET_SIDE != 0;
        const decoy = state.roles & DECOY != 0;
        if (target_side) try countLength(self.allocator, &self.lengths[0], len);
        if (decoy) try countLength(self.allocator, &self.lengths[1], len);
        self.target_side += @intFromBool(target_side);
        self.decoys += @intFromBool(decoy);
        self.collisions_exact += @intFromBool(target_side and decoy);
    }

    /// Counts a group of peptides equal under I = L, by the roles of its peptides.
    fn endIlGroup(self: *Counter, roles: u8) void {
        self.collisions_il += @intFromBool(roles & TARGET_SIDE != 0 and roles & DECOY != 0);
        self.entrapment_known += @intFromBool(roles & KNOWN != 0);
        self.entrapment_all += @intFromBool(roles & ENTRAPMENT != 0);
        self.entrapment_shared += @intFromBool(roles & ENTRAPMENT != 0 and roles & KNOWN != 0);
    }

    fn result(self: *Counter) Peptides {
        var groups = self.parts.valueIterator();
        while (groups.next()) |roles| self.endIlGroup(roles.*);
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

/// Records whose identifier, or whose sequence, equals an earlier record's, counted for the decoy
/// report: each identifier (prefix and identifier) and each sequence is tallied with its count,
/// exactly, in memory set by constants, past which they go to the scratch place; duplicates are
/// the records beyond the first of each.
pub const Repeats = struct {
    names: spill.Tally(Count, wholeHash),
    sequences: spill.Tally(Count, wholeHash),
    name: std.ArrayList(u8) = .empty,
    allocator: std.mem.Allocator,

    /// Each table's memory.
    pub const TABLE_BYTES = 2 << 20;

    pub fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) Repeats {
        return .{ .allocator = allocator, .names = .init(allocator, scratch, TABLE_BYTES), .sequences = .init(allocator, scratch, TABLE_BYTES) };
    }

    pub fn deinit(self: *Repeats) void {
        self.names.deinit();
        self.sequences.deinit();
        self.name.deinit(self.allocator);
    }

    /// Adds one record, whose identifier is `prefix` followed by `identifier`.
    pub fn add(self: *Repeats, prefix: []const u8, identifier: []const u8, sequence: []const u8) spill.Error!void {
        self.name.clearRetainingCapacity();
        try self.name.appendSlice(self.allocator, prefix);
        try self.name.appendSlice(self.allocator, identifier);
        try self.names.add(self.name.items, .{ .records = 1 });
        try self.sequences.add(sequence, .{ .records = 1 });
    }

    pub fn finish(self: *Repeats) spill.Error!DuplicateCounts {
        var names: u64 = 0;
        try self.names.finish(&names, countRepeats);
        var sequences: u64 = 0;
        try self.sequences.finish(&sequences, countRepeats);
        return .{ .identifiers = @intCast(names), .sequences = @intCast(sequences) };
    }

    fn countRepeats(total: *u64, entries: []const spill.Tally(Count, wholeHash).Entry, _: []const u8, _: bool) spill.Error!void {
        for (entries) |entry| total.* += entry.state.records - 1;
    }
};

fn wholeHash(key: []const u8) u64 {
    return std.hash.Wyhash.hash(0, key);
}

/// How many records hold a key: merged by sum, encoded as a LEB128 varint.
const Count = struct {
    records: u64,

    pub fn merge(self: *Count, later: Count) void {
        self.records += later.records;
    }

    pub fn encodedLen(self: Count) usize {
        var len: usize = 1;
        var rest = self.records >> 7;
        while (rest != 0) : (rest >>= 7) len += 1;
        return len;
    }

    pub fn encode(self: Count, out: []u8) void {
        var rest = self.records;
        var at: usize = 0;
        while (rest >= 0x80) : (rest >>= 7) {
            out[at] = @as(u8, @truncate(rest)) | 0x80;
            at += 1;
        }
        out[at] = @intCast(rest);
    }

    pub fn decode(bytes: []const u8) Count {
        var value: u64 = 0;
        var shift: u6 = 0;
        for (bytes) |byte| {
            value |= @as(u64, byte & 0x7f) << shift;
            if (byte & 0x80 == 0) break;
            shift += 7;
        }
        return .{ .records = value };
    }
};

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
