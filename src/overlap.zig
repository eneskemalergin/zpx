//! What the decoy and check reports compare across a whole job, and when two peptides are one.
//!
//! - Peptide identity: the policies that decide when two peptides are one (`exact`, or `il`, which
//!   reads I as L), and the canonical order of peptides under both. Peptides are compared by their
//!   residues, never by hashes.
//! - Overlap and duplicates: the peptides of each role, every record digested under a set
//!   definition and its distinct peptides grouped exactly in a `spill.Tally`, and the records
//!   whose identifier or sequence repeats an earlier one's.

const std = @import("std");

const Definition = @import("definition.zig").Definition;
const digest = @import("digest.zig");
const fasta = @import("fasta.zig");
const ReportText = @import("failure.zig").ReportText;
const spill = @import("spill.zig");

// --- Peptide identity ---

pub const Policy = enum {
    exact,
    il,
};

pub fn orderFolded(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = fasta.foldWord(std.mem.readInt(u64, a[at..][0..8], .big));
        const y = fasta.foldWord(std.mem.readInt(u64, b[at..][0..8], .big));
        if (x != y) return std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        const x = fasta.foldLetter(a[at]);
        const y = fasta.foldLetter(b[at]);
        if (x != y) return std.math.order(x, y);
    }
    return std.math.order(a.len, b.len);
}

pub fn orderFoldedThenBytes(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var variant: std.math.Order = .eq;
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = std.mem.readInt(u64, a[at..][0..8], .big);
        const y = std.mem.readInt(u64, b[at..][0..8], .big);
        if (x == y) continue;
        const fx = fasta.foldWord(x);
        const fy = fasta.foldWord(y);
        if (fx != fy) return std.math.order(fx, fy);
        if (variant == .eq) variant = std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        if (a[at] == b[at]) continue;
        const fx = fasta.foldLetter(a[at]);
        const fy = fasta.foldLetter(b[at]);
        if (fx != fy) return std.math.order(fx, fy);
        if (variant == .eq) variant = std.math.order(a[at], b[at]);
    }
    if (a.len != b.len) return std.math.order(a.len, b.len);
    return variant;
}

// --- Overlap and duplicates ---

pub const Analysis = struct {
    allocator: std.mem.Allocator,
    spans: digest.Spans,
    peptides: spill.Tally(PeptideRoles, peptideHash),
    occurrences: std.enums.EnumArray(fasta.Role, usize) = .initFill(0),
    records: u64 = 0,
    duplicates: ?DuplicateTally = null,

    pub const Sections = struct { duplicates: bool = false };

    pub const PEPTIDE_TABLE_BYTES = 16 << 20;

    pub fn init(allocator: std.mem.Allocator, set: *const Definition, scratch: *spill.Scratch, sections: Sections) Analysis {
        return .{
            .allocator = allocator,
            .spans = digest.Spans.init(allocator, set, .bounding),
            .peptides = .init(allocator, scratch, PEPTIDE_TABLE_BYTES),
            .duplicates = if (sections.duplicates) DuplicateTally.init(allocator, scratch) else null,
        };
    }

    pub fn definition(self: *const Analysis) *const Definition {
        return self.spans.definition;
    }

    pub fn deinit(self: *Analysis) void {
        self.spans.deinit();
        self.peptides.deinit();
        if (self.duplicates) |*duplicates| duplicates.deinit();
    }

    pub const AddError = spill.RecordError || error{ OffsetTooLarge, RecordTooLarge, ProteinTooHeavy };

    pub fn add(self: *Analysis, role: fasta.Role, prefix: []const u8, identifier: []const u8, sequence: []const u8) AddError!void {
        if (self.duplicates) |*duplicates| try duplicates.add(prefix, identifier, sequence);
        const record = self.records;
        if (record >= 1 << 40) return error.OffsetTooLarge;
        self.records += 1;
        if (self.spans.definition.rejects(sequence)) return;
        try self.spans.prepare(sequence);
        const state = PeptideRoles.init(role, record);
        const count = self.occurrences.getPtr(role);
        var cursor = self.spans.cursor();
        while (cursor.next()) |window| {
            const peptide = sequence[window.start..window.end];
            count.* += 1;
            try self.peptides.add(peptide, state);
        }
    }

    pub fn finish(self: *Analysis) spill.RecordError!Peptides {
        var counter: Counter = .{ .allocator = self.allocator, .occurrences = self.occurrences };
        defer counter.deinit();
        try self.peptides.finish(&counter, Counter.visit);
        return counter.result();
    }

    pub fn finishDuplicates(self: *Analysis) spill.RecordError!DuplicateCounts {
        return self.duplicates.?.finish();
    }
};

fn peptideHash(peptide: []const u8) u64 {
    const len = peptide.len;
    var state = WYHASH_SEED_STATE;
    var a: u64 = 0;
    var b: u64 = 0;
    if (len <= 16) {
        if (len >= 4) {
            const end = len - 4;
            const quarter = (len >> 3) << 2;
            a = (foldedRead4(peptide, 0) << 32) | foldedRead4(peptide, quarter);
            b = (foldedRead4(peptide, end) << 32) | foldedRead4(peptide, end - quarter);
        } else if (len > 0) {
            a = @as(u64, fasta.foldLetter(peptide[0])) << 16 | @as(u64, fasta.foldLetter(peptide[len >> 1])) << 8 | fasta.foldLetter(peptide[len - 1]);
        }
    } else {
        var at: usize = 0;
        if (len >= 48) {
            var lanes: [3]u64 = @splat(state);
            while (at + 48 < len) : (at += 48) {
                inline for (&lanes, 0..) |*lane, k| {
                    lane.* = wyMix(foldedRead8(peptide, at + 16 * k) ^ WYHASH_SECRET[k + 1], foldedRead8(peptide, at + 16 * k + 8) ^ lane.*);
                }
            }
            state = lanes[0] ^ lanes[1] ^ lanes[2];
        }
        while (at + 16 < len) : (at += 16) state = wyMix(foldedRead8(peptide, at) ^ WYHASH_SECRET[1], foldedRead8(peptide, at + 8) ^ state);
        a = foldedRead8(peptide, len - 16);
        b = foldedRead8(peptide, len - 8);
    }
    a ^= WYHASH_SECRET[1];
    b ^= state;
    const product = @as(u128, a) * b;
    return wyMix(@as(u64, @truncate(product)) ^ WYHASH_SECRET[0] ^ len, @as(u64, @truncate(product >> 64)) ^ WYHASH_SECRET[1]);
}

const WYHASH_SECRET = [4]u64{ 0xa0761d6478bd642f, 0xe7037ed1a0b428db, 0x8ebc6af09c88c6e3, 0x589965cc75374cc3 };
const WYHASH_SEED_STATE = wyMix(WYHASH_SECRET[0], WYHASH_SECRET[1]);

inline fn wyMix(a: u64, b: u64) u64 {
    const product = @as(u128, a) * b;
    return @as(u64, @truncate(product)) ^ @as(u64, @truncate(product >> 64));
}

inline fn foldedRead8(bytes: []const u8, at: usize) u64 {
    return fasta.foldWord(std.mem.readInt(u64, bytes[at..][0..8], .little));
}

inline fn foldedRead4(bytes: []const u8, at: usize) u64 {
    return @as(u32, @truncate(fasta.foldWord(std.mem.readInt(u32, bytes[at..][0..4], .little))));
}

const PeptideRoles = struct {
    roles: u8 = 0,
    shared: u8 = 0,
    records: [4][5]u8 = undefined,

    fn init(role: fasta.Role, record: u64) PeptideRoles {
        var state: PeptideRoles = .{ .roles = @as(u8, 1) << @intFromEnum(role) };
        std.mem.writeInt(u40, &state.records[@intFromEnum(role)], @intCast(record), .little);
        return state;
    }

    pub fn merge(self: *PeptideRoles, later: PeptideRoles) void {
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

    pub fn encodedLen(self: PeptideRoles) usize {
        return 2 + 5 * @as(usize, @popCount(self.roles));
    }

    pub fn encode(self: PeptideRoles, out: []u8) void {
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

    pub fn decode(bytes: []const u8) PeptideRoles {
        var state: PeptideRoles = .{ .roles = bytes[0], .shared = bytes[1] };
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

const TARGET_SIDE: u8 = 1 << @intFromEnum(fasta.Role.target) | 1 << @intFromEnum(fasta.Role.contaminant) | 1 << @intFromEnum(fasta.Role.entrapment);
const KNOWN: u8 = 1 << @intFromEnum(fasta.Role.target) | 1 << @intFromEnum(fasta.Role.contaminant);
const DECOY: u8 = 1 << @intFromEnum(fasta.Role.decoy);
const ENTRAPMENT: u8 = 1 << @intFromEnum(fasta.Role.entrapment);

const Counter = struct {
    allocator: std.mem.Allocator,
    occurrences: std.enums.EnumArray(fasta.Role, usize),
    distinct: std.enums.EnumArray(fasta.Role, usize) = .initFill(0),
    shared: std.enums.EnumArray(fasta.Role, usize) = .initFill(0),
    lengths: [2]std.ArrayList(usize) = .{ .empty, .empty },
    target_side: usize = 0,
    decoys: usize = 0,
    collisions_exact: usize = 0,
    collisions_il: usize = 0,
    known_groups: usize = 0,
    entrapment_groups: usize = 0,
    known_entrapment_groups: usize = 0,
    sorted: std.ArrayList(Entry) = .empty,
    parts: std.StringHashMapUnmanaged(u8) = .empty,

    const Entry = spill.Tally(PeptideRoles, peptideHash).Entry;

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
        self.sorted.clearRetainingCapacity();
        try self.sorted.appendSlice(self.allocator, peptides);
        std.sort.insertion(Entry, self.sorted.items, keys, foldedLess);
        var group_roles: u8 = 0;
        var group: []const u8 = &.{};
        for (self.sorted.items) |entry| {
            const peptide = entry.key(keys);
            if (group.len > 0 and orderFolded(peptide, group) != .eq) {
                self.endIlGroup(group_roles);
                group_roles = 0;
            }
            group = peptide;
            try self.countPeptide(entry.state, peptide.len);
            group_roles |= entry.state.roles;
        }
        self.endIlGroup(group_roles);
    }

    fn visitPart(self: *Counter, peptides: []const Entry, keys: []const u8) spill.Error!void {
        for (peptides) |entry| {
            const peptide = entry.key(keys);
            try self.countPeptide(entry.state, peptide.len);
            const folded = try self.allocator.alloc(u8, peptide.len);
            for (folded, peptide) |*into, letter| into.* = fasta.foldLetter(letter);
            const found = self.parts.getOrPut(self.allocator, folded) catch |err| {
                self.allocator.free(folded);
                return err;
            };
            if (found.found_existing) self.allocator.free(folded) else found.value_ptr.* = 0;
            found.value_ptr.* |= entry.state.roles;
        }
    }

    fn foldedLess(keys: []const u8, a: Entry, b: Entry) bool {
        return orderFolded(a.key(keys), b.key(keys)) == .lt;
    }

    fn countPeptide(self: *Counter, state: PeptideRoles, len: usize) !void {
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

    fn endIlGroup(self: *Counter, roles: u8) void {
        self.collisions_il += @intFromBool(roles & TARGET_SIDE != 0 and roles & DECOY != 0);
        self.known_groups += @intFromBool(roles & KNOWN != 0);
        self.entrapment_groups += @intFromBool(roles & ENTRAPMENT != 0);
        self.known_entrapment_groups += @intFromBool(roles & ENTRAPMENT != 0 and roles & KNOWN != 0);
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
            .distinct_ratio = ratio(self.decoys, self.target_side),
            .length_distance = lengthDistance(self.lengths[0].items, self.lengths[1].items, self.target_side, self.decoys),
        };
        if (self.occurrences.get(.entrapment) > 0) {
            found.entrapment_known_il = self.known_entrapment_groups;
            found.entrapment_ratio = ratio(self.entrapment_groups - self.known_entrapment_groups, self.known_groups);
        }
        return found;
    }
};

pub const DuplicateTally = struct {
    names: spill.Tally(Count, wholeHash),
    sequences: spill.Tally(Count, wholeHash),
    name: std.ArrayList(u8) = .empty,
    allocator: std.mem.Allocator,

    pub const TABLE_BYTES = 2 << 20;

    fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) DuplicateTally {
        return .{ .allocator = allocator, .names = .init(allocator, scratch, TABLE_BYTES), .sequences = .init(allocator, scratch, TABLE_BYTES) };
    }

    fn deinit(self: *DuplicateTally) void {
        self.names.deinit();
        self.sequences.deinit();
        self.name.deinit(self.allocator);
    }

    fn add(self: *DuplicateTally, prefix: []const u8, identifier: []const u8, sequence: []const u8) spill.RecordError!void {
        if (prefix.len + identifier.len > std.math.maxInt(u32) or sequence.len > std.math.maxInt(u32)) return error.SortRecordTooLarge;
        self.name.clearRetainingCapacity();
        try self.name.appendSlice(self.allocator, prefix);
        try self.name.appendSlice(self.allocator, identifier);
        try self.names.add(self.name.items, .{ .records = 1 });
        try self.sequences.add(sequence, .{ .records = 1 });
    }

    fn finish(self: *DuplicateTally) spill.RecordError!DuplicateCounts {
        var names: u64 = 0;
        try self.names.finish(&names, countRepeats);
        var sequences: u64 = 0;
        try self.sequences.finish(&sequences, countRepeats);
        return .{ .identifiers = names, .sequences = sequences };
    }

    fn countRepeats(total: *u64, entries: []const spill.Tally(Count, wholeHash).Entry, _: []const u8, _: bool) spill.Error!void {
        for (entries) |entry| total.* += entry.state.records - 1;
    }
};

fn wholeHash(key: []const u8) u64 {
    return std.hash.Wyhash.hash(0, key);
}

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
        for (bytes[0..@min(bytes.len, MAX_COUNT_BYTES)], 0..) |byte, at| {
            value |= @as(u64, byte & 0x7f) << @intCast(7 * at);
            if (byte & 0x80 == 0) break;
        }
        return .{ .records = value };
    }

    const MAX_COUNT_BYTES = (64 + 6) / 7;
};

fn countLength(allocator: std.mem.Allocator, counts: *std.ArrayList(usize), len: usize) !void {
    if (len >= counts.items.len) try counts.appendNTimes(allocator, 0, len + 1 - counts.items.len);
    counts.items[len] += 1;
}

pub const Example = struct {
    identifier: []const u8,
    records: u64,

    pub fn jsonStringify(self: Example, jw: anytype) !void {
        try jw.beginObject();
        try jw.objectField("identifier");
        try jw.write(ReportText{ .bytes = self.identifier });
        try jw.objectField("records");
        try jw.write(self.records);
        try jw.endObject();
    }
};

pub const Duplicates = struct {
    allocator: std.mem.Allocator,
    names: spill.Sorter,
    sequences: spill.Sorter,

    pub fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch, buffer_bytes: usize) Duplicates {
        var result: Duplicates = .{ .allocator = allocator, .names = .init(allocator, scratch), .sequences = .init(allocator, scratch) };
        result.names.capacity = buffer_bytes;
        result.sequences.capacity = buffer_bytes;
        return result;
    }

    pub fn deinit(self: *Duplicates) void {
        self.names.deinit();
        self.sequences.deinit();
    }

    pub fn addAt(self: *Duplicates, location: u64, kinds: u8, identifier: []const u8, sequence: []const u8) spill.RecordError!void {
        if (kinds & KIND_IDENTIFIER != 0) try self.names.add(&.{identifier}, &.{});
        if (kinds & KIND_SEQUENCE != 0) {
            var number: [8]u8 = undefined;
            std.mem.writeInt(u64, &number, location, .big);
            try self.sequences.add(&.{sequence}, &.{ &number, identifier });
        }
    }

    pub const KIND_IDENTIFIER: u8 = 1;
    pub const KIND_SEQUENCE: u8 = 2;

    pub const Result = struct {
        identifiers: u64 = 0,
        sequences: u64 = 0,
        identifier_examples: []Example = &.{},
        sequence_examples: []Example = &.{},

        pub fn deinit(self: *Result, allocator: std.mem.Allocator) void {
            for (self.identifier_examples) |example| allocator.free(example.identifier);
            for (self.sequence_examples) |example| allocator.free(example.identifier);
            allocator.free(self.identifier_examples);
            allocator.free(self.sequence_examples);
        }
    };

    pub fn finish(self: *Duplicates, max_examples: usize) spill.Error!Result {
        var result: Result = .{};
        errdefer result.deinit(self.allocator);
        var identifier_examples: std.ArrayList(Example) = .empty;
        defer identifier_examples.deinit(self.allocator);
        errdefer for (identifier_examples.items) |example| self.allocator.free(example.identifier);
        var sequence_examples: std.ArrayList(Example) = .empty;
        defer sequence_examples.deinit(self.allocator);
        errdefer for (sequence_examples.items) |example| self.allocator.free(example.identifier);
        result.identifiers = try countGroups(self.allocator, &self.names, max_examples, &identifier_examples, .key);
        result.sequences = try countGroups(self.allocator, &self.sequences, max_examples, &sequence_examples, .first_record);
        result.identifier_examples = try identifier_examples.toOwnedSlice(self.allocator);
        result.sequence_examples = try sequence_examples.toOwnedSlice(self.allocator);
        return result;
    }

    fn countGroups(allocator: std.mem.Allocator, sorter: *spill.Sorter, max_examples: usize, examples: *std.ArrayList(Example), named_by: enum { key, first_record }) spill.Error!u64 {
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
            var size: u64 = 1;
            const listed = examples.items.len < max_examples;
            if (listed and named_by == .first_record) {
                label.clearRetainingCapacity();
                try label.appendSlice(allocator, first.value[8..]);
            }
            while (try groups.next()) |_| size += 1;
            if (size < 2) continue;
            duplicates += size - 1;
            if (listed) {
                const text = try allocator.dupe(u8, if (named_by == .first_record) label.items else groups.key.items);
                errdefer allocator.free(text);
                try examples.append(allocator, .{ .identifier = text, .records = size });
            }
        }
        return duplicates;
    }
};

pub const Fixed = struct {
    value: f64,

    fn of(value: f64) Fixed {
        return .{ .value = value };
    }

    pub fn jsonStringify(self: Fixed, writer: anytype) !void {
        try writer.print("{d:.6}", .{self.value});
    }
};

pub const Peptides = struct {
    occurrences: ByRole = .{},
    distinct: ByRole = .{},
    shared: ByRole = .{},
    unique: ByRole = .{},
    target_side: u64 = 0,
    decoys: u64 = 0,
    collisions_exact: u64 = 0,
    collisions_il: u64 = 0,
    distinct_ratio: ?Fixed = null,
    length_distance: ?Fixed = null,
    entrapment_known_il: ?u64 = null,
    entrapment_ratio: ?Fixed = null,
};

pub const ByRole = struct {
    target: u64 = 0,
    contaminant: u64 = 0,
    entrapment: u64 = 0,
    decoy: u64 = 0,

    fn of(values: std.enums.EnumArray(fasta.Role, usize)) ByRole {
        return .{ .target = values.get(.target), .contaminant = values.get(.contaminant), .entrapment = values.get(.entrapment), .decoy = values.get(.decoy) };
    }
};

pub const DuplicateCounts = struct { identifiers: u64 = 0, sequences: u64 = 0 };

fn ratio(numerator: usize, denominator: usize) ?Fixed {
    if (denominator == 0) return null;
    return .of(@as(f64, @floatFromInt(numerator)) / @as(f64, @floatFromInt(denominator)));
}

fn lengthDistance(a: []const usize, b: []const usize, total_a: usize, total_b: usize) ?Fixed {
    if (total_a == 0 or total_b == 0) return null;
    const na: f64 = @floatFromInt(total_a);
    const nb: f64 = @floatFromInt(total_b);
    var total: f64 = 0;
    for (0..@max(a.len, b.len)) |len| {
        const in_a: f64 = @floatFromInt(if (len < a.len) a[len] else 0);
        const in_b: f64 = @floatFromInt(if (len < b.len) b[len] else 0);
        total += @abs(in_a / na - in_b / nb);
    }
    return .of(total / 2);
}

// --- Tests ---

test "[failure] - [overlap]: peptides that share a hash are told apart by their residues, and a failed allocation frees each folded key once" {
    const keys = "PEPTIDEKPEPTLDEKSAMPLERK";
    const entries = [_]Counter.Entry{
        .{ .hash = 1, .key_start = 0, .key_len = 8, .state = PeptideRoles.init(.target, 0), .siblings = false },
        .{ .hash = 1, .key_start = 8, .key_len = 8, .state = PeptideRoles.init(.decoy, 1), .siblings = false },
        .{ .hash = 1, .key_start = 16, .key_len = 8, .state = PeptideRoles.init(.target, 2), .siblings = false },
    };
    try std.testing.checkAllAllocationFailures(std.testing.allocator, struct {
        fn run(allocator: std.mem.Allocator, part: []const Counter.Entry, bytes: []const u8) !void {
            var counter: Counter = .{ .allocator = allocator, .occurrences = .initFill(0) };
            defer counter.deinit();
            try counter.visitPart(part, bytes);
        }
    }.run, .{ &entries, keys });
    var counter: Counter = .{ .allocator = std.testing.allocator, .occurrences = .initFill(0) };
    defer counter.deinit();
    try counter.visitPart(&entries, keys);
    try std.testing.expectEqual(@as(usize, 2), counter.distinct.get(.target));
    try std.testing.expectEqual(@as(usize, 1), counter.distinct.get(.decoy));
    try std.testing.expectEqual(@as(usize, 0), counter.distinct.get(.contaminant));
    try std.testing.expectEqual(@as(usize, 2), counter.target_side);
    try std.testing.expectEqual(@as(usize, 1), counter.decoys);
    try std.testing.expectEqual(@as(usize, 0), counter.collisions_exact);
    try std.testing.expectEqual(@as(usize, 2), counter.parts.count());
    const target: u8 = 1 << @intFromEnum(fasta.Role.target);
    try std.testing.expectEqual(target | DECOY, counter.parts.get("PEPTLDEK").?);
    try std.testing.expectEqual(target, counter.parts.get("SAMPLERK").?);
    var together: Counter = .{ .allocator = std.testing.allocator, .occurrences = .initFill(0) };
    defer together.deinit();
    try together.visit(&entries, keys, true);
    try std.testing.expectEqual(@as(usize, 1), together.collisions_il);
    try std.testing.expectEqual(@as(usize, 2), together.known_groups);
}

test "[edge] - [overlap]: a record number at 2^40 is refused with OffsetTooLarge, and the one before it is read" {
    const rules = @import("rules.zig");
    const definition = @import("definition.zig");
    var set = try definition.init(.{ .rule = try rules.resolve("trypsin") }, null);
    defer set.deinit();
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var analysis = Analysis.init(std.testing.allocator, &set, &scratch, .{});
    defer analysis.deinit();
    analysis.records = 1 << 40;
    try std.testing.expectError(error.OffsetTooLarge, analysis.add(.target, "", "a", "MKR"));
    try std.testing.expectEqual(@as(u64, 1 << 40), analysis.records);
    analysis.records = (1 << 40) - 1;
    try analysis.add(.target, "", "a", "MKR");
    try std.testing.expectEqual(@as(u64, 1 << 40), analysis.records);
    try std.testing.expectEqual(@as(u64, 2), (try analysis.finish()).occurrences.target);
}

test "[failure] - [overlap]: duplicates finished with any allocation failing free their examples" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, struct {
        fn run(allocator: std.mem.Allocator) !void {
            var scratch = spill.Scratch.init(allocator, std.testing.io, .memory);
            defer scratch.deinit();
            var duplicates = Duplicates.init(allocator, &scratch, 1 << 10);
            defer duplicates.deinit();
            const both = Duplicates.KIND_IDENTIFIER | Duplicates.KIND_SEQUENCE;
            for ([_][2][]const u8{ .{ "a", "MKR" }, .{ "a", "MKR" }, .{ "b", "PEK" }, .{ "b", "PEK" } }, 0..) |record, at| {
                try duplicates.addAt(at, both, record[0], record[1]);
            }
            var result = try duplicates.finish(4);
            defer result.deinit(allocator);
            try std.testing.expectEqual(@as(u64, 2), result.identifiers);
            try std.testing.expectEqual(@as(u64, 2), result.sequences);
            try std.testing.expectEqualStrings("a", result.identifier_examples[0].identifier);
            try std.testing.expectEqualStrings("b", result.identifier_examples[1].identifier);
            try std.testing.expectEqualStrings("a", result.sequence_examples[0].identifier);
            try std.testing.expectEqualStrings("b", result.sequence_examples[1].identifier);
        }
    }.run, .{});
}

test "[property] - [overlap]: a count reads back as written, from one byte to the full 64 bits" {
    var bytes: [Count.MAX_COUNT_BYTES + 2]u8 = undefined;
    for ([_]u64{ 0, 1, 127, 128, 300, 1 << 35, std.math.maxInt(u64) }) |records| {
        const count = Count{ .records = records };
        count.encode(&bytes);
        try std.testing.expectEqual(records, Count.decode(bytes[0..count.encodedLen()]).records);
    }
    const three_hundred = Count{ .records = 300 };
    three_hundred.encode(&bytes);
    try std.testing.expectEqualSlices(u8, &.{ 0xac, 0x02 }, bytes[0..2]);
}

test "[edge] - [overlap]: a run of continuation bytes stops at the bytes a 64-bit count takes" {
    var bytes: [Count.MAX_COUNT_BYTES + 2]u8 = undefined;
    @memset(&bytes, 0xff);
    try std.testing.expectEqual(std.math.maxInt(u64), Count.decode(&bytes).records);
}

test "[property] - [identity]: a peptide's hash is the standard Wyhash of its folded residues, at every length" {
    var prng = std.Random.DefaultPrng.init(0x11);
    const random = prng.random();
    var letters: [300]u8 = undefined;
    var folded: [300]u8 = undefined;
    for (0..letters.len + 1) |len| {
        for (0..8) |_| {
            for (letters[0..len]) |*letter| letter.* = "ILIKAMXz\x00\xff"[random.uintLessThan(usize, 10)];
            const expected = std.hash.Wyhash.hash(0, fasta.foldInto(&folded, letters[0..len]));
            try std.testing.expectEqual(expected, peptideHash(letters[0..len]));
        }
    }
}

const Pair = struct { a: []const u8, b: []const u8 };

fn randomPair(random: std.Random, alphabet: []const u8, a: []u8, b: []u8) Pair {
    const a_len = random.uintAtMost(usize, a.len);
    const b_len = random.uintAtMost(usize, b.len);
    for (a[0..a_len]) |*letter| letter.* = alphabet[random.uintLessThan(usize, alphabet.len)];
    for (b[0..b_len], 0..) |*letter, at| {
        letter.* = if (at < a_len and random.uintLessThan(u8, 8) != 0) a[at] else alphabet[random.uintLessThan(usize, alphabet.len)];
    }
    return .{ .a = a[0..a_len], .b = b[0..b_len] };
}

test "[property] - [identity]: the folded order is the order of the residues with I read as L" {
    var prng = std.Random.DefaultPrng.init(0x1d3);
    const random = prng.random();
    var a: [24]u8 = undefined;
    var b: [24]u8 = undefined;
    var folded_a: [24]u8 = undefined;
    var folded_b: [24]u8 = undefined;
    for (0..20_000) |_| {
        const pair = randomPair(random, "IILLAKY", &a, &b);
        for (pair.a, folded_a[0..pair.a.len]) |letter, *into| into.* = fasta.foldLetter(letter);
        for (pair.b, folded_b[0..pair.b.len]) |letter, *into| into.* = fasta.foldLetter(letter);
        try std.testing.expectEqual(std.mem.order(u8, folded_a[0..pair.a.len], folded_b[0..pair.b.len]), orderFolded(pair.a, pair.b));
    }
}

test "[property] - [identity]: the one-pass order is the folded order, then the byte order" {
    var prng = std.Random.DefaultPrng.init(0x11b7);
    const random = prng.random();
    var a: [24]u8 = undefined;
    var b: [24]u8 = undefined;
    for (0..20_000) |_| {
        const pair = randomPair(random, "ILKA", &a, &b);
        const folded = orderFolded(pair.a, pair.b);
        const expected = if (folded != .eq) folded else std.mem.order(u8, pair.a, pair.b);
        try std.testing.expectEqual(expected, orderFoldedThenBytes(pair.a, pair.b));
    }
}
