//! What the decoy and check reports compare across a whole job, and when two peptides are one.
//!
//! - Peptide identity: the policies that decide when two peptides are one (`exact`, or `il`, which
//!   reads I as L), and the canonical order of peptides under both. Peptides are compared by their residues,
//!   never by hashes.
//! - Overlap and duplicates: the peptides of each role, every record digested under a set
//!   definition and its distinct peptides grouped exactly in a `spill.Tally`, and the records
//!   whose identifier or sequence repeats an earlier one's.

const std = @import("std");

const Definition = @import("definition.zig").Definition;
const digest = @import("digest.zig");
const fasta = @import("fasta.zig");
const spill = @import("spill.zig");

// --- Peptide identity ---

pub const Policy = enum {
    exact,
    il,
};

pub fn keyBytes(len: usize) usize {
    return len + 1 + (len + 7) / 8;
}

pub fn writeKey(out: []u8, peptide: []const u8) []const u8 {
    var bits = KeyBits{ .out = out, .at = peptide.len + 1 };
    var at: usize = 0;
    while (at + 8 <= peptide.len) : (at += 8) {
        const folded = fasta.foldWord(std.mem.readInt(u64, peptide[at..][0..8], .little));
        std.mem.writeInt(u64, out[at..][0..8], folded, .little);
        const differ = folded ^ (@as(u64, 'L') * 0x0101010101010101);
        const low7: u64 = 0x7f7f7f7f7f7f7f7f;
        var leucines = ~(((differ & low7) +% low7) | differ) & 0x8080808080808080;
        while (leucines != 0) : (leucines &= leucines - 1) bits.push(peptide[at + @ctz(leucines) / 8] == 'L');
    }
    for (peptide[at..], out[at..peptide.len]) |letter, *folded| {
        folded.* = fasta.foldLetter(letter);
        if (folded.* == 'L') bits.push(letter == 'L');
    }
    out[peptide.len] = 0;
    return out[0..bits.finish()];
}

const KeyBits = struct {
    out: []u8,
    at: usize,
    bits: u8 = 0,
    bit: u8 = 0x80,

    fn push(self: *KeyBits, leucine: bool) void {
        if (leucine) self.bits |= self.bit;
        self.bit >>= 1;
        if (self.bit == 0) {
            self.out[self.at] = self.bits;
            self.at += 1;
            self.bits = 0;
            self.bit = 0x80;
        }
    }

    fn finish(self: *KeyBits) usize {
        if (self.bit != 0x80) {
            self.out[self.at] = self.bits;
            self.at += 1;
        }
        return self.at;
    }
};

pub fn comparedLen(key: []const u8, policy: Policy) usize {
    if (policy == .exact) return key.len;
    var at: usize = 0;
    while (at + 8 <= key.len) : (at += 8) {
        const word = std.mem.readInt(u64, key[at..][0..8], .little);
        const low7: u64 = 0x7f7f7f7f7f7f7f7f;
        const zeros = ~(((word & low7) +% low7) | word) & 0x8080808080808080;
        if (zeros != 0) return at + @ctz(zeros) / 8 + 1;
    }
    while (key[at] != 0) at += 1;
    return at + 1;
}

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

pub fn orderBytes(a: []const u8, b: []const u8) std.math.Order {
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

// --- Overlap and duplicates ---

pub const Analysis = struct {
    allocator: std.mem.Allocator,
    spans: digest.Spans,
    peptides: spill.Tally(PeptideState, peptideHash),
    occurrences: std.enums.EnumArray(fasta.Role, usize) = .initFill(0),
    records: u64 = 0,
    duplicates: ?Repeats = null,

    pub const Sections = struct { duplicates: bool = false };

    pub const PEPTIDE_TABLE_BYTES = 16 << 20;

    pub fn init(allocator: std.mem.Allocator, set: *const Definition, scratch: *spill.Scratch, sections: Sections) Analysis {
        return .{
            .allocator = allocator,
            .spans = digest.Spans.init(allocator, set, .bounding),
            .peptides = .init(allocator, scratch, PEPTIDE_TABLE_BYTES),
            .duplicates = if (sections.duplicates) Repeats.init(allocator, scratch) else null,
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

    pub fn add(self: *Analysis, role: fasta.Role, prefix: []const u8, identifier: []const u8, sequence: []const u8) !void {
        if (self.duplicates) |*duplicates| try duplicates.add(prefix, identifier, sequence);
        const record = self.records;
        if (record >= 1 << 40) return error.InputTooLarge;
        self.records += 1;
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

    pub fn finish(self: *Analysis) !Peptides {
        var counter: Counter = .{ .allocator = self.allocator, .occurrences = self.occurrences };
        defer counter.deinit();
        try self.peptides.finish(&counter, Counter.visit);
        return counter.result();
    }

    pub fn duplicateCounts(self: *Analysis) !DuplicateCounts {
        return self.duplicates.?.finish();
    }
};

fn peptideHash(peptide: []const u8) u64 {
    var folded: [FOLD_CHUNK]u8 = undefined;
    if (peptide.len <= FOLD_CHUNK) return std.hash.Wyhash.hash(0, fold(&folded, peptide));
    var hasher = std.hash.Wyhash.init(0);
    var at: usize = 0;
    while (at < peptide.len) : (at += FOLD_CHUNK) hasher.update(fold(&folded, peptide[at..@min(at + FOLD_CHUNK, peptide.len)]));
    return hasher.final();
}

const FOLD_CHUNK = 64;

fn fold(out: *[FOLD_CHUNK]u8, letters: []const u8) []const u8 {
    var at: usize = 0;
    while (at + 8 <= letters.len) : (at += 8) {
        std.mem.writeInt(u64, out[at..][0..8], fasta.foldWord(std.mem.readInt(u64, letters[at..][0..8], .little)), .little);
    }
    for (letters[at..], out[at..letters.len]) |letter, *into| into.* = fasta.foldLetter(letter);
    return out[0..letters.len];
}

const PeptideState = struct {
    roles: u8 = 0,
    shared: u8 = 0,
    records: [4][5]u8 = undefined,

    fn init(role: fasta.Role, record: u64) PeptideState {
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
    entrapment_known: usize = 0,
    entrapment_all: usize = 0,
    entrapment_shared: usize = 0,
    sorted: std.ArrayList(Entry) = .empty,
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
            var folded: std.ArrayList(u8) = .empty;
            defer folded.deinit(self.allocator);
            try folded.resize(self.allocator, peptide.len);
            for (folded.items, peptide) |*into, letter| into.* = fasta.foldLetter(letter);
            const found = try self.parts.getOrPut(self.allocator, folded.items);
            if (!found.found_existing) {
                found.key_ptr.* = try folded.toOwnedSlice(self.allocator);
                found.value_ptr.* = 0;
            }
            found.value_ptr.* |= entry.state.roles;
        }
    }

    fn foldedLess(keys: []const u8, a: Entry, b: Entry) bool {
        return orderFolded(a.key(keys), b.key(keys)) == .lt;
    }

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

pub const Repeats = struct {
    names: spill.Tally(Count, wholeHash),
    sequences: spill.Tally(Count, wholeHash),
    name: std.ArrayList(u8) = .empty,
    allocator: std.mem.Allocator,

    pub const TABLE_BYTES = 2 << 20;

    pub fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) Repeats {
        return .{ .allocator = allocator, .names = .init(allocator, scratch, TABLE_BYTES), .sequences = .init(allocator, scratch, TABLE_BYTES) };
    }

    pub fn deinit(self: *Repeats) void {
        self.names.deinit();
        self.sequences.deinit();
        self.name.deinit(self.allocator);
    }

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

pub const Example = struct {
    identifier: []const u8,
    records: u32,
};

pub const Duplicates = struct {
    allocator: std.mem.Allocator,
    names: spill.Sorter,
    sequences: spill.Sorter,
    records: u64 = 0,

    pub fn init(allocator: std.mem.Allocator, scratch: *spill.Scratch) Duplicates {
        return .{ .allocator = allocator, .names = .init(allocator, scratch), .sequences = .init(allocator, scratch) };
    }

    pub fn deinit(self: *Duplicates) void {
        self.names.deinit();
        self.sequences.deinit();
    }

    pub fn add(self: *Duplicates, prefix: []const u8, identifier: []const u8, sequence: []const u8) spill.Error!void {
        try self.names.add(&.{ prefix, identifier }, &.{});
        var record: [8]u8 = undefined;
        std.mem.writeInt(u64, &record, self.records, .big);
        try self.sequences.add(&.{sequence}, &.{ &record, prefix, identifier });
        self.records += 1;
    }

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
        var sequence_examples: std.ArrayList(Example) = .empty;
        defer sequence_examples.deinit(self.allocator);
        result.identifiers = try countGroups(self.allocator, &self.names, max_examples, &identifier_examples, false);
        result.sequences = try countGroups(self.allocator, &self.sequences, max_examples, &sequence_examples, true);
        result.identifier_examples = try identifier_examples.toOwnedSlice(self.allocator);
        result.sequence_examples = try sequence_examples.toOwnedSlice(self.allocator);
        return result;
    }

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

pub const Fixed = struct {
    value: f64,

    pub fn of(value: f64) Fixed {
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
    target_side: usize = 0,
    decoys: usize = 0,
    collisions_exact: usize = 0,
    collisions_il: usize = 0,
    distinct_ratio: Fixed = .of(0),
    length_distance: Fixed = .of(0),
    entrapment_known_il: ?usize = null,
    entrapment_ratio: ?Fixed = null,
};

pub const ByRole = struct {
    target: usize = 0,
    contaminant: usize = 0,
    entrapment: usize = 0,
    decoy: usize = 0,

    pub fn of(values: std.enums.EnumArray(fasta.Role, usize)) ByRole {
        return .{ .target = values.get(.target), .contaminant = values.get(.contaminant), .entrapment = values.get(.entrapment), .decoy = values.get(.decoy) };
    }
};

pub const DuplicateCounts = struct { identifiers: usize = 0, sequences: usize = 0 };

fn ratio(numerator: usize, denominator: usize) f64 {
    if (denominator == 0) return 0;
    return @as(f64, @floatFromInt(numerator)) / @as(f64, @floatFromInt(denominator));
}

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

// --- Tests ---

test "[property] - [identity]: key order is the canonical order, and each policy's compared bytes decide its equality" {
    var prng = std.Random.DefaultPrng.init(0x1d3);
    const random = prng.random();
    var peptides: [300][12]u8 = undefined;
    var lens: [300]usize = undefined;
    var keys: [300][keyBytes(12)]u8 = undefined;
    var key_lens: [300]usize = undefined;
    for (&peptides, &lens, &keys, &key_lens) |*peptide, *len, *key, *key_len| {
        len.* = random.uintAtMost(usize, 12);
        for (peptide[0..len.*]) |*letter| letter.* = "IILLAKY"[random.uintLessThan(usize, 7)];
        key_len.* = writeKey(key, peptide[0..len.*]).len;
    }
    for (0..peptides.len) |i| {
        const a = peptides[i][0..lens[i]];
        const a_key = keys[i][0..key_lens[i]];
        for (0..peptides.len) |j| {
            const b = peptides[j][0..lens[j]];
            const b_key = keys[j][0..key_lens[j]];
            const folded = orderFolded(a, b);
            const canonical = if (folded != .eq) folded else orderBytes(a, b);
            try std.testing.expectEqual(canonical, std.mem.order(u8, a_key, b_key));
            const il_len = comparedLen(a_key, .il);
            try std.testing.expectEqual(folded == .eq, il_len == comparedLen(b_key, .il) and std.mem.eql(u8, a_key[0..il_len], b_key[0..il_len]));
            try std.testing.expectEqual(std.mem.eql(u8, a, b), std.mem.eql(u8, a_key[0..comparedLen(a_key, .exact)], b_key[0..comparedLen(b_key, .exact)]));
        }
    }
}

test "[unit] - [identity]: byte order compares by words and by bytes alike" {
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

test "[unit] - [identity]: folded order reads I as L, by words and by bytes alike" {
    const cases = [_][2][]const u8{
        .{ "PEPTIDEK", "PEPTLDEK" }, .{ "IIIIIIIIIK", "LLLLLLLLLK" }, .{ "IIIIIIIIIA", "LLLLLLLLLK" },
        .{ "AIK", "ALK" },           .{ "MIKE", "MLKF" },             .{ "ILILILILILIL", "LLLLLLLLLLLM" },
        .{ "", "I" },                .{ "HIJKLMNOP", "HJJKLMNOP" },
    };
    for (cases) |case| {
        var fa: [16]u8 = undefined;
        var fb: [16]u8 = undefined;
        for (case[0], 0..) |letter, at| fa[at] = fasta.foldLetter(letter);
        for (case[1], 0..) |letter, at| fb[at] = fasta.foldLetter(letter);
        const want = std.mem.order(u8, fa[0..case[0].len], fb[0..case[1].len]);
        try std.testing.expectEqual(want, orderFolded(case[0], case[1]));
        try std.testing.expectEqual(want.invert(), orderFolded(case[1], case[0]));
    }
}

test "[property] - [identity]: the one-pass order is the folded order, then the byte order" {
    var prng = std.Random.DefaultPrng.init(0x11b7);
    const random = prng.random();
    var a: [24]u8 = undefined;
    var b: [24]u8 = undefined;
    for (0..20_000) |_| {
        const a_len = random.uintAtMost(usize, a.len);
        const b_len = random.uintAtMost(usize, b.len);
        for (a[0..a_len]) |*letter| letter.* = "ILKA"[random.uintLessThan(usize, 4)];
        for (b[0..b_len], 0..) |*letter, at| {
            letter.* = if (at < a_len and random.uintLessThan(u8, 8) != 0) a[at] else "ILKA"[random.uintLessThan(usize, 4)];
        }
        const folded = orderFolded(a[0..a_len], b[0..b_len]);
        const expected = if (folded != .eq) folded else orderBytes(a[0..a_len], b[0..b_len]);
        try std.testing.expectEqual(expected, orderFoldedThenBytes(a[0..a_len], b[0..b_len]));
    }
}
