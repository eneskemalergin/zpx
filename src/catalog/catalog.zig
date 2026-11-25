//! The Unimod catalog, compiled in: every record's accession, name, tabulated mass, composition,
//! and sites in flat arrays, its exact delta, lookups by name and accession, the search of
//! records and pairs of records by mass, and the resolution of a modification term.
//!
//! A record is named by a `Record` handle, which `byName` and `byAccession` return; a handle is
//! not an accession. A site is a residue, or null for a terminal group, at one of five positions;
//! Unimod's specificities and a declaration's positions share that type.

const std = @import("std");

const mass = @import("../mass.zig");
const unimod = @import("unimod.zig");

pub const Position = enum(u3) {
    anywhere,
    n_term,
    c_term,
    protein_n_term,
    protein_c_term,

    pub fn isN(self: Position) bool {
        return self == .n_term or self == .protein_n_term;
    }

    pub fn isC(self: Position) bool {
        return self == .c_term or self == .protein_c_term;
    }
};

pub const Site = struct {
    residue: ?u8 = null,
    position: Position,
};

pub const SNAPSHOT = unimod.snapshot;
pub const COUNT = UNIMOD_LEN;

pub const Record = enum(u16) {
    _,

    pub fn accession(record: Record) u16 {
        return UNIMOD_ACCESSIONS[@intFromEnum(record)];
    }

    pub fn name(record: Record) []const u8 {
        return run(u8, &UNIMOD_NAMES, &UNIMOD_NAME_ENDS, @intFromEnum(record));
    }

    pub fn delta(record: Record) Delta {
        return UNIMOD_DELTAS[@intFromEnum(record)];
    }

    pub fn tabulated(record: Record) []const u8 {
        return run(u8, &UNIMOD_TABULATED, &UNIMOD_TABULATED_ENDS, @intFromEnum(record));
    }

    pub fn sites(record: Record) []const Site {
        return run(Site, &UNIMOD_SITES, &UNIMOD_SITE_ENDS, @intFromEnum(record));
    }

    pub fn writeFormula(record: Record, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        for (run(mass.Atoms, &UNIMOD_ATOMS, &UNIMOD_ATOM_ENDS, @intFromEnum(record))) |atom| {
            const symbol = @tagName(atom.element);
            if (std.ascii.isDigit(symbol[0])) {
                try writer.print("[{s}{d}]", .{ symbol, atom.count });
            } else if (atom.count == 1) {
                try writer.writeAll(symbol);
            } else {
                try writer.print("{s}{d}", .{ symbol, atom.count });
            }
        }
    }
};

pub fn byAccession(wanted: u16) ?Record {
    const index = std.sort.binarySearch(u16, &UNIMOD_ACCESSIONS, wanted, struct {
        fn order(key: u16, item: u16) std.math.Order {
            return std.math.order(key, item);
        }
    }.order) orelse return null;
    return @enumFromInt(index);
}

/// The record whose name equals `wanted` ignoring case; no two names are equal ignoring case.
pub fn byName(wanted: []const u8) ?Record {
    for (0..UNIMOD_LEN) |index| {
        const record: Record = @enumFromInt(index);
        if (std.ascii.eqlIgnoreCase(record.name(), wanted)) return record;
    }
    return null;
}

pub fn writeSite(site: Site, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    const terminus: []const u8 = switch (site.position) {
        .anywhere => "",
        .n_term => "N-term",
        .c_term => "C-term",
        .protein_n_term => "Protein-N-term",
        .protein_c_term => "Protein-C-term",
    };
    const residue = site.residue orelse return writer.writeAll(terminus);
    if (terminus.len > 0) try writer.print("{s}:", .{terminus});
    try writer.writeByte(residue);
}

/// Whether a listed site admits a wanted one: the same residue or terminal group, at the same
/// position or a wider one (anywhere for a residue, any end for its protein's end).
pub fn covers(listed: Site, wanted: Site) bool {
    if (listed.residue != wanted.residue) return false;
    if (wanted.residue == null) return switch (wanted.position) {
        .anywhere => false,
        .n_term, .c_term => listed.position == wanted.position,
        .protein_n_term => listed.position.isN(),
        .protein_c_term => listed.position.isC(),
    };
    return switch (wanted.position) {
        .anywhere => listed.position == .anywhere,
        .n_term, .c_term => listed.position == .anywhere or listed.position == wanted.position,
        .protein_n_term => listed.position == .anywhere or listed.position.isN(),
        .protein_c_term => listed.position == .anywhere or listed.position.isC(),
    };
}

pub const TermError = error{ InvalidModification, UnknownModification };

pub const Term = struct {
    text: []const u8,
    delta: Delta,
    record: ?Record = null,
};

/// A Unimod name (optionally `U:`), `UNIMOD:` and an accession, `Formula:` and a formula, or a
/// signed mass in daltons.
pub fn resolve(text: []const u8) TermError!Term {
    if (text.len == 0) return error.InvalidModification;
    if (std.mem.startsWith(u8, text, "UNIMOD:")) {
        const accession = decimal(text["UNIMOD:".len..]) orelse return error.UnknownModification;
        const record = byAccession(accession) orelse return error.UnknownModification;
        return .{ .text = text, .delta = record.delta(), .record = record };
    }
    if (std.mem.startsWith(u8, text, "Formula:")) {
        return .{ .text = text, .delta = mass.formulaDelta(text["Formula:".len..]) catch return error.InvalidModification };
    }
    if (text[0] == '+' or text[0] == '-') {
        return .{ .text = text, .delta = mass.parseSignedDaltons(text) catch return error.InvalidModification };
    }
    const record = byName(if (std.mem.startsWith(u8, text, "U:")) text[2..] else text) orelse return error.UnknownModification;
    return .{ .text = text, .delta = record.delta(), .record = record };
}

fn decimal(text: []const u8) ?u16 {
    if (text.len == 0) return null;
    for (text) |byte| if (byte < '0' or byte > '9') return null;
    return std.fmt.parseUnsigned(u16, text, 10) catch null;
}

pub const MassMatches = struct {
    matches: std.ArrayList(Match) = .empty,

    pub const Match = struct { error_nda: Delta, first: Record, second: ?Record };

    pub fn find(allocator: std.mem.Allocator, target: Delta, tolerance: u64, pairs: bool) !MassMatches {
        var result = MassMatches{};
        errdefer result.matches.deinit(allocator);
        var order: [UNIMOD_LEN]u16 = undefined;
        for (&order, 0..) |*slot, index| slot.* = @intCast(index);
        // Ties broken by index make both orders total, so the unstable sort is deterministic.
        std.sort.pdq(u16, &order, {}, struct {
            fn less(_: void, a: u16, b: u16) bool {
                return UNIMOD_DELTAS[a] < UNIMOD_DELTAS[b] or (UNIMOD_DELTAS[a] == UNIMOD_DELTAS[b] and a < b);
            }
        }.less);
        const tolerance_signed: i128 = tolerance;
        const low = @as(i128, target) - tolerance_signed;
        const high = @as(i128, target) + tolerance_signed;
        try result.addRange(allocator, &order, 0, low, high, target, null);
        if (pairs) {
            for (order, 0..) |first, at| {
                const first_delta = UNIMOD_DELTAS[first];
                try result.addRange(allocator, &order, at, low - first_delta, high - first_delta, target, first);
            }
        }
        std.sort.pdq(Match, result.matches.items, {}, struct {
            fn less(_: void, a: Match, b: Match) bool {
                if (@abs(a.error_nda) != @abs(b.error_nda)) return @abs(a.error_nda) < @abs(b.error_nda);
                const a_key = .{ a.first.accession(), if (a.second) |s| s.accession() else 0 };
                const b_key = .{ b.first.accession(), if (b.second) |s| s.accession() else 0 };
                return a_key[0] < b_key[0] or (a_key[0] == b_key[0] and a_key[1] < b_key[1]);
            }
        }.less);
        return result;
    }

    fn addRange(self: *MassMatches, allocator: std.mem.Allocator, order: []const u16, from: usize, low: i128, high: i128, target: Delta, first: ?u16) !void {
        const lower = from + std.sort.lowerBound(u16, order[from..], low, struct {
            fn compare(key: i128, item: u16) std.math.Order {
                return std.math.order(key, UNIMOD_DELTAS[item]);
            }
        }.compare);
        for (order[lower..]) |index| {
            const value: i128 = UNIMOD_DELTAS[index];
            if (value > high) break;
            const total = value + (if (first) |other| UNIMOD_DELTAS[other] else 0);
            const one, const two = if (first) |other|
                (if (UNIMOD_ACCESSIONS[other] <= UNIMOD_ACCESSIONS[index]) .{ other, @as(?u16, index) } else .{ index, @as(?u16, other) })
            else
                .{ index, @as(?u16, null) };
            try self.matches.append(allocator, .{ .error_nda = @intCast(total - target), .first = @enumFromInt(one), .second = if (two) |other| @enumFromInt(other) else null });
        }
    }

    pub fn deinit(self: *MassMatches, allocator: std.mem.Allocator) void {
        self.matches.deinit(allocator);
    }
};

const Delta = mass.Delta;

const UNIMOD_LEN = unimod.records.len;

const UNIMOD_ACCESSIONS: [UNIMOD_LEN]u16 = blk: {
    @setEvalBranchQuota(100_000);
    var accessions: [UNIMOD_LEN]u16 = undefined;
    for (unimod.records, &accessions) |record, *slot| slot.* = record[0];
    break :blk accessions;
};
const UNIMOD_NAMES = concatenated(1);
const UNIMOD_NAME_ENDS: [UNIMOD_LEN]u16 = runEnds(1);
const UNIMOD_TABULATED = concatenated(2);
const UNIMOD_TABULATED_ENDS: [UNIMOD_LEN]u16 = runEnds(2);
const UNIMOD_DELTAS: [UNIMOD_LEN]Delta = blk: {
    @setEvalBranchQuota(2_000_000);
    var deltas: [UNIMOD_LEN]Delta = undefined;
    for (unimod.records, &deltas) |record, *slot| slot.* = mass.deltaOf(record[3]) catch unreachable;
    break :blk deltas;
};

const UNIMOD_ATOMS_LEN = blk: {
    @setEvalBranchQuota(100_000);
    var len: usize = 0;
    for (unimod.records) |record| len += record[3].len;
    break :blk len;
};
const UNIMOD_ATOMS: [UNIMOD_ATOMS_LEN]mass.Atoms = blk: {
    @setEvalBranchQuota(1_000_000);
    var atoms: [UNIMOD_ATOMS_LEN]mass.Atoms = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        @memcpy(atoms[at..][0..record[3].len], record[3]);
        at += record[3].len;
    }
    break :blk atoms;
};
const UNIMOD_ATOM_ENDS: [UNIMOD_LEN]u16 = runEnds(3);

const UNIMOD_SITES_LEN = blk: {
    @setEvalBranchQuota(100_000);
    var len: usize = 0;
    for (unimod.records) |record| len += record[4].len;
    break :blk len;
};
const UNIMOD_SITES: [UNIMOD_SITES_LEN]Site = blk: {
    @setEvalBranchQuota(1_000_000);
    var table: [UNIMOD_SITES_LEN]Site = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        @memcpy(table[at..][0..record[4].len], record[4]);
        at += record[4].len;
    }
    break :blk table;
};
const UNIMOD_SITE_ENDS: [UNIMOD_LEN]u16 = runEnds(4);

fn concatenated(comptime field: usize) [runEnds(field)[UNIMOD_LEN - 1]]u8 {
    @setEvalBranchQuota(1_000_000);
    var bytes: [runEnds(field)[UNIMOD_LEN - 1]]u8 = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        @memcpy(bytes[at..][0..record[field].len], record[field]);
        at += record[field].len;
    }
    return bytes;
}

fn runEnds(comptime field: usize) [UNIMOD_LEN]u16 {
    @setEvalBranchQuota(100_000);
    var result: [UNIMOD_LEN]u16 = undefined;
    var at: usize = 0;
    for (unimod.records, &result) |record, *end| {
        at += record[field].len;
        end.* = at;
    }
    return result;
}

fn run(comptime T: type, items: []const T, run_ends: []const u16, index: usize) []const T {
    const start = if (index == 0) 0 else run_ends[index - 1];
    return items[start..run_ends[index]];
}

fn scaledTenths(text: []const u8) i128 {
    var rest = text;
    const negative = rest[0] == '-';
    if (negative) rest = rest[1..];
    var value: i128 = 0;
    var decimals: ?usize = null;
    for (rest) |byte| {
        if (byte == '.') {
            decimals = 0;
            continue;
        }
        value = value * 10 + (byte - '0');
        if (decimals) |*places| places.* += 1;
    }
    var places = decimals orelse 0;
    while (places < 10) : (places += 1) value *= 10;
    return if (negative) -value else value;
}

test "[unit] - [unimod]: Unimod's element table holds every element zpx's table names" {
    for (std.enums.values(mass.Element)) |element| {
        const found = for (unimod.element_masses) |entry| {
            if (entry[0] == element) break true;
        } else false;
        try std.testing.expect(found);
    }
    try std.testing.expectEqual(std.enums.values(mass.Element).len, unimod.element_masses.len);
}

test "[property] - [unimod]: every record's AME2020 delta differs from Unimod's only by its element table" {
    var unimod_tenths = std.enums.EnumArray(mass.Element, ?i128).initFill(null);
    for (unimod.element_masses) |entry| unimod_tenths.set(entry[0], scaledTenths(entry[1]));
    for (unimod.records, UNIMOD_DELTAS) |record, record_delta| {
        const tabulated_tenths = scaledTenths(record[2]);
        const dot = std.mem.indexOfScalar(u8, record[2], '.');
        const decimals = if (dot) |at| record[2].len - at - 1 else 0;
        var allowed: i128 = @divExact(std.math.pow(i128, 10, 10 - decimals), 2);
        for (record[3]) |atom| {
            const theirs = unimod_tenths.get(atom.element).? * 100;
            const ours = try mass.deltaOf(&.{.{ .element = atom.element, .count = 1000 }});
            const difference: i128 = @intCast(@abs(@as(i128, ours) - theirs));
            allowed += @as(i128, @abs(atom.count)) * @divFloor(difference + 99, 100);
        }
        const ours_tenths = @as(i128, record_delta) * 10;
        allowed += 5;
        try std.testing.expect(@abs(ours_tenths - tabulated_tenths) <= allowed);
    }
    try std.testing.expectEqual(@as(Delta, 15_994_914_619), byAccession(35).?.delta());
    try std.testing.expectEqual(@as(Delta, 57_021_463_719), byAccession(4).?.delta());
    try std.testing.expectEqual(@as(Delta, 304_207_145_303), byAccession(2016).?.delta());
    try std.testing.expectEqual(@as(Delta, -17_026_549_100), byName("Gln->pyro-Glu").?.delta());
}

test "[unit] - [unimod]: records are found by name, ignoring case, and by accession" {
    try std.testing.expectEqual(@as(u16, 35), byName("Oxidation").?.accession());
    try std.testing.expectEqual(@as(u16, 35), byName("oxidation").?.accession());
    try std.testing.expectEqualStrings("Phospho", byAccession(21).?.name());
    try std.testing.expectEqual(@as(?Record, null), byName("Oxidised"));
    try std.testing.expectEqual(@as(?Record, null), byAccession(14));
    for (0..UNIMOD_LEN) |index| {
        const record: Record = @enumFromInt(index);
        try std.testing.expectEqual(record, byName(record.name()).?);
    }
    for (UNIMOD_ACCESSIONS[1..], UNIMOD_ACCESSIONS[0 .. UNIMOD_LEN - 1]) |current, previous| try std.testing.expect(previous < current);
    try std.testing.expectEqual(@as(usize, 1560), UNIMOD_LEN);
}

test "[property] - [unimod]: mass matches equal a scan of every record and every pair" {
    const allocator = std.testing.allocator;
    var seed: u64 = 7;
    for (0..40) |trial| {
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        const a = (seed >> 11) % UNIMOD_LEN;
        const b = (seed >> 29) % UNIMOD_LEN;
        const target: Delta = switch (trial % 3) {
            0 => UNIMOD_DELTAS[a] + @as(Delta, @intCast((seed >> 50) % 2000)) - 1000,
            1 => UNIMOD_DELTAS[a] + UNIMOD_DELTAS[b],
            else => @as(Delta, @intCast((seed >> 20) % 400_000_000_000)) - 100_000_000_000,
        };
        const tolerance: u64 = (seed >> 40) % 20_000_000;
        var found = try MassMatches.find(allocator, target, tolerance, true);
        defer found.deinit(allocator);
        var expected: usize = 0;
        for (0..UNIMOD_LEN) |i| {
            if (@abs(@as(i128, UNIMOD_DELTAS[i]) - target) <= tolerance) expected += 1;
            for (i..UNIMOD_LEN) |j| {
                if (@abs(@as(i128, UNIMOD_DELTAS[i]) + UNIMOD_DELTAS[j] - target) <= tolerance) expected += 1;
            }
        }
        try std.testing.expectEqual(expected, found.matches.items.len);
        for (found.matches.items, 0..) |match, at| {
            const sum = @as(i128, match.first.delta()) + (if (match.second) |s| s.delta() else 0);
            try std.testing.expectEqual(sum - target, match.error_nda);
            if (at > 0) try std.testing.expect(@abs(found.matches.items[at - 1].error_nda) <= @abs(match.error_nda));
        }
    }
    var both = try MassMatches.find(allocator, 95_961_245_506, 1000, true);
    defer both.deinit(allocator);
    var named = false;
    for (both.matches.items) |match| {
        if (match.second) |second| {
            if (match.first.accession() == 21 and second.accession() == 35) named = true;
        }
    }
    try std.testing.expect(named);
}
