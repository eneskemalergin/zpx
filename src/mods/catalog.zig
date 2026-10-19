//! The Unimod catalog, compiled in: every record's accession, name, tabulated mass, composition,
//! and sites in flat arrays, its exact delta, lookups by name and accession, and the search of
//! records and pairs of records by mass.

const std = @import("std");

const mass = @import("mass");
const unimod = @import("unimod");

const Delta = mass.Delta;

const unimod_len = unimod.records.len;

/// The Unimod table in flat arrays: names back to back, compositions and sites as runs of small
/// pairs, each ending where the next record's begins. Deltas are summed at compile time.
const unimod_accessions: [unimod_len]u16 = blk: {
    @setEvalBranchQuota(100_000);
    var accessions: [unimod_len]u16 = undefined;
    for (unimod.records, &accessions) |record, *slot| slot.* = record[0];
    break :blk accessions;
};
/// The names and the tabulated masses as printed, each back to back.
const unimod_names = concatenated(1);
const unimod_name_ends: [unimod_len]u16 = runEnds(1);
const unimod_tabulated = concatenated(2);
const unimod_tabulated_ends: [unimod_len]u16 = runEnds(2);
const unimod_deltas: [unimod_len]Delta = blk: {
    @setEvalBranchQuota(2_000_000);
    var deltas: [unimod_len]Delta = undefined;
    for (unimod.records, &deltas) |record, *slot| slot.* = compositionDelta(record[3]);
    break :blk deltas;
};

const unimod_atoms_len = blk: {
    @setEvalBranchQuota(100_000);
    var len: usize = 0;
    for (unimod.records) |record| len += record[3].len;
    break :blk len;
};
const unimod_atoms: [unimod_atoms_len]mass.Atoms = blk: {
    @setEvalBranchQuota(1_000_000);
    var atoms: [unimod_atoms_len]mass.Atoms = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        for (record[3]) |pair| {
            atoms[at] = .{ .element = pair[0], .count = pair[1] };
            at += 1;
        }
    }
    break :blk atoms;
};
const unimod_atom_ends: [unimod_len]u16 = runEnds(3);

/// One Unimod specificity: a residue letter, or 'n' and 'c' for the termini, and where.
pub const Site = struct { site: u8, position: unimod.Position };
const unimod_sites_len = blk: {
    @setEvalBranchQuota(100_000);
    var len: usize = 0;
    for (unimod.records) |record| len += record[4].len;
    break :blk len;
};
const unimod_sites: [unimod_sites_len]Site = blk: {
    @setEvalBranchQuota(1_000_000);
    var table: [unimod_sites_len]Site = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        for (record[4]) |site| {
            table[at] = .{ .site = site[0], .position = site[1] };
            at += 1;
        }
    }
    break :blk table;
};
const unimod_site_ends: [unimod_len]u16 = runEnds(4);

/// Byte field `field` of every record, back to back; `runEnds(field)` says where each ends.
fn concatenated(comptime field: usize) [runEnds(field)[unimod_len - 1]]u8 {
    @setEvalBranchQuota(1_000_000);
    var bytes: [runEnds(field)[unimod_len - 1]]u8 = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        @memcpy(bytes[at..][0..record[field].len], record[field]);
        at += record[field].len;
    }
    return bytes;
}

/// Where each record's run of field `field` ends in its flat array.
fn runEnds(comptime field: usize) [unimod_len]u16 {
    @setEvalBranchQuota(100_000);
    var result: [unimod_len]u16 = undefined;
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

fn compositionDelta(comptime composition: []const struct { mass.Element, i32 }) Delta {
    var atoms: [composition.len]mass.Atoms = undefined;
    for (composition, &atoms) |pair, *slot| slot.* = .{ .element = pair[0], .count = pair[1] };
    return mass.deltaOf(&atoms) catch unreachable;
}

/// The date of the Unimod snapshot the table holds.
pub const snapshot = unimod.snapshot;
/// How many records the table holds.
pub const count = unimod_len;

/// A Unimod record by its accession.
pub fn byAccession(wanted: u16) ?usize {
    return std.sort.binarySearch(u16, &unimod_accessions, wanted, struct {
        fn order(key: u16, item: u16) std.math.Order {
            return std.math.order(key, item);
        }
    }.order);
}

/// A Unimod record by its name: exact first, then ignoring case (no two names differ only in case).
pub fn byName(wanted: []const u8) ?usize {
    for (0..unimod_len) |index| {
        if (std.mem.eql(u8, name(index), wanted)) return index;
    }
    for (0..unimod_len) |index| {
        if (std.ascii.eqlIgnoreCase(name(index), wanted)) return index;
    }
    return null;
}

pub fn accession(index: usize) u16 {
    return unimod_accessions[index];
}

pub fn name(index: usize) []const u8 {
    return run(u8, &unimod_names, &unimod_name_ends, index);
}

pub fn delta(index: usize) Delta {
    return unimod_deltas[index];
}

/// Unimod's tabulated monoisotopic mass, as printed.
pub fn tabulated(index: usize) []const u8 {
    return run(u8, &unimod_tabulated, &unimod_tabulated_ends, index);
}

pub fn sites(index: usize) []const Site {
    return run(Site, &unimod_sites, &unimod_site_ends, index);
}

/// Writes record `index`'s composition as a ProForma formula, usable as `Formula:`: plain symbols
/// for the monoisotopic nuclides, bracketed mass numbers for the labels, counts other than 1.
pub fn writeFormula(index: usize, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    for (run(mass.Atoms, &unimod_atoms, &unimod_atom_ends, index)) |atom| {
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

/// Writes a site as a position this module parses: `M`, `N-term:Q`, `Protein-N-term`. Unimod
/// lists a few terminal groups at position Anywhere; they read as any terminus.
pub fn writeSite(site: Site, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    if (site.position == .anywhere and (site.site == 'n' or site.site == 'c')) {
        return writer.writeAll(if (site.site == 'n') "N-term" else "C-term");
    }
    const terminus: []const u8 = switch (site.position) {
        .anywhere => "",
        .any_n_term => "N-term",
        .any_c_term => "C-term",
        .protein_n_term => "Protein-N-term",
        .protein_c_term => "Protein-C-term",
    };
    if (site.site == 'n' or site.site == 'c') return writer.writeAll(terminus);
    if (terminus.len > 0) try writer.print("{s}:", .{terminus});
    try writer.writeByte(site.site);
}

/// Records and pairs of records whose delta is within `tolerance` of `target`, every one, in
/// order of absolute error, then accessions. `pairs` adds unordered pairs, a record with itself
/// included. Release with `deinit`.
pub const MassMatches = struct {
    matches: std.ArrayList(Match) = .empty,

    pub const Match = struct { error_nda: Delta, first: u16, second: ?u16 };

    pub fn find(allocator: std.mem.Allocator, target: Delta, tolerance: u64, pairs: bool) !MassMatches {
        var result = MassMatches{};
        errdefer result.matches.deinit(allocator);
        // Records in order of delta, once per call.
        var order: [unimod_len]u16 = undefined;
        for (&order, 0..) |*slot, index| slot.* = @intCast(index);
        // Ties broken by index make both orders total, so the unstable sort is deterministic.
        std.sort.pdq(u16, &order, {}, struct {
            fn less(_: void, a: u16, b: u16) bool {
                return unimod_deltas[a] < unimod_deltas[b] or (unimod_deltas[a] == unimod_deltas[b] and a < b);
            }
        }.less);
        const tolerance_signed: i128 = tolerance;
        const low = @as(i128, target) - tolerance_signed;
        const high = @as(i128, target) + tolerance_signed;
        try result.addRange(allocator, &order, 0, low, high, target, null);
        if (pairs) {
            for (order, 0..) |first, at| {
                const first_delta = unimod_deltas[first];
                try result.addRange(allocator, &order, at, low - first_delta, high - first_delta, target, first);
            }
        }
        std.sort.pdq(Match, result.matches.items, {}, struct {
            fn less(_: void, a: Match, b: Match) bool {
                if (@abs(a.error_nda) != @abs(b.error_nda)) return @abs(a.error_nda) < @abs(b.error_nda);
                const a_key = .{ unimod_accessions[a.first], if (a.second) |s| unimod_accessions[s] else 0 };
                const b_key = .{ unimod_accessions[b.first], if (b.second) |s| unimod_accessions[s] else 0 };
                return a_key[0] < b_key[0] or (a_key[0] == b_key[0] and a_key[1] < b_key[1]);
            }
        }.less);
        return result;
    }

    /// Adds the records from `order[from..]` whose delta lies in `[low, high]`, each paired with `first`.
    fn addRange(self: *MassMatches, allocator: std.mem.Allocator, order: []const u16, from: usize, low: i128, high: i128, target: Delta, first: ?u16) !void {
        const lower = from + std.sort.lowerBound(u16, order[from..], low, struct {
            fn compare(key: i128, item: u16) std.math.Order {
                return std.math.order(key, unimod_deltas[item]);
            }
        }.compare);
        for (order[lower..]) |index| {
            const value: i128 = unimod_deltas[index];
            if (value > high) break;
            const total = value + (if (first) |other| unimod_deltas[other] else 0);
            // A pair is listed once, its records in order of accession.
            const one, const two = if (first) |other|
                (if (unimod_accessions[other] <= unimod_accessions[index]) .{ other, @as(?u16, index) } else .{ index, @as(?u16, other) })
            else
                .{ index, @as(?u16, null) };
            try self.matches.append(allocator, .{ .error_nda = @intCast(total - target), .first = one, .second = two });
        }
    }

    pub fn deinit(self: *MassMatches, allocator: std.mem.Allocator) void {
        self.matches.deinit(allocator);
    }
};

// --- Tests ---

/// A decimal number of daltons in units of 1e-10 Da.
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

test "[property] - [unimod]: every record's AME2020 delta differs from Unimod's only by its element table" {
    // Unimod's tabulated mass is its composition over Unimod's element masses, printed to some
    // decimals. Ours is the same composition over AME2020. The two may differ by the printing
    // and by the element tables' differences, and by nothing else.
    var unimod_tenths = std.enums.EnumArray(mass.Element, ?i128).initFill(null);
    for (unimod.element_masses) |entry| unimod_tenths.set(entry[0], scaledTenths(entry[1]));
    for (unimod.records, unimod_deltas) |record, record_delta| {
        const tabulated_tenths = scaledTenths(record[2]);
        const dot = std.mem.indexOfScalar(u8, record[2], '.');
        const decimals = if (dot) |at| record[2].len - at - 1 else 0;
        var allowed: i128 = @divExact(std.math.pow(i128, 10, 10 - decimals), 2);
        for (record[3]) |pair| {
            // Each atom may move the sum by its elements' difference, in picodaltons, rounded up.
            const theirs = unimod_tenths.get(pair[0]).? * 100;
            // A thousand atoms weigh, in nanodaltons, what one weighs in picodaltons.
            const ours = try mass.deltaOf(&.{.{ .element = pair[0], .count = 1000 }});
            const difference: i128 = @intCast(@abs(@as(i128, ours) - theirs));
            allowed += @as(i128, @abs(pair[1])) * @divFloor(difference + 99, 100);
        }
        // Ours in 1e-10 Da: nanodaltons times ten.
        const ours_tenths = @as(i128, record_delta) * 10;
        // Our rounding to the nanodalton adds at most 5e-10 Da.
        allowed += 5;
        try std.testing.expect(@abs(ours_tenths - tabulated_tenths) <= allowed);
    }
    // Spot checks against exact decimal sums of the AME2020 masses.
    try std.testing.expectEqual(@as(Delta, 15_994_914_619), delta(byAccession(35).?));
    try std.testing.expectEqual(@as(Delta, 57_021_463_719), delta(byAccession(4).?));
    try std.testing.expectEqual(@as(Delta, 304_207_145_303), delta(byAccession(2016).?));
    try std.testing.expectEqual(@as(Delta, -17_026_549_100), delta(byName("Gln->pyro-Glu").?));
}

test "[unit] - [unimod]: records are found by name, ignoring case, and by accession" {
    try std.testing.expectEqual(@as(u16, 35), accession(byName("Oxidation").?));
    try std.testing.expectEqual(@as(u16, 35), accession(byName("oxidation").?));
    try std.testing.expectEqualStrings("Phospho", name(byAccession(21).?));
    try std.testing.expectEqual(@as(?usize, null), byName("Oxidised"));
    try std.testing.expectEqual(@as(?usize, null), byAccession(14));
    // Sorted by accession, each once.
    for (unimod_accessions[1..], unimod_accessions[0 .. unimod_len - 1]) |current, previous| try std.testing.expect(previous < current);
    try std.testing.expectEqual(@as(usize, 1560), unimod_len);
}

test "[property] - [unimod]: mass matches equal a scan of every record and every pair" {
    const allocator = std.testing.allocator;
    var seed: u64 = 7;
    for (0..40) |trial| {
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        // Targets near a record's delta or a pair's sum, and arbitrary ones.
        const a = (seed >> 11) % unimod_len;
        const b = (seed >> 29) % unimod_len;
        const target: Delta = switch (trial % 3) {
            0 => unimod_deltas[a] + @as(Delta, @intCast((seed >> 50) % 2000)) - 1000,
            1 => unimod_deltas[a] + unimod_deltas[b],
            else => @as(Delta, @intCast((seed >> 20) % 400_000_000_000)) - 100_000_000_000,
        };
        const tolerance: u64 = (seed >> 40) % 20_000_000;
        var found = try MassMatches.find(allocator, target, tolerance, true);
        defer found.deinit(allocator);
        var expected: usize = 0;
        for (0..unimod_len) |i| {
            if (@abs(@as(i128, unimod_deltas[i]) - target) <= tolerance) expected += 1;
            for (i..unimod_len) |j| {
                if (@abs(@as(i128, unimod_deltas[i]) + unimod_deltas[j] - target) <= tolerance) expected += 1;
            }
        }
        try std.testing.expectEqual(expected, found.matches.items.len);
        for (found.matches.items, 0..) |match, at| {
            const sum = @as(i128, unimod_deltas[match.first]) + (if (match.second) |s| unimod_deltas[s] else 0);
            try std.testing.expectEqual(sum - target, match.error_nda);
            if (at > 0) try std.testing.expect(@abs(found.matches.items[at - 1].error_nda) <= @abs(match.error_nda));
        }
    }
    // Oxidation and Phospho together, within a microdalton.
    var both = try MassMatches.find(allocator, 95_961_245_506, 1000, true);
    defer both.deinit(allocator);
    var named = false;
    for (both.matches.items) |match| {
        if (match.second) |second| {
            if (accession(match.first) == 21 and accession(second) == 35) named = true;
        }
    }
    try std.testing.expect(named);
}
