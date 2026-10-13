//! Exact masses: unsigned integers in nanodaltons (1e-9 Da).
//!
//! Sums of integers are exact and do not depend on order, so equal peptides always have equal
//! masses, and a peptide at a window's edge is always on the same side of it. Residue masses are
//! summed from elemental compositions in picodaltons and rounded once to nanodaltons.

const std = @import("std");

const residue = @import("residue");

/// A mass in nanodaltons. The largest value is about 1.8e10 Da.
pub const Mass = u64;
/// A mass difference in nanodaltons, such as a modification that removes atoms.
pub const Delta = i64;

pub const per_dalton: Mass = 1_000_000_000;

pub const ParseError = error{InvalidMass};

/// Monoisotopic element masses in picodaltons (1e-12 Da): the NIST values Pyteomics carries in
/// `nist_mass` (H 1.00782503207, C 12, N 14.0030740048, O 15.99491461956, S 31.972071, Se 79.9165213).
const Element = enum { H, C, N, O, S, Se };
const element_picodaltons = std.enums.EnumArray(Element, u64).init(.{
    .H = 1_007_825_032_070,
    .C = 12_000_000_000_000,
    .N = 14_003_074_004_800,
    .O = 15_994_914_619_560,
    .S = 31_972_071_000_000,
    .Se = 79_916_521_300_000,
});

const Composition = struct { H: u32 = 0, C: u32 = 0, N: u32 = 0, O: u32 = 0, S: u32 = 0, Se: u32 = 0 };

fn fromComposition(composition: Composition) Mass {
    var picodaltons: u64 = 0;
    inline for (std.meta.fields(Composition)) |field| {
        picodaltons += @as(u64, @field(composition, field.name)) * element_picodaltons.get(@field(Element, field.name));
    }
    // Round half up to nanodaltons.
    return (picodaltons + 500) / 1000;
}

/// H2O, added once to every peptide.
pub const water: Mass = fromComposition(.{ .H = 2, .O = 1 });

/// Residue compositions (the amino acid minus H2O). B, J, X, and Z are ambiguous and have none.
const residue_compositions = [_]struct { u8, Composition }{
    .{ 'G', .{ .C = 2, .H = 3, .N = 1, .O = 1 } },
    .{ 'A', .{ .C = 3, .H = 5, .N = 1, .O = 1 } },
    .{ 'S', .{ .C = 3, .H = 5, .N = 1, .O = 2 } },
    .{ 'P', .{ .C = 5, .H = 7, .N = 1, .O = 1 } },
    .{ 'V', .{ .C = 5, .H = 9, .N = 1, .O = 1 } },
    .{ 'T', .{ .C = 4, .H = 7, .N = 1, .O = 2 } },
    .{ 'C', .{ .C = 3, .H = 5, .N = 1, .O = 1, .S = 1 } },
    .{ 'L', .{ .C = 6, .H = 11, .N = 1, .O = 1 } },
    .{ 'I', .{ .C = 6, .H = 11, .N = 1, .O = 1 } },
    .{ 'N', .{ .C = 4, .H = 6, .N = 2, .O = 2 } },
    .{ 'D', .{ .C = 4, .H = 5, .N = 1, .O = 3 } },
    .{ 'Q', .{ .C = 5, .H = 8, .N = 2, .O = 2 } },
    .{ 'K', .{ .C = 6, .H = 12, .N = 2, .O = 1 } },
    .{ 'E', .{ .C = 5, .H = 7, .N = 1, .O = 3 } },
    .{ 'M', .{ .C = 5, .H = 9, .N = 1, .O = 1, .S = 1 } },
    .{ 'H', .{ .C = 6, .H = 7, .N = 3, .O = 1 } },
    .{ 'F', .{ .C = 9, .H = 9, .N = 1, .O = 1 } },
    .{ 'U', .{ .C = 3, .H = 5, .N = 1, .O = 1, .Se = 1 } },
    .{ 'R', .{ .C = 6, .H = 12, .N = 4, .O = 1 } },
    .{ 'Y', .{ .C = 9, .H = 9, .N = 1, .O = 2 } },
    .{ 'W', .{ .C = 11, .H = 10, .N = 2, .O = 1 } },
    .{ 'O', .{ .C = 12, .H = 19, .N = 3, .O = 2 } },
};

/// Neutral monoisotopic peptide masses, residues plus one water, inclusive.
/// A peptide with a residue that has no mass (B, J, X, Z) is outside every window.
pub const Window = struct {
    min: Mass = 0,
    /// `maxInt` sets no upper bound.
    max: Mass = std.math.maxInt(Mass),
    /// Residue masses with any fixed modifications applied.
    residues: Residues = .standard(),
};

/// A fixed modification: every residue in `residues` carries `delta`.
pub const Fixed = struct {
    residues: []const u8,
    delta: Delta,
};

/// Residue masses for 'A' to 'Z', fixed modifications included; 0 means the residue has no mass.
pub const Residues = struct {
    masses: [26]Mass,

    /// The standard residues, without modifications.
    pub fn standard() Residues {
        var table = Residues{ .masses = @splat(0) };
        for (residue_compositions) |entry| table.masses[entry[0] - 'A'] = fromComposition(entry[1]);
        return table;
    }

    /// Applies fixed modifications, at most one per residue. A residue without a mass cannot carry
    /// one, and a result must stay positive.
    pub fn withFixed(base: Residues, fixed: []const Fixed) error{InvalidModification}!Residues {
        var table = base;
        var seen: u26 = 0;
        for (fixed) |modification| {
            if (modification.residues.len == 0) return error.InvalidModification;
            for (modification.residues) |letter| {
                if (letter < 'A' or letter > 'Z') return error.InvalidModification;
                const bit = @as(u26, 1) << @intCast(letter - 'A');
                if (seen & bit != 0) return error.InvalidModification;
                seen |= bit;
                const current = table.masses[letter - 'A'];
                if (current == 0) return error.InvalidModification;
                const shifted = @as(i128, current) + modification.delta;
                if (shifted <= 0 or shifted > std.math.maxInt(Mass)) return error.InvalidModification;
                table.masses[letter - 'A'] = @intCast(shifted);
            }
        }
        return table;
    }

    /// The mass of a normalized residue ('A' to 'Z'), or 0 when it has none.
    pub inline fn of(self: *const Residues, letter: u8) Mass {
        return self.masses[letter -% 'A'];
    }
};

/// Parses a non-negative decimal number of daltons exactly. At most nine decimal places are
/// accepted: more cannot be represented, and they are rejected rather than rounded.
pub fn parseDaltons(text: []const u8) ParseError!Mass {
    const value = try parseSignedDaltons(text);
    if (value < 0 or (text.len > 0 and text[0] == '-')) return error.InvalidMass;
    return @intCast(value);
}

/// Parses a decimal number of daltons, optionally signed, exactly (see `parseDaltons`).
pub fn parseSignedDaltons(text: []const u8) ParseError!Delta {
    var rest = text;
    var negative = false;
    if (rest.len > 0 and (rest[0] == '-' or rest[0] == '+')) {
        negative = rest[0] == '-';
        rest = rest[1..];
    }
    const dot = std.mem.indexOfScalar(u8, rest, '.');
    const whole_text = if (dot) |at| rest[0..at] else rest;
    const fraction_text = if (dot) |at| rest[at + 1 ..] else "";
    if (whole_text.len == 0 or (dot != null and fraction_text.len == 0)) return error.InvalidMass;
    if (fraction_text.len > 9) return error.InvalidMass;
    var nanodaltons: u64 = 0;
    for (whole_text) |byte| {
        if (byte < '0' or byte > '9') return error.InvalidMass;
        nanodaltons = std.math.mul(u64, nanodaltons, 10) catch return error.InvalidMass;
        nanodaltons = std.math.add(u64, nanodaltons, byte - '0') catch return error.InvalidMass;
    }
    nanodaltons = std.math.mul(u64, nanodaltons, per_dalton) catch return error.InvalidMass;
    var scale: u64 = per_dalton / 10;
    for (fraction_text) |byte| {
        if (byte < '0' or byte > '9') return error.InvalidMass;
        nanodaltons = std.math.add(u64, nanodaltons, (byte - '0') * scale) catch return error.InvalidMass;
        scale /= 10;
    }
    if (nanodaltons > std.math.maxInt(Delta)) return error.InvalidMass;
    const magnitude: Delta = @intCast(nanodaltons);
    return if (negative) -magnitude else magnitude;
}

/// Writes `value` in daltons with nine decimal places.
pub fn formatDaltons(value: Mass, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try writer.print("{d}.{d:0>9}", .{ value / per_dalton, value % per_dalton });
}

// --- Tests ---

test "[unit] - [mass]: residues and water equal Pyteomics' masses rounded to nanodaltons" {
    // std_aa_mass and calculate_mass(formula='H2O') from Pyteomics, which uses the same element table.
    const expected = [_]struct { u8, f64 }{
        .{ 'G', 57.02146372057 },  .{ 'A', 71.03711378471 },  .{ 'S', 87.03202840427 },  .{ 'P', 97.05276384885 },
        .{ 'V', 99.06841391299 },  .{ 'T', 101.04767846841 }, .{ 'C', 103.00918478471 }, .{ 'L', 113.08406397713 },
        .{ 'I', 113.08406397713 }, .{ 'N', 114.04292744114 }, .{ 'D', 115.02694302383 }, .{ 'Q', 128.05857750528 },
        .{ 'K', 128.094963014 },   .{ 'E', 129.04259308797 }, .{ 'M', 131.04048491299 }, .{ 'H', 137.05891185845 },
        .{ 'F', 147.06841391299 }, .{ 'U', 150.95363508471 }, .{ 'R', 156.1011110236 },  .{ 'Y', 163.06332853255 },
        .{ 'W', 186.07931294986 }, .{ 'O', 237.14772686285 },
    };
    const table = Residues.standard();
    for (expected) |entry| {
        const want: Mass = @intFromFloat(@round(entry[1] * 1e9));
        try std.testing.expectEqual(want, table.of(entry[0]));
    }
    try std.testing.expectEqual(@as(Mass, 18_010_564_684), water);
    // Exactly the ambiguity codes have no mass.
    for (residue.letters) |letter| try std.testing.expectEqual(residue.ambiguous.contains(letter), table.of(letter) == 0);
}

test "[unit] - [mass]: decimal daltons parse exactly" {
    try std.testing.expectEqual(@as(Mass, 57_021_464_000), try parseDaltons("57.021464"));
    try std.testing.expectEqual(@as(Mass, 500_000_000_000), try parseDaltons("500"));
    try std.testing.expectEqual(@as(Mass, 1), try parseDaltons("0.000000001"));
    try std.testing.expectEqual(@as(Mass, 0), try parseDaltons("0"));
    try std.testing.expectEqual(@as(Delta, -18_010_565_000), try parseSignedDaltons("-18.010565"));
    try std.testing.expectEqual(@as(Delta, 15_994_915_000), try parseSignedDaltons("+15.994915"));
    for ([_][]const u8{ "", ".", "1.", ".5", "-", "1.0000000001", "1e3", "12a", "1.2.3", "-1", "18446744073709551616" }) |bad| {
        try std.testing.expectError(error.InvalidMass, parseDaltons(bad));
    }
    try std.testing.expectError(error.InvalidMass, parseSignedDaltons("9223372036.854775808"));
}

test "[unit] - [mass]: fixed modifications shift residues and reject impossible ones" {
    const table = try Residues.standard().withFixed(&.{.{ .residues = "C", .delta = 57_021_464_000 }});
    try std.testing.expectEqual(Residues.standard().of('C') + 57_021_464_000, table.of('C'));
    try std.testing.expectEqual(Residues.standard().of('K'), table.of('K'));
    try std.testing.expectError(error.InvalidModification, Residues.standard().withFixed(&.{.{ .residues = "X", .delta = 1 }}));
    try std.testing.expectError(error.InvalidModification, Residues.standard().withFixed(&.{.{ .residues = "G", .delta = -60_000_000_000 }}));
    try std.testing.expectError(error.InvalidModification, Residues.standard().withFixed(&.{.{ .residues = "", .delta = 1 }}));
    try std.testing.expectError(error.InvalidModification, Residues.standard().withFixed(&.{ .{ .residues = "ST", .delta = 1 }, .{ .residues = "T", .delta = 1 } }));
    try std.testing.expectError(error.InvalidModification, Residues.standard().withFixed(&.{.{ .residues = "a", .delta = 1 }}));
}

test "[unit] - [mass]: daltons format with nine decimals" {
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try formatDaltons(18_010_564_684, &writer);
    try std.testing.expectEqualStrings("18.010564684", writer.buffered());
}
