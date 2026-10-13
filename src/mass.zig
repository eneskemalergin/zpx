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

/// The nuclides compositions are written in: a plain symbol names the element's most abundant
/// isotope, which is what a monoisotopic mass uses; the four stable isotopes labels use are named
/// with their mass number. These are the 39 that Unimod compositions use.
pub const Element = enum(u8) {
    H,
    @"2H",
    Li,
    B,
    C,
    @"13C",
    N,
    @"15N",
    O,
    @"18O",
    F,
    Na,
    Mg,
    Al,
    Si,
    P,
    S,
    Cl,
    K,
    Ca,
    Cr,
    Mn,
    Fe,
    Co,
    Ni,
    Cu,
    Zn,
    As,
    Se,
    Br,
    Mo,
    Ru,
    Pd,
    Ag,
    Cd,
    I,
    Pt,
    Au,
    Hg,
};

/// Atomic masses in picodaltons (1e-12 Da), from the 2020 Atomic Mass Evaluation (AME2020: Wang et
/// al., Chinese Physics C 45, 030003, 2021): 1H, 14N, and 16O from its table of the most precise
/// masses, every other nuclide from its main table (`mass_1.mas20`) exactly as printed.
const element_picodaltons = std.enums.EnumArray(Element, u64).init(.{
    .H = 1_007_825_031_898,
    .@"2H" = 2_014_101_777_844,
    .Li = 7_016_003_434_260,
    .B = 11_009_305_166_000,
    .C = 12_000_000_000_000,
    .@"13C" = 13_003_354_835_340,
    .N = 14_003_074_004_251,
    .@"15N" = 15_000_108_898_270,
    .O = 15_994_914_619_257,
    .@"18O" = 17_999_159_612_140,
    .F = 18_998_403_162_070,
    .Na = 22_989_769_281_950,
    .Mg = 23_985_041_689_000,
    .Al = 26_981_538_408_000,
    .Si = 27_976_926_534_420,
    .P = 30_973_761_997_680,
    .S = 31_972_071_173_540,
    .Cl = 34_968_852_694_000,
    .K = 38_963_706_484_820,
    .Ca = 39_962_590_850_000,
    .Cr = 51_940_504_714_000,
    .Mn = 54_938_043_040_000,
    .Fe = 55_934_935_537_000,
    .Co = 58_933_193_524_000,
    .Ni = 57_935_341_650_000,
    .Cu = 62_929_597_119_000,
    .Zn = 63_929_141_776_000,
    .As = 74_921_594_562_000,
    .Se = 79_916_521_761_000,
    .Br = 78_918_337_574_000,
    .Mo = 97_905_403_609_000,
    .Ru = 101_904_340_312_000,
    .Pd = 105_903_480_287_000,
    .Ag = 106_905_091_509_000,
    .Cd = 113_903_364_998_000,
    .I = 126_904_472_592_000,
    .Pt = 194_964_794_325_000,
    .Au = 196_966_570_103_000,
    .Hg = 201_970_643_604_000,
});

/// The mass of one atom of `element` in picodaltons.
pub fn picodaltons(element: Element) u64 {
    return element_picodaltons.get(element);
}

/// A signed number of atoms of one nuclide; a composition is a list of them, repeats allowed.
pub const Atoms = struct { element: Element, count: i32 };

pub const CompositionError = error{InvalidComposition};

/// The mass of `composition` in nanodaltons: summed exactly in picodaltons and rounded once,
/// halves away from zero, so a composition and its negation give opposite deltas.
/// Fails when nothing is left or the result does not fit.
pub fn deltaOf(composition: []const Atoms) CompositionError!Delta {
    var total: i128 = 0;
    for (composition) |atoms| {
        if (atoms.count == 0) return error.InvalidComposition;
        total += @as(i128, atoms.count) * element_picodaltons.get(atoms.element);
    }
    if (composition.len == 0) return error.InvalidComposition;
    const magnitude = (@abs(total) + 500) / 1000;
    if (magnitude > std.math.maxInt(Delta)) return error.InvalidComposition;
    const rounded: Delta = @intCast(magnitude);
    return if (total < 0) -rounded else rounded;
}

/// Each element's symbol and the mass number of the nuclide its plain symbol names.
const symbols = std.enums.EnumArray(Element, struct { []const u8, u16 }).init(.{
    .H = .{ "H", 1 },
    .@"2H" = .{ "H", 2 },
    .Li = .{ "Li", 7 },
    .B = .{ "B", 11 },
    .C = .{ "C", 12 },
    .@"13C" = .{ "C", 13 },
    .N = .{ "N", 14 },
    .@"15N" = .{ "N", 15 },
    .O = .{ "O", 16 },
    .@"18O" = .{ "O", 18 },
    .F = .{ "F", 19 },
    .Na = .{ "Na", 23 },
    .Mg = .{ "Mg", 24 },
    .Al = .{ "Al", 27 },
    .Si = .{ "Si", 28 },
    .P = .{ "P", 31 },
    .S = .{ "S", 32 },
    .Cl = .{ "Cl", 35 },
    .K = .{ "K", 39 },
    .Ca = .{ "Ca", 40 },
    .Cr = .{ "Cr", 52 },
    .Mn = .{ "Mn", 55 },
    .Fe = .{ "Fe", 56 },
    .Co = .{ "Co", 59 },
    .Ni = .{ "Ni", 58 },
    .Cu = .{ "Cu", 63 },
    .Zn = .{ "Zn", 64 },
    .As = .{ "As", 75 },
    .Se = .{ "Se", 80 },
    .Br = .{ "Br", 79 },
    .Mo = .{ "Mo", 98 },
    .Ru = .{ "Ru", 102 },
    .Pd = .{ "Pd", 106 },
    .Ag = .{ "Ag", 107 },
    .Cd = .{ "Cd", 114 },
    .I = .{ "I", 127 },
    .Pt = .{ "Pt", 195 },
    .Au = .{ "Au", 197 },
    .Hg = .{ "Hg", 202 },
});

/// The nuclide `symbol` names, with `mass_number` when given: the plain symbol's nuclide, or a
/// named isotope.
fn nuclide(symbol: []const u8, mass_number: ?u16) ?Element {
    for (std.enums.values(Element)) |element| {
        const entry = symbols.get(element);
        if (!std.mem.eql(u8, entry[0], symbol)) continue;
        const plain = std.mem.indexOfScalar(u8, @tagName(element), entry[0][0]) == 0;
        if (mass_number) |number| {
            if (entry[1] == number) return element;
        } else if (plain) return element;
    }
    return null;
}

/// Parses an elemental formula with ProForma 2.1's rules (section 7.4): element symbols in
/// conventional case, each followed by an optional nonzero signed count (1 when absent), spaces
/// allowed between them, and isotopes in brackets with their mass number first, as `[13C2]`.
/// A bracketed mass number that is the plain symbol's names that nuclide (`[12C-2]` is `C-2`).
/// Writes into `buffer` and returns the atoms in the order written.
pub fn parseFormula(text: []const u8, buffer: []Atoms) CompositionError![]Atoms {
    var len: usize = 0;
    var at: usize = 0;
    while (true) {
        while (at < text.len and text[at] == ' ') at += 1;
        if (at == text.len) break;
        const bracketed = text[at] == '[';
        if (bracketed) at += 1;
        var mass_number: ?u16 = null;
        if (bracketed) {
            const digits_start = at;
            while (at < text.len and std.ascii.isDigit(text[at])) at += 1;
            if (at == digits_start) return error.InvalidComposition;
            mass_number = std.fmt.parseInt(u16, text[digits_start..at], 10) catch return error.InvalidComposition;
        }
        if (at == text.len or !std.ascii.isUpper(text[at])) return error.InvalidComposition;
        const symbol_start = at;
        at += 1;
        if (at < text.len and std.ascii.isLower(text[at])) at += 1;
        const element = nuclide(text[symbol_start..at], mass_number) orelse return error.InvalidComposition;
        var count: i32 = 1;
        const count_start = at;
        if (at < text.len and text[at] == '-') at += 1;
        while (at < text.len and std.ascii.isDigit(text[at])) at += 1;
        if (at > count_start) {
            count = std.fmt.parseInt(i32, text[count_start..at], 10) catch return error.InvalidComposition;
            if (count == 0) return error.InvalidComposition;
        }
        if (bracketed) {
            if (at == text.len or text[at] != ']') return error.InvalidComposition;
            at += 1;
        }
        if (len == buffer.len) return error.InvalidComposition;
        buffer[len] = .{ .element = element, .count = count };
        len += 1;
    }
    if (len == 0) return error.InvalidComposition;
    return buffer[0..len];
}

fn fromComposition(composition: []const Atoms) Mass {
    return @intCast(deltaOf(composition) catch unreachable);
}

/// H2O, added once to every peptide.
pub const water: Mass = fromComposition(&.{ .{ .element = .H, .count = 2 }, .{ .element = .O, .count = 1 } });

fn residueAtoms(comptime c: i32, comptime h: i32, comptime n: i32, comptime o: i32, comptime s: i32, comptime se: i32) []const Atoms {
    comptime {
        var atoms: []const Atoms = &.{};
        for ([_]struct { Element, i32 }{ .{ .C, c }, .{ .H, h }, .{ .N, n }, .{ .O, o }, .{ .S, s }, .{ .Se, se } }) |pair| {
            if (pair[1] != 0) atoms = atoms ++ [_]Atoms{.{ .element = pair[0], .count = pair[1] }};
        }
        return atoms;
    }
}

/// Residue compositions (the amino acid minus H2O): C, H, N, O, S, Se. B, J, X, and Z are
/// ambiguous and have none.
const residue_compositions = [_]struct { u8, []const Atoms }{
    .{ 'G', residueAtoms(2, 3, 1, 1, 0, 0) },
    .{ 'A', residueAtoms(3, 5, 1, 1, 0, 0) },
    .{ 'S', residueAtoms(3, 5, 1, 2, 0, 0) },
    .{ 'P', residueAtoms(5, 7, 1, 1, 0, 0) },
    .{ 'V', residueAtoms(5, 9, 1, 1, 0, 0) },
    .{ 'T', residueAtoms(4, 7, 1, 2, 0, 0) },
    .{ 'C', residueAtoms(3, 5, 1, 1, 1, 0) },
    .{ 'L', residueAtoms(6, 11, 1, 1, 0, 0) },
    .{ 'I', residueAtoms(6, 11, 1, 1, 0, 0) },
    .{ 'N', residueAtoms(4, 6, 2, 2, 0, 0) },
    .{ 'D', residueAtoms(4, 5, 1, 3, 0, 0) },
    .{ 'Q', residueAtoms(5, 8, 2, 2, 0, 0) },
    .{ 'K', residueAtoms(6, 12, 2, 1, 0, 0) },
    .{ 'E', residueAtoms(5, 7, 1, 3, 0, 0) },
    .{ 'M', residueAtoms(5, 9, 1, 1, 1, 0) },
    .{ 'H', residueAtoms(6, 7, 3, 1, 0, 0) },
    .{ 'F', residueAtoms(9, 9, 1, 1, 0, 0) },
    .{ 'U', residueAtoms(3, 5, 1, 1, 0, 1) },
    .{ 'R', residueAtoms(6, 12, 4, 1, 0, 0) },
    .{ 'Y', residueAtoms(9, 9, 1, 2, 0, 0) },
    .{ 'W', residueAtoms(11, 10, 2, 1, 0, 0) },
    .{ 'O', residueAtoms(12, 19, 3, 2, 0, 0) },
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
        return standard_residues;
    }

    /// Summed once, at compile time.
    const standard_residues: Residues = blk: {
        var table = Residues{ .masses = @splat(0) };
        for (residue_compositions) |entry| table.masses[entry[0] - 'A'] = fromComposition(entry[1]);
        break :blk table;
    };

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
    // At most eleven whole digits (2^64 nDa is about 1.8e10 Da), a point, and nine decimals.
    var text: [21]u8 = undefined;
    var fraction = value % per_dalton;
    var at: usize = text.len;
    for (0..4) |_| {
        at -= 2;
        text[at..][0..2].* = std.fmt.digits2(@intCast(fraction % 100));
        fraction /= 100;
    }
    at -= 1;
    text[at] = '0' + @as(u8, @intCast(fraction));
    at -= 1;
    text[at] = '.';
    var whole = value / per_dalton;
    while (true) {
        at -= 1;
        text[at] = '0' + @as(u8, @intCast(whole % 10));
        whole /= 10;
        if (whole == 0) break;
    }
    try writer.writeAll(text[at..]);
}

// --- Tests ---

test "[unit] - [mass]: residues and water equal their AME2020 sums rounded to nanodaltons" {
    // Exact decimal sums of the AME2020 element masses over each composition, rounded half up.
    const expected = [_]struct { u8, Mass }{
        .{ 'G', 57_021_463_719 },  .{ 'A', 71_037_113_783 },  .{ 'S', 87_032_028_402 },  .{ 'P', 97_052_763_847 },
        .{ 'V', 99_068_413_911 },  .{ 'T', 101_047_678_466 }, .{ 'C', 103_009_184_957 }, .{ 'L', 113_084_063_974 },
        .{ 'I', 113_084_063_974 }, .{ 'N', 114_042_927_438 }, .{ 'D', 115_026_943_022 }, .{ 'Q', 128_058_577_502 },
        .{ 'K', 128_094_963_011 }, .{ 'E', 129_042_593_085 }, .{ 'M', 131_040_485_084 }, .{ 'H', 137_058_911_855 },
        .{ 'F', 147_068_413_911 }, .{ 'U', 150_953_635_544 }, .{ 'R', 156_101_111_019 }, .{ 'Y', 163_063_328_530 },
        .{ 'W', 186_079_312_947 }, .{ 'O', 237_147_726_857 },
    };
    const table = Residues.standard();
    for (expected) |entry| try std.testing.expectEqual(entry[1], table.of(entry[0]));
    try std.testing.expectEqual(@as(Mass, 18_010_564_683), water);
    // Exactly the ambiguity codes have no mass.
    for (residue.letters) |letter| try std.testing.expectEqual(residue.ambiguous.contains(letter), table.of(letter) == 0);
}

test "[unit] - [mass]: residues stay within 6 nanodaltons of Pyteomics' older element table, apart from S and Se" {
    // std_aa_mass from Pyteomics, whose element masses come from an earlier evaluation. Its
    // sulfur is about 172 nDa and its selenium about 459 nDa below AME2020's, which moves C, M, and U.
    const pyteomics = [_]struct { u8, f64 }{
        .{ 'G', 57.02146372057 },  .{ 'A', 71.03711378471 },  .{ 'S', 87.03202840427 },  .{ 'P', 97.05276384885 },
        .{ 'V', 99.06841391299 },  .{ 'T', 101.04767846841 }, .{ 'C', 103.00918478471 }, .{ 'L', 113.08406397713 },
        .{ 'I', 113.08406397713 }, .{ 'N', 114.04292744114 }, .{ 'D', 115.02694302383 }, .{ 'Q', 128.05857750528 },
        .{ 'K', 128.094963014 },   .{ 'E', 129.04259308797 }, .{ 'M', 131.04048491299 }, .{ 'H', 137.05891185845 },
        .{ 'F', 147.06841391299 }, .{ 'U', 150.95363508471 }, .{ 'R', 156.1011110236 },  .{ 'Y', 163.06332853255 },
        .{ 'W', 186.07931294986 }, .{ 'O', 237.14772686285 },
    };
    const table = Residues.standard();
    for (pyteomics) |entry| {
        const theirs: i64 = @intFromFloat(@round(entry[1] * 1e9));
        const bound: u64 = switch (entry[0]) {
            'C', 'M' => 200,
            'U' => 600,
            else => 6,
        };
        try std.testing.expect(@abs(@as(i64, @intCast(table.of(entry[0]))) - theirs) <= bound);
    }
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
    // Zero, a whole number, leading zeros in the fraction, and the largest value.
    for ([_]struct { Mass, []const u8 }{
        .{ 0, "0.000000000" },
        .{ 5_000_000_000, "5.000000000" },
        .{ 1_000_000_001, "1.000000001" },
        .{ std.math.maxInt(Mass), "18446744073.709551615" },
    }) |case| {
        writer = std.Io.Writer.fixed(&buffer);
        try formatDaltons(case[0], &writer);
        try std.testing.expectEqualStrings(case[1], writer.buffered());
    }
}

test "[unit] - [mass]: compositions sum exactly and round halves away from zero" {
    const cases = [_]struct { []const Atoms, Delta }{
        // Exact decimal sums of the AME2020 masses, computed independently.
        .{ &.{ .{ .element = .H, .count = 3 }, .{ .element = .C, .count = 2 }, .{ .element = .N, .count = 1 }, .{ .element = .O, .count = 1 } }, 57_021_463_719 },
        .{ &.{ .{ .element = .H, .count = 1 }, .{ .element = .O, .count = 3 }, .{ .element = .P, .count = 1 } }, 79_966_330_887 },
        .{ &.{ .{ .element = .H, .count = -2 }, .{ .element = .O, .count = -1 } }, -18_010_564_683 },
        .{ &.{ .{ .element = .@"13C", .count = 7 }, .{ .element = .@"15N", .count = 2 }, .{ .element = .C, .count = 8 }, .{ .element = .H, .count = 25 }, .{ .element = .N, .count = 1 }, .{ .element = .O, .count = 3 } }, 304_207_145_303 },
    };
    for (cases) |case| try std.testing.expectEqual(case[1], try deltaOf(case[0]));
    try std.testing.expectError(error.InvalidComposition, deltaOf(&.{}));
    try std.testing.expectError(error.InvalidComposition, deltaOf(&.{.{ .element = .C, .count = 0 }}));
    // Every nuclide's plain symbol or mass number finds it again.
    for (std.enums.values(Element)) |element| {
        const entry = symbols.get(element);
        try std.testing.expectEqual(element, nuclide(entry[0], entry[1]).?);
    }
}

test "[unit] - [mass]: formulas follow ProForma's rules, isotopes included" {
    var buffer: [16]Atoms = undefined;
    const cases = [_]struct { []const u8, Delta }{
        // ProForma 2.1, section 7.4, and the same counts written other ways.
        .{ "C12H20O2", 196_146_329_876 },
        .{ "C12 H20 O2", 196_146_329_876 },
        .{ "O2C12H20", 196_146_329_876 },
        .{ "HN-1O2", 18_994_580_266 },
        .{ "[13C2][12C-2]H2N", 18_025_433_739 },
        .{ "[13C2]C-2H2N", 18_025_433_739 },
        .{ "H3C2NO", 57_021_463_719 },
        .{ "C2H3NO", 57_021_463_719 },
        .{ "C1C1H3N1O1", 57_021_463_719 },
    };
    for (cases) |case| try std.testing.expectEqual(case[1], try deltaOf(try parseFormula(case[0], &buffer)));
    const bad = [_][]const u8{ "", " ", "c2", "C0", "C-0", "Xx", "[13C2", "[C2]", "[14C]", "[13]", "C2 3", "C+2", "CO-", "Hg2 [2H", "Cl-", "[13C2]]" };
    for (bad) |text| try std.testing.expectError(error.InvalidComposition, parseFormula(text, &buffer));
    try std.testing.expectError(error.InvalidComposition, parseFormula("CHNOS", buffer[0..4]));
}
