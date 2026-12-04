//! Exact masses: unsigned integers in nanodaltons (1e-9 Da).
//!
//! Sums of integers are exact and do not depend on order, so equal peptides always have equal
//! masses, and a peptide at a window's edge is always on the same side of it. Residue masses are
//! summed from elemental compositions in picodaltons and rounded once to nanodaltons. `PROTON`
//! (CODATA 2018) and `C13_STEP` (a 13C in place of a 12C, AME2020) serve a reader that turns a
//! neutral mass into m/z or places isotope peaks; zpx itself stops at the neutral mass.

const std = @import("std");
const tsv = @import("tsv.zig");

pub const Mass = u64;
pub const Delta = i64;

pub const PER_DALTON: Mass = 1_000_000_000;

pub const ParseError = error{InvalidMass};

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

pub const Atoms = struct { element: Element, count: i32 };

pub const CompositionError = error{InvalidComposition};

pub fn deltaOf(composition: []const Atoms) CompositionError!Delta {
    var total: i128 = 0;
    for (composition) |atoms| {
        if (atoms.count == 0) return error.InvalidComposition;
        total += @as(i128, atoms.count) * ELEMENT_PICODALTONS.get(atoms.element);
    }
    if (composition.len == 0) return error.InvalidComposition;
    return roundPicodaltons(total);
}

fn roundPicodaltons(total: i128) CompositionError!Delta {
    const magnitude = (@abs(total) + 500) / 1000;
    if (magnitude > std.math.maxInt(Delta)) return error.InvalidComposition;
    const rounded: Delta = @intCast(magnitude);
    return if (total < 0) -rounded else rounded;
}

pub fn formulaDelta(text: []const u8) CompositionError!Delta {
    if (std.mem.allEqual(u8, text, ' ')) return error.InvalidComposition;
    var total: i128 = 0;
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
        total = std.math.add(i128, total, @as(i128, count) * ELEMENT_PICODALTONS.get(element)) catch return error.InvalidComposition;
    }
    return roundPicodaltons(total);
}

pub const WATER: Mass = fromComposition(&.{ .{ .element = .H, .count = 2 }, .{ .element = .O, .count = 1 } });

pub const PROTON: Mass = 1_007_276_467;

pub const C13_STEP: Mass = fromComposition(&.{.{ .element = .@"13C", .count = 1 }}) - fromComposition(&.{.{ .element = .C, .count = 1 }});

pub const Window = struct {
    min: Mass = 0,
    max: ?Mass = null,
};

pub const Residues = struct {
    masses: [26]Mass,

    pub fn standard() Residues {
        return STANDARD_RESIDUES;
    }

    const STANDARD_RESIDUES: Residues = blk: {
        var table = Residues{ .masses = @splat(0) };
        for (RESIDUE_COMPOSITIONS) |entry| table.masses[entry[0] - 'A'] = fromComposition(entry[1]);
        break :blk table;
    };

    pub inline fn of(self: *const Residues, letter: u8) Mass {
        const index = letter -% 'A';
        return if (index < self.masses.len) self.masses[index] else 0;
    }

    pub fn shift(self: *Residues, letter: u8, delta: Delta) error{ResidueWithoutMass}!void {
        const index = letter -% 'A';
        if (index >= self.masses.len) return error.ResidueWithoutMass;
        const shifted = @as(i128, self.masses[index]) + delta;
        if (shifted <= 0) return error.ResidueWithoutMass;
        self.masses[index] = @intCast(shifted);
    }
};

pub fn parseDaltons(text: []const u8) ParseError!Mass {
    const value = try parseSignedDaltons(text);
    if (value < 0 or (text.len > 0 and text[0] == '-')) return error.InvalidMass;
    return @intCast(value);
}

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
    nanodaltons = std.math.mul(u64, nanodaltons, PER_DALTON) catch return error.InvalidMass;
    var scale: u64 = PER_DALTON / 10;
    for (fraction_text) |byte| {
        if (byte < '0' or byte > '9') return error.InvalidMass;
        nanodaltons = std.math.add(u64, nanodaltons, (byte - '0') * scale) catch return error.InvalidMass;
        scale /= 10;
    }
    if (nanodaltons > std.math.maxInt(Delta)) return error.InvalidMass;
    const magnitude: Delta = @intCast(nanodaltons);
    return if (negative) -magnitude else magnitude;
}

pub fn formatDaltons(value: Mass, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    var text: [MAX_DALTONS_TEXT]u8 = undefined;
    try writer.writeAll(text[0..renderDaltons(value, &text)]);
}

pub const MAX_DALTONS_TEXT = 21;

pub fn formatDelta(value: Delta, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    if (value < 0) try writer.writeByte('-');
    try formatDaltons(@abs(value), writer);
}

pub fn renderDaltons(value: Mass, out: []u8) usize {
    const whole = value / PER_DALTON;
    const whole_len = tsv.decimalLength(whole);
    tsv.writeDecimal(out[0..whole_len], whole);
    const fraction: u32 = @intCast(value % PER_DALTON);
    const low = fraction % 100_000_000;
    const text = out[whole_len..][0..FRACTION_LEN];
    text[0] = '.';
    text[1] = '0' + @as(u8, @intCast(fraction / 100_000_000));
    text[2..4].* = std.fmt.digits2(@intCast(low / 1_000_000));
    text[4..6].* = std.fmt.digits2(@intCast(low / 10_000 % 100));
    text[6..8].* = std.fmt.digits2(@intCast(low / 100 % 100));
    text[8..10].* = std.fmt.digits2(@intCast(low % 100));
    return whole_len + FRACTION_LEN;
}

const FRACTION_LEN = ".000000000".len;

const ELEMENT_PICODALTONS = std.enums.EnumArray(Element, u64).init(.{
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

const SYMBOLS = std.enums.EnumArray(Element, struct { []const u8, u16 }).init(.{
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

fn nuclide(symbol: []const u8, mass_number: ?u16) ?Element {
    for (std.enums.values(Element)) |element| {
        const entry = SYMBOLS.get(element);
        if (!std.mem.eql(u8, entry[0], symbol)) continue;
        const plain = std.mem.eql(u8, @tagName(element), entry[0]);
        if (mass_number) |number| {
            if (entry[1] == number) return element;
        } else if (plain) return element;
    }
    return null;
}

fn fromComposition(composition: []const Atoms) Mass {
    return @intCast(deltaOf(composition) catch unreachable);
}

fn residueAtoms(comptime c: i32, comptime h: i32, comptime n: i32, comptime o: i32, comptime s: i32, comptime se: i32) []const Atoms {
    comptime {
        var atoms: []const Atoms = &.{};
        for ([_]struct { Element, i32 }{ .{ .C, c }, .{ .H, h }, .{ .N, n }, .{ .O, o }, .{ .S, s }, .{ .Se, se } }) |pair| {
            if (pair[1] != 0) atoms = atoms ++ [_]Atoms{.{ .element = pair[0], .count = pair[1] }};
        }
        return atoms;
    }
}

const RESIDUE_COMPOSITIONS = [_]struct { u8, []const Atoms }{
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

// --- Tests ---

test "[unit] - [mass]: the proton and the 13C step are their published values in nanodaltons" {
    try std.testing.expectEqual(@as(Mass, 1_007_276_467), PROTON);
    try std.testing.expectEqual(@as(Mass, 1_003_354_835), C13_STEP);
}

test "[unit] - [mass]: residues and water equal their AME2020 sums rounded to nanodaltons" {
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
    try std.testing.expectEqual(@as(Mass, 18_010_564_683), WATER);
    for ('A'..'Z' + 1) |letter| try std.testing.expectEqual(std.mem.indexOfScalar(u8, "BJXZ", @intCast(letter)) != null, table.of(@intCast(letter)) == 0);
}

test "[unit] - [mass]: residues stay within 6 nanodaltons of Pyteomics' older element table, apart from those holding S or Se (C, M, U)" {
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
        const theirs: i64 = @round(entry[1] * 1e9);
        const bound: u64 = switch (entry[0]) {
            'C', 'M' => 200,
            'U' => 600,
            else => 6,
        };
        try std.testing.expect(@abs(@as(i64, @intCast(table.of(entry[0]))) - theirs) <= bound);
    }
}

test "[property] - [mass]: a shift refuses zero or less and leaves the table unchanged, so no entry is ever non-positive" {
    var prng = std.Random.DefaultPrng.init(0x6d61_7373);
    const random = prng.random();
    for (0..2000) |_| {
        var table = Residues.standard();
        const letter: u8 = 'A' + random.uintLessThan(u8, 26);
        const before = table;
        const delta = random.intRangeAtMost(Delta, -300 * @as(Delta, PER_DALTON), 300 * @as(Delta, PER_DALTON));
        const expected = @as(i128, before.of(letter)) + delta;
        if (table.shift(letter, delta)) |_| {
            try std.testing.expect(expected > 0);
            try std.testing.expectEqual(@as(Mass, @intCast(expected)), table.of(letter));
        } else |err| {
            try std.testing.expectEqual(error.ResidueWithoutMass, err);
            try std.testing.expect(expected <= 0);
            try std.testing.expectEqualDeep(before, table);
        }
        for (table.masses, 0..) |entry, index| {
            if (before.masses[index] != 0) try std.testing.expect(entry > 0);
        }
    }
    var exact = Residues.standard();
    const glycine: Delta = @intCast(exact.of('G'));
    try std.testing.expectError(error.ResidueWithoutMass, exact.shift('G', -glycine));
    try exact.shift('G', 1 - glycine);
    try std.testing.expectEqual(@as(Mass, 1), exact.of('G'));
}

test "[edge] - [mass]: a byte outside A to Z has no mass and takes no shift" {
    var table = Residues.standard();
    for (0..256) |byte| {
        const letter: u8 = @intCast(byte);
        if (letter >= 'A' and letter <= 'Z') continue;
        try std.testing.expectEqual(@as(Mass, 0), table.of(letter));
        try std.testing.expectError(error.ResidueWithoutMass, table.shift(letter, 1));
    }
    try std.testing.expectEqual(Residues.standard(), table);
}

test "[unit] - [mass]: decimal daltons parse exactly" {
    try std.testing.expectEqual(@as(Mass, 57_021_464_000), try parseDaltons("57.021464"));
    try std.testing.expectEqual(@as(Mass, 500_000_000_000), try parseDaltons("500"));
    try std.testing.expectEqual(@as(Mass, 1), try parseDaltons("0.000000001"));
    try std.testing.expectEqual(@as(Mass, 0), try parseDaltons("0"));
    try std.testing.expectEqual(@as(Delta, -18_010_565_000), try parseSignedDaltons("-18.010565"));
    try std.testing.expectEqual(@as(Delta, 15_994_915_000), try parseSignedDaltons("+15.994915"));
    try std.testing.expectEqual(@as(Mass, 1_500_000_000), try parseDaltons("+1.5"));
    try std.testing.expectEqual(@as(Delta, std.math.maxInt(Delta)), try parseSignedDaltons("9223372036.854775807"));
    for ([_][]const u8{ "", ".", "1.", ".5", "-", "-0", "1.0000000001", "1e3", "12a", "1.2.3", "-1", "18446744073709551616" }) |bad| {
        try std.testing.expectError(error.InvalidMass, parseDaltons(bad));
    }
    try std.testing.expectError(error.InvalidMass, parseSignedDaltons("9223372036.854775808"));
}

test "[unit] - [mass]: daltons format with nine decimals" {
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try formatDaltons(18_010_564_684, &writer);
    try std.testing.expectEqualStrings("18.010564684", writer.buffered());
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
        .{ &.{ .{ .element = .H, .count = 3 }, .{ .element = .C, .count = 2 }, .{ .element = .N, .count = 1 }, .{ .element = .O, .count = 1 } }, 57_021_463_719 },
        .{ &.{ .{ .element = .H, .count = 1 }, .{ .element = .O, .count = 3 }, .{ .element = .P, .count = 1 } }, 79_966_330_887 },
        .{ &.{ .{ .element = .H, .count = -2 }, .{ .element = .O, .count = -1 } }, -18_010_564_683 },
        .{ &.{ .{ .element = .@"13C", .count = 7 }, .{ .element = .@"15N", .count = 2 }, .{ .element = .C, .count = 8 }, .{ .element = .H, .count = 25 }, .{ .element = .N, .count = 1 }, .{ .element = .O, .count = 3 } }, 304_207_145_303 },
        .{ &.{ .{ .element = .H, .count = -3 }, .{ .element = .C, .count = -3 }, .{ .element = .O, .count = 2 }, .{ .element = .P, .count = 1 } }, 23_940_116_141 },
        .{ &.{ .{ .element = .H, .count = 3 }, .{ .element = .C, .count = 3 }, .{ .element = .O, .count = -2 }, .{ .element = .P, .count = -1 } }, -23_940_116_141 },
    };
    for (cases) |case| try std.testing.expectEqual(case[1], try deltaOf(case[0]));
    try std.testing.expectError(error.InvalidComposition, deltaOf(&.{}));
    try std.testing.expectError(error.InvalidComposition, deltaOf(&.{.{ .element = .C, .count = 0 }}));
    for (std.enums.values(Element)) |element| {
        const entry = SYMBOLS.get(element);
        try std.testing.expectEqual(element, nuclide(entry[0], entry[1]).?);
    }
}

test "[unit] - [mass]: formulas follow ProForma's rules, isotopes included" {
    const cases = [_]struct { []const u8, Delta }{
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
    for (cases) |case| try std.testing.expectEqual(case[1], try formulaDelta(case[0]));
    const bad = [_][]const u8{ "", " ", "c2", "C0", "C-0", "Xx", "[13C2", "[C2]", "[14C]", "[13]", "C2 3", "C+2", "CO-", "Hg2 [2H", "Cl-", "[13C2]]" };
    for (bad) |text| try std.testing.expectError(error.InvalidComposition, formulaDelta(text));
}

test "[edge] - [mass]: a formula of any number of terms resolves, each atom summed once" {
    const carbons = "C" ** 200;
    try std.testing.expectEqual(@as(Delta, 2_400_000_000_000), try formulaDelta(carbons));
    try std.testing.expectEqual(try formulaDelta("C200"), try formulaDelta(carbons));
    try std.testing.expectEqual(try formulaDelta("C2H3NO"), try formulaDelta("C H C H H N O" ++ " C C-1" ** 80));
}

test "[edge] - [mass]: a formula's delta stops at the i64 range, and one carbon past it is refused" {
    try std.testing.expectEqual(@as(Delta, 9_223_372_032_000_000_000), try formulaDelta("C768614336"));
    try std.testing.expectError(error.InvalidComposition, formulaDelta("C768614337"));
    try std.testing.expectError(error.InvalidComposition, formulaDelta("C2147483647"));
}

test "[unit] - [mass]: signed daltons keep nine decimals" {
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try formatDelta(-18_010_564_683, &writer);
    try writer.writeByte(' ');
    try formatDelta(0, &writer);
    try writer.writeByte(' ');
    try formatDelta(1, &writer);
    try std.testing.expectEqualStrings("-18.010564683 0.000000000 0.000000001", writer.buffered());
}
