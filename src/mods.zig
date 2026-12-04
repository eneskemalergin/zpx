//! Modifications and the Unimod catalog: what a modification term means, where it may sit on a
//! span, and the peptidoforms of each span.
//!
//! - The Unimod catalog, compiled in from `unimod.zig`: every record's accession, name, tabulated
//!   mass, composition, and sites in flat arrays, its exact delta, lookup by name and accession,
//!   the search of records and pairs of records by mass, and the resolution of a modification
//!   term. A record is named by a `Record` handle, which `byName` and `byAccession` return; a
//!   handle is not an accession. A site is a residue, or null for a terminal group, at one of five
//!   positions; Unimod's specificities and a declaration's positions share that type.
//! - Modifications: Unimod terms, formulas, and mass deltas declared in ProForma 2.1's
//!   global-modification form (`[TERM]@POSITIONS`, optionally `^N`), compiled into the placement
//!   rules of one set definition, and the peptidoforms of each span, counted exactly or enumerated
//!   with their placements and ProForma text. A span has `len + 2` slots: 0 is its N-terminal group, `i + 1` its residue
//!   `i`, and `len + 1` its C-terminal group. Each slot carries at most one modification. Fixed
//!   modifications take every slot they match; a variable one may take any slot it matches,
//!   replacing a fixed one there, at most `max_variable` per peptidoform and at most its cap of
//!   each capped one. `Placer.spreadWithin` hands a sink the forms a span's placements give, by
//!   mass, counts exact up to 2^128. For a plan whose modifications all take residues anywhere,
//!   `spreadLetters` works from the count of each `LetterGroups` group (the letters that take the
//!   same modifications and displace the same fixed one), and `LetterSpread` remembers each such
//!   count's forms by delta, for at most four groups below 65,536 residues each and 65,536 deltas
//!   in all, and gives back each group's count. `Marks` lists a peptidoform's modifications in
//!   slot order, one a slot and at most `marksBound(len)`: the placement's and the fixed ones on
//!   residues anywhere, a placed mark replacing a fixed one on its slot.
//! - The mods job: the compiled table as TSV, one modification's explanation, and the records and
//!   pairs of records whose delta matches a mass shift.

const std = @import("std");

const Suggestion = @import("failure.zig").Suggestion;
const mass = @import("mass.zig");
const tsv = @import("tsv.zig");
const unimod = @import("unimod.zig");

pub const MAX_DECLARATIONS = 32;
pub const MAX_VARIABLE_LIMIT = 5;
const MAX_DELTA = std.math.maxInt(mass.Delta) / 16;

const Delta = mass.Delta;

pub const MAX_PEPTIDE_LEN = std.math.maxInt(u16) - 1;

const MAX_SITES = blk: {
    var residues = 0;
    for ('A'..'Z' + 1) |letter| residues += @intFromBool(mass.Residues.standard().of(letter) != 0);
    break :blk residues * 5 + 4;
};

// --- The Unimod catalog ---

pub const Position = enum(u3) {
    anywhere,
    n_term,
    c_term,
    protein_n_term,
    protein_c_term,

    fn isN(self: Position) bool {
        return self == .n_term or self == .protein_n_term;
    }

    fn isC(self: Position) bool {
        return self == .c_term or self == .protein_c_term;
    }
};

pub const Site = struct {
    residue: ?u8 = null,
    position: Position,
};

pub const SNAPSHOT = unimod.snapshot;

pub const Record = enum(u16) {
    _,

    pub fn accession(record: Record) u16 {
        return UNIMOD_ACCESSIONS[@intFromEnum(record)];
    }

    fn name(record: Record) []const u8 {
        return run(u8, &UNIMOD_NAMES, &UNIMOD_NAME_ENDS, @intFromEnum(record));
    }

    pub fn delta(record: Record) Delta {
        return UNIMOD_DELTAS[@intFromEnum(record)];
    }

    fn tabulated(record: Record) []const u8 {
        return run(u8, &UNIMOD_TABULATED, &UNIMOD_TABULATED_ENDS, @intFromEnum(record));
    }

    fn sites(record: Record) []const Site {
        return run(Site, &UNIMOD_SITES, &UNIMOD_SITE_ENDS, @intFromEnum(record));
    }

    fn writeFormula(record: Record, writer: *std.Io.Writer) std.Io.Writer.Error!void {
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

pub fn byName(wanted: []const u8) ?Record {
    for (0..UNIMOD_LEN) |index| {
        const record: Record = @enumFromInt(index);
        if (std.ascii.eqlIgnoreCase(record.name(), wanted)) return record;
    }
    return null;
}

pub fn suggest(text: []const u8) ?[]const u8 {
    const close = if (text.len > 0 and text[0] == '[') std.mem.indexOfScalar(u8, text, ']') orelse return null else null;
    var suggestion: Suggestion = .{ .given = if (close) |end| text[1..end] else text };
    for (0..UNIMOD_LEN) |index| suggestion.consider(@as(Record, @enumFromInt(index)).name());
    return suggestion.best;
}

fn writeSite(site: Site, writer: *std.Io.Writer) std.Io.Writer.Error!void {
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

fn covers(listed: Site, wanted: Site) bool {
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

pub const TermError = error{ InvalidModification, InvalidAccession, InvalidComposition, UnknownModification, InvalidDelta, DeltaTooLarge };

pub const Term = struct {
    text: []const u8,
    delta: Delta,
    record: ?Record = null,
};

pub fn resolve(text: []const u8) TermError!Term {
    if (text.len == 0) return error.InvalidModification;
    if (std.mem.startsWith(u8, text, "UNIMOD:")) {
        const digits = text["UNIMOD:".len..];
        if (!allDigits(digits)) return error.InvalidAccession;
        const accession = decimal(u16, digits) orelse return error.UnknownModification;
        const record = byAccession(accession) orelse return error.UnknownModification;
        return .{ .text = text, .delta = record.delta(), .record = record };
    }
    if (std.mem.startsWith(u8, text, "Formula:")) {
        return .{ .text = text, .delta = try mass.formulaDelta(text["Formula:".len..]) };
    }
    if (text[0] == '+' or text[0] == '-') {
        const delta = mass.parseSignedDaltons(text) catch return deltaFault(text[1..]);
        if (@abs(delta) > MAX_DELTA) return error.DeltaTooLarge;
        return .{ .text = text, .delta = delta };
    }
    const record = byName(if (std.mem.startsWith(u8, text, "U:")) text[2..] else text) orelse return error.UnknownModification;
    return .{ .text = text, .delta = record.delta(), .record = record };
}

fn deltaFault(digits: []const u8) TermError {
    const dot = std.mem.indexOfScalar(u8, digits, '.');
    const whole = digits[0 .. dot orelse digits.len];
    const fraction = if (dot) |at| digits[at + 1 ..] else "";
    if (!allDigits(whole) or dot != null and !allDigits(fraction)) return error.InvalidModification;
    if (fraction.len > 9) return error.InvalidDelta;
    return error.DeltaTooLarge;
}

fn allDigits(text: []const u8) bool {
    if (text.len == 0) return false;
    for (text) |byte| if (byte < '0' or byte > '9') return false;
    return true;
}

pub const MassMatches = struct {
    matches: std.ArrayList(Match) = .empty,

    pub const Match = struct { error_nda: Delta, first: Record, second: ?Record };

    pub fn find(allocator: std.mem.Allocator, target: Delta, tolerance: u64, pairs: bool) std.mem.Allocator.Error!MassMatches {
        var result = MassMatches{};
        errdefer result.matches.deinit(allocator);
        var order: [UNIMOD_LEN]u16 = undefined;
        for (&order, 0..) |*slot, index| slot.* = @intCast(index);
        std.sort.pdq(u16, &order, {}, struct {
            fn less(_: void, a: u16, b: u16) bool {
                return UNIMOD_DELTAS[a] < UNIMOD_DELTAS[b] or (UNIMOD_DELTAS[a] == UNIMOD_DELTAS[b] and a < b);
            }
        }.less);
        const tolerance_signed: i128 = @min(tolerance, std.math.maxInt(Delta));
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

// --- Modifications ---

fn sameEnd(position: Position) [2]Position {
    return if (position.isN()) .{ .n_term, .protein_n_term } else .{ .c_term, .protein_c_term };
}

pub const DeclarationError = TermError || error{ RepeatedPosition, InvalidCap };

pub const Declaration = struct {
    term: Term,
    positions: []const u8,
    site_buffer: [MAX_SITES]Site = undefined,
    site_count: u8 = 0,
    cap: ?u8 = null,

    pub fn sites(self: *const Declaration) []const Site {
        return self.site_buffer[0..self.site_count];
    }

    fn withinUnimodSites(self: *const Declaration) ?bool {
        const record = self.term.record orelse return null;
        for (self.sites()) |target| {
            if (!siteCovers(record, target)) return false;
        }
        return true;
    }
};

pub fn parseDeclaration(text: []const u8) DeclarationError!Declaration {
    if (text.len < 4 or text[0] != '[') return error.InvalidModification;
    var depth: usize = 0;
    const close = for (text, 0..) |byte, index| {
        if (byte == '[') depth += 1;
        if (byte == ']') {
            depth -= 1;
            if (depth == 0) break index;
        }
    } else return error.InvalidModification;
    if (close + 1 >= text.len or text[close + 1] != '@') return error.InvalidModification;
    var declaration = Declaration{ .term = try resolve(text[1..close]), .positions = undefined };
    var rest = text[close + 2 ..];
    if (std.mem.lastIndexOfScalar(u8, rest, '^')) |caret| {
        const cap = decimal(u8, rest[caret + 1 ..]) orelse return error.InvalidModification;
        if (cap == 0 or cap > MAX_VARIABLE_LIMIT) return error.InvalidCap;
        declaration.cap = cap;
        rest = rest[0..caret];
    }
    declaration.positions = rest;
    var positions = std.mem.splitScalar(u8, rest, ',');
    while (positions.next()) |position| {
        const target = try parsePosition(position);
        for (declaration.sites()) |seen| {
            if (seen.position == target.position and seen.residue == target.residue) return error.RepeatedPosition;
        }
        declaration.site_buffer[declaration.site_count] = target;
        declaration.site_count += 1;
    }
    return declaration;
}

fn decimal(comptime T: type, text: []const u8) ?T {
    if (text.len == 0) return null;
    for (text) |byte| if (byte < '0' or byte > '9') return null;
    return std.fmt.parseUnsigned(T, text, 10) catch null;
}

fn parsePosition(text: []const u8) DeclarationError!Site {
    if (text.len == 1) {
        if (!hasMass(text[0])) return error.InvalidModification;
        return .{ .position = .anywhere, .residue = text[0] };
    }
    const terminals = [_]struct { []const u8, Position }{
        .{ "N-term", .n_term },
        .{ "C-term", .c_term },
        .{ "Protein-N-term", .protein_n_term },
        .{ "Protein-C-term", .protein_c_term },
    };
    for (terminals) |terminal| {
        if (!std.mem.startsWith(u8, text, terminal[0])) continue;
        const rest = text[terminal[0].len..];
        if (rest.len == 0) return .{ .position = terminal[1] };
        if (rest.len == 2 and rest[0] == ':' and hasMass(rest[1])) return .{ .position = terminal[1], .residue = rest[1] };
        return error.InvalidModification;
    }
    return error.InvalidModification;
}

fn hasMass(letter: u8) bool {
    return letter >= 'A' and letter <= 'Z' and mass.Residues.standard().of(letter) != 0;
}

fn siteCovers(record: Record, target: Site) bool {
    for (record.sites()) |listed| {
        if (covers(listed, target)) return true;
    }
    return false;
}

pub const Kind = enum { fixed, variable };

pub const Id = enum(u8) {
    _,

    pub fn variable(index: usize) Id {
        return @enumFromInt(index);
    }

    pub fn fixed(index: usize) Id {
        return @enumFromInt(MAX_DECLARATIONS + index);
    }
};

pub const Placement = struct {
    slots: [CAPACITY]u16 = @splat(0),
    ids: [CAPACITY]Id = @splat(.variable(0)),
    len: u8 = 0,

    pub const CAPACITY = MAX_VARIABLE_LIMIT + 4;

    pub fn push(self: *Placement, slot: u32, id: Id) void {
        self.slots[self.len] = @intCast(slot);
        self.ids[self.len] = id;
        self.len += 1;
    }

    pub fn order(a: *const Placement, b: *const Placement) std.math.Order {
        const len = @min(a.len, b.len);
        for (a.slots[0..len], b.slots[0..len], a.ids[0..len], b.ids[0..len]) |sa, sb, ia, ib| {
            if (sa != sb) return std.math.order(sa, sb);
            if (ia != ib) return std.math.order(@intFromEnum(ia), @intFromEnum(ib));
        }
        return std.math.order(a.len, b.len);
    }
};

pub const Plan = struct {
    max_variable: u8 = 0,
    strict_sites: bool = false,
    fixed_count: u8 = 0,
    entries: [2 * MAX_DECLARATIONS]Entry = undefined,
    variable_count: u8 = 0,
    capped: bool = false,
    text: [4096]u8 = undefined,
    text_len: u16 = 0,
    declarations: [2 * MAX_DECLARATIONS]struct { kind: Kind, start: u16, len: u16, outside_unimod_sites: bool } = undefined,
    declaration_count: u8 = 0,
    fixed_residue: [5][26]u8 = @splat(@splat(0)),
    variable_residue: [5][26]u32 = @splat(@splat(0)),
    fixed_group: [4]u8 = @splat(0),
    variable_group: [4]u32 = @splat(0),
    fixed_letters: [26]u8 = undefined,
    fixed_letter_count: u8 = 0,
    longest_term: u16 = 0,

    pub const AddError = DeclarationError || error{
        ConflictingFixedModifications,
        RepeatedModification,
        TooManyModifications,
        ModificationTextTooLong,
        CappedFixedModification,
    };

    pub fn add(self: *Plan, kind: Kind, text: []const u8) AddError!void {
        const declaration = try parseDeclaration(text);
        if (@abs(declaration.term.delta) > MAX_DELTA) return error.DeltaTooLarge;
        if (kind == .fixed and declaration.cap != null) return error.CappedFixedModification;
        const same_kind = if (kind == .fixed) self.entries[MAX_DECLARATIONS..][0..self.fixed_count] else self.entries[0..self.variable_count];
        for (same_kind) |entry| {
            if (self.sameModification(entry, declaration.term)) return error.RepeatedModification;
        }
        for (declaration.sites()) |target| {
            if (self.alreadyOn(declaration.term, target)) return error.RepeatedModification;
        }
        if (self.declaration_count == self.declarations.len) return error.TooManyModifications;
        if (self.text.len - self.text_len < text.len) return error.ModificationTextTooLong;
        var next = self.*;
        const term_start: u16 = next.text_len + 1;
        @memcpy(next.text[next.text_len..][0..text.len], text);
        next.declarations[next.declaration_count] = .{
            .kind = kind,
            .start = next.text_len,
            .len = @intCast(text.len),
            .outside_unimod_sites = declaration.withinUnimodSites() == false,
        };
        next.declaration_count += 1;
        next.text_len += @intCast(text.len);
        next.longest_term = @max(next.longest_term, @as(u16, @intCast(declaration.term.text.len)));
        const entry = Entry{ .delta = declaration.term.delta, .term_start = term_start, .term_len = @intCast(declaration.term.text.len), .record = declaration.term.record, .cap = declaration.cap };
        switch (kind) {
            .fixed => {
                if (next.fixed_count == MAX_DECLARATIONS) return error.TooManyModifications;
                const id = next.fixed_count;
                next.entries[MAX_DECLARATIONS + id] = entry;
                next.fixed_count += 1;
                for (declaration.sites()) |target| {
                    if (target.residue == null) {
                        for (sameEnd(target.position)) |end| {
                            if (next.fixed_group[@intFromEnum(end) - 1] != 0) return error.ConflictingFixedModifications;
                        }
                        next.fixed_group[@intFromEnum(target.position) - 1] = id + 1;
                    } else {
                        for (next.fixed_residue) |row| {
                            if (row[target.residue.? - 'A'] != 0) return error.ConflictingFixedModifications;
                        }
                        next.fixed_residue[@intFromEnum(target.position)][target.residue.? - 'A'] = id + 1;
                        if (target.position != .anywhere) continue;
                        next.fixed_letters[next.fixed_letter_count] = target.residue.?;
                        next.fixed_letter_count += 1;
                    }
                }
            },
            .variable => {
                if (next.variable_count == MAX_DECLARATIONS) return error.TooManyModifications;
                const bit = @as(u32, 1) << @intCast(next.variable_count);
                next.entries[next.variable_count] = entry;
                next.variable_count += 1;
                for (declaration.sites()) |target| {
                    if (target.residue == null) {
                        next.variable_group[@intFromEnum(target.position) - 1] |= bit;
                    } else {
                        next.variable_residue[@intFromEnum(target.position)][target.residue.? - 'A'] |= bit;
                    }
                }
            },
        }
        next.updateCapped();
        self.* = next;
    }

    fn alreadyOn(self: *const Plan, wanted: Term, target: Site) bool {
        for (self.entries[MAX_DECLARATIONS..][0..self.fixed_count], 1..) |entry, mark| {
            if (!self.sameModification(entry, wanted)) continue;
            if (target.residue == null) {
                for (sameEnd(target.position)) |end| {
                    if (self.fixed_group[@intFromEnum(end) - 1] == mark) return true;
                }
            } else for (self.fixed_residue) |row| {
                if (row[target.residue.? - 'A'] == mark) return true;
            }
        }
        for (self.entries[0..self.variable_count], 0..) |entry, id| {
            if (!self.sameModification(entry, wanted)) continue;
            const bit = @as(u32, 1) << @intCast(id);
            if (target.residue == null) {
                for (sameEnd(target.position)) |end| {
                    if (self.variable_group[@intFromEnum(end) - 1] & bit != 0) return true;
                }
            } else for (self.variable_residue) |row| {
                if (row[target.residue.? - 'A'] & bit != 0) return true;
            }
        }
        return false;
    }

    fn sameModification(self: *const Plan, entry: Entry, wanted: Term) bool {
        if (entry.record) |known| return wanted.record == known;
        return wanted.record == null and std.mem.eql(u8, self.text[entry.term_start..][0..entry.term_len], wanted.text);
    }

    fn updateCapped(self: *Plan) void {
        self.capped = false;
        for (self.entries[0..self.variable_count]) |entry| {
            if (entry.cap) |cap| self.capped = self.capped or cap < self.max_variable;
        }
    }

    pub const FinishError = error{ LimitWithoutVariable, VariableWithoutLimit, InvalidVariableLimit, ResidueWithoutMass, OutsideUnimodSites };

    pub fn finish(self: *Plan, max_variable: ?usize, strict_sites: bool) FinishError!void {
        self.strict_sites = strict_sites;
        if (max_variable) |limit| {
            if (!self.hasVariable()) return error.LimitWithoutVariable;
            self.setMaxVariable(limit) catch return error.InvalidVariableLimit;
        } else if (self.hasVariable()) {
            return error.VariableWithoutLimit;
        }
        try self.checkResidues();
        if (strict_sites and self.outsideUnimodSites() != null) return error.OutsideUnimodSites;
    }

    inline fn variableAtN(self: *const Plan, protein_n: bool) u32 {
        return self.variable_group[0] | (if (protein_n) self.variable_group[2] else 0);
    }

    inline fn variableAtC(self: *const Plan, protein_c: bool) u32 {
        return self.variable_group[1] | (if (protein_c) self.variable_group[3] else 0);
    }

    inline fn variableOn(self: *const Plan, index: usize, at_n: bool, at_c: bool, protein_n: bool, protein_c: bool) u32 {
        var mask = self.variable_residue[0][index];
        if (at_n) mask |= self.variable_residue[1][index] | (if (protein_n) self.variable_residue[3][index] else 0);
        if (at_c) mask |= self.variable_residue[2][index] | (if (protein_c) self.variable_residue[4][index] else 0);
        return mask;
    }

    inline fn anywhereCandidate(self: *const Plan, index: usize, slot: u32) Candidate {
        const mask = self.variable_residue[0][index];
        if (mask == 0) return .{ .slot = slot, .mask = 0 };
        const fixed = self.fixed_residue[0][index];
        return .{ .slot = slot, .mask = mask, .displaced = if (fixed != 0) self.fixedEntry(fixed).delta else 0 };
    }

    fn setMaxVariable(self: *Plan, limit: usize) error{InvalidVariableLimit}!void {
        if (limit > MAX_VARIABLE_LIMIT) return error.InvalidVariableLimit;
        self.max_variable = @intCast(limit);
        self.updateCapped();
    }

    pub fn outsideUnimodSites(self: *const Plan) ?[]const u8 {
        for (self.declarations[0..self.declaration_count]) |entry| {
            if (entry.outside_unimod_sites) return self.text[entry.start..][0..entry.len];
        }
        return null;
    }

    pub fn isEmpty(self: *const Plan) bool {
        return self.declaration_count == 0;
    }

    pub fn hasVariable(self: *const Plan) bool {
        return self.variable_count > 0;
    }

    pub fn onlyResidueFixed(self: *const Plan) bool {
        if (self.variable_count > 0) return false;
        for (self.fixed_group) |id| if (id != 0) return false;
        for (self.fixed_residue[1..]) |row| {
            for (row) |id| if (id != 0) return false;
        }
        return true;
    }

    pub fn anywhereOnly(self: *const Plan) bool {
        for (self.fixed_group) |id| if (id != 0) return false;
        for (self.variable_group) |mask| if (mask != 0) return false;
        for (self.fixed_residue[1..], self.variable_residue[1..]) |fixed_row, variable_row| {
            for (fixed_row, variable_row) |id, mask| if (id != 0 or mask != 0) return false;
        }
        return true;
    }

    pub fn residueMasses(self: *const Plan) error{ResidueWithoutMass}!mass.Residues {
        var table = mass.Residues.standard();
        for (self.fixed_residue[0], 'A'..) |id, letter| {
            if (id != 0) try table.shift(@intCast(letter), self.fixedEntry(id).delta);
        }
        return table;
    }

    pub fn checkResidues(self: *const Plan) error{ResidueWithoutMass}!void {
        if (self.residueWithoutMass() != null) return error.ResidueWithoutMass;
    }

    pub fn residueWithoutMass(self: *const Plan) ?[]const u8 {
        for (self.fixed_residue) |row| {
            for (row, 'A'..) |id, letter| {
                if (id == 0) continue;
                var table = mass.Residues.standard();
                table.shift(@intCast(letter), self.fixedEntry(id).delta) catch return self.fixedDeclaration(id - 1);
            }
        }
        return null;
    }

    fn fixedDeclaration(self: *const Plan, id: usize) []const u8 {
        var seen: usize = 0;
        for (self.declarations[0..self.declaration_count]) |entry| {
            if (entry.kind != .fixed) continue;
            if (seen == id) return self.text[entry.start..][0..entry.len];
            seen += 1;
        }
        unreachable;
    }

    fn fixedEntry(self: *const Plan, mark: u8) Entry {
        return self.entries[MAX_DECLARATIONS + mark - 1];
    }

    pub fn term(self: *const Plan, id: Id) []const u8 {
        const entry = self.entries[@intFromEnum(id)];
        return self.text[entry.term_start..][0..entry.term_len];
    }

    pub const Modification = struct { term: []const u8, delta: Delta, cap: ?u8, record: ?Record };

    pub fn modification(self: *const Plan, id: Id) Modification {
        const entry = self.entries[@intFromEnum(id)];
        return .{ .term = self.term(id), .delta = entry.delta, .cap = entry.cap, .record = entry.record };
    }

    pub fn usesProteinEnds(self: *const Plan) struct { n: bool, c: bool } {
        const n = @intFromEnum(Position.protein_n_term);
        const c = @intFromEnum(Position.protein_c_term);
        var uses: [2]bool = .{ self.fixed_group[n - 1] != 0 or self.variable_group[n - 1] != 0, self.fixed_group[c - 1] != 0 or self.variable_group[c - 1] != 0 };
        for ([_]u8{ n, c }, &uses) |position, *used| {
            for (self.fixed_residue[position], self.variable_residue[position]) |fixed, variable| used.* = used.* or fixed != 0 or variable != 0;
        }
        return .{ .n = uses[0], .c = uses[1] };
    }

    pub fn declarationTexts(self: *const Plan, kind: Kind, out: [][]const u8) [][]const u8 {
        var len: usize = 0;
        for (self.declarations[0..self.declaration_count]) |declaration| {
            if (declaration.kind != kind) continue;
            out[len] = self.text[declaration.start..][0..declaration.len];
            len += 1;
        }
        return out[0..len];
    }

    pub fn deltaBounds(self: *const Plan) struct { up: u64, down: u64 } {
        var up: u64 = 0;
        var down: u64 = 0;
        var largest_fixed: u64 = 0;
        var smallest_fixed: u64 = 0;
        for (self.entries[MAX_DECLARATIONS..][0..self.fixed_count]) |entry| {
            if (entry.delta > 0) largest_fixed = @max(largest_fixed, @as(u64, @intCast(entry.delta))) else smallest_fixed = @max(smallest_fixed, @abs(entry.delta));
        }
        const ends = self.endBounds();
        up +|= ends.up;
        down +|= ends.down;
        const variable = self.variableBounds();
        up +|= (variable.up +| smallest_fixed) *| self.max_variable;
        down +|= (variable.down +| largest_fixed) *| self.max_variable;
        return .{ .up = up, .down = down };
    }

    fn formsHaveMass(self: *const Plan, min_len: usize) error{ResidueWithoutMass}!bool {
        const standard = mass.Residues.standard();
        const modified = try self.residueMasses();
        var lightest: u64 = std.math.maxInt(u64);
        for (standard.masses, modified.masses) |plain, fixed| {
            if (plain == 0) continue;
            lightest = @min(lightest, plain, fixed);
        }
        const least = @as(u128, mass.WATER) + @as(u128, min_len) * lightest;
        const lowered = @as(u128, self.endBounds().down) + @as(u128, self.variableBounds().down) * self.max_variable;
        return least > lowered;
    }

    fn endBounds(self: *const Plan) struct { up: u64, down: u64 } {
        const group = self.fixed_group;
        const residue = self.fixed_residue;
        const n_residue = [_][26]u8{ residue[@intFromEnum(Position.n_term)], residue[@intFromEnum(Position.protein_n_term)] };
        const c_residue = [_][26]u8{ residue[@intFromEnum(Position.c_term)], residue[@intFromEnum(Position.protein_c_term)] };
        const positions = [_][]const u8{ &.{ group[0], group[2] }, std.mem.sliceAsBytes(&n_residue), std.mem.sliceAsBytes(&c_residue), &.{ group[1], group[3] } };
        var up: u64 = 0;
        var down: u64 = 0;
        for (positions) |ids| {
            var most_up: u64 = 0;
            var most_down: u64 = 0;
            for (ids) |id| {
                if (id == 0) continue;
                const delta = self.fixedEntry(id).delta;
                if (delta > 0) most_up = @max(most_up, @as(u64, @intCast(delta))) else most_down = @max(most_down, @abs(delta));
            }
            up +|= most_up;
            down +|= most_down;
        }
        return .{ .up = up, .down = down };
    }

    fn variableBounds(self: *const Plan) struct { up: u64, down: u64 } {
        var up: u64 = 0;
        var down: u64 = 0;
        for (self.entries[0..self.variable_count]) |entry| {
            if (entry.delta > 0) up = @max(up, @as(u64, @intCast(entry.delta))) else down = @max(down, @abs(entry.delta));
        }
        return .{ .up = up, .down = down };
    }
};

const Entry = struct {
    delta: Delta,
    term_start: u16,
    term_len: u16,
    record: ?Record,
    cap: ?u8,
};

const Candidate = struct {
    slot: u32,
    mask: u32,
    displaced: Delta = 0,
};

pub const ProteinSpan = struct {
    start: usize,
    end: usize,
    protein_n: bool,
    protein_c: bool,
};

pub const Counter = struct {
    allocator: std.mem.Allocator,
    plan: *const Plan,
    sequence: []const u8 = &.{},
    prefix: std.ArrayList(u32) = .empty,
    sums: std.ArrayList(u64) = .empty,
    width: usize = 1,
    unknown: std.ArrayList(u32) = .empty,
    anywhere_only: bool,
    single_choice: bool,
    classes: [256]u8,

    pub fn init(allocator: std.mem.Allocator, plan: *const Plan, min_len: usize) ?Counter {
        if (plan.capped or !(plan.formsHaveMass(min_len) catch false)) return null;
        var single = true;
        for (plan.variable_residue[0]) |mask| {
            if (@popCount(mask) > 1) single = false;
        }
        var classes: [256]u8 = @splat(2);
        for (mass.Residues.standard().masses, 'A'..) |residue_mass, letter| {
            if (residue_mass == 0) continue;
            classes[letter] = @intFromBool(plan.variable_residue[0][letter - 'A'] != 0);
        }
        return .{ .allocator = allocator, .plan = plan, .anywhere_only = plan.anywhereOnly(), .single_choice = single, .classes = classes };
    }

    pub fn deinit(self: *Counter) void {
        self.prefix.deinit(self.allocator);
        self.sums.deinit(self.allocator);
        self.unknown.deinit(self.allocator);
    }

    pub fn prepare(self: *Counter, sequence: []const u8) error{OutOfMemory}!void {
        if (self.single_choice) return self.prepareSingle(sequence);
        switch (self.plan.max_variable) {
            inline 0...MAX_VARIABLE_LIMIT => |limit| return self.prepareSums(@max(limit, 1), sequence),
            else => unreachable,
        }
    }

    fn prepareSums(self: *Counter, comptime width: usize, sequence: []const u8) error{OutOfMemory}!void {
        self.sequence = sequence;
        self.width = width;
        try self.sums.resize(self.allocator, (sequence.len + 1) * width);
        try self.unknown.resize(self.allocator, sequence.len + 1);
        const anywhere = &self.plan.variable_residue[0];
        const standard = mass.Residues.standard();
        var sum: [MAX_VARIABLE_LIMIT]u64 = @splat(0);
        var unknown: u32 = 0;
        for (sequence, self.unknown.items[0..sequence.len], 0..) |letter, *unknown_slot, at| {
            self.sums.items[at * width ..][0..width].* = sum[0..width].*;
            unknown_slot.* = unknown;
            const index = letter -% 'A';
            if (index >= 26 or standard.masses[index] == 0) {
                unknown += 1;
                continue;
            }
            const options: u64 = @popCount(anywhere[index]);
            var power: u64 = options;
            for (sum[0..width]) |*slot| {
                slot.* += power;
                power *= options;
            }
        }
        self.sums.items[sequence.len * width ..][0..width].* = sum[0..width].*;
        self.unknown.items[sequence.len] = unknown;
    }

    fn prepareSingle(self: *Counter, sequence: []const u8) error{OutOfMemory}!void {
        self.sequence = sequence;
        try self.prefix.resize(self.allocator, sequence.len + 1);
        try self.unknown.resize(self.allocator, sequence.len + 1);
        const classes = &self.classes;
        var candidates: u32 = 0;
        var unknown: u32 = 0;
        for (sequence, self.prefix.items[0..sequence.len], self.unknown.items[0..sequence.len]) |letter, *candidate_slot, *unknown_slot| {
            candidate_slot.* = candidates;
            unknown_slot.* = unknown;
            const class = classes[letter];
            candidates += class & 1;
            unknown += class >> 1;
        }
        self.prefix.items[sequence.len] = candidates;
        self.unknown.items[sequence.len] = unknown;
    }

    pub fn holdsUnknown(self: *const Counter, start: usize, end: usize) bool {
        return self.unknown.items[end] != self.unknown.items[start];
    }

    pub inline fn countSpan(self: *Counter, span: ProteinSpan) error{ CounterOverflow, PeptideTooLong }!SpanCount {
        std.debug.assert(!self.plan.capped);
        const len = span.end - span.start;
        if (self.anywhere_only and self.single_choice and len <= SHORT_SPAN) {
            const n: u64 = self.prefix.items[span.end] - self.prefix.items[span.start];
            return .{ .peptidoforms = binomialSum(u64, n, self.plan.max_variable), .modifiable = n > 0 };
        }
        if (len > SHORT_SPAN) {
            @branchHint(.unlikely);
            return self.countLongSpan(span);
        }
        return self.countSpanIn(u64, span);
    }

    pub const SpanCount = struct { peptidoforms: u64, modifiable: bool };

    noinline fn countLongSpan(self: *Counter, span: ProteinSpan) error{ CounterOverflow, PeptideTooLong }!SpanCount {
        if (span.end - span.start > MAX_PEPTIDE_LEN) return error.PeptideTooLong;
        return self.countSpanIn(u128, span);
    }

    inline fn countSpanIn(self: *const Counter, comptime T: type, span: ProteinSpan) error{CounterOverflow}!SpanCount {
        switch (self.plan.max_variable) {
            inline 0...MAX_VARIABLE_LIMIT => |limit| return self.countSpanUpTo(T, limit, span),
            else => unreachable,
        }
    }

    inline fn countSpanUpTo(self: *const Counter, comptime T: type, comptime limit: usize, span: ProteinSpan) error{CounterOverflow}!SpanCount {
        const plan = self.plan;
        const len = span.end - span.start;
        var modifiable = false;
        var interior: [limit + 1]T = undefined;
        interior[0] = 1;
        inline for (1..limit + 1) |k| interior[k] = 0;
        const ends_have_rules = !self.anywhere_only;
        const interior_start = if (ends_have_rules) span.start + 1 else span.start;
        const interior_end = if (ends_have_rules) span.end - 1 else span.end;
        if (interior_end > interior_start) {
            if (self.single_choice) {
                const n: T = self.prefix.items[interior_end] - self.prefix.items[interior_start];
                if (n > 0) modifiable = true;
                var term: T = 1;
                inline for (1..limit + 1) |k| {
                    term = term *% (n -% (k - 1)) / k;
                    if (T != u64 and term > std.math.maxInt(u64)) return error.CounterOverflow;
                    interior[k] = term;
                }
            } else {
                const width = comptime @max(limit, 1);
                std.debug.assert(self.width == width);
                const high = self.sums.items[interior_end * width ..][0..width];
                const low = self.sums.items[interior_start * width ..][0..width];
                var power: [MAX_VARIABLE_LIMIT]u64 = @splat(0);
                for (power[0..width], high, low) |*slot, h, l| slot.* = h - l;
                if (power[0] > 0) modifiable = true;
                const e = elementary(T, limit, power) orelse return error.CounterOverflow;
                inline for (1..limit + 1) |k| interior[k] = e[k];
            }
        }
        if (!ends_have_rules) {
            var total: T = 0;
            inline for (interior) |value| total = std.math.add(T, total, value) catch return error.CounterOverflow;
            return .{ .peptidoforms = std.math.cast(u64, total) orelse return error.CounterOverflow, .modifiable = modifiable };
        }
        var ends_ways: [limit + 1]T = undefined;
        ends_ways[0] = 1;
        inline for (1..limit + 1) |k| ends_ways[k] = 0;
        const n_choices: u32 = @popCount(plan.variableAtN(span.protein_n));
        const c_choices: u32 = @popCount(plan.variableAtC(span.protein_c));
        const first = self.residueChoices(span, 0, len);
        const last = if (len > 1) self.residueChoices(span, len - 1, len) else 0;
        for ([_]u32{ n_choices, first, last, c_choices }) |options| {
            if (options == 0) continue;
            modifiable = true;
            comptime var k = limit;
            inline while (k > 0) : (k -= 1) ends_ways[k] +%= ends_ways[k - 1] *% options;
        }
        var total: T = 0;
        inline for (0..limit + 1) |k| {
            inline for (0..k + 1) |i| {
                const ways = std.math.mul(T, interior[i], ends_ways[k - i]) catch return error.CounterOverflow;
                total = std.math.add(T, total, ways) catch return error.CounterOverflow;
            }
        }
        return .{ .peptidoforms = std.math.cast(u64, total) orelse return error.CounterOverflow, .modifiable = modifiable };
    }

    inline fn residueChoices(self: *const Counter, span: ProteinSpan, offset: usize, len: usize) u32 {
        const index = self.sequence[span.start + offset] - 'A';
        return @popCount(self.plan.variableOn(index, offset == 0, offset == len - 1, span.protein_n, span.protein_c));
    }
};

pub const Placer = struct {
    allocator: std.mem.Allocator,
    plan: *const Plan,
    sequence: []const u8 = &.{},
    prefix: std.ArrayList(u32) = .empty,
    positions: std.ArrayList(u32) = .empty,
    fixed_positions: std.ArrayList(u32) = .empty,
    fixed_prefix: std.ArrayList(u32) = .empty,
    candidates: std.ArrayList(Candidate) = .empty,
    conditional_delta: Delta = 0,
    conditional: [4]Conditional = undefined,
    conditional_count: u8 = 0,
    span: ProteinSpan = undefined,
    alone: bool = false,
    anywhere_only: bool,
    current: Placement = .{},
    chosen: [MAX_VARIABLE_LIMIT]Choice = undefined,
    used: [MAX_DECLARATIONS]u8 = @splat(0),

    const Choice = struct { candidate: u32, id: u8 };
    const Conditional = struct { slot: u32, id: u8 };

    pub fn init(allocator: std.mem.Allocator, plan: *const Plan) Placer {
        return .{ .allocator = allocator, .plan = plan, .anywhere_only = plan.anywhereOnly() };
    }

    pub fn deinit(self: *Placer) void {
        self.prefix.deinit(self.allocator);
        self.positions.deinit(self.allocator);
        self.fixed_positions.deinit(self.allocator);
        self.fixed_prefix.deinit(self.allocator);
        self.candidates.deinit(self.allocator);
    }

    pub fn prepare(self: *Placer, sequence: []const u8) error{OutOfMemory}!void {
        self.sequence = sequence;
        self.alone = false;
        try self.prefix.resize(self.allocator, sequence.len + 1);
        self.positions.clearRetainingCapacity();
        const anywhere = &self.plan.variable_residue[0];
        var found: u32 = 0;
        for (sequence, 0..) |letter, position| {
            self.prefix.items[position] = found;
            const index = letter -% 'A';
            if (index >= 26) continue;
            if (anywhere[index] != 0) {
                if (self.positions.items.len == self.positions.capacity) try self.positions.ensureUnusedCapacity(self.allocator, 1);
                self.positions.appendAssumeCapacity(@intCast(position));
                found += 1;
            }
        }
        self.prefix.items[sequence.len] = found;
        self.fixed_positions.clearRetainingCapacity();
        if (self.plan.fixed_letter_count == 0) return;
        try self.fixed_prefix.resize(self.allocator, sequence.len + 1);
        const fixed = &self.plan.fixed_residue[0];
        for (sequence, self.fixed_prefix.items[0..sequence.len], 0..) |letter, *slot, position| {
            slot.* = @intCast(self.fixed_positions.items.len);
            const index = letter -% 'A';
            if (index < 26 and fixed[index] != 0) {
                if (self.fixed_positions.items.len == self.fixed_positions.capacity) try self.fixed_positions.ensureUnusedCapacity(self.allocator, 1);
                self.fixed_positions.appendAssumeCapacity(@intCast(position));
            }
        }
        self.fixed_prefix.items[sequence.len] = @intCast(self.fixed_positions.items.len);
    }

    pub fn select(self: *Placer, span: ProteinSpan) error{ OutOfMemory, PeptideTooLong }!void {
        return self.selectSpan(span, false);
    }

    pub inline fn selectPeptide(self: *Placer, peptide: []const u8, protein_n: bool, protein_c: bool) error{ OutOfMemory, PeptideTooLong }!void {
        self.sequence = peptide;
        self.alone = true;
        return self.selectSpan(.{ .start = 0, .end = peptide.len, .protein_n = protein_n, .protein_c = protein_c }, true);
    }

    inline fn selectSpan(self: *Placer, span: ProteinSpan, comptime alone: bool) error{ OutOfMemory, PeptideTooLong }!void {
        const len = span.end - span.start;
        if (len > MAX_PEPTIDE_LEN) return error.PeptideTooLong;
        self.span = span;
        const plan = self.plan;
        self.candidates.clearRetainingCapacity();
        if (alone and self.anywhere_only) {
            if (self.candidates.capacity < len) try self.candidates.ensureTotalCapacity(self.allocator, len);
            for (self.sequence, 1..) |letter, slot| {
                const candidate = plan.anywhereCandidate(letter - 'A', @intCast(slot));
                if (candidate.mask != 0) self.candidates.appendAssumeCapacity(candidate);
            }
            return;
        }
        self.conditional_delta = 0;
        self.conditional_count = 0;

        const n_fixed = if (plan.fixed_group[0] != 0) plan.fixed_group[0] else if (span.protein_n) plan.fixed_group[2] else 0;
        var displaced: Delta = 0;
        if (n_fixed != 0) {
            displaced = plan.fixedEntry(n_fixed).delta;
            self.conditional_delta += displaced;
            self.addConditional(0, n_fixed - 1);
        }
        const n_mask = plan.variableAtN(span.protein_n);
        if (n_mask != 0) try self.candidates.append(self.allocator, .{ .slot = 0, .mask = n_mask, .displaced = displaced });

        try self.selectResidue(0, len);
        if (len > 2 and alone) {
            if (self.candidates.capacity < len) try self.candidates.ensureTotalCapacity(self.allocator, len);
            for (self.sequence[1 .. len - 1], 2..) |letter, slot| {
                const candidate = plan.anywhereCandidate(letter - 'A', @intCast(slot));
                if (candidate.mask != 0) self.candidates.appendAssumeCapacity(candidate);
            }
        } else if (len > 2) {
            for (self.positions.items[self.prefix.items[span.start + 1]..self.prefix.items[span.end - 1]]) |position| {
                try self.candidates.append(self.allocator, plan.anywhereCandidate(self.sequence[position] - 'A', @intCast(position - span.start + 1)));
            }
        }
        if (len > 1) try self.selectResidue(len - 1, len);

        const c_fixed = if (plan.fixed_group[1] != 0) plan.fixed_group[1] else if (span.protein_c) plan.fixed_group[3] else 0;
        displaced = 0;
        if (c_fixed != 0) {
            displaced = plan.fixedEntry(c_fixed).delta;
            self.conditional_delta += displaced;
            self.addConditional(@intCast(len + 1), c_fixed - 1);
        }
        const c_mask = plan.variableAtC(span.protein_c);
        if (c_mask != 0) try self.candidates.append(self.allocator, .{ .slot = @intCast(len + 1), .mask = c_mask, .displaced = displaced });
    }

    inline fn selectResidue(self: *Placer, offset: usize, len: usize) error{OutOfMemory}!void {
        const plan = self.plan;
        const index = self.sequence[self.span.start + offset] - 'A';
        const at_n = offset == 0;
        const at_c = offset == len - 1;
        const fixed_id = self.residueFixed(index, at_n, at_c);
        const displaced: Delta = if (fixed_id != 0) plan.fixedEntry(fixed_id).delta else 0;
        if (fixed_id != 0 and plan.fixed_residue[0][index] == 0) {
            self.conditional_delta += displaced;
            self.addConditional(@intCast(offset + 1), fixed_id - 1);
        }
        const mask = plan.variableOn(index, at_n, at_c, self.span.protein_n, self.span.protein_c);
        if (mask != 0) try self.candidates.append(self.allocator, .{ .slot = @intCast(offset + 1), .mask = mask, .displaced = displaced });
    }

    fn addConditional(self: *Placer, slot: u32, id: u8) void {
        self.conditional[self.conditional_count] = .{ .slot = slot, .id = id };
        self.conditional_count += 1;
    }

    fn residueFixed(self: *const Placer, index: usize, at_n: bool, at_c: bool) u8 {
        const rows = &self.plan.fixed_residue;
        const span = self.span;
        if (rows[0][index] != 0) return rows[0][index];
        if (at_n and rows[1][index] != 0) return rows[1][index];
        if (at_n and span.protein_n and rows[3][index] != 0) return rows[3][index];
        if (at_c and rows[2][index] != 0) return rows[2][index];
        if (at_c and span.protein_c and rows[4][index] != 0) return rows[4][index];
        return 0;
    }

    pub fn countWithin(self: *Placer, base: mass.Mass, min: mass.Mass, max: mass.Mass) error{CounterOverflow}!u64 {
        var batches: [MAX_BATCHES]Batch = undefined;
        var len: usize = 0;
        var single = true;
        for (self.candidates.items) |candidate| {
            single = single and @popCount(candidate.mask) == 1;
            for (batches[0..len]) |*batch| {
                if (batch.mask == candidate.mask and batch.displaced == candidate.displaced) {
                    batch.slots += 1;
                    break;
                }
            } else {
                batches[len] = .{ .mask = candidate.mask, .displaced = candidate.displaced, .slots = 1 };
                len += 1;
            }
        }
        const start = @as(i128, base) + self.conditional_delta;
        var lowest: i128 = 0;
        var highest: i128 = 0;
        for (batches[0..len]) |batch| {
            var ids = batch.mask;
            while (ids != 0) : (ids &= ids - 1) {
                const delta = self.plan.entries[@ctz(ids)].delta - batch.displaced;
                lowest = @min(lowest, delta);
                highest = @max(highest, delta);
            }
        }
        const limit: i128 = self.plan.max_variable;
        const low = start + lowest * limit;
        const high = start + highest * limit;
        if (high < min or low > max) return 0;
        if (single and !self.plan.capped and low > 0 and low >= min and high <= max and self.candidates.items.len <= SHORT_SPAN) {
            return binomialSum(u64, self.candidates.items.len, self.plan.max_variable);
        }
        if (len == 0) return @intFromBool(start > 0 and start >= min and start <= max);
        return self.walk(batches[0..len], batches[0].mask, batches[0].slots, self.plan.max_variable, start, min, max);
    }

    const MAX_BATCHES = 26 + 4;

    pub fn spreadWithin(self: *Placer, base: mass.Mass, min: mass.Mass, max: mass.Mass, sink: anytype) !void {
        var batches: [MAX_BATCHES]Batch = undefined;
        var len: usize = 0;
        for (self.candidates.items) |candidate| {
            for (batches[0..len]) |*batch| {
                if (batch.mask == candidate.mask and batch.displaced == candidate.displaced) {
                    batch.slots += 1;
                    break;
                }
            } else {
                batches[len] = .{ .mask = candidate.mask, .displaced = candidate.displaced, .slots = 1 };
                len += 1;
            }
        }
        const start = @as(i128, base) + self.conditional_delta;
        if (len == 0) {
            if (start > 0 and start >= min and start <= max) try sink.add(@intCast(start), 1);
            return;
        }
        try self.spreadWalk(batches[0..len], batches[0].mask, batches[0].slots, self.plan.max_variable, start, min, max, 1, sink);
    }

    fn spreadLetters(self: *Placer, groups: *const LetterGroups, letters: *const [26]u32, base: mass.Mass, min: mass.Mass, max: mass.Mass, sink: anytype) !void {
        std.debug.assert(self.anywhere_only);
        var batches: [26]Batch = undefined;
        const made = groups.batches(letters, &batches);
        if (made.len == 0) {
            if (base > 0 and base >= min and base <= max) try sink.add(base, 1);
            return;
        }
        try self.spreadWalk(made, made[0].mask, made[0].slots, self.plan.max_variable, base, min, max, 1, sink);
    }

    fn spreadWalk(self: *Placer, batches: []const Batch, ids: u32, free: u64, remaining: usize, total: i128, min: mass.Mass, max: mass.Mass, ways: u128, sink: anytype) !void {
        const id: u8 = @ctz(ids);
        const delta = self.plan.entries[id].delta - batches[0].displaced;
        const rest_ids = ids & (ids - 1);
        var limit: u64 = @min(remaining, free);
        if (self.plan.entries[id].cap) |cap| limit = @min(limit, cap - self.used[id]);
        var choices: u128 = 1;
        var c: u64 = 0;
        while (true) {
            const reached = total + @as(i128, delta) * c;
            const here = ways *| choices;
            self.used[id] += @intCast(c);
            errdefer self.used[id] -= @intCast(c);
            if (rest_ids != 0) {
                try self.spreadWalk(batches, rest_ids, free - c, remaining - c, reached, min, max, here, sink);
            } else if (batches.len > 1) {
                try self.spreadWalk(batches[1..], batches[1].mask, batches[1].slots, remaining - c, reached, min, max, here, sink);
            } else if (reached > 0 and reached >= min and reached <= max) {
                try sink.add(@intCast(reached), here);
            }
            self.used[id] -= @intCast(c);
            if (c == limit) break;
            c += 1;
            choices = choices * (free - c + 1) / c;
        }
    }

    const Batch = struct { mask: u32, displaced: Delta, slots: u64 };

    fn walk(self: *Placer, batches: []const Batch, ids: u32, free: u64, remaining: usize, total: i128, min: mass.Mass, max: mass.Mass) error{CounterOverflow}!u64 {
        const id: u8 = @ctz(ids);
        const delta = self.plan.entries[id].delta - batches[0].displaced;
        const rest_ids = ids & (ids - 1);
        var limit: u64 = @min(remaining, free);
        if (self.plan.entries[id].cap) |cap| limit = @min(limit, cap - self.used[id]);
        var sum: u64 = 0;
        var ways: ?u64 = 1;
        var c: u64 = 0;
        while (true) {
            const reached = total + @as(i128, delta) * c;
            self.used[id] += @intCast(c);
            const rest = rest: {
                errdefer self.used[id] -= @intCast(c);
                break :rest if (rest_ids != 0)
                    try self.walk(batches, rest_ids, free - c, remaining - c, reached, min, max)
                else if (batches.len > 1)
                    try self.walk(batches[1..], batches[1].mask, batches[1].slots, remaining - c, reached, min, max)
                else
                    @intFromBool(reached > 0 and reached >= min and reached <= max);
            };
            self.used[id] -= @intCast(c);
            if (rest != 0) {
                const counted = std.math.mul(u64, ways orelse return error.CounterOverflow, rest) catch return error.CounterOverflow;
                sum = std.math.add(u64, sum, counted) catch return error.CounterOverflow;
            }
            if (c == limit) break;
            c += 1;
            if (ways) |value| ways = std.math.cast(u64, @as(u128, value) * (free - c + 1) / c);
        }
        return sum;
    }

    pub fn forEach(self: *Placer, visitor: anytype) !void {
        if (self.plan.capped) {
            self.used = @splat(0);
            try self.visit(true, visitor, 0, 0, self.conditional_delta);
        } else {
            try self.visit(false, visitor, 0, 0, self.conditional_delta);
        }
    }

    fn visit(self: *Placer, comptime capped: bool, visitor: anytype, depth: usize, from: usize, delta: Delta) !void {
        if (self.conditional_count == 0) self.current.len = @intCast(depth) else self.place(depth, &self.current);
        try visitor.form(self, delta);
        if (depth == self.plan.max_variable) return;
        for (self.candidates.items[from..], from..) |candidate, index| {
            var mask = candidate.mask;
            while (mask != 0) : (mask &= mask - 1) {
                const id: u8 = @ctz(mask);
                if (capped) {
                    if (self.plan.entries[id].cap) |cap| if (self.used[id] == cap) continue;
                    self.used[id] += 1;
                }
                self.chosen[depth] = .{ .candidate = @intCast(index), .id = id };
                self.current.slots[depth] = @intCast(candidate.slot);
                self.current.ids[depth] = .variable(id);
                try self.visit(capped, visitor, depth + 1, index + 1, delta + self.plan.entries[id].delta - candidate.displaced);
                if (capped) self.used[id] -= 1;
            }
        }
    }

    pub fn modifiable(self: *const Placer) bool {
        return self.candidates.items.len > 0;
    }

    pub fn inCanonicalOrder(self: *const Placer) bool {
        return self.conditional_count == 0;
    }

    pub fn placement(self: *const Placer) *const Placement {
        return &self.current;
    }

    fn place(self: *const Placer, depth: usize, result: *Placement) void {
        result.len = 0;
        const chosen = self.chosen[0..depth];
        const fixed = self.conditional[0..self.conditional_count];
        var c: usize = 0;
        var f: usize = 0;
        while (c < chosen.len or f < fixed.len) {
            const chosen_slot = if (c < chosen.len) self.candidates.items[chosen[c].candidate].slot else std.math.maxInt(u32);
            const fixed_slot = if (f < fixed.len) fixed[f].slot else std.math.maxInt(u32);
            if (fixed_slot < chosen_slot) {
                result.push(fixed_slot, .fixed(fixed[f].id));
                f += 1;
            } else {
                if (fixed_slot == chosen_slot) f += 1;
                result.push(chosen_slot, .variable(chosen[c].id));
                c += 1;
            }
        }
    }

    pub inline fn writeForm(self: *const Placer, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        return self.renderTo(writer);
    }

    pub fn formBound(self: *const Placer) usize {
        return peptidoformBound(self.plan, self.span.end - self.span.start);
    }

    pub inline fn renderForm(self: *const Placer, out: []u8) usize {
        std.debug.assert(out.len >= self.formBound());
        var sink = SliceSink{ .out = out };
        self.renderTo(&sink) catch unreachable;
        return sink.at;
    }

    inline fn renderTo(self: *const Placer, sink: anytype) !void {
        const marks = &self.current;
        const span = self.span;
        const peptide = self.sequence[span.start..span.end];
        if (self.alone) return render(sink, self.plan, peptide, marks, FixedScan{ .plan = self.plan, .residues = peptide });
        const fixed = if (self.plan.fixed_letter_count == 0) &.{} else self.fixed_positions.items[self.fixed_prefix.items[span.start]..self.fixed_prefix.items[span.end]];
        return render(sink, self.plan, peptide, marks, FixedList{ .plan = self.plan, .sequence = self.sequence, .positions = fixed, .start = span.start });
    }
};

pub fn peptidoformBound(plan: *const Plan, residues_len: usize) usize {
    return residues_len + (residues_len + 2) * (@as(usize, plan.longest_term) + 3);
}

pub fn writePeptidoform(plan: *const Plan, residues: []const u8, placement: *const Placement, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    const bound = peptidoformBound(plan, residues.len);
    if (bound > writer.buffer.len) return render(writer, plan, residues, placement, FixedScan{ .plan = plan, .residues = residues });
    writer.advance(renderPeptidoform(plan, residues, placement, try writer.writableSliceGreedy(bound)));
}

pub fn renderPeptidoform(plan: *const Plan, residues: []const u8, placement: *const Placement, out: []u8) usize {
    std.debug.assert(out.len >= peptidoformBound(plan, residues.len));
    var sink = SliceSink{ .out = out };
    render(&sink, plan, residues, placement, FixedScan{ .plan = plan, .residues = residues }) catch unreachable;
    return sink.at;
}

pub const LetterGroups = struct {
    letters: [26]u32 = undefined,
    candidates: [26]Candidate = undefined,
    count: u8 = 0,

    fn of(plan: *const Plan) LetterGroups {
        var groups: LetterGroups = .{};
        for (0..26) |index| {
            const candidate = plan.anywhereCandidate(index, 0);
            if (candidate.mask == 0) continue;
            for (groups.candidates[0..groups.count], groups.letters[0..groups.count]) |known, *members| {
                if (known.mask == candidate.mask and known.displaced == candidate.displaced) {
                    members.* |= @as(u32, 1) << @intCast(index);
                    break;
                }
            } else {
                groups.candidates[groups.count] = candidate;
                groups.letters[groups.count] = @as(u32, 1) << @intCast(index);
                groups.count += 1;
            }
        }
        return groups;
    }

    fn batches(self: *const LetterGroups, letters: *const [26]u32, out: *[26]Placer.Batch) []Placer.Batch {
        var len: usize = 0;
        for (self.letters[0..self.count], self.candidates[0..self.count]) |members, candidate| {
            var slots: u64 = 0;
            var each = members;
            while (each != 0) : (each &= each - 1) slots += letters[@ctz(each)];
            out[len] = .{ .mask = candidate.mask, .displaced = candidate.displaced, .slots = slots };
            len += @intFromBool(slots != 0);
        }
        return out[0..len];
    }
};

pub const LetterSpread = struct {
    groups: LetterGroups,
    known: std.HashMapUnmanaged(u64, [2]u32, KeyContext, std.hash_map.default_max_load_percentage) = .empty,
    deltas: std.ArrayList(DeltaForms) = .empty,

    const DeltaForms = struct { delta: i128, forms: u128 };

    const KeyContext = struct {
        pub fn hash(_: KeyContext, key: u64) u64 {
            return (key ^ (key >> 29)) *% 0x9e3779b97f4a7c15;
        }
        pub fn eql(_: KeyContext, a: u64, b: u64) bool {
            return a == b;
        }
    };
    const MAX_DELTAS = 1 << 16;
    const ORIGIN: i128 = 1 << 63;

    pub fn of(plan: *const Plan) LetterSpread {
        return .{ .groups = .of(plan) };
    }

    pub fn deinit(self: *LetterSpread, allocator: std.mem.Allocator) void {
        self.known.deinit(allocator);
        self.deltas.deinit(allocator);
    }

    pub fn spread(self: *LetterSpread, allocator: std.mem.Allocator, placer: *Placer, residues: []const u8, base: mass.Mass, min: mass.Mass, max: mass.Mass, sink: anytype) !?u64 {
        const groups = &self.groups;
        var letters: [26]u32 = @splat(0);
        if (groups.count > 4) return spreadCounted(placer, groups, residues, &letters, base, min, max, sink);
        const Lanes = @Vector(16, u8);
        const whole = residues.len & ~@as(usize, 15);
        const tail = shortLanes(residues[whole..]);
        var key: u64 = 0;
        for (groups.letters[0..groups.count], 0..) |members, at| {
            var slots: u64 = 0;
            var each = members;
            while (each != 0) : (each &= each - 1) {
                const letter: Lanes = @splat(@as(u8, 'A') + @ctz(each));
                var chunk: usize = 0;
                while (chunk < whole) : (chunk += 16) slots += @popCount(@as(u16, @bitCast(@as(Lanes, residues[chunk..][0..16].*) == letter)));
                slots += @popCount(@as(u16, @bitCast(tail == letter)));
            }
            if (slots >= 1 << 16) return spreadCounted(placer, groups, residues, &letters, base, min, max, sink);
            key |= slots << @intCast(16 * at);
        }
        const found = self.known.get(key) orelse found: {
            if (self.deltas.items.len >= MAX_DELTAS) {
                _ = try spreadCounted(placer, groups, residues, &letters, base, min, max, sink);
                return key;
            }
            const first = self.deltas.items.len;
            const Collect = struct {
                list: *std.ArrayList(DeltaForms),
                allocator: std.mem.Allocator,
                pub fn add(collect: @This(), reached: u64, forms: u128) !void {
                    try collect.list.append(collect.allocator, .{ .delta = @as(i128, reached) - ORIGIN, .forms = forms });
                }
            };
            for (residues) |letter| letters[letter - 'A'] += 1;
            var batches: [26]Placer.Batch = undefined;
            const made = groups.batches(&letters, &batches);
            const collect = Collect{ .list = &self.deltas, .allocator = allocator };
            if (made.len == 0) try collect.add(@intCast(ORIGIN), 1) else try placer.spreadWalk(made, made[0].mask, made[0].slots, placer.plan.max_variable, ORIGIN, 0, std.math.maxInt(mass.Mass), 1, collect);
            const range = [2]u32{ @intCast(first), @intCast(self.deltas.items.len - first) };
            try self.known.put(allocator, key, range);
            break :found range;
        };
        for (self.deltas.items[found[0]..][0..found[1]]) |leaf| {
            const reached = @as(i128, base) + leaf.delta;
            if (reached > 0 and reached >= min and reached <= max) try sink.add(@intCast(reached), leaf.forms);
        }
        return key;
    }

    inline fn shortLanes(bytes: []const u8) @Vector(16, u8) {
        const n = bytes.len;
        std.debug.assert(n < 16);
        var low: u64 = 0;
        var high: u64 = 0;
        if (n >= 8) {
            low = std.mem.readInt(u64, bytes[0..8], .little);
            if (n > 8) high = std.mem.readInt(u64, bytes[n - 8 ..][0..8], .little) >> @intCast(8 * (16 - n));
        } else if (n >= 4) {
            const last: u64 = std.mem.readInt(u32, bytes[n - 4 ..][0..4], .little);
            low = std.mem.readInt(u32, bytes[0..4], .little) | (last >> @intCast(8 * (8 - n))) << 32;
        } else if (n > 0) {
            low = @as(u64, bytes[0]) | @as(u64, bytes[n / 2]) << @intCast(8 * (n / 2)) | @as(u64, bytes[n - 1]) << @intCast(8 * (n - 1));
        }
        return @bitCast([2]u64{ low, high });
    }

    fn spreadCounted(placer: *Placer, groups: *const LetterGroups, residues: []const u8, letters: *[26]u32, base: mass.Mass, min: mass.Mass, max: mass.Mass, sink: anytype) !?u64 {
        @memset(letters, 0);
        for (residues) |letter| letters[letter - 'A'] += 1;
        try placer.spreadLetters(groups, letters, base, min, max, sink);
        return null;
    }
};

pub const Mark = struct { slot: u16, id: Id };

pub fn marksBound(len: usize) usize {
    return len + 2;
}

pub const Marks = struct {
    placement: *const Placement,
    fixed: FixedScan,
    next_fixed: ?Mark,
    at: usize = 0,

    pub fn init(plan: *const Plan, residues: []const u8, placement: *const Placement) Marks {
        var fixed = FixedScan{ .plan = plan, .residues = residues };
        const first = fixed.nextMark();
        return .{ .placement = placement, .fixed = fixed, .next_fixed = first };
    }

    pub fn next(self: *Marks) ?Mark {
        const placed: ?Mark = if (self.at < self.placement.len) .{ .slot = self.placement.slots[self.at], .id = self.placement.ids[self.at] } else null;
        if (self.next_fixed) |fixed| {
            if (placed == null or fixed.slot < placed.?.slot) {
                self.next_fixed = self.fixed.nextMark();
                return fixed;
            }
            if (fixed.slot == placed.?.slot) self.next_fixed = self.fixed.nextMark();
        }
        self.at += @intFromBool(placed != null);
        return placed;
    }
};

const SliceSink = struct {
    out: []u8,
    at: usize = 0,

    inline fn writeAll(self: *SliceSink, bytes: []const u8) error{}!void {
        tsv.copyShort(self.out[self.at..][0..bytes.len], bytes);
        self.at += bytes.len;
    }

    inline fn writeByte(self: *SliceSink, byte: u8) error{}!void {
        self.out[self.at] = byte;
        self.at += 1;
    }
};

inline fn render(sink: anytype, plan: *const Plan, residues: []const u8, placement: *const Placement, fixed_source: anytype) !void {
    const slots = placement.slots[0..placement.len];
    var fixed = fixed_source;
    var next_fixed = fixed.next();
    var mark: usize = 0;
    var written: usize = 0;
    while (true) {
        const mark_slot: usize = if (mark < slots.len) slots[mark] else std.math.maxInt(usize);
        if (mark_slot <= next_fixed.slot) {
            if (mark == slots.len) break;
            try renderMark(sink, residues, &written, mark_slot, plan.term(placement.ids[mark]));
            mark += 1;
            if (mark_slot == next_fixed.slot) next_fixed = fixed.next();
        } else {
            try renderMark(sink, residues, &written, next_fixed.slot, next_fixed.term);
            next_fixed = fixed.next();
        }
    }
    try sink.writeAll(residues[written..]);
}

const FixedMark = struct { slot: usize, term: []const u8 };

const NO_FIXED = FixedMark{ .slot = std.math.maxInt(usize), .term = "" };

const FixedList = struct {
    plan: *const Plan,
    sequence: []const u8,
    positions: []const u32,
    start: usize,
    at: usize = 0,

    inline fn next(self: *FixedList) FixedMark {
        if (self.at == self.positions.len) return NO_FIXED;
        self.at += 1;
        const position = self.positions[self.at - 1];
        return .{ .slot = position - self.start + 1, .term = self.plan.term(.fixed(self.plan.fixed_residue[0][self.sequence[position] - 'A'] - 1)) };
    }
};

const FixedScan = struct {
    plan: *const Plan,
    residues: []const u8,
    chunk: usize = 0,
    hits: u16 = 0,

    inline fn next(self: *FixedScan) FixedMark {
        const hit = self.nextMark() orelse return NO_FIXED;
        return .{ .slot = hit.slot, .term = self.plan.term(hit.id) };
    }

    inline fn nextMark(self: *FixedScan) ?Mark {
        while (self.hits == 0) {
            if (self.chunk >= self.residues.len) return null;
            self.hits = fixedHits(self.plan, self.residues, self.chunk);
            self.chunk += 16;
        }
        const slot = self.chunk - 16 + @ctz(self.hits) + 1;
        self.hits &= self.hits - 1;
        return .{ .slot = @intCast(slot), .id = .fixed(self.plan.fixed_residue[0][self.residues[slot - 1] - 'A'] - 1) };
    }
};

inline fn fixedHits(plan: *const Plan, residues: []const u8, start: usize) u16 {
    if (plan.fixed_letter_count == 0) return 0;
    var padded: [16]u8 = @splat(0);
    const count = @min(16, residues.len - start);
    tsv.copyShort(padded[0..count], residues[start..][0..count]);
    const block: @Vector(16, u8) = padded;
    var hits: u16 = 0;
    for (plan.fixed_letters[0..plan.fixed_letter_count]) |letter| {
        hits |= @bitCast(block == @as(@Vector(16, u8), @splat(letter)));
    }
    return hits;
}

inline fn renderMark(sink: anytype, peptide: []const u8, written: *usize, slot: usize, term: []const u8) !void {
    if (slot == 0) {
        try sink.writeByte('[');
        try sink.writeAll(term);
        return sink.writeAll("]-");
    }
    const end = @min(slot, peptide.len);
    try sink.writeAll(peptide[written.*..end]);
    written.* = end;
    if (slot == peptide.len + 1) try sink.writeAll("-[") else try sink.writeByte('[');
    try sink.writeAll(term);
    try sink.writeByte(']');
}

inline fn binomialSum(comptime T: type, n: T, limit: usize) T {
    switch (limit) {
        inline 0...MAX_VARIABLE_LIMIT => |top| {
            var total: T = 1;
            var term: T = 1;
            inline for (1..top + 1) |k| {
                term = term *% (n -% (k - 1)) / k;
                total +%= term;
            }
            return total;
        },
        else => unreachable,
    }
}

inline fn elementary(comptime T: type, comptime limit: usize, power: [MAX_VARIABLE_LIMIT]u64) ?[limit + 1]T {
    const S = if (T == u64) i128 else i256;
    var e: [limit + 1]S = undefined;
    e[0] = 1;
    inline for (1..limit + 1) |k| {
        var sum: S = 0;
        inline for (1..k + 1) |i| {
            const term = e[k - i] * @as(S, power[i - 1]);
            sum = if (i % 2 == 1) sum + term else sum - term;
        }
        e[k] = @divExact(sum, k);
    }
    var result: [limit + 1]T = undefined;
    inline for (&result, e) |*slot, value| slot.* = std.math.cast(T, value) orelse return null;
    return result;
}

const SHORT_SPAN = 4096;

// --- The mods job ---

pub const DEFAULT_TOLERANCE: mass.Mass = 10_000_000;

pub fn writeTable(writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try writer.writeAll("accession\tname\tdelta\tunimod_delta\tformula\tunimod_sites\n");
    for (0..UNIMOD_LEN) |index| {
        const record: Record = @enumFromInt(index);
        try writer.print("{d}\t{s}\t", .{ record.accession(), record.name() });
        try mass.formatDelta(record.delta(), writer);
        try writer.print("\t{s}\t", .{record.tabulated()});
        try record.writeFormula(writer);
        try writer.writeByte('\t');
        try writeSites(record, writer);
        try writer.writeByte('\n');
    }
}

pub fn writeExplanation(writer: *std.Io.Writer, text: []const u8) (DeclarationError || std.Io.Writer.Error)!void {
    const is_declaration = text.len > 0 and text[0] == '[';
    const declaration = if (is_declaration) try parseDeclaration(text) else null;
    const term = if (declaration) |parsed| parsed.term else try resolve(text);
    try writer.print("term: {s}\n", .{term.text});
    if (term.record) |record| {
        try writer.print("accession: {d}\nname: {s}\n", .{ record.accession(), record.name() });
    }
    try writer.writeAll("delta: ");
    try mass.formatDelta(term.delta, writer);
    try writer.writeByte('\n');
    if (term.record) |record| {
        try writer.print("unimod_delta: {s}\nformula: ", .{record.tabulated()});
        try record.writeFormula(writer);
        try writer.writeAll("\nunimod_sites: ");
        try writeSites(record, writer);
        try writer.writeByte('\n');
    } else if (std.mem.startsWith(u8, term.text, "Formula:")) {
        try writer.print("formula: {s}\n", .{term.text["Formula:".len..]});
    }
    const parsed = declaration orelse return;
    try writer.print("positions: {s}\n", .{parsed.positions});
    if (parsed.cap) |cap| try writer.print("cap: {d}\n", .{cap});
    if (parsed.withinUnimodSites()) |within| try writer.print("within_unimod_sites: {}\n", .{within});
}

pub fn writeMatches(allocator: std.mem.Allocator, writer: *std.Io.Writer, target: mass.Delta, tolerance: mass.Mass, pairs: bool) (std.mem.Allocator.Error || std.Io.Writer.Error)!void {
    var found = try MassMatches.find(allocator, target, tolerance, pairs);
    defer found.deinit(allocator);
    try writer.writeAll("error\tdelta\taccessions\tnames\n");
    for (found.matches.items) |match| {
        try mass.formatDelta(match.error_nda, writer);
        try writer.writeByte('\t');
        try mass.formatDelta(match.error_nda + target, writer);
        try writer.print("\t{d}", .{match.first.accession()});
        if (match.second) |second| try writer.print("+{d}", .{second.accession()});
        try writer.print("\t{s}", .{match.first.name()});
        if (match.second) |second| try writer.print("+{s}", .{second.name()});
        try writer.writeByte('\n');
    }
}

fn writeSites(record: Record, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    for (record.sites(), 0..) |site, at| {
        if (at > 0) try writer.writeByte(',');
        try writeSite(site, writer);
    }
}

// --- Tests ---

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
    for (0..UNIMOD_LEN) |first| {
        for (first + 1..UNIMOD_LEN) |second| {
            const a: Record = @enumFromInt(first);
            const b: Record = @enumFromInt(second);
            try std.testing.expect(!std.ascii.eqlIgnoreCase(a.name(), b.name()));
        }
    }
    for (UNIMOD_ACCESSIONS[1..], UNIMOD_ACCESSIONS[0 .. UNIMOD_LEN - 1]) |current, previous| try std.testing.expect(previous < current);
    try std.testing.expectEqual(@as(usize, 1560), UNIMOD_LEN);
}

test "[unit] - [unimod]: the record site lists hold 2826 sites in all" {
    var sites: usize = 0;
    for (0..UNIMOD_LEN) |index| sites += @as(Record, @enumFromInt(index)).sites().len;
    try std.testing.expectEqual(@as(usize, 2826), sites);
}

test "[failure] - [unimod]: a tolerance past 2^63 - 1 nDa searches as that tolerance" {
    for ([_]Delta{ std.math.minInt(Delta), 0, std.math.maxInt(Delta) }) |target| {
        var found = try MassMatches.find(std.testing.allocator, target, std.math.maxInt(u64), true);
        defer found.deinit(std.testing.allocator);
        var capped = try MassMatches.find(std.testing.allocator, target, std.math.maxInt(Delta), true);
        defer capped.deinit(std.testing.allocator);
        try std.testing.expectEqual(capped.matches.items.len, found.matches.items.len);
        for (found.matches.items) |match| {
            const sum = @as(i128, match.first.delta()) + (if (match.second) |s| s.delta() else 0);
            try std.testing.expectEqual(sum - target, match.error_nda);
        }
    }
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

test "[unit] - [declarations]: ProForma 2.1 global-modification forms, and failures" {
    const oxidation = try parseDeclaration("[Oxidation]@M");
    try std.testing.expectEqualStrings("Oxidation", oxidation.term.text);
    try std.testing.expectEqual(@as(u16, 35), oxidation.term.record.?.accession());
    try std.testing.expectEqual(null, oxidation.cap);
    const capped = try parseDeclaration("[Phospho]@S,T,Y^2");
    try std.testing.expectEqual(@as(?u8, 2), capped.cap);
    try std.testing.expectEqual(@as(usize, 3), capped.sites().len);
    try std.testing.expectEqual(@as(?u8, 5), (try parseDeclaration("[Oxidation]@M^5")).cap);
    try std.testing.expectEqualSlices(Site, &.{.{ .position = .anywhere, .residue = 'M' }}, oxidation.sites());

    const tmt = try parseDeclaration("[UNIMOD:2016]@K,N-term");
    try std.testing.expectEqual(@as(Delta, 304_207_145_303), tmt.term.delta);
    try std.testing.expectEqual(Site{ .position = .n_term }, tmt.sites()[1]);

    const pyro = try parseDeclaration("[U:Gln->pyro-Glu]@N-term:Q");
    try std.testing.expectEqual(Site{ .position = .n_term, .residue = 'Q' }, pyro.sites()[0]);
    const acetyl = try parseDeclaration("[Acetyl]@Protein-N-term,Protein-C-term:K");
    try std.testing.expectEqual(Site{ .position = .protein_n_term }, acetyl.sites()[0]);
    try std.testing.expectEqual(Site{ .position = .protein_c_term, .residue = 'K' }, acetyl.sites()[1]);

    try std.testing.expectEqual(@as(Delta, 57_021_463_719), (try parseDeclaration("[Formula:C2H3NO]@C")).term.delta);
    try std.testing.expectEqual(@as(Delta, 18_025_433_739), (try parseDeclaration("[Formula:[13C2][12C-2]H2N]@K")).term.delta);
    try std.testing.expectEqual(@as(Delta, -18_010_565_000), (try parseDeclaration("[-18.010565]@C-term")).term.delta);
    try std.testing.expectEqualStrings("Xlink:DTSSP[88]", (try parseDeclaration("[Xlink:DTSSP[88]]@K")).term.text);

    const unknown = [_][]const u8{ "[Oxidised]@M", "[UNIMOD:14]@M", "[UNIMOD:99999]@M" };
    for (unknown) |text| try std.testing.expectError(error.UnknownModification, parseDeclaration(text));
    const invalid = [_][]const u8{
        "",                  "Oxidation@M",        "[Oxidation]",     "[Oxidation]@",       "[Oxidation]M",
        "[Oxidation]@m",     "[Oxidation]@X",      "[Oxidation]@B",   "[Oxidation]@MM",     "[+1.2.3]@M",
        "[Oxidation]@M,",    "[]@M",               "[+1e3]@M",        "[Oxidation]@n-term", "[Acetyl]@N-term:",
        "[Acetyl]@N-term:X", "[Acetyl]@Protein-N", "[Oxidation@M",    "[[Oxidation]@M",     "[+]@M",
        "[+.5]@M",           "[Oxidation]@M^",     "[Oxidation]@M^x", "[Oxidation]@M^+1",   "[Oxidation]@^1",
        "[Oxidation]@M^1^1", "[Oxidation]@M^0_2",  "[+1.]@M",
    };
    for (invalid) |text| try std.testing.expectError(error.InvalidModification, parseDeclaration(text));
    for ([_][]const u8{ "[UNIMOD:x]@M", "[UNIMOD:3_5]@M", "[UNIMOD:+35]@M", "[UNIMOD:]@M" }) |text| try std.testing.expectError(error.InvalidAccession, parseDeclaration(text));
    try std.testing.expectError(error.InvalidComposition, parseDeclaration("[Formula:Xx]@M"));
    for ([_][]const u8{ "[Oxidation]@M,M", "[Acetyl]@N-term,K,N-term" }) |text| try std.testing.expectError(error.RepeatedPosition, parseDeclaration(text));
    for ([_][]const u8{ "[Oxidation]@M^0", "[Oxidation]@M^6", "[Oxidation]@M^255" }) |text| try std.testing.expectError(error.InvalidCap, parseDeclaration(text));
    for ([_][]const u8{ "[+1.0000000001]@M", "[-0.0000000000]@M" }) |text| try std.testing.expectError(error.InvalidDelta, parseDeclaration(text));
    for ([_][]const u8{ "[+576460753]@M", "[-9999999999]@M", "[+99999999999999999999.5]@M" }) |text| try std.testing.expectError(error.DeltaTooLarge, parseDeclaration(text));
}

test "[edge] - [declarations]: one declaration lists every position the grammar allows, each once" {
    var buffer: [2048]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writer.writeAll("[Oxidation]@");
    const ends = [_][]const u8{ "N-term", "C-term", "Protein-N-term", "Protein-C-term" };
    for (ends) |end| try writer.print("{s},", .{end});
    for ('A'..'Z' + 1) |letter| {
        if (!hasMass(@intCast(letter))) continue;
        try writer.print("{c},", .{@as(u8, @intCast(letter))});
        for (ends) |end| try writer.print("{s}:{c},", .{ end, @as(u8, @intCast(letter)) });
    }
    const every = writer.buffered()[0 .. writer.buffered().len - 1];
    try std.testing.expectEqual(114, MAX_SITES);
    try std.testing.expectEqual(MAX_SITES, (try parseDeclaration(every)).sites().len);
    var plan = Plan{};
    try plan.add(.variable, every);
    var repeated: [2048]u8 = undefined;
    try std.testing.expectError(error.RepeatedPosition, parseDeclaration(try std.fmt.bufPrint(&repeated, "{s},Protein-C-term:Y", .{every})));
}

test "[failure] - [counting]: the prefix-sum counter is made only for plans it counts exactly" {
    var plain = Plan{};
    try plain.add(.variable, "[Oxidation]@M^2");
    try plain.finish(2, false);
    try std.testing.expect(Counter.init(std.testing.allocator, &plain, 1) != null);
    var capped = Plan{};
    try capped.add(.variable, "[Oxidation]@M^1");
    try capped.finish(2, false);
    try std.testing.expect(Counter.init(std.testing.allocator, &capped, 1) == null);
    var light = Plan{};
    try light.add(.variable, "[-500]@N-term");
    try light.finish(1, false);
    try std.testing.expect(Counter.init(std.testing.allocator, &light, 1) == null);
    try std.testing.expect(Counter.init(std.testing.allocator, &light, 10) != null);
}

test "[edge] - [plans]: a modification's delta is refused past a sixteenth of the delta range, so no placement's sum overflows" {
    var plan = Plan{};
    var text: [64]u8 = undefined;
    const largest = MAX_DELTA / mass.PER_DALTON;
    try plan.add(.variable, try std.fmt.bufPrint(&text, "[+{d}]@M", .{largest}));
    try plan.add(.variable, try std.fmt.bufPrint(&text, "[-{d}]@W", .{largest}));
    try std.testing.expectError(error.DeltaTooLarge, plan.add(.variable, try std.fmt.bufPrint(&text, "[+{d}]@S", .{largest + 1})));
    try std.testing.expectError(error.DeltaTooLarge, plan.add(.fixed, try std.fmt.bufPrint(&text, "[-{d}]@C", .{largest + 1})));
    var formula: [64]u8 = undefined;
    try std.testing.expectError(error.DeltaTooLarge, plan.add(.variable, try std.fmt.bufPrint(&formula, "[Formula:C{d}]@S", .{largest / 12 + 1})));
    var nanodalton = Plan{};
    try nanodalton.add(.variable, "[+576460752.303423487]@M");
    var past = Plan{};
    try std.testing.expectError(error.DeltaTooLarge, past.add(.variable, "[+576460752.303423488]@M"));
}

test "[edge] - [plans]: declarations past the plan's text are refused as text, not as a count" {
    var plan = Plan{};
    var text: [600]u8 = undefined;
    var added: usize = 0;
    while (true) : (added += 1) {
        var fill: std.Io.Writer = .fixed(&text);
        try fill.print("[Formula:C{d}", .{added + 1});
        for (0..120) |_| try fill.writeAll("H1");
        try fill.writeAll("]@S");
        plan.add(.variable, fill.buffered()) catch |err| {
            try std.testing.expectEqual(error.ModificationTextTooLong, err);
            break;
        };
    }
    try std.testing.expect(added < MAX_DECLARATIONS);
    try std.testing.expectEqual(@as(u8, @intCast(added)), plan.variable_count);
}

test "[unit] - [plans]: queries give each id's term, delta, cap, and record" {
    var plan = Plan{};
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try plan.add(.fixed, "[TMT6plex]@N-term");
    try plan.add(.variable, "[Oxidation]@M^1");
    try plan.add(.variable, "[Acetyl]@Protein-N-term,K");
    try plan.finish(2, false);
    const oxidation = plan.modification(.variable(0));
    try std.testing.expectEqualStrings("Oxidation", oxidation.term);
    try std.testing.expectEqual(byName("Oxidation").?.delta(), oxidation.delta);
    try std.testing.expectEqual(@as(?u8, 1), oxidation.cap);
    try std.testing.expectEqual(byName("Oxidation").?, oxidation.record.?);
    try std.testing.expectEqualStrings("TMT6plex", plan.modification(.fixed(1)).term);
    try std.testing.expectEqual(null, plan.modification(.fixed(0)).cap);
    const ends = plan.usesProteinEnds();
    try std.testing.expect(ends.n and !ends.c);
    var amidated = Plan{};
    try amidated.add(.variable, "[Amidated]@Protein-C-term:K");
    try amidated.finish(1, false);
    try std.testing.expect(!amidated.usesProteinEnds().n and amidated.usesProteinEnds().c);
}

test "[failure] - [placements]: a visitor's error leaves the next walk's caps intact" {
    var plan = Plan{};
    try plan.add(.variable, "[Oxidation]@M^1");
    try plan.add(.variable, "[Phospho]@S");
    try plan.finish(2, false);
    var placer = Placer.init(std.testing.allocator, &plan);
    defer placer.deinit();
    try placer.prepare("MMSS");
    try placer.select(.{ .start = 0, .end = 4, .protein_n = true, .protein_c = true });
    const Stop = struct {
        left: usize,
        pub fn form(self: *@This(), _: *Placer, _: Delta) error{Stop}!void {
            if (self.left == 0) return error.Stop;
            self.left -= 1;
        }
    };
    var stop = Stop{ .left = 2 };
    try std.testing.expectError(error.Stop, placer.forEach(&stop));
    const Count = struct {
        forms: usize = 0,
        pub fn form(self: *@This(), _: *Placer, _: Delta) error{}!void {
            self.forms += 1;
        }
    };
    var counted = Count{};
    try placer.forEach(&counted);
    try std.testing.expectEqual(10, counted.forms);
}

test "[failure] - [plans]: one modification is declared once per kind, under any name and on any positions" {
    var plan = Plan{};
    try plan.add(.variable, "[Oxidation]@M^1");
    for ([_][]const u8{ "[UNIMOD:35]@M", "[Oxidation]@N-term:M^1", "[Oxidation]@W^1", "[U:oxidation]@W" }) |text| {
        try std.testing.expectError(error.RepeatedModification, plan.add(.variable, text));
    }
    try plan.add(.variable, "[Acetyl]@N-term");
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Acetyl]@Protein-N-term"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Acetyl]@C-term"));
    try plan.add(.variable, "[+15.994915]@M");
    try plan.add(.variable, "[Formula:O]@M");
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try plan.add(.variable, "[Carbamidomethyl]@N-term");
    try std.testing.expectError(error.RepeatedModification, plan.add(.fixed, "[UNIMOD:4]@K"));
    try std.testing.expectEqual(@as(u8, 5), plan.variable_count);
}

test "[failure] - [plans]: conflicting, repeated, and capped fixed modifications are refused" {
    var plan = Plan{};
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Formula:C2H3NO]@C"));
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Acetyl]@N-term:C"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Carbamidomethyl]@C"));
    try std.testing.expectError(error.CappedFixedModification, plan.add(.fixed, "[Oxidation]@M^1"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[UNIMOD:4]@C"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Carbamidomethyl]@C-term:C"));
    try plan.add(.variable, "[Oxidation]@C,M");
    try plan.add(.fixed, "[TMT6plex]@N-term");
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Acetyl]@Protein-N-term"));
    try plan.add(.variable, "[Acetyl]@Protein-N-term^1");
    try std.testing.expectError(error.InvalidVariableLimit, plan.setMaxVariable(6));
    try std.testing.expectEqual(@as(u8, 2), plan.fixed_count);
    try std.testing.expectEqual(@as(u8, 2), plan.variable_count);
    try plan.setMaxVariable(1);
    try std.testing.expect(!plan.capped);
    try plan.setMaxVariable(2);
    try std.testing.expect(plan.capped);
    try std.testing.expect(!plan.onlyResidueFixed());
    var residue_only = Plan{};
    try residue_only.add(.fixed, "[Carbamidomethyl]@C");
    try std.testing.expect(residue_only.onlyResidueFixed());
    var heavy = Plan{};
    try heavy.add(.fixed, "[-100]@G");
    try std.testing.expectError(error.ResidueWithoutMass, heavy.checkResidues());
    try std.testing.expectEqualStrings("[-100]@G", heavy.residueWithoutMass().?);
    try std.testing.expectError(error.ResidueWithoutMass, heavy.residueMasses());
    var to_zero = Plan{};
    try to_zero.add(.fixed, "[-57.021463719]@G");
    try std.testing.expectError(error.ResidueWithoutMass, to_zero.checkResidues());
    var to_one = Plan{};
    try to_one.add(.fixed, "[-57.021463718]@G");
    try to_one.checkResidues();
    try std.testing.expectEqual(@as(mass.Mass, 1), (try to_one.residueMasses()).of('G'));
    var terminal = Plan{};
    try terminal.add(.fixed, "[-200]@N-term:G");
    try std.testing.expectEqualStrings("[-200]@N-term:G", terminal.residueWithoutMass().?);
    var both_ends = Plan{};
    try std.testing.expectError(error.ConflictingFixedModifications, both_ends.add(.fixed, "[-40]@N-term:G,C-term:G"));
    var ends = Plan{};
    try ends.add(.fixed, "[-40]@N-term:G");
    try std.testing.expectError(error.RepeatedModification, ends.add(.fixed, "[-40]@C-term:G"));
    try std.testing.expectError(error.ConflictingFixedModifications, ends.add(.fixed, "[-41]@C-term:G"));
}

test "[unit] - [declarations]: forms have a mass unless the modifications can take it all away" {
    const cases = [_]struct { declarations: []const struct { Kind, []const u8 }, max_variable: u8, min_len: usize, has_mass: bool }{
        .{ .declarations = &.{.{ .variable, "[Oxidation]@M" }}, .max_variable = 3, .min_len = 1, .has_mass = true },
        .{ .declarations = &.{.{ .variable, "[Gln->pyro-Glu]@N-term:Q" }}, .max_variable = 2, .min_len = 1, .has_mass = true },
        .{ .declarations = &.{.{ .variable, "[-150]@C-term" }}, .max_variable = 1, .min_len = 1, .has_mass = false },
        .{ .declarations = &.{.{ .variable, "[-150]@C-term" }}, .max_variable = 1, .min_len = 3, .has_mass = true },
        .{ .declarations = &.{.{ .fixed, "[-40]@N-term,N-term:G,C-term,C-term:A" }}, .max_variable = 0, .min_len = 2, .has_mass = false },
        .{ .declarations = &.{.{ .fixed, "[-40]@N-term,N-term:G,C-term,C-term:A" }}, .max_variable = 0, .min_len = 3, .has_mass = true },
    };
    for (cases) |case| {
        var plan = Plan{};
        for (case.declarations) |declaration| try plan.add(declaration[0], declaration[1]);
        if (case.max_variable > 0) try plan.setMaxVariable(case.max_variable);
        try std.testing.expectEqual(case.has_mass, plan.formsHaveMass(case.min_len));
    }
}

test "[unit] - [unimod]: sites cover the positions Unimod lists, and the narrower ones within them" {
    const oxidation = byName("Oxidation").?;
    try std.testing.expect(siteCovers(oxidation, .{ .position = .anywhere, .residue = 'M' }));
    try std.testing.expect(siteCovers(oxidation, .{ .position = .n_term, .residue = 'M' }));
    try std.testing.expect(siteCovers(oxidation, .{ .position = .protein_c_term, .residue = 'M' }));
    try std.testing.expect(!siteCovers(oxidation, .{ .position = .anywhere, .residue = 'A' }));
    try std.testing.expect(!siteCovers(oxidation, .{ .position = .n_term }));
    try std.testing.expect(siteCovers(oxidation, .{ .position = .c_term, .residue = 'G' }));
    try std.testing.expect(siteCovers(oxidation, .{ .position = .protein_c_term, .residue = 'G' }));
    try std.testing.expect(!siteCovers(oxidation, .{ .position = .anywhere, .residue = 'G' }));
    try std.testing.expect(!siteCovers(oxidation, .{ .position = .n_term, .residue = 'G' }));
    const acetyl = byName("Acetyl").?;
    try std.testing.expect(siteCovers(acetyl, .{ .position = .n_term }));
    try std.testing.expect(siteCovers(acetyl, .{ .position = .protein_n_term }));
    try std.testing.expect(!siteCovers(acetyl, .{ .position = .c_term }));
    const pyro = byName("Gln->pyro-Glu").?;
    try std.testing.expect(siteCovers(pyro, .{ .position = .n_term, .residue = 'Q' }));
    try std.testing.expect(siteCovers(pyro, .{ .position = .protein_n_term, .residue = 'Q' }));
    try std.testing.expect(!siteCovers(pyro, .{ .position = .anywhere, .residue = 'Q' }));
    try std.testing.expect(!covers(.{ .position = .protein_n_term }, .{ .position = .n_term }));
    try std.testing.expect(!covers(.{ .position = .protein_c_term }, .{ .position = .c_term }));
    try std.testing.expect(!covers(.{ .position = .protein_n_term, .residue = 'G' }, .{ .position = .n_term, .residue = 'G' }));
    try std.testing.expect(!covers(.{ .position = .protein_c_term, .residue = 'G' }, .{ .position = .c_term, .residue = 'G' }));

    var plan = Plan{};
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try plan.add(.variable, "[Formula:O]@P");
    try plan.add(.variable, "[Phospho]@S,T,Y");
    try std.testing.expectEqual(@as(?[]const u8, null), plan.outsideUnimodSites());
    try plan.add(.variable, "[Oxidation]@G");
    try std.testing.expectEqualStrings("[Oxidation]@G", plan.outsideUnimodSites().?);
}

test "[unit] - [unimod]: formulas and sites are written so they parse back" {
    var buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try byName("TMTpro").?.writeFormula(&writer);
    try std.testing.expectEqualStrings("H25C8[13C7]N[15N2]O3", writer.buffered());
    for (0..UNIMOD_LEN) |index| {
        const record: Record = @enumFromInt(index);
        writer = std.Io.Writer.fixed(&buffer);
        try record.writeFormula(&writer);
        const parsed = mass.formulaDelta(writer.buffered()) catch {
            try std.testing.expectEqual(@as(usize, 0), writer.buffered().len);
            continue;
        };
        try std.testing.expectEqual(record.delta(), parsed);
        for (record.sites()) |site| {
            writer = std.Io.Writer.fixed(&buffer);
            try writeSite(site, &writer);
            _ = try parsePosition(writer.buffered());
        }
    }
    writer = std.Io.Writer.fixed(&buffer);
    try writeSite(.{ .residue = 'Q', .position = .n_term }, &writer);
    try std.testing.expectEqualStrings("N-term:Q", writer.buffered());
}

test "[unit] - [unimod]: a terminal group Unimod lists at position Anywhere is at any terminus" {
    const biotin_n = byAccession(1251).?;
    try std.testing.expect(siteCovers(biotin_n, .{ .position = .n_term }));
    try std.testing.expect(siteCovers(biotin_n, .{ .position = .protein_n_term }));
    try std.testing.expect(!siteCovers(biotin_n, .{ .position = .c_term }));
    const biotin_c = byAccession(811).?;
    try std.testing.expect(siteCovers(biotin_c, .{ .position = .c_term }));
    try std.testing.expect(siteCovers(biotin_c, .{ .position = .protein_c_term }));
}

test "[unit] - [unimod]: a record that lists one terminus writes it there and covers no other end" {
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const methyl = byAccession(298).?;
    try writeSites(methyl, &writer);
    try std.testing.expectEqualStrings("C-term,D,E,K,R", writer.buffered());
    try std.testing.expect(siteCovers(methyl, .{ .position = .c_term }));
    try std.testing.expect(!siteCovers(methyl, .{ .position = .n_term }));
    try std.testing.expect(!siteCovers(methyl, .{ .position = .protein_n_term }));

    writer = std.Io.Writer.fixed(&buffer);
    const biotin_h = byAccession(1252).?;
    try writeSites(biotin_h, &writer);
    try std.testing.expectEqualStrings("N-term", writer.buffered());
    try std.testing.expect(siteCovers(biotin_h, .{ .position = .n_term }));
    try std.testing.expect(!siteCovers(biotin_h, .{ .position = .c_term }));
    try std.testing.expect(!siteCovers(biotin_h, .{ .position = .protein_c_term }));

    writer = std.Io.Writer.fixed(&buffer);
    const methyl_13c = byAccession(2140).?;
    try writeSites(methyl_13c, &writer);
    try std.testing.expectEqualStrings("K,N-term", writer.buffered());
    try std.testing.expect(siteCovers(methyl_13c, .{ .position = .n_term }));
    try std.testing.expect(!siteCovers(methyl_13c, .{ .position = .c_term }));
    try std.testing.expect(!siteCovers(methyl_13c, .{ .position = .protein_c_term }));
}

test "[edge] - [placements]: counting within a window includes forms exactly at its bounds" {
    var plan = Plan{};
    try plan.add(.variable, "[Oxidation]@M");
    try plan.setMaxVariable(1);
    var placer = Placer.init(std.testing.allocator, &plan);
    defer placer.deinit();
    try placer.prepare("MK");
    try placer.select(.{ .start = 0, .end = 2, .protein_n = true, .protein_c = true });
    const base = mass.WATER + mass.Residues.standard().of('M') + mass.Residues.standard().of('K');
    const oxidized = base + @as(mass.Mass, @intCast(byName("Oxidation").?.delta()));
    try std.testing.expectEqual(@as(u64, 1), placer.countWithin(base, oxidized, oxidized + 1));
    try std.testing.expectEqual(@as(u64, 1), placer.countWithin(base, base - 1, base));
    try std.testing.expectEqual(@as(u64, 2), placer.countWithin(base, base, oxidized));
    try std.testing.expectEqual(@as(u64, 0), placer.countWithin(base, oxidized + 1, oxidized + 2));
    try std.testing.expectEqual(@as(u64, 0), placer.countWithin(base, 0, base - 1));
}

fn countByChoices(placer: *const Placer) u64 {
    std.debug.assert(!placer.plan.capped);
    var ways: [MAX_VARIABLE_LIMIT + 1]u64 = @splat(0);
    ways[0] = 1;
    const limit = placer.plan.max_variable;
    for (placer.candidates.items) |candidate| {
        const options: u64 = @popCount(candidate.mask);
        var k: usize = limit;
        while (k > 0) : (k -= 1) ways[k] +|= ways[k - 1] *| options;
    }
    var total: u64 = 0;
    for (ways[0 .. @as(usize, limit) + 1]) |value| total +|= value;
    return total;
}

test "[property] - [placements]: spans longer than the u64 path count the same in u128" {
    const allocator = std.testing.allocator;
    const plans = [_][]const []const u8{
        &.{"[Oxidation]@M"},
        &.{ "[Oxidation]@M", "[Acetyl]@Protein-N-term" },
        &.{ "[Phospho]@S,T,Y", "[Formyl]@S,K", "[Amidated]@C-term" },
    };
    var protein: [6000]u8 = undefined;
    var state: u64 = 3;
    for (&protein) |*letter| {
        state = state *% 6364136223846793005 +% 1442695040888963407;
        letter.* = "MSTKAGPE"[(state >> 33) % 8];
    }
    for (plans) |declarations| {
        for (0..MAX_VARIABLE_LIMIT + 1) |limit| {
            var plan = Plan{};
            for (declarations) |text| try plan.add(.variable, text);
            try plan.setMaxVariable(limit);
            var placer = Placer.init(allocator, &plan);
            defer placer.deinit();
            try placer.prepare(&protein);
            var counter = Counter.init(allocator, &plan, 1).?;
            defer counter.deinit();
            try counter.prepare(&protein);
            for ([_][2]usize{ .{ 0, 6000 }, .{ 17, 5000 }, .{ 900, 5000 } }) |bounds| {
                const span = ProteinSpan{ .start = bounds[0], .end = bounds[1], .protein_n = bounds[0] == 0, .protein_c = bounds[1] == protein.len };
                try placer.select(span);
                try std.testing.expectEqual(countByChoices(&placer), (try counter.countSpan(span)).peptidoforms);
            }
        }
    }
}

test "[unit] - [placements]: a peptide tail of 0 to 15 residues fills the first lanes and leaves the rest zero" {
    const source = "ABCDEFGHIJKLMNOP";
    for (0..16) |n| {
        const lanes: [16]u8 = LetterSpread.shortLanes(source[0..n]);
        var want: [16]u8 = @splat(0);
        @memcpy(want[0..n], source[0..n]);
        try std.testing.expectEqualSlices(u8, &want, &lanes);
    }
}

test "[property] - [placements]: a peptide's forms spread by mass are the forms its placements give, mass for mass" {
    const allocator = std.testing.allocator;
    const pool = [_]struct { Kind, []const u8 }{
        .{ .variable, "[Oxidation]@M" },             .{ .variable, "[Phospho]@S,T,Y^2" },
        .{ .variable, "[Acetyl]@Protein-N-term,K" }, .{ .variable, "[Gln->pyro-Glu]@N-term:Q" },
        .{ .variable, "[Amidated]@C-term" },         .{ .variable, "[Methylthio]@C" },
        .{ .fixed, "[Carbamidomethyl]@C" },          .{ .fixed, "[TMT6plex]@N-term" },
        .{ .fixed, "[Formyl]@Protein-N-term:M" },
    };
    var prng = std.Random.DefaultPrng.init(0x5eed);
    const random = prng.random();
    const five_groups = [_][]const u8{ "[Oxidation]@M", "[Phospho]@S", "[Deamidated]@N", "[Methyl]@E", "[Acetyl]@K" };
    for (0..300) |trial| {
        var plan = Plan{};
        if (trial % 10 == 1) {
            for (five_groups) |text| try plan.add(.variable, text);
        } else for (pool) |entry| {
            if (trial % 2 == 0 and std.mem.indexOf(u8, entry[1], "term") != null) continue;
            if (random.boolean()) plan.add(entry[0], entry[1]) catch {};
        }
        try plan.setMaxVariable(random.uintAtMost(usize, MAX_VARIABLE_LIMIT));
        var placer = Placer.init(allocator, &plan);
        defer placer.deinit();
        var remembered: LetterSpread = .of(&plan);
        defer remembered.deinit(allocator);
        const groups = LetterGroups.of(&plan);
        for (0..8) |_| {
            var peptide: [40]u8 = undefined;
            const len = random.intRangeAtMost(usize, 1, peptide.len);
            for (peptide[0..len]) |*letter| letter.* = "MSTKQCAGENP"[random.uintLessThan(usize, 11)];
            try placer.selectPeptide(peptide[0..len], random.boolean(), random.boolean());
            const base: mass.Mass = 1000 * mass.PER_DALTON;
            const min: mass.Mass = base - random.uintAtMost(u64, 200) * mass.PER_DALTON;
            const max: mass.Mass = base + random.uintAtMost(u64, 400) * mass.PER_DALTON;
            var placed = SpreadVisitor{ .base = base, .min = min, .max = max };
            defer placed.masses.deinit(allocator);
            try placer.forEach(&placed);
            var spread = SpreadVisitor{ .base = base, .min = min, .max = max };
            defer spread.masses.deinit(allocator);
            try placer.spreadWithin(base, min, max, &spread);
            try placed.expectSame(&spread);
            var total: u64 = 0;
            for (placed.masses.values()) |forms| total += @intCast(forms);
            try std.testing.expectEqual(total, try placer.countWithin(base, min, max));
            if (!plan.anywhereOnly()) continue;
            var letters: [26]u32 = @splat(0);
            for (peptide[0..len]) |letter| letters[letter - 'A'] += 1;
            var counted = SpreadVisitor{ .base = base, .min = min, .max = max };
            defer counted.masses.deinit(allocator);
            try placer.spreadLetters(&groups, &letters, base, min, max, &counted);
            try placed.expectSame(&counted);
            var again = SpreadVisitor{ .base = base, .min = min, .max = max };
            defer again.masses.deinit(allocator);
            const slots = try remembered.spread(allocator, &placer, peptide[0..len], base, min, max, &again);
            if (slots) |held| for (groups.letters[0..groups.count], 0..) |members, at| {
                var want: u64 = 0;
                var each = members;
                while (each != 0) : (each &= each - 1) want += letters[@ctz(each)];
                try std.testing.expectEqual(want, (held >> @intCast(16 * at)) & 0xffff);
            };
            try placed.expectSame(&again);
        }
    }
}

const SpreadVisitor = struct {
    masses: std.AutoArrayHashMapUnmanaged(u64, u128) = .empty,
    base: mass.Mass,
    min: mass.Mass,
    max: mass.Mass,

    pub fn form(self: *SpreadVisitor, _: *Placer, delta: Delta) !void {
        const reached = @as(i128, self.base) + delta;
        if (reached <= 0 or reached < self.min or reached > self.max) return;
        try self.add(@intCast(reached), 1);
    }

    pub fn add(self: *SpreadVisitor, form_mass: u64, forms: u128) !void {
        const entry = try self.masses.getOrPutValue(std.testing.allocator, form_mass, 0);
        entry.value_ptr.* += forms;
    }

    fn expectSame(self: *const SpreadVisitor, other: *const SpreadVisitor) !void {
        try std.testing.expectEqual(self.masses.count(), other.masses.count());
        for (self.masses.keys(), self.masses.values()) |key, forms| try std.testing.expectEqual(forms, other.masses.get(key) orelse return error.TestUnexpectedResult);
    }
};

test "[unit] - [mods job]: the default tolerance is 0.01 Da, inclusive" {
    try std.testing.expectEqual(try mass.parseDaltons("0.01"), DEFAULT_TOLERANCE);
    const oxidation = byName("Oxidation").?.delta();
    for ([_]mass.Delta{ 0, 1 }, [_]bool{ true, false }) |beyond, found| {
        var output: std.Io.Writer.Allocating = .init(std.testing.allocator);
        defer output.deinit();
        try writeMatches(std.testing.allocator, &output.writer, oxidation + DEFAULT_TOLERANCE + beyond, DEFAULT_TOLERANCE, false);
        try std.testing.expectEqual(found, std.mem.indexOf(u8, output.written(), "\t35\tOxidation\n") != null);
    }
}
