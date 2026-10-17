//! Modifications: Unimod terms, formulas, and mass deltas declared in ProForma 2.1's
//! global-modification form (`[TERM]@POSITIONS`, optionally `^N`), compiled into the placement
//! rules of one set definition, and the peptidoforms of each span: counted exactly or enumerated
//! in canonical order. Also the compiled Unimod table: lookup by name, accession, and mass.
//!
//! A span has `len + 2` slots: 0 is its N-terminal group, `i + 1` its residue `i`, and `len + 1`
//! its C-terminal group. Each slot carries at most one modification. Fixed modifications take
//! every slot they match; a variable one may take any slot it matches, replacing a fixed one
//! there, at most `max_variable` per peptidoform and at most its cap of each capped one.

const std = @import("std");

const mass = @import("mass");
const unimod = @import("unimod");

pub const Delta = mass.Delta;

/// The most modifications of each kind one plan holds, and the most positions one declaration lists.
pub const max_declarations = 32;
pub const max_targets = 32;
/// The most variable modifications one peptidoform carries, as MSFragger and Comet allow.
pub const max_variable_limit = 5;

// --- Unimod ---

const unimod_len = unimod.records.len;

/// The Unimod table in flat arrays: names back to back, compositions and sites as runs of small
/// pairs, each ending where the next record's begins. Deltas are summed at compile time.
const unimod_accessions: [unimod_len]u16 = blk: {
    @setEvalBranchQuota(100_000);
    var accessions: [unimod_len]u16 = undefined;
    for (unimod.records, &accessions) |record, *accession| accession.* = record[0];
    break :blk accessions;
};
const unimod_names_len = blk: {
    @setEvalBranchQuota(100_000);
    var len: usize = 0;
    for (unimod.records) |record| len += record[1].len;
    break :blk len;
};
const unimod_names: [unimod_names_len]u8 = blk: {
    @setEvalBranchQuota(1_000_000);
    var names: [unimod_names_len]u8 = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        @memcpy(names[at..][0..record[1].len], record[1]);
        at += record[1].len;
    }
    break :blk names;
};
const unimod_name_ends: [unimod_len]u16 = runEnds(1);
/// The tabulated masses as printed, back to back like the names.
const unimod_tabulated_len = blk: {
    @setEvalBranchQuota(100_000);
    var len: usize = 0;
    for (unimod.records) |record| len += record[2].len;
    break :blk len;
};
const unimod_tabulated: [unimod_tabulated_len]u8 = blk: {
    @setEvalBranchQuota(1_000_000);
    var text: [unimod_tabulated_len]u8 = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        @memcpy(text[at..][0..record[2].len], record[2]);
        at += record[2].len;
    }
    break :blk text;
};
const unimod_tabulated_ends: [unimod_len]u16 = runEnds(2);
const unimod_deltas: [unimod_len]Delta = blk: {
    @setEvalBranchQuota(2_000_000);
    var deltas: [unimod_len]Delta = undefined;
    for (unimod.records, &deltas) |record, *delta| delta.* = compositionDelta(record[3]);
    break :blk deltas;
};

/// One element of a compiled composition.
const Atom = packed struct { element: mass.Element, count: i16 };
const unimod_atoms_len = blk: {
    @setEvalBranchQuota(100_000);
    var len: usize = 0;
    for (unimod.records) |record| len += record[3].len;
    break :blk len;
};
const unimod_atoms: [unimod_atoms_len]Atom = blk: {
    @setEvalBranchQuota(1_000_000);
    var atoms: [unimod_atoms_len]Atom = undefined;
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
    var sites: [unimod_sites_len]Site = undefined;
    var at: usize = 0;
    for (unimod.records) |record| {
        for (record[4]) |site| {
            sites[at] = .{ .site = site[0], .position = site[1] };
            at += 1;
        }
    }
    break :blk sites;
};
const unimod_site_ends: [unimod_len]u16 = runEnds(4);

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

pub const unimod_snapshot = unimod.snapshot;
pub const unimod_count = unimod_len;

/// A Unimod record by its accession.
pub fn unimodByAccession(accession: u16) ?usize {
    return std.sort.binarySearch(u16, &unimod_accessions, accession, struct {
        fn order(key: u16, item: u16) std.math.Order {
            return std.math.order(key, item);
        }
    }.order);
}

/// A Unimod record by its name: exact first, then ignoring case (no two names differ only in case).
pub fn unimodByName(name: []const u8) ?usize {
    for (0..unimod_len) |index| {
        if (std.mem.eql(u8, unimodName(index), name)) return index;
    }
    for (0..unimod_len) |index| {
        if (std.ascii.eqlIgnoreCase(unimodName(index), name)) return index;
    }
    return null;
}

pub fn unimodAccession(index: usize) u16 {
    return unimod_accessions[index];
}

pub fn unimodName(index: usize) []const u8 {
    return run(u8, &unimod_names, &unimod_name_ends, index);
}

pub fn unimodDelta(index: usize) Delta {
    return unimod_deltas[index];
}

/// Unimod's tabulated monoisotopic mass, as printed.
pub fn unimodTabulated(index: usize) []const u8 {
    return run(u8, &unimod_tabulated, &unimod_tabulated_ends, index);
}

pub fn unimodSites(index: usize) []const Site {
    return run(Site, &unimod_sites, &unimod_site_ends, index);
}

/// Writes record `index`'s composition as a ProForma formula, usable as `Formula:`: plain symbols
/// for the monoisotopic nuclides, bracketed mass numbers for the labels, counts other than 1.
pub fn writeUnimodFormula(index: usize, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    for (run(Atom, &unimod_atoms, &unimod_atom_ends, index)) |atom| {
        const name = @tagName(atom.element);
        if (std.ascii.isDigit(name[0])) {
            try writer.print("[{s}{d}]", .{ name, atom.count });
        } else if (atom.count == 1) {
            try writer.writeAll(name);
        } else {
            try writer.print("{s}{d}", .{ name, atom.count });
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
                const delta = unimod_deltas[first];
                try result.addRange(allocator, &order, at, low - delta, high - delta, target, first);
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
            const delta: i128 = unimod_deltas[index];
            if (delta > high) break;
            const total = delta + (if (first) |other| unimod_deltas[other] else 0);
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

// --- Declarations ---

/// Where a declaration may place its modification.
pub const Where = enum(u3) {
    anywhere,
    n_term,
    c_term,
    protein_n_term,
    protein_c_term,

    fn isN(self: Where) bool {
        return self == .n_term or self == .protein_n_term;
    }
};

/// One position: a residue anywhere, or a terminus: its group when `residue` is 0, else that
/// residue when it sits at the terminus (ProForma 2.1, section 6.2.1.4: the side chain).
pub const Target = struct {
    where: Where,
    residue: u8 = 0,
};

pub const DeclarationError = error{ InvalidModification, UnknownModification };

/// A parsed `[TERM]@POSITIONS^N`. `term` borrows the declaration's text inside the brackets.
pub const Declaration = struct {
    term: []const u8,
    delta: Delta,
    /// The Unimod record when the term names one.
    record: ?usize = null,
    targets: [max_targets]Target = undefined,
    target_count: usize = 0,
    /// The most of this modification one peptidoform carries; 0 for no cap of its own.
    cap: u8 = 0,

    pub fn targetSlice(self: *const Declaration) []const Target {
        return self.targets[0..self.target_count];
    }

    pub fn accession(self: *const Declaration) ?u16 {
        return if (self.record) |index| unimod_accessions[index] else null;
    }
};

/// Parses one declaration. Residue positions must have a mass: B, J, X, and Z cannot carry one.
pub fn parseDeclaration(text: []const u8) DeclarationError!Declaration {
    if (text.len < 4 or text[0] != '[') return error.InvalidModification;
    // The term ends at the bracket that closes the first; names and formulas may nest brackets.
    var depth: usize = 0;
    const close = for (text, 0..) |byte, index| {
        if (byte == '[') depth += 1;
        if (byte == ']') {
            depth -= 1;
            if (depth == 0) break index;
        }
    } else return error.InvalidModification;
    if (close + 1 >= text.len or text[close + 1] != '@') return error.InvalidModification;
    var declaration = Declaration{ .term = text[1..close], .delta = 0 };
    try resolveTerm(&declaration);

    var rest = text[close + 2 ..];
    if (std.mem.lastIndexOfScalar(u8, rest, '^')) |caret| {
        const cap = decimal(u8, rest[caret + 1 ..]) orelse return error.InvalidModification;
        if (cap == 0 or cap > max_variable_limit) return error.InvalidModification;
        declaration.cap = cap;
        rest = rest[0..caret];
    }
    var positions = std.mem.splitScalar(u8, rest, ',');
    while (positions.next()) |position| {
        const target = try parsePosition(position);
        for (declaration.targetSlice()) |seen| {
            if (seen.where == target.where and seen.residue == target.residue) return error.InvalidModification;
        }
        if (declaration.target_count == max_targets) return error.InvalidModification;
        declaration.targets[declaration.target_count] = target;
        declaration.target_count += 1;
    }
    return declaration;
}

/// Resolves a bare term (`Oxidation`, `UNIMOD:35`, `Formula:C2H3NO`, `+15.994915`) to its delta
/// and Unimod record.
pub fn parseTerm(term: []const u8) DeclarationError!Declaration {
    var declaration = Declaration{ .term = term, .delta = 0 };
    try resolveTerm(&declaration);
    return declaration;
}

fn resolveTerm(declaration: *Declaration) DeclarationError!void {
    const term = declaration.term;
    if (term.len == 0) return error.InvalidModification;
    if (std.mem.startsWith(u8, term, "UNIMOD:")) {
        const accession = decimal(u16, term["UNIMOD:".len..]) orelse return error.UnknownModification;
        const index = unimodByAccession(accession) orelse return error.UnknownModification;
        declaration.record = index;
        declaration.delta = unimod_deltas[index];
    } else if (std.mem.startsWith(u8, term, "Formula:")) {
        var atoms: [64]mass.Atoms = undefined;
        const composition = mass.parseFormula(term["Formula:".len..], &atoms) catch return error.InvalidModification;
        declaration.delta = mass.deltaOf(composition) catch return error.InvalidModification;
    } else if (term[0] == '+' or term[0] == '-') {
        declaration.delta = mass.parseSignedDaltons(term) catch return error.InvalidModification;
    } else {
        const name = if (std.mem.startsWith(u8, term, "U:")) term[2..] else term;
        const index = unimodByName(name) orelse return error.UnknownModification;
        declaration.record = index;
        declaration.delta = unimod_deltas[index];
    }
}

/// `text` as a decimal number: digits alone, no sign or separator; null otherwise or when it does
/// not fit `T`.
fn decimal(comptime T: type, text: []const u8) ?T {
    if (text.len == 0) return null;
    for (text) |byte| if (byte < '0' or byte > '9') return null;
    return std.fmt.parseUnsigned(T, text, 10) catch null;
}

fn parsePosition(text: []const u8) DeclarationError!Target {
    if (text.len == 1) {
        if (!hasMass(text[0])) return error.InvalidModification;
        return .{ .where = .anywhere, .residue = text[0] };
    }
    const terminals = [_]struct { []const u8, Where }{
        .{ "N-term", .n_term },
        .{ "C-term", .c_term },
        .{ "Protein-N-term", .protein_n_term },
        .{ "Protein-C-term", .protein_c_term },
    };
    for (terminals) |terminal| {
        if (!std.mem.startsWith(u8, text, terminal[0])) continue;
        const rest = text[terminal[0].len..];
        if (rest.len == 0) return .{ .where = terminal[1] };
        if (rest.len == 2 and rest[0] == ':' and hasMass(rest[1])) return .{ .where = terminal[1], .residue = rest[1] };
        return error.InvalidModification;
    }
    return error.InvalidModification;
}

fn hasMass(letter: u8) bool {
    return letter >= 'A' and letter <= 'Z' and mass.Residues.standard().of(letter) != 0;
}

/// Whether one of Unimod's specificities of `record` covers `target`: the same residue or
/// terminus at the same or a wider position.
pub fn siteCovers(record: usize, target: Target) bool {
    for (unimodSites(record)) |listed| {
        // A terminal group listed at position Anywhere is at any terminus.
        var site = listed;
        if (site.position == .anywhere and site.site == 'n') site.position = .any_n_term;
        if (site.position == .anywhere and site.site == 'c') site.position = .any_c_term;
        const n_side = site.position == .any_n_term or site.position == .protein_n_term;
        const c_side = site.position == .any_c_term or site.position == .protein_c_term;
        const covered = if (target.residue == 0) switch (target.where) {
            .anywhere => false,
            .n_term => site.site == 'n' and site.position == .any_n_term,
            .protein_n_term => site.site == 'n' and n_side,
            .c_term => site.site == 'c' and site.position == .any_c_term,
            .protein_c_term => site.site == 'c' and c_side,
        } else site.site == target.residue and switch (target.where) {
            .anywhere => site.position == .anywhere,
            .n_term => site.position == .anywhere or site.position == .any_n_term,
            .protein_n_term => site.position == .anywhere or n_side,
            .c_term => site.position == .anywhere or site.position == .any_c_term,
            .protein_c_term => site.position == .anywhere or c_side,
        };
        if (covered) return true;
    }
    return false;
}

// --- Plans ---

pub const Kind = enum { fixed, variable };

pub const PlanError = DeclarationError || error{
    /// Two fixed modifications could take one slot.
    ConflictingFixedModifications,
    RepeatedModification,
    TooManyModifications,
    InvalidVariableLimit,
    /// A cap on a fixed modification.
    CappedFixedModification,
};

const Entry = struct {
    delta: Delta,
    term_start: u16,
    term_len: u16,
    record: ?usize,
    cap: u8 = 0,
};

/// The modifications of one set definition, compiled into per-slot rules. Plain data: copy it
/// freely; it owns the text of its terms.
pub const Plan = struct {
    max_variable: u8 = 0,
    fixed: [max_declarations]Entry = undefined,
    fixed_count: u8 = 0,
    variable: [max_declarations]Entry = undefined,
    variable_count: u8 = 0,
    /// Whether some variable modification has a cap of its own below `max_variable`.
    capped: bool = false,
    /// Every declaration's text, for rendering and explaining.
    text: [4096]u8 = undefined,
    text_len: u16 = 0,
    declarations: [2 * max_declarations]struct { kind: Kind, start: u16, len: u16 } = undefined,
    declaration_count: u8 = 0,
    /// Per `Where` and residue letter: the fixed modification's index plus one, or 0.
    fixed_residue: [5][26]u8 = @splat(@splat(0)),
    /// Per `Where` and residue letter: a bit per variable modification that may sit there.
    variable_residue: [5][26]u32 = @splat(@splat(0)),
    /// Per terminal `Where` (index `where - 1`): the fixed group modification's index plus one, or 0.
    fixed_group: [4]u8 = @splat(0),
    variable_group: [4]u32 = @splat(0),

    /// Adds one declaration of `kind`. Fails without changing the plan.
    pub fn add(self: *Plan, kind: Kind, text: []const u8) PlanError!void {
        const declaration = try parseDeclaration(text);
        if (kind == .fixed and declaration.cap != 0) return error.CappedFixedModification;
        for (self.declarations[0..self.declaration_count]) |seen| {
            if (std.mem.eql(u8, self.text[seen.start..][0..seen.len], text)) return error.RepeatedModification;
        }
        if (self.declaration_count == self.declarations.len) return error.TooManyModifications;
        if (self.text.len - self.text_len < text.len) return error.TooManyModifications;
        var next = self.*;
        const term_start: u16 = next.text_len + 1;
        @memcpy(next.text[next.text_len..][0..text.len], text);
        next.declarations[next.declaration_count] = .{ .kind = kind, .start = next.text_len, .len = @intCast(text.len) };
        next.declaration_count += 1;
        next.text_len += @intCast(text.len);
        const entry = Entry{ .delta = declaration.delta, .term_start = term_start, .term_len = @intCast(declaration.term.len), .record = declaration.record, .cap = declaration.cap };
        switch (kind) {
            .fixed => {
                if (next.fixed_count == max_declarations) return error.TooManyModifications;
                const id = next.fixed_count;
                next.fixed[id] = entry;
                next.fixed_count += 1;
                for (declaration.targetSlice()) |target| {
                    if (target.residue == 0) {
                        // One group modification per terminus: the protein's terminus is also the peptide's.
                        const same_end = if (target.where.isN()) [2]Where{ .n_term, .protein_n_term } else [2]Where{ .c_term, .protein_c_term };
                        for (same_end) |where| {
                            if (next.fixed_group[@intFromEnum(where) - 1] != 0) return error.ConflictingFixedModifications;
                        }
                        next.fixed_group[@intFromEnum(target.where) - 1] = id + 1;
                    } else {
                        // A residue takes one fixed modification whatever its context.
                        for (next.fixed_residue) |row| {
                            if (row[target.residue - 'A'] != 0) return error.ConflictingFixedModifications;
                        }
                        next.fixed_residue[@intFromEnum(target.where)][target.residue - 'A'] = id + 1;
                    }
                }
            },
            .variable => {
                if (next.variable_count == max_declarations) return error.TooManyModifications;
                const bit = @as(u32, 1) << @intCast(next.variable_count);
                next.variable[next.variable_count] = entry;
                next.variable_count += 1;
                for (declaration.targetSlice()) |target| {
                    if (target.residue == 0) {
                        next.variable_group[@intFromEnum(target.where) - 1] |= bit;
                    } else {
                        next.variable_residue[@intFromEnum(target.where)][target.residue - 'A'] |= bit;
                    }
                }
            },
        }
        next.updateCapped();
        self.* = next;
    }

    fn updateCapped(self: *Plan) void {
        self.capped = false;
        for (self.variable[0..self.variable_count]) |entry| {
            if (entry.cap != 0 and entry.cap < self.max_variable) self.capped = true;
        }
    }

    pub fn setMaxVariable(self: *Plan, limit: usize) PlanError!void {
        if (limit > max_variable_limit) return error.InvalidVariableLimit;
        self.max_variable = @intCast(limit);
        self.updateCapped();
    }

    /// The first declaration with a Unimod term and a position none of the record's
    /// specificities covers, or null.
    pub fn outsideUnimodSites(self: *const Plan) ?[]const u8 {
        for (self.declarations[0..self.declaration_count]) |entry| {
            const text = self.text[entry.start..][0..entry.len];
            const declaration = parseDeclaration(text) catch unreachable;
            const record = declaration.record orelse continue;
            for (declaration.targetSlice()) |target| {
                if (!siteCovers(record, target)) return text;
            }
        }
        return null;
    }

    pub fn isEmpty(self: *const Plan) bool {
        return self.declaration_count == 0;
    }

    pub fn hasVariable(self: *const Plan) bool {
        return self.variable_count > 0;
    }

    /// Whether every fixed modification sits on a residue anywhere: then a residue table alone
    /// gives every span's mass, and span output (TSV, FASTA) can use it.
    pub fn onlyResidueFixed(self: *const Plan) bool {
        if (self.variable_count > 0) return false;
        for (self.fixed_group) |id| if (id != 0) return false;
        for (self.fixed_residue[1..]) |row| {
            for (row) |id| if (id != 0) return false;
        }
        return true;
    }

    /// Whether every rule, fixed or variable, is a residue anywhere: no terminus, and no residue
    /// restricted to one.
    pub fn anywhereOnly(self: *const Plan) bool {
        for (self.fixed_group) |id| if (id != 0) return false;
        for (self.variable_group) |mask| if (mask != 0) return false;
        for (self.fixed_residue[1..], self.variable_residue[1..]) |fixed_row, variable_row| {
            for (fixed_row, variable_row) |id, mask| if (id != 0 or mask != 0) return false;
        }
        return true;
    }

    /// Residue masses with every fixed modification that applies anywhere.
    pub fn residues(self: *const Plan) mass.Residues {
        var table = mass.Residues.standard();
        for (self.fixed_residue[0], 0..) |id, letter| {
            if (id == 0) continue;
            const shifted = @as(i128, table.masses[letter]) + self.fixed[id - 1].delta;
            // A residue's mass must stay positive; `checkResidues` reports the failure first.
            table.masses[letter] = if (shifted > 0) @intCast(shifted) else 1;
        }
        return table;
    }

    /// Fails when a fixed modification would leave a residue without a positive mass.
    pub fn checkResidues(self: *const Plan) error{ResidueWithoutMass}!void {
        if (self.residueWithoutMass() != null) return error.ResidueWithoutMass;
    }

    /// The declaration of a fixed modification that leaves a residue weighing zero or less, or
    /// null when every modified residue keeps a positive mass.
    pub fn residueWithoutMass(self: *const Plan) ?[]const u8 {
        const standard = mass.Residues.standard();
        for (self.fixed_residue) |row| {
            for (row, 0..) |id, letter| {
                if (id == 0) continue;
                if (@as(i128, standard.masses[letter]) + self.fixed[id - 1].delta <= 0) return self.fixedDeclaration(id - 1);
            }
        }
        return null;
    }

    /// The declaration text of fixed modification `id`: fixed ids follow the order added.
    fn fixedDeclaration(self: *const Plan, id: usize) []const u8 {
        var seen: usize = 0;
        for (self.declarations[0..self.declaration_count]) |entry| {
            if (entry.kind != .fixed) continue;
            if (seen == id) return self.text[entry.start..][0..entry.len];
            seen += 1;
        }
        unreachable;
    }

    /// The term of fixed modification `id`, as declared.
    pub fn fixedTerm(self: *const Plan, id: usize) []const u8 {
        const entry = self.fixed[id];
        return self.text[entry.term_start..][0..entry.term_len];
    }

    pub fn variableTerm(self: *const Plan, id: usize) []const u8 {
        const entry = self.variable[id];
        return self.text[entry.term_start..][0..entry.term_len];
    }

    /// The declarations of `kind`, in the order added.
    pub fn declarationTexts(self: *const Plan, kind: Kind, out: [][]const u8) [][]const u8 {
        var len: usize = 0;
        for (self.declarations[0..self.declaration_count]) |declaration| {
            if (declaration.kind != kind) continue;
            out[len] = self.text[declaration.start..][0..declaration.len];
            len += 1;
        }
        return out[0..len];
    }

    /// How far modifications can move a span's mass from its residues plus water: the
    /// conditional fixed modifications on the span's end positions, and up to `max_variable`
    /// variable ones, each of which may also take a fixed one's place.
    pub fn deltaBounds(self: *const Plan) struct { up: u64, down: u64 } {
        var up: u64 = 0;
        var down: u64 = 0;
        var largest_fixed: u64 = 0;
        var smallest_fixed: u64 = 0;
        for (self.fixed[0..self.fixed_count]) |entry| {
            if (entry.delta > 0) largest_fixed = @max(largest_fixed, @as(u64, @intCast(entry.delta))) else smallest_fixed = @max(smallest_fixed, @abs(entry.delta));
        }
        const ends = self.endBounds();
        up +|= ends.up;
        down +|= ends.down;
        const variable = self.variableBounds();
        // A variable modification replacing a fixed one also removes the fixed one's delta.
        up +|= (variable.up +| smallest_fixed) *| self.max_variable;
        down +|= (variable.down +| largest_fixed) *| self.max_variable;
        return .{ .up = up, .down = down };
    }

    /// Whether every form of a span of at least `min_len` residues weighs more than zero. Each
    /// residue weighs at least the lightest residue, with or without its fixed modification on
    /// residues anywhere, and a variable modification there replaces that one; so a form weighs
    /// at least water and `min_len` lightest residues, less what the fixed modifications on the
    /// end positions and `max_variable` variable ones can take away.
    pub fn formsHaveMass(self: *const Plan, min_len: usize) bool {
        const standard = mass.Residues.standard();
        const modified = self.residues();
        var lightest: u64 = std.math.maxInt(u64);
        for (standard.masses, modified.masses) |plain, fixed| {
            // Letters without a mass give no span.
            if (plain == 0) continue;
            lightest = @min(lightest, plain, fixed);
        }
        const least = @as(u128, mass.water) + @as(u128, min_len) * lightest;
        const lowered = @as(u128, self.endBounds().down) + @as(u128, self.variableBounds().down) * self.max_variable;
        return least > lowered;
    }

    /// The most the fixed modifications on a span's end positions add and take away. They sit on
    /// four positions, at most one on each: the N-terminal group and residue, the C-terminal
    /// residue and group. One declaration may take several of them.
    fn endBounds(self: *const Plan) struct { up: u64, down: u64 } {
        const group = self.fixed_group;
        const residue = self.fixed_residue;
        const n_residue = [_][26]u8{ residue[@intFromEnum(Where.n_term)], residue[@intFromEnum(Where.protein_n_term)] };
        const c_residue = [_][26]u8{ residue[@intFromEnum(Where.c_term)], residue[@intFromEnum(Where.protein_c_term)] };
        const positions = [_][]const u8{ &.{ group[0], group[2] }, std.mem.sliceAsBytes(&n_residue), std.mem.sliceAsBytes(&c_residue), &.{ group[1], group[3] } };
        var up: u64 = 0;
        var down: u64 = 0;
        for (positions) |ids| {
            var most_up: u64 = 0;
            var most_down: u64 = 0;
            for (ids) |id| {
                if (id == 0) continue;
                const delta = self.fixed[id - 1].delta;
                if (delta > 0) most_up = @max(most_up, @as(u64, @intCast(delta))) else most_down = @max(most_down, @abs(delta));
            }
            up +|= most_up;
            down +|= most_down;
        }
        return .{ .up = up, .down = down };
    }

    /// The largest delta of one variable modification up, and down.
    fn variableBounds(self: *const Plan) struct { up: u64, down: u64 } {
        var up: u64 = 0;
        var down: u64 = 0;
        for (self.variable[0..self.variable_count]) |entry| {
            if (entry.delta > 0) up = @max(up, @as(u64, @intCast(entry.delta))) else down = @max(down, @abs(entry.delta));
        }
        return .{ .up = up, .down = down };
    }
};

// --- Peptidoforms of one span ---

/// A slot a variable modification may take, with a bit per allowed variable modification, and
/// the delta of the fixed modification a variable one would replace there.
pub const Candidate = struct {
    slot: u32,
    mask: u32,
    displaced: Delta = 0,
};

/// What a span is: its coordinates in the protein and whether it touches the protein's ends.
pub const SpanContext = struct {
    start: usize,
    end: usize,
    /// The span starts the protein: at its first residue, or after its initiator methionine.
    protein_n: bool,
    protein_c: bool,
};

/// The sum of C(n, k) for k from 0 to `limit`, with every divisor known at compile time.
inline fn binomialSum(comptime T: type, n: T, limit: usize) T {
    switch (limit) {
        inline 0...max_variable_limit => |top| {
            var total: T = 1;
            var term: T = 1;
            // Below `short_span` residues nothing overflows; once k passes n the term is 0 and
            // stays 0, so wrapping on n - (k - 1) is harmless.
            inline for (1..top + 1) |k| {
                term = term *% (n -% (k - 1)) / k;
                total +%= term;
            }
            return total;
        },
        else => unreachable,
    }
}

/// The elementary symmetric sums e0 to e5 from the power sums p1 to p5 (Newton's identities):
/// k e_k = sum over i of (-1)^(i-1) e_(k-i) p_i, exact in signed integers.
inline fn elementary(comptime T: type, power: [max_variable_limit]u64) [max_variable_limit + 1]T {
    const S = if (T == u64) i128 else i256;
    var e: [max_variable_limit + 1]S = undefined;
    e[0] = 1;
    inline for (1..max_variable_limit + 1) |k| {
        var sum: S = 0;
        inline for (1..k + 1) |i| {
            const term = e[k - i] * @as(S, power[i - 1]);
            sum = if (i % 2 == 1) sum + term else sum - term;
        }
        e[k] = @divExact(sum, k);
    }
    var result: [max_variable_limit + 1]T = undefined;
    inline for (&result, e) |*slot, value| slot.* = std.math.cast(T, value) orelse std.math.maxInt(T);
    return result;
}

/// The per-protein and per-span state for one plan. One `Placer` serves a whole input.
pub const Placer = struct {
    allocator: std.mem.Allocator,
    plan: *const Plan,
    sequence: []const u8 = &.{},
    /// Per protein: the residues a variable modification may take anywhere (a fixed one there
    /// or not), and how many come before each position.
    prefix: std.ArrayList(u32) = .empty,
    positions: std.ArrayList(u32) = .empty,
    /// Per span: the variable candidates in canonical slot order.
    candidates: std.ArrayList(Candidate) = .empty,
    /// Per protein: the residues a fixed modification takes anywhere, and how many come before
    /// each position. Per span: every fixed modification's slot and term, in slot order.
    fixed_positions: std.ArrayList(u32) = .empty,
    fixed_prefix: std.ArrayList(u32) = .empty,
    marks: std.ArrayList(Mark) = .empty,
    /// Per span: the sum of the fixed modifications that depend on its ends.
    conditional_delta: Delta = 0,
    /// Per span, after `select`: those fixed modifications as (slot, fixed index), in slot order.
    /// A variable modification chosen on one of these slots replaces it there.
    conditional: [4]Conditional = undefined,
    conditional_count: u8 = 0,
    span: SpanContext = undefined,
    /// Enumeration state: the chosen modifications, and how many of each so far.
    chosen: [max_variable_limit]Choice = undefined,
    used: [max_declarations]u8 = @splat(0),
    /// Per protein, for counting: prefix sums of the choices at each residue a variable
    /// modification may take anywhere and of their powers up to the fifth; and the number of
    /// residues without a mass before each position.
    sums: std.ArrayList([max_variable_limit]u64) = .empty,
    unknown: std.ArrayList(u32) = .empty,
    /// Whether `select` records the fixed marks `writeForm` needs; counting does without them.
    record_marks: bool = true,
    /// Every rule is a residue anywhere: a span's count needs only its prefix sums.
    anywhere_only: bool = false,
    /// Per byte, for counting: 1 for a residue a variable modification may take anywhere, 2 for
    /// one without a mass.
    classes: [256]u8 = @splat(0),
    /// Every residue has at most one variable modification: a span's count needs only how many
    /// candidates it holds, `prefix` alone.
    single_choice: bool = false,
    /// Each variable modification's delta, and the variable residue masks, copied for the hot loops.
    variable_deltas: [max_declarations]Delta = @splat(0),

    pub const Choice = struct { candidate: u32, id: u8 };
    pub const Conditional = struct { slot: u32, id: u8 };
    const Mark = struct { slot: u32, term: []const u8 };

    pub fn init(allocator: std.mem.Allocator, plan: *const Plan) Placer {
        var single = true;
        for (plan.variable_residue[0]) |mask| {
            if (@popCount(mask) > 1) single = false;
        }
        var classes: [256]u8 = @splat(2);
        for (mass.Residues.standard().masses, 'A'..) |residue_mass, letter| {
            if (residue_mass == 0) continue;
            classes[letter] = @intFromBool(plan.variable_residue[0][letter - 'A'] != 0);
        }
        var deltas: [max_declarations]Delta = @splat(0);
        for (plan.variable[0..plan.variable_count], deltas[0..plan.variable_count]) |entry, *delta| delta.* = entry.delta;
        return .{
            .allocator = allocator,
            .plan = plan,
            .anywhere_only = plan.anywhereOnly(),
            .single_choice = single,
            .classes = classes,
            .variable_deltas = deltas,
        };
    }

    pub fn deinit(self: *Placer) void {
        self.prefix.deinit(self.allocator);
        self.positions.deinit(self.allocator);
        self.candidates.deinit(self.allocator);
        self.fixed_positions.deinit(self.allocator);
        self.fixed_prefix.deinit(self.allocator);
        self.marks.deinit(self.allocator);
        self.sums.deinit(self.allocator);
        self.unknown.deinit(self.allocator);
    }

    /// Finds the residues of `sequence` that modifications may take anywhere.
    pub fn prepare(self: *Placer, sequence: []const u8) !void {
        self.sequence = sequence;
        try self.prefix.resize(self.allocator, sequence.len + 1);
        try self.fixed_prefix.resize(self.allocator, sequence.len + 1);
        self.positions.clearRetainingCapacity();
        self.fixed_positions.clearRetainingCapacity();
        const anywhere = &self.plan.variable_residue[0];
        const fixed = &self.plan.fixed_residue[0];
        var found: u32 = 0;
        var fixed_found: u32 = 0;
        for (sequence, 0..) |letter, position| {
            self.prefix.items[position] = found;
            self.fixed_prefix.items[position] = fixed_found;
            const index = letter -% 'A';
            if (index >= 26) continue;
            if (fixed[index] != 0) {
                try self.fixed_positions.append(self.allocator, @intCast(position));
                fixed_found += 1;
            }
            if (anywhere[index] != 0) {
                try self.positions.append(self.allocator, @intCast(position));
                found += 1;
            }
        }
        self.prefix.items[sequence.len] = found;
        self.fixed_prefix.items[sequence.len] = fixed_found;
    }

    /// Prepares `sequence` for `countSpan`, which needs no candidate list.
    pub fn prepareCounting(self: *Placer, sequence: []const u8) !void {
        if (self.single_choice) return self.prepareSingleCounting(sequence);
        self.sequence = sequence;
        try self.sums.resize(self.allocator, sequence.len + 1);
        try self.unknown.resize(self.allocator, sequence.len + 1);
        const anywhere = &self.plan.variable_residue[0];
        const standard = mass.Residues.standard();
        var sum: [max_variable_limit]u64 = @splat(0);
        var unknown: u32 = 0;
        for (sequence, self.sums.items[0..sequence.len], self.unknown.items[0..sequence.len]) |letter, *sum_slot, *unknown_slot| {
            sum_slot.* = sum;
            unknown_slot.* = unknown;
            const index = letter -% 'A';
            if (index >= 26 or standard.masses[index] == 0) {
                unknown += 1;
                continue;
            }
            const options: u64 = @popCount(anywhere[index]);
            var power: u64 = options;
            for (&sum) |*slot| {
                slot.* += power;
                power *= options;
            }
        }
        self.sums.items[sequence.len] = sum;
        self.unknown.items[sequence.len] = unknown;
    }

    /// The prefix counts of candidates and of residues without a mass, nothing else.
    fn prepareSingleCounting(self: *Placer, sequence: []const u8) !void {
        self.sequence = sequence;
        try self.prefix.resize(self.allocator, sequence.len + 1);
        try self.unknown.resize(self.allocator, sequence.len + 1);
        // A byte table: 1 for a candidate, 2 for a residue without a mass.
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

    /// Whether the span holds a residue without a mass. Valid after `prepareCounting`.
    pub fn holdsUnknown(self: *const Placer, start: usize, end: usize) bool {
        return self.unknown.items[end] != self.unknown.items[start];
    }

    /// The number of peptidoforms of a span, in constant time after `prepareCounting`, and
    /// whether some slot of it may take a variable modification. The interior residues' count of
    /// ways to choose k candidates, each with one of its modifications, is the k-th elementary
    /// symmetric sum of their choices, which Newton's identities give from the power sums; the
    /// ends and the termini join it by convolution. Valid only for plans without caps.
    pub inline fn countSpan(self: *Placer, span: SpanContext) SpanCount {
        std.debug.assert(!self.plan.capped);
        const len = span.end - span.start;
        if (self.anywhere_only and self.single_choice and len <= short_span) {
            // Each candidate has one choice: k of n candidates in C(n, k) ways.
            const n: u64 = self.prefix.items[span.end] - self.prefix.items[span.start];
            return .{ .forms = binomialSum(u64, n, self.plan.max_variable), .modifiable = n > 0 };
        }
        return self.countSpanGeneral(span);
    }

    pub const SpanCount = struct { forms: u64, modifiable: bool };
    /// Spans up to this length count in u64: C(4096 * 32, 5) is below 2^64.
    const short_span = 4096;

    inline fn countSpanGeneral(self: *Placer, span: SpanContext) SpanCount {
        const len = span.end - span.start;
        if (len > short_span) {
            @branchHint(.unlikely);
            return self.countLongSpan(span);
        }
        return self.countSpanIn(u64, span);
    }

    /// Spans longer than `short_span` residues, which digestion rarely makes: in u128, with the
    /// limit at run time, so this rare path stays one small function.
    noinline fn countLongSpan(self: *Placer, span: SpanContext) SpanCount {
        const plan = self.plan;
        const len = span.end - span.start;
        const limit: usize = plan.max_variable;
        var modifiable = false;
        var interior: [max_variable_limit + 1]u128 = .{ 1, 0, 0, 0, 0, 0 };
        const ends_have_rules = !self.anywhere_only;
        const interior_start = if (ends_have_rules) span.start + 1 else span.start;
        const interior_end = if (ends_have_rules) span.end - 1 else span.end;
        if (self.single_choice) {
            const n: u128 = self.prefix.items[interior_end] - self.prefix.items[interior_start];
            if (n > 0) modifiable = true;
            for (1..limit + 1) |k| interior[k] = interior[k - 1] * (n -| (k - 1)) / k;
        } else {
            var power: [max_variable_limit]u64 = undefined;
            for (&power, self.sums.items[interior_end], self.sums.items[interior_start]) |*slot, h, l| slot.* = h - l;
            if (power[0] > 0) modifiable = true;
            interior = elementary(u128, power);
        }
        var ends_ways: [max_variable_limit + 1]u128 = .{ 1, 0, 0, 0, 0, 0 };
        if (ends_have_rules) {
            const n_choices: u32 = @popCount(plan.variable_group[0] | (if (span.protein_n) plan.variable_group[2] else 0));
            const c_choices: u32 = @popCount(plan.variable_group[1] | (if (span.protein_c) plan.variable_group[3] else 0));
            for ([_]u32{ n_choices, self.residueChoices(span, 0, len), self.residueChoices(span, len - 1, len), c_choices }) |options| {
                if (options == 0) continue;
                modifiable = true;
                var k: usize = limit;
                while (k > 0) : (k -= 1) ends_ways[k] +|= ends_ways[k - 1] *| options;
            }
        }
        var total: u128 = 0;
        for (0..limit + 1) |k| {
            for (0..k + 1) |i| total +|= interior[i] *| ends_ways[k - i];
        }
        return .{ .forms = std.math.cast(u64, total) orelse std.math.maxInt(u64), .modifiable = modifiable };
    }

    /// The count in integers of type `T`: u64 is exact for spans up to `short_span` residues.
    inline fn countSpanIn(self: *const Placer, comptime T: type, span: SpanContext) SpanCount {
        switch (self.plan.max_variable) {
            inline 0...max_variable_limit => |limit| return self.countSpanUpTo(T, limit, span),
            else => unreachable,
        }
    }

    /// The count for a limit known at compile time, so every convolution unrolls to its length.
    inline fn countSpanUpTo(self: *const Placer, comptime T: type, comptime limit: usize, span: SpanContext) SpanCount {
        const plan = self.plan;
        const len = span.end - span.start;
        var modifiable = false;
        var interior: [limit + 1]T = undefined;
        interior[0] = 1;
        inline for (1..limit + 1) |k| interior[k] = 0;
        // With anywhere rules only, every residue is interior.
        const ends_have_rules = !self.anywhere_only;
        const interior_start = if (ends_have_rules) span.start + 1 else span.start;
        const interior_end = if (ends_have_rules) span.end - 1 else span.end;
        if (interior_end > interior_start) {
            if (self.single_choice) {
                const n: T = self.prefix.items[interior_end] - self.prefix.items[interior_start];
                if (n > 0) modifiable = true;
                // C(n, k), each divisor known at compile time.
                var term: T = 1;
                inline for (1..limit + 1) |k| {
                    term = term *% (n -% (k - 1)) / k;
                    interior[k] = term;
                }
            } else {
                const high = self.sums.items[interior_end];
                const low = self.sums.items[interior_start];
                var power: [max_variable_limit]u64 = undefined;
                for (&power, high, low) |*slot, h, l| slot.* = h - l;
                if (power[0] > 0) modifiable = true;
                const e = elementary(T, power);
                inline for (1..limit + 1) |k| interior[k] = e[k];
            }
        }
        if (!ends_have_rules) {
            var total: T = 0;
            inline for (interior) |value| total +%= value;
            return .{ .forms = std.math.cast(u64, total) orelse std.math.maxInt(u64), .modifiable = modifiable };
        }
        var ends_ways: [limit + 1]T = undefined;
        ends_ways[0] = 1;
        inline for (1..limit + 1) |k| ends_ways[k] = 0;
        const n_choices: u32 = @popCount(plan.variable_group[0] | (if (span.protein_n) plan.variable_group[2] else 0));
        const c_choices: u32 = @popCount(plan.variable_group[1] | (if (span.protein_c) plan.variable_group[3] else 0));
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
            inline for (0..k + 1) |i| total +%= interior[i] *% ends_ways[k - i];
        }
        return .{ .forms = std.math.cast(u64, total) orelse std.math.maxInt(u64), .modifiable = modifiable };
    }

    /// The choices of variable modifications on residue `offset` of a span.
    inline fn residueChoices(self: *const Placer, span: SpanContext, offset: usize, len: usize) u32 {
        const plan = self.plan;
        const index = self.sequence[span.start + offset] - 'A';
        var mask = plan.variable_residue[0][index];
        if (offset == 0) mask |= plan.variable_residue[1][index] | (if (span.protein_n) plan.variable_residue[3][index] else 0);
        if (offset == len - 1) mask |= plan.variable_residue[2][index] | (if (span.protein_c) plan.variable_residue[4][index] else 0);
        return @popCount(mask);
    }

    /// Collects the span's candidates and conditional fixed modifications.
    pub fn select(self: *Placer, span: SpanContext) !void {
        self.span = span;
        const plan = self.plan;
        self.candidates.clearRetainingCapacity();
        self.marks.clearRetainingCapacity();
        self.conditional_delta = 0;
        self.conditional_count = 0;
        const len = span.end - span.start;

        // The N-terminal group.
        const n_fixed = if (plan.fixed_group[0] != 0) plan.fixed_group[0] else if (span.protein_n) plan.fixed_group[2] else 0;
        var displaced: Delta = 0;
        if (n_fixed != 0) {
            displaced = plan.fixed[n_fixed - 1].delta;
            self.conditional_delta += displaced;
            self.addConditional(0, n_fixed - 1);
            if (self.record_marks) try self.marks.append(self.allocator, .{ .slot = 0, .term = plan.fixedTerm(n_fixed - 1) });
        }
        const n_mask = plan.variable_group[0] | (if (span.protein_n) plan.variable_group[2] else 0);
        if (n_mask != 0) try self.candidates.append(self.allocator, .{ .slot = 0, .mask = n_mask, .displaced = displaced });

        // Residues: the first and the last get their terminal rules; the interior ones only the
        // anywhere rules, whose positions `prepare` found.
        try self.selectResidue(0, len);
        // Residues a fixed modification takes anywhere, after a conditional one on the first.
        if (self.record_marks) {
            for (self.fixed_positions.items[self.fixed_prefix.items[span.start]..self.fixed_prefix.items[span.end]]) |position| {
                const index = self.sequence[position] - 'A';
                try self.marks.append(self.allocator, .{ .slot = @intCast(position - span.start + 1), .term = plan.fixedTerm(plan.fixed_residue[0][index] - 1) });
            }
        }
        if (len > 2) {
            for (self.positions.items[self.prefix.items[span.start + 1]..self.prefix.items[span.end - 1]]) |position| {
                const index = self.sequence[position] - 'A';
                const fixed = plan.fixed_residue[0][index];
                try self.candidates.append(self.allocator, .{
                    .slot = @intCast(position - span.start + 1),
                    .mask = plan.variable_residue[0][index],
                    .displaced = if (fixed != 0) plan.fixed[fixed - 1].delta else 0,
                });
            }
        }
        if (len > 1) try self.selectResidue(len - 1, len);

        // The C-terminal group.
        const c_fixed = if (plan.fixed_group[1] != 0) plan.fixed_group[1] else if (span.protein_c) plan.fixed_group[3] else 0;
        displaced = 0;
        if (c_fixed != 0) {
            displaced = plan.fixed[c_fixed - 1].delta;
            self.conditional_delta += displaced;
            self.addConditional(@intCast(len + 1), c_fixed - 1);
            if (self.record_marks) try self.marks.append(self.allocator, .{ .slot = @intCast(len + 1), .term = plan.fixedTerm(c_fixed - 1) });
        }
        const c_mask = plan.variable_group[1] | (if (span.protein_c) plan.variable_group[3] else 0);
        if (c_mask != 0) try self.candidates.append(self.allocator, .{ .slot = @intCast(len + 1), .mask = c_mask, .displaced = displaced });
    }

    /// Adds residue `offset` of a span of `len` residues, with its terminal rules, as a
    /// candidate, and its conditional fixed modification to the span's delta.
    inline fn selectResidue(self: *Placer, offset: usize, len: usize) !void {
        const plan = self.plan;
        const index = self.sequence[self.span.start + offset] - 'A';
        const at_n = offset == 0;
        const at_c = offset == len - 1;
        const fixed_id = self.residueFixed(index, at_n, at_c);
        const displaced: Delta = if (fixed_id != 0) plan.fixed[fixed_id - 1].delta else 0;
        if (fixed_id != 0 and plan.fixed_residue[0][index] == 0) {
            self.conditional_delta += displaced;
            self.addConditional(@intCast(offset + 1), fixed_id - 1);
            if (self.record_marks) try self.marks.append(self.allocator, .{ .slot = @intCast(offset + 1), .term = plan.fixedTerm(fixed_id - 1) });
        }
        var mask = plan.variable_residue[0][index];
        if (at_n) mask |= plan.variable_residue[1][index] | (if (self.span.protein_n) plan.variable_residue[3][index] else 0);
        if (at_c) mask |= plan.variable_residue[2][index] | (if (self.span.protein_c) plan.variable_residue[4][index] else 0);
        if (mask != 0) try self.candidates.append(self.allocator, .{ .slot = @intCast(offset + 1), .mask = mask, .displaced = displaced });
    }

    fn addConditional(self: *Placer, slot: u32, id: u8) void {
        self.conditional[self.conditional_count] = .{ .slot = slot, .id = id };
        self.conditional_count += 1;
    }

    /// The fixed modification (index plus one) on a residue of the selected span, or 0.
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

    /// The number of peptidoforms of the selected span, without building any: a count of the
    /// ways to choose up to `max_variable` candidates, each with one of its modifications, within
    /// the caps.
    pub fn count(self: *Placer) u64 {
        if (self.plan.capped) {
            var counter = Counter{};
            self.forEach(&counter) catch unreachable;
            return counter.forms;
        }
        var ways: [max_variable_limit + 1]u64 = @splat(0);
        ways[0] = 1;
        const limit = self.plan.max_variable;
        for (self.candidates.items) |candidate| {
            const options: u64 = @popCount(candidate.mask);
            var k: usize = limit;
            while (k > 0) : (k -= 1) ways[k] +|= ways[k - 1] *| options;
        }
        var total: u64 = 0;
        for (ways[0 .. @as(usize, limit) + 1]) |value| total +|= value;
        return total;
    }

    /// The number of forms of the selected span whose mass, `base` plus their modifications, lies
    /// in `[min, max]` and is positive. When each candidate has one choice, a form's mass depends
    /// only on how many of each (modification, displaced fixed delta) group it carries, so the walk
    /// is over count vectors weighted by binomial coefficients instead of over forms.
    pub fn countWithin(self: *Placer, base: mass.Mass, min: mass.Mass, max: mass.Mass) u64 {
        var groups: [2 * max_declarations]Group = undefined;
        var len: usize = 0;
        for (self.candidates.items) |candidate| {
            if (@popCount(candidate.mask) != 1) return self.countWithinByForms(base, min, max);
            const id: u8 = @ctz(candidate.mask);
            const delta = self.variable_deltas[id] - candidate.displaced;
            for (groups[0..len]) |*group| {
                if (group.id == id and group.delta == delta) {
                    group.n += 1;
                    break;
                }
            } else {
                if (len == groups.len) return self.countWithinByForms(base, min, max);
                groups[len] = .{ .id = id, .delta = delta, .n = 1 };
                len += 1;
            }
        }
        const start = @as(i128, base) + self.conditional_delta;
        // When even the extremes of the span's forms lie in the window, every form does: without
        // caps that is the sum of C(n, k) over the candidates, with no walk at all.
        if (!self.plan.capped) {
            var lowest: i128 = 0;
            var highest: i128 = 0;
            for (groups[0..len]) |group| {
                lowest = @min(lowest, group.delta);
                highest = @max(highest, group.delta);
            }
            const limit: i128 = self.plan.max_variable;
            const low = start + lowest * limit;
            const high = start + highest * limit;
            if (low > 0 and low >= min and high <= max) {
                return binomialSum(u64, self.candidates.items.len, self.plan.max_variable);
            }
            if (high < min or low > max) return 0;
        }
        return self.walk(groups[0..len], self.plan.max_variable, start, min, max);
    }

    const Group = struct { id: u8, delta: Delta, n: u64 };

    fn walk(self: *Placer, groups: []const Group, remaining: usize, total: i128, min: mass.Mass, max: mass.Mass) u64 {
        if (groups.len == 0) return @intFromBool(total > 0 and total >= min and total <= max);
        const group = groups[0];
        const cap = self.plan.variable[group.id].cap;
        var limit: u64 = @min(remaining, group.n);
        if (cap != 0) limit = @min(limit, cap - self.used[group.id]);
        var sum: u64 = 0;
        var ways: u64 = 1;
        var c: u64 = 0;
        while (true) {
            self.used[group.id] += @intCast(c);
            const rest = self.walk(groups[1..], remaining - c, total + @as(i128, group.delta) * c, min, max);
            self.used[group.id] -= @intCast(c);
            sum +|= ways *| rest;
            if (c == limit) break;
            c += 1;
            ways = ways *| (group.n - c + 1) / c;
        }
        return sum;
    }

    fn countWithinByForms(self: *Placer, base: mass.Mass, min: mass.Mass, max: mass.Mass) u64 {
        var counter = WindowCounter{ .base = base, .min = min, .max = max };
        self.forEach(&counter) catch unreachable;
        return counter.forms;
    }

    const WindowCounter = struct {
        base: mass.Mass,
        min: mass.Mass,
        max: mass.Mass,
        forms: u64 = 0,

        pub fn form(self: *WindowCounter, _: *Placer, _: usize, delta: Delta) error{}!void {
            const total = @as(i128, self.base) + delta;
            self.forms += @intFromBool(total > 0 and total >= self.min and total <= self.max);
        }
    };

    const Counter = struct {
        forms: u64 = 0,

        pub fn form(self: *Counter, _: *Placer, _: usize, _: Delta) error{}!void {
            self.forms += 1;
        }
    };

    /// Calls `visitor.form(placer, depth, delta)` for each peptidoform of the selected span in
    /// canonical order: the unmodified form first, then by the slots of the variable
    /// modifications, leftmost first, then by declaration order at each slot. `delta` is the sum
    /// of every modification on the span; `choices(depth)` names the variable ones.
    pub fn forEach(self: *Placer, visitor: anytype) !void {
        // Plans without caps never look at the counts of each modification.
        if (self.plan.capped) {
            try self.visit(true, visitor, 0, 0, self.conditional_delta);
        } else {
            try self.visit(false, visitor, 0, 0, self.conditional_delta);
        }
    }

    fn visit(self: *Placer, comptime capped: bool, visitor: anytype, depth: usize, from: usize, delta: Delta) !void {
        try visitor.form(self, depth, delta);
        if (depth == self.plan.max_variable) return;
        for (self.candidates.items[from..], from..) |candidate, index| {
            var mask = candidate.mask;
            while (mask != 0) : (mask &= mask - 1) {
                const id: u8 = @ctz(mask);
                if (capped) {
                    const cap = self.plan.variable[id].cap;
                    if (cap != 0 and self.used[id] == cap) continue;
                    self.used[id] += 1;
                }
                self.chosen[depth] = .{ .candidate = @intCast(index), .id = id };
                try self.visit(capped, visitor, depth + 1, index + 1, delta + self.variable_deltas[id] - candidate.displaced);
                if (capped) self.used[id] -= 1;
            }
        }
    }

    /// The variable modifications of the form being visited, in slot order.
    pub fn choices(self: *const Placer, depth: usize) []const Choice {
        return self.chosen[0..depth];
    }

    /// The slot of a chosen modification.
    pub fn choiceSlot(self: *const Placer, choice: Choice) u32 {
        return self.candidates.items[choice.candidate].slot;
    }

    /// Writes the visited form in ProForma 2.1: `[TERM]-` for the N-terminal group, `X[TERM]` for
    /// a residue, `-[TERM]` for the C-terminal group, every modification inline.
    pub inline fn writeForm(self: *const Placer, depth: usize, writer: *std.Io.Writer) !void {
        const span = self.span;
        const peptide = self.sequence[span.start..span.end];
        const len = peptide.len;
        const marks = self.marks.items;
        const chosen = self.chosen[0..depth];
        // Fixed marks and chosen variable ones, merged by slot; a chosen one replaces a fixed
        // one on its slot.
        var chosen_slots: [max_variable_limit + 1]u32 = undefined;
        for (chosen, chosen_slots[0..depth]) |choice, *slot| slot.* = self.candidates.items[choice.candidate].slot;
        chosen_slots[depth] = std.math.maxInt(u32);
        var mark_at: usize = 0;
        var chosen_at: usize = 0;
        var written: usize = 0;
        while (true) {
            const next_chosen = chosen_slots[chosen_at];
            var slot: usize = undefined;
            var term: []const u8 = undefined;
            if (mark_at < marks.len and marks[mark_at].slot < next_chosen) {
                slot = marks[mark_at].slot;
                term = marks[mark_at].term;
                mark_at += 1;
            } else if (chosen_at < depth) {
                if (mark_at < marks.len and marks[mark_at].slot == next_chosen) mark_at += 1;
                slot = next_chosen;
                term = self.plan.variableTerm(chosen[chosen_at].id);
                chosen_at += 1;
            } else break;
            if (slot == 0) {
                try writer.writeByte('[');
                try writer.writeAll(term);
                try writer.writeAll("]-");
            } else if (slot == len + 1) {
                try writer.writeAll(peptide[written..]);
                written = len;
                try writer.writeAll("-[");
                try writer.writeAll(term);
                try writer.writeByte(']');
            } else {
                try writer.writeAll(peptide[written..slot]);
                written = slot;
                try writer.writeByte('[');
                try writer.writeAll(term);
                try writer.writeByte(']');
            }
        }
        try writer.writeAll(peptide[written..]);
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
    for (unimod.records, unimod_deltas) |record, delta| {
        const tabulated = scaledTenths(record[2]);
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
        const ours_tenths = @as(i128, delta) * 10;
        // Our rounding to the nanodalton adds at most 5e-10 Da.
        allowed += 5;
        try std.testing.expect(@abs(ours_tenths - tabulated) <= allowed);
    }
    // Spot checks against exact decimal sums of the AME2020 masses.
    try std.testing.expectEqual(@as(Delta, 15_994_914_619), unimodDelta(unimodByAccession(35).?));
    try std.testing.expectEqual(@as(Delta, 57_021_463_719), unimodDelta(unimodByAccession(4).?));
    try std.testing.expectEqual(@as(Delta, 304_207_145_303), unimodDelta(unimodByAccession(2016).?));
    try std.testing.expectEqual(@as(Delta, -17_026_549_100), unimodDelta(unimodByName("Gln->pyro-Glu").?));
}

test "[unit] - [unimod]: records are found by name, ignoring case, and by accession" {
    try std.testing.expectEqual(@as(u16, 35), unimodAccession(unimodByName("Oxidation").?));
    try std.testing.expectEqual(@as(u16, 35), unimodAccession(unimodByName("oxidation").?));
    try std.testing.expectEqualStrings("Phospho", unimodName(unimodByAccession(21).?));
    try std.testing.expectEqual(@as(?usize, null), unimodByName("Oxidised"));
    try std.testing.expectEqual(@as(?usize, null), unimodByAccession(14));
    // Sorted by accession, each once.
    for (unimod_accessions[1..], unimod_accessions[0 .. unimod_len - 1]) |accession, previous| try std.testing.expect(previous < accession);
    try std.testing.expectEqual(@as(usize, 1560), unimod_len);
}

test "[unit] - [declarations]: ProForma 2.1 global-modification forms, and failures" {
    const oxidation = try parseDeclaration("[Oxidation]@M");
    try std.testing.expectEqualStrings("Oxidation", oxidation.term);
    try std.testing.expectEqual(@as(?u16, 35), oxidation.accession());
    try std.testing.expectEqual(@as(u8, 0), oxidation.cap);
    const capped = try parseDeclaration("[Phospho]@S,T,Y^2");
    try std.testing.expectEqual(@as(u8, 2), capped.cap);
    try std.testing.expectEqual(@as(usize, 3), capped.target_count);
    try std.testing.expectEqual(@as(u8, 5), (try parseDeclaration("[Oxidation]@M^5")).cap);
    try std.testing.expectEqual(@as(?u16, null), (try parseTerm("+1")).accession());
    try std.testing.expectEqual(@as(?u16, 21), (try parseTerm("Phospho")).accession());
    try std.testing.expectEqual(@as(usize, 1), oxidation.target_count);
    try std.testing.expectEqual(Target{ .where = .anywhere, .residue = 'M' }, oxidation.targets[0]);

    const tmt = try parseDeclaration("[UNIMOD:2016]@K,N-term");
    try std.testing.expectEqual(@as(Delta, 304_207_145_303), tmt.delta);
    try std.testing.expectEqual(Target{ .where = .n_term }, tmt.targets[1]);

    const pyro = try parseDeclaration("[U:Gln->pyro-Glu]@N-term:Q");
    try std.testing.expectEqual(Target{ .where = .n_term, .residue = 'Q' }, pyro.targets[0]);
    const acetyl = try parseDeclaration("[Acetyl]@Protein-N-term,Protein-C-term:K");
    try std.testing.expectEqual(Target{ .where = .protein_n_term }, acetyl.targets[0]);
    try std.testing.expectEqual(Target{ .where = .protein_c_term, .residue = 'K' }, acetyl.targets[1]);

    try std.testing.expectEqual(@as(Delta, 57_021_463_719), (try parseDeclaration("[Formula:C2H3NO]@C")).delta);
    try std.testing.expectEqual(@as(Delta, 18_025_433_739), (try parseDeclaration("[Formula:[13C2][12C-2]H2N]@K")).delta);
    try std.testing.expectEqual(@as(Delta, -18_010_565_000), (try parseDeclaration("[-18.010565]@C-term")).delta);
    // A name holding brackets is still one term.
    try std.testing.expectEqualStrings("Xlink:DTSSP[88]", (try parseDeclaration("[Xlink:DTSSP[88]]@K")).term);

    const unknown = [_][]const u8{ "[Oxidised]@M", "[UNIMOD:14]@M", "[UNIMOD:x]@M", "[UNIMOD:99999]@M", "[UNIMOD:3_5]@M", "[UNIMOD:+35]@M", "[UNIMOD:]@M" };
    for (unknown) |text| try std.testing.expectError(error.UnknownModification, parseDeclaration(text));
    const invalid = [_][]const u8{
        "",                 "Oxidation@M",       "[Oxidation]",        "[Oxidation]@",    "[Oxidation]M",
        "[Oxidation]@m",    "[Oxidation]@X",     "[Oxidation]@B",      "[Oxidation]@MM",  "[Oxidation]@M,M",
        "[Oxidation]@M,",   "[]@M",              "[Formula:Xx]@M",     "[+1e3]@M",        "[Oxidation]@n-term",
        "[Acetyl]@N-term:", "[Acetyl]@N-term:X", "[Acetyl]@Protein-N", "[Oxidation@M",    "[[Oxidation]@M",
        "[Oxidation]@M^0",  "[Oxidation]@M^6",   "[Oxidation]@M^",     "[Oxidation]@M^x", "[Oxidation]@M^+1",
        "[Oxidation]@^1",   "[Oxidation]@M^1^1", "[Oxidation]@M^0_2",
    };
    for (invalid) |text| try std.testing.expectError(error.InvalidModification, parseDeclaration(text));
}

test "[failure] - [plans]: conflicting, repeated, and capped fixed modifications are refused" {
    var plan = Plan{};
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Formula:C2H3NO]@C"));
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Acetyl]@N-term:C"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Carbamidomethyl]@C"));
    try std.testing.expectError(error.CappedFixedModification, plan.add(.fixed, "[Oxidation]@M^1"));
    // A variable modification may take a fixed one's slot: it replaces it there.
    try plan.add(.variable, "[Oxidation]@C,M");
    try plan.add(.fixed, "[TMT6plex]@N-term");
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Acetyl]@Protein-N-term"));
    try plan.add(.variable, "[Acetyl]@Protein-N-term^1");
    try std.testing.expectError(error.InvalidVariableLimit, plan.setMaxVariable(6));
    // A failed add leaves the plan as it was.
    try std.testing.expectEqual(@as(u8, 2), plan.fixed_count);
    try std.testing.expectEqual(@as(u8, 2), plan.variable_count);
    // A cap counts only when it is below the limit.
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
}

/// The reference: every slot's options from the declarations alone, every combination within
/// the limit, sorted canonically.
const Oracle = struct {
    const Form = struct { text: []const u8, mass: i128, key: []const u32 };

    fn matches(target: Target, slot: usize, peptide: []const u8, span: SpanContext) bool {
        const len = peptide.len;
        if (slot == 0) return target.residue == 0 and (target.where == .n_term or (target.where == .protein_n_term and span.protein_n));
        if (slot == len + 1) return target.residue == 0 and (target.where == .c_term or (target.where == .protein_c_term and span.protein_c));
        if (target.residue != peptide[slot - 1]) return false;
        const first = slot == 1;
        const last = slot == len;
        return switch (target.where) {
            .anywhere => true,
            .n_term => first,
            .protein_n_term => first and span.protein_n,
            .c_term => last,
            .protein_c_term => last and span.protein_c,
        };
    }

    fn forms(
        allocator: std.mem.Allocator,
        fixed: []const Declaration,
        variable: []const Declaration,
        limit: usize,
        peptide: []const u8,
        span: SpanContext,
    ) ![]Form {
        const slots = peptide.len + 2;
        const fixed_at = try allocator.alloc(?usize, slots);
        const options = try allocator.alloc(std.ArrayList(usize), slots);
        for (0..slots) |slot| {
            fixed_at[slot] = null;
            options[slot] = .empty;
            for (fixed, 0..) |declaration, id| {
                for (declaration.targetSlice()) |target| {
                    if (matches(target, slot, peptide, span)) fixed_at[slot] = id;
                }
            }
            // A variable modification may replace a fixed one on its slot.
            for (variable, 0..) |declaration, id| {
                for (declaration.targetSlice()) |target| {
                    if (matches(target, slot, peptide, span)) {
                        try options[slot].append(allocator, id);
                        break;
                    }
                }
            }
        }
        var result: std.ArrayList(Form) = .empty;
        const choice = try allocator.alloc(?usize, slots);
        @memset(choice, null);
        try enumerate(allocator, &result, fixed, variable, limit, peptide, fixed_at, options, choice, 0, 0);
        // Caps: drop the forms with more of a modification than its cap.
        var kept: usize = 0;
        for (result.items) |form| {
            var counts: [max_declarations]usize = @splat(0);
            for (form.key) |key| counts[key % 64] += 1;
            const within = for (variable, 0..) |declaration, id| {
                if (declaration.cap != 0 and counts[id] > declaration.cap) break false;
            } else true;
            if (within) {
                result.items[kept] = form;
                kept += 1;
            }
        }
        result.items.len = kept;
        std.mem.sort(Form, result.items, {}, struct {
            fn less(_: void, a: Form, b: Form) bool {
                return std.mem.order(u32, a.key, b.key) == .lt;
            }
        }.less);
        return result.items;
    }

    fn enumerate(
        allocator: std.mem.Allocator,
        result: *std.ArrayList(Form),
        fixed: []const Declaration,
        variable: []const Declaration,
        limit: usize,
        peptide: []const u8,
        fixed_at: []const ?usize,
        options: []const std.ArrayList(usize),
        choice: []?usize,
        slot: usize,
        used: usize,
    ) !void {
        if (slot == choice.len) {
            var text: std.ArrayList(u8) = .empty;
            var key: std.ArrayList(u32) = .empty;
            var total: i128 = mass.water;
            for (peptide) |letter| total += mass.Residues.standard().of(letter);
            for (0..choice.len) |at| {
                const term: ?[]const u8 = if (choice[at]) |id| blk: {
                    total += variable[id].delta;
                    // Slot then declaration, so sorting the keys sorts the forms canonically.
                    try key.append(allocator, @intCast(at * 64 + id));
                    break :blk variable[id].term;
                } else if (fixed_at[at]) |id| blk: {
                    total += fixed[id].delta;
                    break :blk fixed[id].term;
                } else null;
                if (at == 0) {
                    if (term) |t| try text.print(allocator, "[{s}]-", .{t});
                } else if (at == choice.len - 1) {
                    if (term) |t| try text.print(allocator, "-[{s}]", .{t});
                } else {
                    try text.append(allocator, peptide[at - 1]);
                    if (term) |t| try text.print(allocator, "[{s}]", .{t});
                }
            }
            try result.append(allocator, .{ .text = text.items, .mass = total, .key = key.items });
            return;
        }
        try enumerate(allocator, result, fixed, variable, limit, peptide, fixed_at, options, choice, slot + 1, used);
        if (used == limit) return;
        for (options[slot].items) |id| {
            choice[slot] = id;
            try enumerate(allocator, result, fixed, variable, limit, peptide, fixed_at, options, choice, slot + 1, used + 1);
            choice[slot] = null;
        }
    }
};

const Recorder = struct {
    allocator: std.mem.Allocator,
    base: mass.Mass,
    forms: std.ArrayList(Oracle.Form) = .empty,

    pub fn form(self: *Recorder, placer: *Placer, depth: usize, delta: Delta) !void {
        var text: std.Io.Writer.Allocating = .init(self.allocator);
        try placer.writeForm(depth, &text.writer);
        try self.forms.append(self.allocator, .{ .text = text.written(), .mass = @as(i128, self.base) + delta, .key = &.{} });
    }
};

test "[property] - [placements]: forms, their order, masses, and counts equal a per-slot enumeration" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const pool = [_]struct { Kind, []const u8 }{
        .{ .variable, "[Oxidation]@M" },
        .{ .variable, "[Phospho]@S,T,Y^2" },
        .{ .variable, "[Acetyl]@Protein-N-term,K" },
        .{ .variable, "[Gln->pyro-Glu]@N-term:Q" },
        .{ .variable, "[Deamidated]@N,Q^1" },
        .{ .variable, "[Amidated]@C-term" },
        .{ .variable, "[Methyl]@Protein-C-term:K,C-term,E" },
        // A second choice on K and S, so residues offer several modifications.
        .{ .variable, "[Formyl]@K,S" },
        // Variable modifications on fixed ones' slots, which they replace.
        .{ .variable, "[Methylthio]@C" },
        .{ .variable, "[Propionyl]@N-term" },
        .{ .fixed, "[Carbamidomethyl]@C" },
        .{ .fixed, "[TMT6plex]@N-term" },
        .{ .fixed, "[Formula:H-1N-1O]@Protein-C-term" },
        .{ .fixed, "[Dimethyl]@C-term:R" },
    };
    var seed: u64 = 0x9e3779b97f4a7c15;
    var trials: usize = 0;
    while (trials < 3000) : (trials += 1) {
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        var plan = Plan{};
        var fixed: std.ArrayList(Declaration) = .empty;
        var variable: std.ArrayList(Declaration) = .empty;
        for (pool, 0..) |entry, index| {
            if ((seed >> @intCast(index * 3 % 61)) & 1 == 0) continue;
            plan.add(entry[0], entry[1]) catch continue;
            const declaration = try parseDeclaration(entry[1]);
            switch (entry[0]) {
                .fixed => try fixed.append(allocator, declaration),
                .variable => try variable.append(allocator, declaration),
            }
        }
        try plan.setMaxVariable(@intCast((seed >> 40) % 6));
        const alphabet = "MSTYKQNCEPRGA";
        var protein: [12]u8 = undefined;
        const protein_len = 1 + (seed >> 20) % protein.len;
        var state = seed;
        for (protein[0..protein_len]) |*letter| {
            state = state *% 6364136223846793005 +% 1442695040888963407;
            letter.* = alphabet[(state >> 33) % alphabet.len];
        }
        var placer = Placer.init(allocator, &plan);
        try placer.prepare(protein[0..protein_len]);
        for (0..protein_len) |start| {
            for (start + 1..protein_len + 1) |end| {
                const span = SpanContext{ .start = start, .end = end, .protein_n = start == 0, .protein_c = end == protein_len };
                const peptide = protein[start..end];
                try placer.select(span);
                var base: mass.Mass = mass.water;
                for (peptide) |letter| base += plan.residues().of(letter);
                var recorder = Recorder{ .allocator = allocator, .base = base };
                try placer.forEach(&recorder);
                const expected = try Oracle.forms(allocator, fixed.items, variable.items, plan.max_variable, peptide, span);
                try std.testing.expectEqual(expected.len, recorder.forms.items.len);
                try std.testing.expectEqual(@as(u64, expected.len), placer.count());
                if (!plan.capped) {
                    var counter = Placer.init(allocator, &plan);
                    try counter.prepareCounting(protein[0..protein_len]);
                    try std.testing.expectEqual(@as(u64, expected.len), counter.countSpan(span).forms);
                    try std.testing.expectEqual(placer.candidates.items.len > 0, counter.countSpan(span).modifiable);
                }
                for (expected, recorder.forms.items) |want, got| {
                    try std.testing.expectEqualStrings(want.text, got.text);
                    try std.testing.expectEqual(want.mass, got.mass);
                }
                // Counting within a window, from count vectors, equals the forms in it.
                const low: mass.Mass = (state >> 7) % 2_000 * mass.per_dalton;
                const high = low + (state >> 19) % 1_500 * mass.per_dalton;
                var within: u64 = 0;
                for (expected) |want| within += @intFromBool(want.mass > 0 and want.mass >= low and want.mass <= high);
                try std.testing.expectEqual(within, placer.countWithin(base, low, high));
            }
        }
    }
}

test "[unit] - [declarations]: forms have a mass unless the modifications can take it all away" {
    const cases = [_]struct { declarations: []const struct { Kind, []const u8 }, max_variable: u8, min_len: usize, has_mass: bool }{
        .{ .declarations = &.{.{ .variable, "[Oxidation]@M" }}, .max_variable = 3, .min_len = 1, .has_mass = true },
        // Water and glycine are 75 Da; two pyro-Glu forms take 34 Da.
        .{ .declarations = &.{.{ .variable, "[Gln->pyro-Glu]@N-term:Q" }}, .max_variable = 2, .min_len = 1, .has_mass = true },
        .{ .declarations = &.{.{ .variable, "[-150]@C-term" }}, .max_variable = 1, .min_len = 1, .has_mass = false },
        .{ .declarations = &.{.{ .variable, "[-150]@C-term" }}, .max_variable = 1, .min_len = 3, .has_mass = true },
        // A fixed modification on four end positions takes 4 x 40 Da; two residues weigh at least 114.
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
    const oxidation = unimodByName("Oxidation").?;
    try std.testing.expect(siteCovers(oxidation, .{ .where = .anywhere, .residue = 'M' }));
    try std.testing.expect(siteCovers(oxidation, .{ .where = .n_term, .residue = 'M' }));
    try std.testing.expect(siteCovers(oxidation, .{ .where = .protein_c_term, .residue = 'M' }));
    try std.testing.expect(!siteCovers(oxidation, .{ .where = .anywhere, .residue = 'A' }));
    try std.testing.expect(!siteCovers(oxidation, .{ .where = .n_term }));
    // Oxidation of G only at a C-terminus: covered there, not anywhere.
    try std.testing.expect(siteCovers(oxidation, .{ .where = .c_term, .residue = 'G' }));
    try std.testing.expect(siteCovers(oxidation, .{ .where = .protein_c_term, .residue = 'G' }));
    try std.testing.expect(!siteCovers(oxidation, .{ .where = .anywhere, .residue = 'G' }));
    try std.testing.expect(!siteCovers(oxidation, .{ .where = .n_term, .residue = 'G' }));
    const acetyl = unimodByName("Acetyl").?;
    try std.testing.expect(siteCovers(acetyl, .{ .where = .n_term }));
    try std.testing.expect(siteCovers(acetyl, .{ .where = .protein_n_term }));
    try std.testing.expect(!siteCovers(acetyl, .{ .where = .c_term }));
    // Gln->pyro-Glu: Q at any N-terminus, and so at the protein's.
    const pyro = unimodByName("Gln->pyro-Glu").?;
    try std.testing.expect(siteCovers(pyro, .{ .where = .n_term, .residue = 'Q' }));
    try std.testing.expect(siteCovers(pyro, .{ .where = .protein_n_term, .residue = 'Q' }));
    try std.testing.expect(!siteCovers(pyro, .{ .where = .anywhere, .residue = 'Q' }));

    var plan = Plan{};
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try plan.add(.variable, "[Formula:O]@P");
    try plan.add(.variable, "[Phospho]@S,T,Y");
    try std.testing.expectEqual(@as(?[]const u8, null), plan.outsideUnimodSites());
    try plan.add(.variable, "[Phospho]@G");
    try std.testing.expectEqualStrings("[Phospho]@G", plan.outsideUnimodSites().?);
}

test "[unit] - [unimod]: formulas and sites are written so they parse back" {
    var buffer: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeUnimodFormula(unimodByName("TMTpro").?, &writer);
    try std.testing.expectEqualStrings("H25C8[13C7]N[15N2]O3", writer.buffered());
    // The written formula gives the record's delta again, for every record.
    for (0..unimod_len) |index| {
        writer = std.Io.Writer.fixed(&buffer);
        try writeUnimodFormula(index, &writer);
        var atoms: [64]mass.Atoms = undefined;
        const parsed = mass.parseFormula(writer.buffered(), &atoms) catch {
            // Only records without atoms have an empty formula.
            try std.testing.expectEqual(@as(usize, 0), writer.buffered().len);
            continue;
        };
        try std.testing.expectEqual(unimodDelta(index), try mass.deltaOf(parsed));
        // Every site, written, parses as the position it names.
        for (unimodSites(index)) |site| {
            writer = std.Io.Writer.fixed(&buffer);
            try writeSite(site, &writer);
            _ = try parsePosition(writer.buffered());
        }
    }
    writer = std.Io.Writer.fixed(&buffer);
    try writeSite(.{ .site = 'Q', .position = .any_n_term }, &writer);
    try std.testing.expectEqualStrings("N-term:Q", writer.buffered());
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
            if (unimodAccession(match.first) == 21 and unimodAccession(second) == 35) named = true;
        }
    }
    try std.testing.expect(named);
}

test "[unit] - [unimod]: a terminal group Unimod lists at position Anywhere is at any terminus" {
    const biotin_n = unimodByAccession(1251).?;
    try std.testing.expect(siteCovers(biotin_n, .{ .where = .n_term }));
    try std.testing.expect(siteCovers(biotin_n, .{ .where = .protein_n_term }));
    try std.testing.expect(!siteCovers(biotin_n, .{ .where = .c_term }));
    const biotin_c = unimodByAccession(811).?;
    try std.testing.expect(siteCovers(biotin_c, .{ .where = .c_term }));
    try std.testing.expect(siteCovers(biotin_c, .{ .where = .protein_c_term }));
}

test "[edge] - [placements]: counting within a window includes forms exactly at its bounds" {
    var plan = Plan{};
    try plan.add(.variable, "[Oxidation]@M");
    try plan.setMaxVariable(1);
    var placer = Placer.init(std.testing.allocator, &plan);
    defer placer.deinit();
    try placer.prepare("MK");
    try placer.select(.{ .start = 0, .end = 2, .protein_n = true, .protein_c = true });
    const base = mass.water + mass.Residues.standard().of('M') + mass.Residues.standard().of('K');
    const oxidized = base + @as(mass.Mass, @intCast(unimodDelta(unimodByName("Oxidation").?)));
    // The heaviest form exactly at the lower bound, the lightest exactly at the upper bound.
    try std.testing.expectEqual(@as(u64, 1), placer.countWithin(base, oxidized, oxidized + 1));
    try std.testing.expectEqual(@as(u64, 1), placer.countWithin(base, base - 1, base));
    try std.testing.expectEqual(@as(u64, 2), placer.countWithin(base, base, oxidized));
    try std.testing.expectEqual(@as(u64, 0), placer.countWithin(base, oxidized + 1, oxidized + 2));
    try std.testing.expectEqual(@as(u64, 0), placer.countWithin(base, 0, base - 1));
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
        for (0..max_variable_limit + 1) |limit| {
            var plan = Plan{};
            for (declarations) |text| try plan.add(.variable, text);
            try plan.setMaxVariable(limit);
            var placer = Placer.init(allocator, &plan);
            defer placer.deinit();
            try placer.prepare(&protein);
            var counter = Placer.init(allocator, &plan);
            defer counter.deinit();
            try counter.prepareCounting(&protein);
            for ([_][2]usize{ .{ 0, 6000 }, .{ 17, 5000 }, .{ 900, 5000 } }) |bounds| {
                const span = SpanContext{ .start = bounds[0], .end = bounds[1], .protein_n = bounds[0] == 0, .protein_c = bounds[1] == protein.len };
                try placer.select(span);
                try std.testing.expectEqual(placer.count(), counter.countSpan(span).forms);
            }
        }
    }
}
