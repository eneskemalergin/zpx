//! Modifications: Unimod terms, formulas, and mass deltas declared in ProForma 2.1's
//! global-modification form (`[TERM]@POSITIONS`), compiled into the placement rules of one set
//! definition, and the peptidoforms of each span: counted exactly or enumerated in canonical order.
//!
//! A span has `len + 2` slots: 0 is its N-terminal group, `i + 1` its residue `i`, and `len + 1`
//! its C-terminal group. Each slot carries at most one modification. Fixed modifications take
//! every slot they match; variable ones are optional on the slots fixed ones leave free, at most
//! `max_variable` per peptidoform.

const std = @import("std");

const mass = @import("mass");
const unimod = @import("unimod");

pub const Delta = mass.Delta;

/// The most modifications of each kind one plan holds, and the most positions one declaration lists.
pub const max_declarations = 32;
pub const max_targets = 32;
/// The most variable modifications one peptidoform carries: an 8-byte placement holds three.
pub const max_variable_limit = 3;

// --- Unimod ---

const unimod_len = unimod.records.len;

/// The Unimod table without compositions: what lookups and masses need at run time.
const unimod_accessions: [unimod_len]u16 = blk: {
    @setEvalBranchQuota(100_000);
    var accessions: [unimod_len]u16 = undefined;
    for (unimod.records, &accessions) |record, *accession| accession.* = record[0];
    break :blk accessions;
};
/// Every name, back to back, and where each ends: 16 bits a name instead of a 16-byte slice.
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
const unimod_name_ends: [unimod_len]u16 = blk: {
    @setEvalBranchQuota(100_000);
    var ends: [unimod_len]u16 = undefined;
    var at: usize = 0;
    for (unimod.records, &ends) |record, *end| {
        at += record[1].len;
        end.* = at;
    }
    break :blk ends;
};
const unimod_deltas: [unimod_len]Delta = blk: {
    @setEvalBranchQuota(2_000_000);
    var deltas: [unimod_len]Delta = undefined;
    for (unimod.records, &deltas) |record, *delta| delta.* = compositionDelta(record[3]);
    break :blk deltas;
};

fn compositionDelta(comptime composition: []const struct { mass.Element, i32 }) Delta {
    var atoms: [composition.len]mass.Atoms = undefined;
    for (composition, &atoms) |pair, *slot| slot.* = .{ .element = pair[0], .count = pair[1] };
    return mass.deltaOf(&atoms) catch unreachable;
}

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
    const start = if (index == 0) 0 else unimod_name_ends[index - 1];
    return unimod_names[start..unimod_name_ends[index]];
}

pub fn unimodDelta(index: usize) Delta {
    return unimod_deltas[index];
}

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

/// A parsed `[TERM]@POSITIONS`. `term` borrows the declaration's text inside the brackets.
pub const Declaration = struct {
    term: []const u8,
    delta: Delta,
    /// The Unimod accession when the term names a Unimod record.
    accession: ?u16 = null,
    targets: [max_targets]Target = undefined,
    target_count: usize = 0,

    pub fn targetSlice(self: *const Declaration) []const Target {
        return self.targets[0..self.target_count];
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

    var positions = std.mem.splitScalar(u8, text[close + 2 ..], ',');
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

fn resolveTerm(declaration: *Declaration) DeclarationError!void {
    const term = declaration.term;
    if (term.len == 0) return error.InvalidModification;
    if (std.mem.startsWith(u8, term, "UNIMOD:")) {
        const accession = std.fmt.parseInt(u16, term["UNIMOD:".len..], 10) catch return error.UnknownModification;
        const index = unimodByAccession(accession) orelse return error.UnknownModification;
        declaration.accession = accession;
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
        declaration.accession = unimod_accessions[index];
        declaration.delta = unimod_deltas[index];
    }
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

// --- Plans ---

pub const Kind = enum { fixed, variable };

pub const PlanError = DeclarationError || error{
    /// Two fixed modifications could take one slot.
    ConflictingFixedModifications,
    /// A variable modification whose every position a fixed one always takes.
    UnplaceableModification,
    RepeatedModification,
    TooManyModifications,
    InvalidVariableLimit,
};

const Entry = struct {
    delta: Delta,
    term_start: u16,
    term_len: u16,
    accession: ?u16,
};

/// The modifications of one set definition, compiled into per-slot rules. Plain data: copy it
/// freely; it owns the text of its terms.
pub const Plan = struct {
    max_variable: u8 = 0,
    fixed: [max_declarations]Entry = undefined,
    fixed_count: u8 = 0,
    variable: [max_declarations]Entry = undefined,
    variable_count: u8 = 0,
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
        const entry = Entry{ .delta = declaration.delta, .term_start = term_start, .term_len = @intCast(declaration.term.len), .accession = declaration.accession };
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
        try next.checkPlaceable();
        self.* = next;
    }

    /// Fails when some variable modification can never be placed: every position it lists is one
    /// a fixed modification always takes.
    fn checkPlaceable(self: *const Plan) PlanError!void {
        for (0..self.variable_count) |index| {
            const bit = @as(u32, 1) << @intCast(index);
            var placeable = false;
            for (self.variable_residue, 0..) |row, where| {
                for (row, 0..) |mask, letter| {
                    if (mask & bit == 0) continue;
                    if (self.fixed_residue[0][letter] == 0 and (where == 0 or self.fixed_residue[where][letter] == 0)) placeable = true;
                }
            }
            for (self.variable_group, 0..) |mask, slot| {
                if (mask & bit == 0) continue;
                // The peptide's terminus takes its fixed group modification on every span.
                const peptide_fixed = self.fixed_group[if (slot == 0 or slot == 2) 0 else 1];
                if (peptide_fixed == 0 and self.fixed_group[slot] == 0) placeable = true;
            }
            if (!placeable) return error.UnplaceableModification;
        }
    }

    pub fn setMaxVariable(self: *Plan, limit: usize) PlanError!void {
        if (limit > max_variable_limit) return error.InvalidVariableLimit;
        self.max_variable = @intCast(limit);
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
    pub fn checkResidues(self: *const Plan) error{InvalidModification}!void {
        const standard = mass.Residues.standard();
        for (self.fixed_residue) |row| {
            for (row, 0..) |id, letter| {
                if (id == 0) continue;
                if (@as(i128, standard.masses[letter]) + self.fixed[id - 1].delta <= 0) return error.InvalidModification;
            }
        }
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

    /// How far modifications can move a span's mass from its residues plus water: every
    /// conditional fixed modification and up to `max_variable` variable ones, each direction.
    pub fn deltaBounds(self: *const Plan) struct { up: u64, down: u64 } {
        var up: u64 = 0;
        var down: u64 = 0;
        const conditional = self.conditionalFixed();
        for (conditional[0..self.fixed_count], self.fixed[0..self.fixed_count]) |is_conditional, entry| {
            if (!is_conditional) continue;
            // A conditional fixed modification applies at most once per end of a span.
            if (entry.delta > 0) up +|= 2 * @as(u64, @intCast(entry.delta)) else down +|= 2 * @abs(entry.delta);
        }
        var largest_up: u64 = 0;
        var largest_down: u64 = 0;
        for (self.variable[0..self.variable_count]) |entry| {
            if (entry.delta > 0) largest_up = @max(largest_up, @as(u64, @intCast(entry.delta))) else largest_down = @max(largest_down, @abs(entry.delta));
        }
        up +|= largest_up * self.max_variable;
        down +|= largest_down * self.max_variable;
        return .{ .up = up, .down = down };
    }

    /// Fixed modifications not on a residue anywhere: they depend on the span's ends.
    fn conditionalFixed(self: *const Plan) [max_declarations]bool {
        var conditional: [max_declarations]bool = @splat(false);
        for (self.fixed_group) |id| {
            if (id != 0) conditional[id - 1] = true;
        }
        for (self.fixed_residue[1..]) |row| {
            for (row) |id| if (id != 0) {
                conditional[id - 1] = true;
            };
        }
        return conditional;
    }
};

// --- Peptidoforms of one span ---

/// A slot a variable modification may take, with a bit per allowed variable modification.
pub const Candidate = struct {
    slot: u32,
    mask: u32,
};

/// What a span is: its coordinates in the protein and whether it touches the protein's ends.
pub const SpanContext = struct {
    start: usize,
    end: usize,
    /// The span starts the protein: at its first residue, or after its initiator methionine.
    protein_n: bool,
    protein_c: bool,
};

/// The per-protein and per-span state for one plan. One `Placer` serves a whole input.
pub const Placer = struct {
    allocator: std.mem.Allocator,
    plan: *const Plan,
    sequence: []const u8 = &.{},
    /// Per protein: the number of residues before each position that a variable modification may
    /// take anywhere, and their positions.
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
    span: SpanContext = undefined,
    /// Enumeration state.
    chosen: [max_variable_limit]Choice = undefined,
    /// Per protein, for counting: prefix sums of the choices at each residue a variable
    /// modification may take anywhere, of their squares, and of their cubes; and the number of
    /// residues without a mass before each position.
    sums: std.ArrayList([3]u64) = .empty,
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

    const Choice = struct { candidate: u32, id: u8 };
    const Mark = struct { slot: u32, term: []const u8 };

    pub fn init(allocator: std.mem.Allocator, plan: *const Plan) Placer {
        var single = true;
        for (plan.variable_residue[0], plan.fixed_residue[0]) |mask, fixed| {
            if (fixed == 0 and @popCount(mask) > 1) single = false;
        }
        var classes: [256]u8 = @splat(2);
        for (mass.Residues.standard().masses, 'A'..) |residue_mass, letter| {
            if (residue_mass == 0) continue;
            const index = letter - 'A';
            classes[letter] = @intFromBool(plan.fixed_residue[0][index] == 0 and plan.variable_residue[0][index] != 0);
        }
        return .{ .allocator = allocator, .plan = plan, .anywhere_only = plan.anywhereOnly(), .single_choice = single, .classes = classes };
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

    /// Finds the residues of `sequence` that variable modifications may take anywhere.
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
            } else if (anywhere[index] != 0) {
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
        const fixed = &self.plan.fixed_residue[0];
        const standard = mass.Residues.standard();
        var sum: [3]u64 = .{ 0, 0, 0 };
        var unknown: u32 = 0;
        for (sequence, self.sums.items[0..sequence.len], self.unknown.items[0..sequence.len]) |letter, *sum_slot, *unknown_slot| {
            sum_slot.* = sum;
            unknown_slot.* = unknown;
            const index = letter -% 'A';
            if (index >= 26 or standard.masses[index] == 0) {
                unknown += 1;
                continue;
            }
            const options: u64 = if (fixed[index] == 0) @popCount(anywhere[index]) else 0;
            sum[0] += options;
            sum[1] += options * options;
            sum[2] += options * options * options;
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
    /// ends and the termini join it by convolution.
    pub inline fn countSpan(self: *Placer, span: SpanContext) SpanCount {
        const len = span.end - span.start;
        if (self.anywhere_only and self.single_choice) {
            // Each candidate has one choice: k of n candidates in C(n, k) ways.
            const n: u64 = self.prefix.items[span.end] - self.prefix.items[span.start];
            const total: u64 = switch (self.plan.max_variable) {
                0 => 1,
                1 => 1 + n,
                2 => 1 + n + n *| (n -| 1) / 2,
                else => 1 +| n +| n *| (n -| 1) / 2 +| n *| (n -| 1) *| (n -| 2) / 6,
            };
            return .{ .forms = total, .modifiable = n > 0 };
        }
        if (self.anywhere_only and len <= short_span) {
            // Every residue follows the anywhere rules, and short spans stay within u64.
            const high = self.sums.items[span.end];
            const low = self.sums.items[span.start];
            const e = elementary(u64, high[0] - low[0], high[1] - low[1], high[2] - low[2]);
            var total: u64 = 1;
            for (1..@as(usize, self.plan.max_variable) + 1) |k| total += @intCast(e[k]);
            return .{ .forms = total, .modifiable = high[0] != low[0] };
        }
        return self.countSpanGeneral(span);
    }

    pub const SpanCount = struct { forms: u64, modifiable: bool };
    /// Spans up to this length count in u64 on the fast path.
    const short_span = 4096;

    inline fn countSpanGeneral(self: *Placer, span: SpanContext) SpanCount {
        const len = span.end - span.start;
        if (len > short_span) {
            @branchHint(.unlikely);
            return self.countLongSpan(span);
        }
        return self.countSpanIn(u64, span);
    }

    noinline fn countLongSpan(self: *Placer, span: SpanContext) SpanCount {
        return self.countSpanIn(u128, span);
    }

    /// The count in integers of type `T`: u64 is exact for spans up to `short_span` residues.
    inline fn countSpanIn(self: *const Placer, comptime T: type, span: SpanContext) SpanCount {
        const plan = self.plan;
        const len = span.end - span.start;
        var ends: [max_variable_limit + 1]T = .{ 1, 0, 0, 0 };
        var modifiable = false;
        const n_fixed = plan.fixed_group[0] != 0 or (span.protein_n and plan.fixed_group[2] != 0);
        const n_choices: u32 = if (n_fixed) 0 else @popCount(plan.variable_group[0] | (if (span.protein_n) plan.variable_group[2] else 0));
        const c_fixed = plan.fixed_group[1] != 0 or (span.protein_c and plan.fixed_group[3] != 0);
        const c_choices: u32 = if (c_fixed) 0 else @popCount(plan.variable_group[1] | (if (span.protein_c) plan.variable_group[3] else 0));
        const first = self.residueChoices(span, 0, len);
        const last = if (len > 1) self.residueChoices(span, len - 1, len) else 0;
        for ([_]u32{ n_choices, first, last, c_choices }) |options| {
            if (options == 0) continue;
            modifiable = true;
            var k: usize = max_variable_limit;
            while (k > 0) : (k -= 1) ends[k] += ends[k - 1] * options;
        }
        var interior: [max_variable_limit + 1]T = .{ 1, 0, 0, 0 };
        if (len > 2 and self.single_choice) {
            const n: T = self.prefix.items[span.end - 1] - self.prefix.items[span.start + 1];
            if (n > 0) modifiable = true;
            interior = .{ 1, n, n * (n -| 1) / 2, n * (n -| 1) * (n -| 2) / 6 };
        } else if (len > 2) {
            const high = self.sums.items[span.end - 1];
            const low = self.sums.items[span.start + 1];
            if (high[0] != low[0]) modifiable = true;
            interior = elementary(T, high[0] - low[0], high[1] - low[1], high[2] - low[2]);
        }
        var total: T = 0;
        for (0..@as(usize, plan.max_variable) + 1) |k| {
            for (0..k + 1) |i| total +|= interior[i] *| ends[k - i];
        }
        return .{ .forms = std.math.cast(u64, total) orelse std.math.maxInt(u64), .modifiable = modifiable };
    }

    /// The elementary symmetric sums e0 to e3 from the power sums p1 to p3 (Newton's identities).
    inline fn elementary(comptime T: type, p1_sum: u64, p2_sum: u64, p3_sum: u64) [max_variable_limit + 1]T {
        const p1: T = p1_sum;
        const p2: T = p2_sum;
        const p3: T = p3_sum;
        return .{ 1, p1, (p1 * p1 - p2) / 2, (p1 * p1 * p1 + 2 * p3 - 3 * p1 * p2) / 6 };
    }

    /// The choices of variable modifications on residue `offset` of a span: 0 when a fixed one takes it.
    inline fn residueChoices(self: *const Placer, span: SpanContext, offset: usize, len: usize) u32 {
        const plan = self.plan;
        const index = self.sequence[span.start + offset] - 'A';
        const at_n = offset == 0;
        const at_c = offset == len - 1;
        if (fixedOn(plan, span, index, at_n, at_c) != 0) return 0;
        var mask = plan.variable_residue[0][index];
        if (at_n) mask |= plan.variable_residue[1][index] | (if (span.protein_n) plan.variable_residue[3][index] else 0);
        if (at_c) mask |= plan.variable_residue[2][index] | (if (span.protein_c) plan.variable_residue[4][index] else 0);
        return @popCount(mask);
    }

    /// Collects the span's candidates and conditional fixed modifications.
    pub fn select(self: *Placer, span: SpanContext) !void {
        self.span = span;
        const plan = self.plan;
        self.candidates.clearRetainingCapacity();
        self.marks.clearRetainingCapacity();
        self.conditional_delta = 0;
        const len = span.end - span.start;

        // The N-terminal group.
        const n_fixed = if (plan.fixed_group[0] != 0) plan.fixed_group[0] else if (span.protein_n) plan.fixed_group[2] else 0;
        if (n_fixed != 0) {
            self.conditional_delta += plan.fixed[n_fixed - 1].delta;
            try self.marks.append(self.allocator, .{ .slot = 0, .term = plan.fixedTerm(n_fixed - 1) });
        } else {
            const mask = plan.variable_group[0] | (if (span.protein_n) plan.variable_group[2] else 0);
            if (mask != 0) try self.candidates.append(self.allocator, .{ .slot = 0, .mask = mask });
        }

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
                try self.candidates.append(self.allocator, .{ .slot = @intCast(position - span.start + 1), .mask = plan.variable_residue[0][index] });
            }
        }
        if (len > 1) try self.selectResidue(len - 1, len);

        // The C-terminal group.
        const c_fixed = if (plan.fixed_group[1] != 0) plan.fixed_group[1] else if (span.protein_c) plan.fixed_group[3] else 0;
        if (c_fixed != 0) {
            self.conditional_delta += plan.fixed[c_fixed - 1].delta;
            try self.marks.append(self.allocator, .{ .slot = @intCast(len + 1), .term = plan.fixedTerm(c_fixed - 1) });
        } else {
            const mask = plan.variable_group[1] | (if (span.protein_c) plan.variable_group[3] else 0);
            if (mask != 0) try self.candidates.append(self.allocator, .{ .slot = @intCast(len + 1), .mask = mask });
        }
    }

    /// Adds residue `offset` of a span of `len` residues, with its terminal rules, as a
    /// candidate, or its conditional fixed modification to the span's delta.
    fn selectResidue(self: *Placer, offset: usize, len: usize) !void {
        const plan = self.plan;
        const index = self.sequence[self.span.start + offset] - 'A';
        const at_n = offset == 0;
        const at_c = offset == len - 1;
        const fixed_id = self.residueFixed(index, at_n, at_c);
        if (fixed_id != 0) {
            if (plan.fixed_residue[0][index] == 0) {
                self.conditional_delta += plan.fixed[fixed_id - 1].delta;
                try self.marks.append(self.allocator, .{ .slot = @intCast(offset + 1), .term = plan.fixedTerm(fixed_id - 1) });
            }
            return;
        }
        var mask = plan.variable_residue[0][index];
        if (at_n) mask |= plan.variable_residue[1][index] | (if (self.span.protein_n) plan.variable_residue[3][index] else 0);
        if (at_c) mask |= plan.variable_residue[2][index] | (if (self.span.protein_c) plan.variable_residue[4][index] else 0);
        if (mask != 0) try self.candidates.append(self.allocator, .{ .slot = @intCast(offset + 1), .mask = mask });
    }

    /// The fixed modification (index plus one) on a residue of the selected span, or 0.
    fn residueFixed(self: *const Placer, index: usize, at_n: bool, at_c: bool) u8 {
        return fixedOn(self.plan, self.span, index, at_n, at_c);
    }

    /// The fixed modification (index plus one) on a residue of `span`, or 0.
    inline fn fixedOn(plan: *const Plan, span: SpanContext, index: usize, at_n: bool, at_c: bool) u8 {
        const rows = &plan.fixed_residue;
        if (rows[0][index] != 0) return rows[0][index];
        if (at_n and rows[1][index] != 0) return rows[1][index];
        if (at_n and span.protein_n and rows[3][index] != 0) return rows[3][index];
        if (at_c and rows[2][index] != 0) return rows[2][index];
        if (at_c and span.protein_c and rows[4][index] != 0) return rows[4][index];
        return 0;
    }

    /// The number of peptidoforms of the selected span, without building any: a count of the
    /// ways to choose up to `max_variable` candidates, each with one of its modifications.
    pub fn count(self: *const Placer) u64 {
        var ways: [max_variable_limit + 1]u64 = .{ 1, 0, 0, 0 };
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

    /// Calls `visitor.form(placer, delta)` for each peptidoform of the selected span in canonical
    /// order: the unmodified form first, then by the slots of the variable modifications, leftmost
    /// first, then by declaration order at each slot. `delta` is the sum of every modification on
    /// the span; `chosen()` names the variable ones.
    pub fn forEach(self: *Placer, visitor: anytype) !void {
        try self.visit(visitor, 0, 0, self.conditional_delta);
    }

    fn visit(self: *Placer, visitor: anytype, depth: usize, from: usize, delta: Delta) !void {
        try visitor.form(self, depth, delta);
        if (depth == self.plan.max_variable) return;
        for (self.candidates.items[from..], from..) |candidate, index| {
            var mask = candidate.mask;
            while (mask != 0) : (mask &= mask - 1) {
                const id: u8 = @ctz(mask);
                self.chosen[depth] = .{ .candidate = @intCast(index), .id = id };
                try self.visit(visitor, depth + 1, index + 1, delta + self.plan.variable[id].delta);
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
    pub fn writeForm(self: *const Placer, depth: usize, writer: *std.Io.Writer) !void {
        const span = self.span;
        const peptide = self.sequence[span.start..span.end];
        const len = peptide.len;
        const marks = self.marks.items;
        const chosen = self.chosen[0..depth];
        // Fixed marks and chosen variable ones, merged by slot: they never share one.
        var mark_at: usize = 0;
        var chosen_at: usize = 0;
        var written: usize = 0;
        while (mark_at < marks.len or chosen_at < chosen.len) {
            const take_mark = chosen_at == chosen.len or
                (mark_at < marks.len and marks[mark_at].slot < self.candidates.items[chosen[chosen_at].candidate].slot);
            const slot: usize, const term: []const u8 = if (take_mark) blk: {
                defer mark_at += 1;
                break :blk .{ marks[mark_at].slot, marks[mark_at].term };
            } else blk: {
                defer chosen_at += 1;
                const choice = chosen[chosen_at];
                break :blk .{ self.candidates.items[choice.candidate].slot, self.plan.variableTerm(choice.id) };
            };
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
            const difference: i128 = @intCast(@abs(@as(i128, mass.picodaltons(pair[0])) - theirs));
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
    try std.testing.expectEqual(@as(?u16, 35), oxidation.accession);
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

    const unknown = [_][]const u8{ "[Oxidised]@M", "[UNIMOD:14]@M", "[UNIMOD:x]@M", "[UNIMOD:99999]@M" };
    for (unknown) |text| try std.testing.expectError(error.UnknownModification, parseDeclaration(text));
    const invalid = [_][]const u8{
        "",                 "Oxidation@M",       "[Oxidation]",        "[Oxidation]@",   "[Oxidation]M",
        "[Oxidation]@m",    "[Oxidation]@X",     "[Oxidation]@B",      "[Oxidation]@MM", "[Oxidation]@M,M",
        "[Oxidation]@M,",   "[]@M",              "[Formula:Xx]@M",     "[+1e3]@M",       "[Oxidation]@n-term",
        "[Acetyl]@N-term:", "[Acetyl]@N-term:X", "[Acetyl]@Protein-N", "[Oxidation@M",   "[[Oxidation]@M",
    };
    for (invalid) |text| try std.testing.expectError(error.InvalidModification, parseDeclaration(text));
}

test "[failure] - [plans]: conflicting, repeated, and unplaceable modifications are refused" {
    var plan = Plan{};
    try plan.add(.fixed, "[Carbamidomethyl]@C");
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Formula:C2H3NO]@C"));
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Acetyl]@N-term:C"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Carbamidomethyl]@C"));
    try std.testing.expectError(error.UnplaceableModification, plan.add(.variable, "[Oxidation]@C"));
    try plan.add(.variable, "[Oxidation]@C,M");
    try plan.add(.fixed, "[TMT6plex]@N-term");
    try std.testing.expectError(error.ConflictingFixedModifications, plan.add(.fixed, "[Acetyl]@Protein-N-term"));
    try std.testing.expectError(error.UnplaceableModification, plan.add(.variable, "[Acetyl]@Protein-N-term"));
    try std.testing.expectError(error.InvalidVariableLimit, plan.setMaxVariable(4));
    // A failed add leaves the plan as it was.
    try std.testing.expectEqual(@as(u8, 2), plan.fixed_count);
    try std.testing.expectEqual(@as(u8, 1), plan.variable_count);
    try std.testing.expect(!plan.onlyResidueFixed());
    var residue_only = Plan{};
    try residue_only.add(.fixed, "[Carbamidomethyl]@C");
    try std.testing.expect(residue_only.onlyResidueFixed());
    var heavy = Plan{};
    try heavy.add(.fixed, "[-100]@G");
    try std.testing.expectError(error.InvalidModification, heavy.checkResidues());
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
        var fixed_at = try allocator.alloc(?usize, slots);
        var options = try allocator.alloc(std.ArrayList(usize), slots);
        for (0..slots) |slot| {
            fixed_at[slot] = null;
            options[slot] = .empty;
            for (fixed, 0..) |declaration, id| {
                for (declaration.targetSlice()) |target| {
                    if (matches(target, slot, peptide, span)) fixed_at[slot] = id;
                }
            }
            if (fixed_at[slot] != null) continue;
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
        .{ .variable, "[Phospho]@S,T,Y" },
        .{ .variable, "[Acetyl]@Protein-N-term,K" },
        .{ .variable, "[Gln->pyro-Glu]@N-term:Q" },
        .{ .variable, "[Deamidated]@N,Q" },
        .{ .variable, "[Amidated]@C-term" },
        .{ .variable, "[Methyl]@Protein-C-term:K,C-term,E" },
        // A second choice on K and S, so residues offer several modifications.
        .{ .variable, "[Formyl]@K,S" },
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
        try plan.setMaxVariable(@intCast((seed >> 40) % 4));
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
                var counter = Placer.init(allocator, &plan);
                try counter.prepareCounting(protein[0..protein_len]);
                try std.testing.expectEqual(@as(u64, expected.len), counter.countSpan(span).forms);
                try std.testing.expectEqual(placer.candidates.items.len > 0, counter.countSpan(span).modifiable);
                for (expected, recorder.forms.items) |want, got| {
                    try std.testing.expectEqualStrings(want.text, got.text);
                    try std.testing.expectEqual(want.mass, got.mass);
                }
            }
        }
    }
}
