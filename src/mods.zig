//! Modifications: Unimod terms, formulas, and mass deltas declared in ProForma 2.1's
//! global-modification form (`[TERM]@POSITIONS`, optionally `^N`), compiled into the placement
//! rules of one set definition, and the peptidoforms of each span: counted exactly or enumerated
//! in canonical order. Also the compiled Unimod table: lookup by name, accession, and mass.
//!
//! A span has `len + 2` slots: 0 is its N-terminal group, `i + 1` its residue `i`, and `len + 1`
//! its C-terminal group. Each slot carries at most one modification. Fixed modifications take
//! every slot they match; a variable one may take any slot it matches, replacing a fixed one
//! there, at most `max_variable` per peptidoform and at most its cap of each capped one.
//!
//! The `zpx mods` job: the compiled Unimod table, one modification's explanation, and the
//! records and pairs of records matching a mass shift.
//!
//! The Unimod catalog, compiled in: every record's accession, name, tabulated mass, composition,
//! and sites in flat arrays, its exact delta, lookups by name and accession, the search of
//! records and pairs of records by mass, and the resolution of a modification term.
//!
//! A record is named by a `Record` handle, which `byName` and `byAccession` return; a handle is
//! not an accession. A site is a residue, or null for a terminal group, at one of five positions;
//! Unimod's specificities and a declaration's positions share that type.

const std = @import("std");

const mass = @import("mass.zig");
const unimod = @import("unimod.zig");

pub const MAX_DECLARATIONS = 32;
pub const MAX_VARIABLE_LIMIT = 5;

const Delta = mass.Delta;

const MAX_TARGETS = 32;

fn sameEnd(position: Position) [2]Position {
    return if (position.isN()) .{ .n_term, .protein_n_term } else .{ .c_term, .protein_c_term };
}

pub const DeclarationError = TermError;

pub const Declaration = struct {
    term: []const u8,
    delta: Delta,
    record: ?Record = null,
    positions: []const u8 = "",
    targets: [MAX_TARGETS]Site = undefined,
    target_count: usize = 0,
    cap: u8 = 0,

    pub fn targetSlice(self: *const Declaration) []const Site {
        return self.targets[0..self.target_count];
    }

    pub fn accession(self: *const Declaration) ?u16 {
        return if (self.record) |record| record.accession() else null;
    }

    pub fn withinUnimodSites(self: *const Declaration) ?bool {
        const record = self.record orelse return null;
        for (self.targetSlice()) |target| {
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
    const term = try resolve(text[1..close]);
    var declaration = Declaration{ .term = term.text, .delta = term.delta, .record = term.record };

    var rest = text[close + 2 ..];
    if (std.mem.lastIndexOfScalar(u8, rest, '^')) |caret| {
        const cap = decimal(u8, rest[caret + 1 ..]) orelse return error.InvalidModification;
        if (cap == 0 or cap > MAX_VARIABLE_LIMIT) return error.InvalidModification;
        declaration.cap = cap;
        rest = rest[0..caret];
    }
    declaration.positions = rest;
    var positions = std.mem.splitScalar(u8, rest, ',');
    while (positions.next()) |position| {
        const target = try parsePosition(position);
        for (declaration.targetSlice()) |seen| {
            if (seen.position == target.position and seen.residue == target.residue) return error.InvalidModification;
        }
        if (declaration.target_count == MAX_TARGETS) return error.InvalidModification;
        declaration.targets[declaration.target_count] = target;
        declaration.target_count += 1;
    }
    return declaration;
}

pub fn parseTerm(text: []const u8) DeclarationError!Declaration {
    const term = try resolve(text);
    return .{ .term = term.text, .delta = term.delta, .record = term.record };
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

pub const PlanError = DeclarationError || error{
    ConflictingFixedModifications,
    RepeatedModification,
    TooManyModifications,
    InvalidVariableLimit,
    CappedFixedModification,
};

pub const Plan = struct {
    max_variable: u8 = 0,
    strict_sites: bool = false,
    fixed: [MAX_DECLARATIONS]Entry = undefined,
    fixed_count: u8 = 0,
    variable: [MAX_DECLARATIONS]Entry = undefined,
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

    pub fn add(self: *Plan, kind: Kind, text: []const u8) PlanError!void {
        const declaration = try parseDeclaration(text);
        if (kind == .fixed and declaration.cap != 0) return error.CappedFixedModification;
        for (self.declarations[0..self.declaration_count]) |seen| {
            if (std.mem.eql(u8, self.text[seen.start..][0..seen.len], text)) return error.RepeatedModification;
        }
        for (declaration.targetSlice()) |target| {
            if (self.alreadyOn(declaration.record, declaration.term, target)) return error.RepeatedModification;
        }
        if (self.declaration_count == self.declarations.len) return error.TooManyModifications;
        if (self.text.len - self.text_len < text.len) return error.TooManyModifications;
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
        const entry = Entry{ .delta = declaration.delta, .term_start = term_start, .term_len = @intCast(declaration.term.len), .record = declaration.record, .cap = declaration.cap };
        switch (kind) {
            .fixed => {
                if (next.fixed_count == MAX_DECLARATIONS) return error.TooManyModifications;
                const id = next.fixed_count;
                next.fixed[id] = entry;
                next.fixed_count += 1;
                for (declaration.targetSlice()) |target| {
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
                    }
                }
            },
            .variable => {
                if (next.variable_count == MAX_DECLARATIONS) return error.TooManyModifications;
                const bit = @as(u32, 1) << @intCast(next.variable_count);
                next.variable[next.variable_count] = entry;
                next.variable_count += 1;
                for (declaration.targetSlice()) |target| {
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

    fn alreadyOn(self: *const Plan, record: ?Record, term: []const u8, target: Site) bool {
        for (self.fixed[0..self.fixed_count], 1..) |entry, mark| {
            if (!self.sameModification(entry, record, term)) continue;
            if (target.residue == null) {
                for (sameEnd(target.position)) |end| {
                    if (self.fixed_group[@intFromEnum(end) - 1] == mark) return true;
                }
            } else for (self.fixed_residue) |row| {
                if (row[target.residue.? - 'A'] == mark) return true;
            }
        }
        for (self.variable[0..self.variable_count], 0..) |entry, id| {
            if (!self.sameModification(entry, record, term)) continue;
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

    fn sameModification(self: *const Plan, entry: Entry, record: ?Record, term: []const u8) bool {
        if (entry.record) |known| return record == known;
        return record == null and std.mem.eql(u8, self.text[entry.term_start..][0..entry.term_len], term);
    }

    fn updateCapped(self: *Plan) void {
        self.capped = false;
        for (self.variable[0..self.variable_count]) |entry| {
            if (entry.cap != 0 and entry.cap < self.max_variable) self.capped = true;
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

    pub inline fn anywhereCandidate(self: *const Plan, index: usize, slot: u32) Candidate {
        const mask = self.variable_residue[0][index];
        if (mask == 0) return .{ .slot = slot, .mask = 0 };
        const fixed = self.fixed_residue[0][index];
        return .{ .slot = slot, .mask = mask, .displaced = if (fixed != 0) self.fixed[fixed - 1].delta else 0 };
    }

    pub fn setMaxVariable(self: *Plan, limit: usize) PlanError!void {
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

    pub fn residues(self: *const Plan) error{ResidueWithoutMass}!mass.Residues {
        var table = mass.Residues.standard();
        for (self.fixed_residue[0], 'A'..) |id, letter| {
            if (id != 0) try table.shift(@intCast(letter), self.fixed[id - 1].delta);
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
                table.shift(@intCast(letter), self.fixed[id - 1].delta) catch return self.fixedDeclaration(id - 1);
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

    pub fn fixedTerm(self: *const Plan, id: usize) []const u8 {
        const entry = self.fixed[id];
        return self.text[entry.term_start..][0..entry.term_len];
    }

    pub fn variableTerm(self: *const Plan, id: usize) []const u8 {
        const entry = self.variable[id];
        return self.text[entry.term_start..][0..entry.term_len];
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
        for (self.fixed[0..self.fixed_count]) |entry| {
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

    pub fn formsHaveMass(self: *const Plan, min_len: usize) error{ResidueWithoutMass}!bool {
        const standard = mass.Residues.standard();
        const modified = try self.residues();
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
                const delta = self.fixed[id - 1].delta;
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
        for (self.variable[0..self.variable_count]) |entry| {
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
    cap: u8 = 0,
};

pub const Candidate = struct {
    slot: u32,
    mask: u32,
    displaced: Delta = 0,
};

pub const SpanContext = struct {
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
    sums: std.ArrayList([MAX_VARIABLE_LIMIT]u64) = .empty,
    unknown: std.ArrayList(u32) = .empty,
    anywhere_only: bool,
    single_choice: bool,
    classes: [256]u8,

    pub fn init(allocator: std.mem.Allocator, plan: *const Plan) Counter {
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

    pub fn prepare(self: *Counter, sequence: []const u8) !void {
        if (self.single_choice) return self.prepareSingle(sequence);
        self.sequence = sequence;
        try self.sums.resize(self.allocator, sequence.len + 1);
        try self.unknown.resize(self.allocator, sequence.len + 1);
        const anywhere = &self.plan.variable_residue[0];
        const standard = mass.Residues.standard();
        var sum: [MAX_VARIABLE_LIMIT]u64 = @splat(0);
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

    fn prepareSingle(self: *Counter, sequence: []const u8) !void {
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

    pub inline fn countSpan(self: *Counter, span: SpanContext) error{CounterOverflow}!SpanCount {
        std.debug.assert(!self.plan.capped);
        const len = span.end - span.start;
        if (self.anywhere_only and self.single_choice and len <= SHORT_SPAN) {
            const n: u64 = self.prefix.items[span.end] - self.prefix.items[span.start];
            return .{ .forms = binomialSum(u64, n, self.plan.max_variable), .modifiable = n > 0 };
        }
        return self.countSpanGeneral(span);
    }

    pub const SpanCount = struct { forms: u64, modifiable: bool };

    inline fn countSpanGeneral(self: *Counter, span: SpanContext) error{CounterOverflow}!SpanCount {
        const len = span.end - span.start;
        if (len > SHORT_SPAN) {
            @branchHint(.unlikely);
            return self.countLongSpan(span);
        }
        return self.countSpanIn(u64, span);
    }

    noinline fn countLongSpan(self: *Counter, span: SpanContext) error{CounterOverflow}!SpanCount {
        return self.countSpanIn(u128, span);
    }

    inline fn countSpanIn(self: *const Counter, comptime T: type, span: SpanContext) error{CounterOverflow}!SpanCount {
        switch (self.plan.max_variable) {
            inline 0...MAX_VARIABLE_LIMIT => |limit| return self.countSpanUpTo(T, limit, span),
            else => unreachable,
        }
    }

    inline fn countSpanUpTo(self: *const Counter, comptime T: type, comptime limit: usize, span: SpanContext) error{CounterOverflow}!SpanCount {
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
                    // In u128, for long spans, a term past 2^64 - 1 is already an overflow, and
                    // below it the next product fits.
                    if (T != u64 and term > std.math.maxInt(u64)) return error.CounterOverflow;
                    interior[k] = term;
                }
            } else {
                const high = self.sums.items[interior_end];
                const low = self.sums.items[interior_start];
                var power: [MAX_VARIABLE_LIMIT]u64 = undefined;
                for (&power, high, low) |*slot, h, l| slot.* = h - l;
                if (power[0] > 0) modifiable = true;
                const e = elementary(T, power) orelse return error.CounterOverflow;
                inline for (1..limit + 1) |k| interior[k] = e[k];
            }
        }
        if (!ends_have_rules) {
            var total: T = 0;
            inline for (interior) |value| total = std.math.add(T, total, value) catch return error.CounterOverflow;
            return .{ .forms = std.math.cast(u64, total) orelse return error.CounterOverflow, .modifiable = modifiable };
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
        return .{ .forms = std.math.cast(u64, total) orelse return error.CounterOverflow, .modifiable = modifiable };
    }

    inline fn residueChoices(self: *const Counter, span: SpanContext, offset: usize, len: usize) u32 {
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
    candidates: std.ArrayList(Candidate) = .empty,
    fixed_positions: std.ArrayList(u32) = .empty,
    fixed_prefix: std.ArrayList(u32) = .empty,
    marks: std.ArrayList(Mark) = .empty,
    conditional_delta: Delta = 0,
    conditional: [4]Conditional = undefined,
    conditional_count: u8 = 0,
    span: SpanContext = undefined,
    chosen: [MAX_VARIABLE_LIMIT]Choice = undefined,
    used: [MAX_DECLARATIONS]u8 = @splat(0),

    pub const Choice = struct { candidate: u32, id: u8 };
    pub const Conditional = struct { slot: u32, id: u8 };
    const Mark = struct { slot: u32, term: []const u8 };

    pub fn init(allocator: std.mem.Allocator, plan: *const Plan) Placer {
        return .{ .allocator = allocator, .plan = plan };
    }

    pub fn deinit(self: *Placer) void {
        self.prefix.deinit(self.allocator);
        self.positions.deinit(self.allocator);
        self.candidates.deinit(self.allocator);
        self.fixed_positions.deinit(self.allocator);
        self.fixed_prefix.deinit(self.allocator);
        self.marks.deinit(self.allocator);
    }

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

    pub fn select(self: *Placer, span: SpanContext) !void {
        self.span = span;
        const plan = self.plan;
        self.candidates.clearRetainingCapacity();
        self.marks.clearRetainingCapacity();
        self.conditional_delta = 0;
        self.conditional_count = 0;
        const len = span.end - span.start;

        const n_fixed = if (plan.fixed_group[0] != 0) plan.fixed_group[0] else if (span.protein_n) plan.fixed_group[2] else 0;
        var displaced: Delta = 0;
        if (n_fixed != 0) {
            displaced = plan.fixed[n_fixed - 1].delta;
            self.conditional_delta += displaced;
            self.addConditional(0, n_fixed - 1);
            try self.marks.append(self.allocator, .{ .slot = 0, .term = plan.fixedTerm(n_fixed - 1) });
        }
        const n_mask = plan.variableAtN(span.protein_n);
        if (n_mask != 0) try self.candidates.append(self.allocator, .{ .slot = 0, .mask = n_mask, .displaced = displaced });

        try self.selectResidue(0, len);
        for (self.fixed_positions.items[self.fixed_prefix.items[span.start]..self.fixed_prefix.items[span.end]]) |position| {
            const index = self.sequence[position] - 'A';
            try self.marks.append(self.allocator, .{ .slot = @intCast(position - span.start + 1), .term = plan.fixedTerm(plan.fixed_residue[0][index] - 1) });
        }
        if (len > 2) {
            for (self.positions.items[self.prefix.items[span.start + 1]..self.prefix.items[span.end - 1]]) |position| {
                try self.candidates.append(self.allocator, plan.anywhereCandidate(self.sequence[position] - 'A', @intCast(position - span.start + 1)));
            }
        }
        if (len > 1) try self.selectResidue(len - 1, len);

        const c_fixed = if (plan.fixed_group[1] != 0) plan.fixed_group[1] else if (span.protein_c) plan.fixed_group[3] else 0;
        displaced = 0;
        if (c_fixed != 0) {
            displaced = plan.fixed[c_fixed - 1].delta;
            self.conditional_delta += displaced;
            self.addConditional(@intCast(len + 1), c_fixed - 1);
            try self.marks.append(self.allocator, .{ .slot = @intCast(len + 1), .term = plan.fixedTerm(c_fixed - 1) });
        }
        const c_mask = plan.variableAtC(span.protein_c);
        if (c_mask != 0) try self.candidates.append(self.allocator, .{ .slot = @intCast(len + 1), .mask = c_mask, .displaced = displaced });
    }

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
            try self.marks.append(self.allocator, .{ .slot = @intCast(offset + 1), .term = plan.fixedTerm(fixed_id - 1) });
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
        var groups: [2 * MAX_DECLARATIONS]Group = undefined;
        var len: usize = 0;
        for (self.candidates.items) |candidate| {
            if (@popCount(candidate.mask) != 1) return self.countWithinByForms(base, min, max);
            const id: u8 = @ctz(candidate.mask);
            const delta = self.plan.variable[id].delta - candidate.displaced;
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
            if (low > 0 and low >= min and high <= max and self.candidates.items.len <= SHORT_SPAN) {
                return binomialSum(u64, self.candidates.items.len, self.plan.max_variable);
            }
            if (high < min or low > max) return 0;
        }
        return self.walk(groups[0..len], self.plan.max_variable, start, min, max);
    }

    const Group = struct { id: u8, delta: Delta, n: u64 };

    fn walk(self: *Placer, groups: []const Group, remaining: usize, total: i128, min: mass.Mass, max: mass.Mass) error{CounterOverflow}!u64 {
        if (groups.len == 0) return @intFromBool(total > 0 and total >= min and total <= max);
        const group = groups[0];
        const cap = self.plan.variable[group.id].cap;
        var limit: u64 = @min(remaining, group.n);
        if (cap != 0) limit = @min(limit, cap - self.used[group.id]);
        var sum: u64 = 0;
        var ways: ?u64 = 1;
        var c: u64 = 0;
        while (true) {
            self.used[group.id] += @intCast(c);
            const rest = try self.walk(groups[1..], remaining - c, total + @as(i128, group.delta) * c, min, max);
            self.used[group.id] -= @intCast(c);
            if (rest != 0) {
                const counted = std.math.mul(u64, ways orelse return error.CounterOverflow, rest) catch return error.CounterOverflow;
                sum = std.math.add(u64, sum, counted) catch return error.CounterOverflow;
            }
            if (c == limit) break;
            c += 1;
            if (ways) |value| ways = std.math.cast(u64, @as(u128, value) * (group.n - c + 1) / c);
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

    pub fn forEach(self: *Placer, visitor: anytype) !void {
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
                try self.visit(capped, visitor, depth + 1, index + 1, delta + self.plan.variable[id].delta - candidate.displaced);
                if (capped) self.used[id] -= 1;
            }
        }
    }

    pub fn choices(self: *const Placer, depth: usize) []const Choice {
        return self.chosen[0..depth];
    }

    pub fn choiceSlot(self: *const Placer, choice: Choice) u32 {
        return self.candidates.items[choice.candidate].slot;
    }

    pub inline fn writeForm(self: *const Placer, depth: usize, writer: *std.Io.Writer) !void {
        const span = self.span;
        const peptide = self.sequence[span.start..span.end];
        const marks = self.marks.items;
        const chosen = self.chosen[0..depth];
        var chosen_slots: [MAX_VARIABLE_LIMIT + 1]u32 = undefined;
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
            try writeMark(writer, peptide, &written, slot, term);
        }
        try writer.writeAll(peptide[written..]);
    }
};

pub inline fn writeMark(writer: *std.Io.Writer, peptide: []const u8, written: *usize, slot: usize, term: []const u8) std.Io.Writer.Error!void {
    if (slot == 0) {
        try writer.writeByte('[');
        try writer.writeAll(term);
        return writer.writeAll("]-");
    }
    const end = @min(slot, peptide.len);
    try writer.writeAll(peptide[written.*..end]);
    written.* = end;
    try writer.writeAll(if (slot == peptide.len + 1) "-[" else "[");
    try writer.writeAll(term);
    try writer.writeByte(']');
}

inline fn binomialSum(comptime T: type, n: T, limit: usize) T {
    switch (limit) {
        inline 0...MAX_VARIABLE_LIMIT => |top| {
            var total: T = 1;
            var term: T = 1;
            // Below `SHORT_SPAN` residues nothing overflows; once k passes n the term is 0 and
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

inline fn elementary(comptime T: type, power: [MAX_VARIABLE_LIMIT]u64) ?[MAX_VARIABLE_LIMIT + 1]T {
    const S = if (T == u64) i128 else i256;
    var e: [MAX_VARIABLE_LIMIT + 1]S = undefined;
    e[0] = 1;
    inline for (1..MAX_VARIABLE_LIMIT + 1) |k| {
        var sum: S = 0;
        inline for (1..k + 1) |i| {
            const term = e[k - i] * @as(S, power[i - 1]);
            sum = if (i % 2 == 1) sum + term else sum - term;
        }
        e[k] = @divExact(sum, k);
    }
    var result: [MAX_VARIABLE_LIMIT + 1]T = undefined;
    inline for (&result, e) |*slot, value| slot.* = std.math.cast(T, value) orelse return null;
    return result;
}

const SHORT_SPAN = 4096;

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
    try std.testing.expectEqual(Site{ .position = .anywhere, .residue = 'M' }, oxidation.targets[0]);

    const tmt = try parseDeclaration("[UNIMOD:2016]@K,N-term");
    try std.testing.expectEqual(@as(Delta, 304_207_145_303), tmt.delta);
    try std.testing.expectEqual(Site{ .position = .n_term }, tmt.targets[1]);

    const pyro = try parseDeclaration("[U:Gln->pyro-Glu]@N-term:Q");
    try std.testing.expectEqual(Site{ .position = .n_term, .residue = 'Q' }, pyro.targets[0]);
    const acetyl = try parseDeclaration("[Acetyl]@Protein-N-term,Protein-C-term:K");
    try std.testing.expectEqual(Site{ .position = .protein_n_term }, acetyl.targets[0]);
    try std.testing.expectEqual(Site{ .position = .protein_c_term, .residue = 'K' }, acetyl.targets[1]);

    try std.testing.expectEqual(@as(Delta, 57_021_463_719), (try parseDeclaration("[Formula:C2H3NO]@C")).delta);
    try std.testing.expectEqual(@as(Delta, 18_025_433_739), (try parseDeclaration("[Formula:[13C2][12C-2]H2N]@K")).delta);
    try std.testing.expectEqual(@as(Delta, -18_010_565_000), (try parseDeclaration("[-18.010565]@C-term")).delta);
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

test "[failure] - [plans]: one modification is refused on slots it already takes, under any name" {
    var plan = Plan{};
    try plan.add(.variable, "[Oxidation]@M");
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[UNIMOD:35]@M"));
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Oxidation]@N-term:M^1"));
    try plan.add(.variable, "[Acetyl]@N-term");
    try std.testing.expectError(error.RepeatedModification, plan.add(.variable, "[Acetyl]@Protein-N-term"));
    try plan.add(.variable, "[Oxidation]@W");
    try plan.add(.variable, "[Acetyl]@C-term");
    try plan.add(.variable, "[+15.994915]@M");
    try plan.add(.variable, "[Formula:O]@M");
    try std.testing.expectEqual(@as(u8, 6), plan.variable_count);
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
    try std.testing.expectError(error.ResidueWithoutMass, heavy.residues());
    var to_zero = Plan{};
    try to_zero.add(.fixed, "[-57.021463719]@G");
    try std.testing.expectError(error.ResidueWithoutMass, to_zero.checkResidues());
    var to_one = Plan{};
    try to_one.add(.fixed, "[-57.021463718]@G");
    try to_one.checkResidues();
    try std.testing.expectEqual(@as(mass.Mass, 1), (try to_one.residues()).of('G'));
    var terminal = Plan{};
    try terminal.add(.fixed, "[-200]@N-term:G");
    try std.testing.expectEqualStrings("[-200]@N-term:G", terminal.residueWithoutMass().?);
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
    try byName("TMTpro").?.writeFormula(&writer);
    try std.testing.expectEqualStrings("H25C8[13C7]N[15N2]O3", writer.buffered());
    for (0..COUNT) |index| {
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
            var counter = Counter.init(allocator, &plan);
            defer counter.deinit();
            try counter.prepare(&protein);
            for ([_][2]usize{ .{ 0, 6000 }, .{ 17, 5000 }, .{ 900, 5000 } }) |bounds| {
                const span = SpanContext{ .start = bounds[0], .end = bounds[1], .protein_n = bounds[0] == 0, .protein_c = bounds[1] == protein.len };
                try placer.select(span);
                try std.testing.expectEqual(countByChoices(&placer), (try counter.countSpan(span)).forms);
            }
        }
    }
}

/// The mass search's tolerance when the request names none: 0.01 Da.
pub const DEFAULT_TOLERANCE: mass.Mass = 10_000_000;

/// TSV of every record: accession, name, delta, Unimod's tabulated delta, formula, and sites.
pub fn writeTable(writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try writer.writeAll("accession\tname\tdelta\tunimod_delta\tformula\tunimod_sites\n");
    for (0..COUNT) |index| {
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

/// One key per line for a declaration (`[Oxidation]@M^2`, starting with `[`) or a bare term.
pub fn writeExplanation(writer: *std.Io.Writer, text: []const u8) (DeclarationError || std.Io.Writer.Error)!void {
    const is_declaration = text.len > 0 and text[0] == '[';
    const declaration = try if (is_declaration) parseDeclaration(text) else parseTerm(text);
    try writer.print("term: {s}\n", .{declaration.term});
    if (declaration.record) |record| {
        try writer.print("accession: {d}\nname: {s}\n", .{ record.accession(), record.name() });
    }
    try writer.writeAll("delta: ");
    try mass.formatDelta(declaration.delta, writer);
    try writer.writeByte('\n');
    if (declaration.record) |record| {
        try writer.print("unimod_delta: {s}\nformula: ", .{record.tabulated()});
        try record.writeFormula(writer);
        try writer.writeAll("\nunimod_sites: ");
        try writeSites(record, writer);
        try writer.writeByte('\n');
    } else if (std.mem.startsWith(u8, declaration.term, "Formula:")) {
        try writer.print("formula: {s}\n", .{declaration.term["Formula:".len..]});
    }
    if (!is_declaration) return;
    try writer.print("positions: {s}\n", .{declaration.positions});
    if (declaration.cap != 0) try writer.print("cap: {d}\n", .{declaration.cap});
    if (declaration.withinUnimodSites()) |within| try writer.print("within_unimod_sites: {}\n", .{within});
}

/// TSV of every record, and with `pairs` every unordered pair of records, whose delta is within
/// `tolerance` of `target`, closest first.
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
        const accession = decimal(u16, text["UNIMOD:".len..]) orelse return error.UnknownModification;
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
