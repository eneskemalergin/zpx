//! Cleavage rules: what a rule is, where it cuts a protein, how a rule is read from a file, and the
//! `zpx rules` job.
//!
//! - Rules and profiles: the rule types (pocket rules by residue flags, context rules, and no
//!   cleavage), the profiles of `rules_catalog.zig` with their evidence, and resolving a profile by
//!   its canonical name or compiling one from residue flags.
//! - Site finding: a rule's cleavage sites in one sequence, the bonds `i`, `0 < i < len`, where it
//!   cuts, in increasing order. `SiteFinder.boundaries` sizes its own buffer and returns `0`, the
//!   sites, and `len`, valid until its next call. The plan, chosen by the rule's shape and never by
//!   profile, is a scan for K, for K and R, chunked residue sets, an anchored or a chunked context
//!   scan, or the plain per-bond check; every plan finds the same sites.
//! - Rule files: the `zpx.rule.v1` document, one rule as JSON (pockets, contexts, or no cleavage),
//!   compiled to a `Rule` or refused with the field path and the reason, and written back.
//! - Comparison: the bonds of each record where exactly one of two rules cuts, as TSV rows or
//!   counts, one protein's sites under each rule at a time.
//! - The rules job: the catalog as TSV, and one rule explained with its sources and, given a set
//!   definition, the definition's settings.

const std = @import("std");

const definition = @import("definition.zig");
const fasta = @import("fasta.zig");
const streams = @import("streams.zig");
const tsv = @import("tsv.zig");
const catalog = @import("rules_catalog.zig");
const digest = @import("digest.zig");
const Definition = @import("definition.zig").Definition;
const Failure = @import("failure.zig").Failure;
const Suggestion = @import("failure.zig").Suggestion;
const mass = @import("mass.zig");
const mods = @import("mods.zig");

// --- Rules and profiles ---

pub const Direction = enum {
    after,
    before,
};

pub const PocketRule = struct {
    direction: Direction,
    cut: fasta.Set,
    restrict: fasta.Set = .{},
};

pub const PatternAnchor = enum {
    none,
    start,
};

pub const Pattern = struct {
    before: []const fasta.Set = &.{},
    after: []const fasta.Set = &.{},
    anchor: PatternAnchor = .none,
};

pub const ContextAlternative = struct {
    match: Pattern,
    reject: []const Pattern = &.{},
};

pub const ContextRule = struct {
    alternatives: []const ContextAlternative,
    reject: []const Pattern = &.{},
};

pub const Rule = union(enum) {
    pockets: PocketRule,
    context: ContextRule,
    no_cleavage,

    pub fn forEachSet(self: Rule, context: anytype, comptime visit: fn (@TypeOf(context), fasta.Set) void) void {
        switch (self) {
            .no_cleavage => {},
            .pockets => |rule| {
                visit(context, rule.cut);
                visit(context, rule.restrict);
            },
            .context => |rule| {
                for (rule.alternatives) |alternative| {
                    visitPattern(alternative.match, context, visit);
                    for (alternative.reject) |pattern| visitPattern(pattern, context, visit);
                }
                for (rule.reject) |pattern| visitPattern(pattern, context, visit);
            },
        }
    }

    fn visitPattern(pattern: Pattern, context: anytype, comptime visit: fn (@TypeOf(context), fasta.Set) void) void {
        for (pattern.before) |set| visit(context, set);
        for (pattern.after) |set| visit(context, set);
    }
};

pub const EvidenceClass = enum {
    primary_semantic,
    implementation_exact,
    project_owned,
    peer_comparator,
};

pub const EvidenceRelation = enum {
    exact,
    equivalent,
    variant,
};

pub const Evidence = struct {
    class: EvidenceClass,
    relation: EvidenceRelation,
    source: []const u8,
    selector: []const u8,
    revision: []const u8,
    expression: []const u8,
    note: []const u8 = "",
};

pub const ProfileEntry = struct {
    canonical_id: []const u8,
    summary: []const u8,
    rule: Rule,
    evidence: []const Evidence,
};

pub const Profile = struct {
    canonical_id: []const u8,
    rule: Rule,
    summary: ?[]const u8,
    evidence: []const Evidence,

    pub fn jsonStringify(self: Profile, jw: anytype) !void {
        if (self.summary != null) return jw.write(self.canonical_id);
        try write(jw, self);
    }
};

pub const OwnedRule = struct {
    arena: std.heap.ArenaAllocator,
    label: []const u8,
    rule: Rule,

    pub fn profile(self: *const OwnedRule) Profile {
        return .{ .canonical_id = self.label, .rule = self.rule, .summary = null, .evidence = &catalog.CUSTOM_EVIDENCE };
    }

    pub fn deinit(self: *OwnedRule) void {
        self.arena.deinit();
        self.* = undefined;
    }
};

pub const ResolveError = error{
    UnknownProfile,
    EmptyCustomRule,
    ConflictingRuleDirections,
    InvalidRuleResidue,
    RuleTooLong,
    InvalidRuleFile,
};

pub fn catalogIds() []const []const u8 {
    return &CATALOG_IDS;
}

pub const MAX_BYTES: usize = 1 << 20;

pub const Source = union(enum) {
    profile: []const u8,
    residues: struct { after: []const u8 = "", before: []const u8 = "", restrict: []const u8 = "" },
    document: []const u8,
    value: *const std.json.Value,
};

pub fn load(
    allocator: std.mem.Allocator,
    source: Source,
    owned: *?OwnedRule,
    diagnostic: ?*definition.Diagnostic,
) (ResolveError || error{RuleFileTooLarge} || std.mem.Allocator.Error)!Profile {
    switch (source) {
        .profile => |name| return resolve(name),
        .residues => |flags| return compileCustom(flags.after, flags.before, flags.restrict),
        .document => |bytes| {
            std.debug.assert(owned.* == null);
            owned.* = try compile(allocator, bytes, diagnostic);
        },
        .value => |value| {
            std.debug.assert(owned.* == null);
            owned.* = try compileValue(allocator, value, diagnostic);
        },
    }
    return owned.*.?.profile();
}

fn reservedName(name: []const u8) bool {
    if (std.mem.eql(u8, name, catalog.CUSTOM_NAME)) return true;
    _ = resolve(name) catch return false;
    return true;
}

pub fn resolve(name: []const u8) error{UnknownProfile}!Profile {
    for (catalog.PROFILES[0..]) |*entry| {
        if (!std.mem.eql(u8, name, entry.canonical_id)) continue;
        return .{ .canonical_id = entry.canonical_id, .rule = entry.rule, .summary = entry.summary, .evidence = entry.evidence };
    }
    return error.UnknownProfile;
}

pub fn suggest(name: []const u8) ?[]const u8 {
    var suggestion: Suggestion = .{ .given = name };
    for (CATALOG_IDS) |id| suggestion.consider(id);
    return suggestion.best;
}

pub fn compileCustom(
    cut_after: []const u8,
    cut_before: []const u8,
    restrict: []const u8,
) error{ EmptyCustomRule, ConflictingRuleDirections, InvalidRuleResidue, RuleTooLong }!Profile {
    if (cut_after.len > 0 and cut_before.len > 0) return error.ConflictingRuleDirections;
    if (cut_after.len == 0 and cut_before.len == 0) return error.EmptyCustomRule;
    try validateResidues(cut_after);
    try validateResidues(cut_before);
    try validateResidues(restrict);
    const direction: Direction = if (cut_after.len > 0) .after else .before;
    const cut = if (cut_after.len > 0) cut_after else cut_before;
    return .{ .canonical_id = catalog.CUSTOM_NAME, .rule = catalog.pocketRule(direction, cut, restrict), .summary = null, .evidence = &catalog.CUSTOM_EVIDENCE };
}

const CATALOG_IDS = ids: {
    var ids: [catalog.PROFILES.len][]const u8 = undefined;
    for (catalog.PROFILES, 0..) |entry, index| ids[index] = entry.canonical_id;
    break :ids ids;
};

fn validateResidues(bytes: []const u8) error{ RuleTooLong, InvalidRuleResidue }!void {
    if (bytes.len > 26) return error.RuleTooLong;
    for (bytes) |byte| {
        if (byte < 'A' or byte > 'Z') return error.InvalidRuleResidue;
    }
}

// --- Site finding ---

pub const SiteFinder = struct {
    rule: Rule,
    plan: Plan,

    const Plan = union(enum) {
        none,
        after_k,
        after_kr,
        residue_sets: struct { cut: ResidueList, restrict: ResidueList },
        residue,
        context_vector: VectorContext,
        context_anchored: ContextAnchor,
        context,
    };

    pub fn init(rule: Rule) SiteFinder {
        return .{ .rule = rule, .plan = switch (rule) {
            .no_cleavage => .none,
            .pockets => |pocket_rule| residuePlan(pocket_rule),
            .context => |context_rule| contextPlan(context_rule),
        } };
    }

    fn residuePlan(rule: PocketRule) Plan {
        if (rule.direction == .after and rule.restrict.isEmpty()) {
            if (rule.cut.eql(K_SET)) return .after_k;
            if (rule.cut.eql(KR_SET)) return .after_kr;
        }
        const cut = ResidueList.of(rule.cut) orelse return .residue;
        const restrict = ResidueList.of(rule.restrict) orelse return .residue;
        return .{ .residue_sets = .{ .cut = cut, .restrict = restrict } };
    }

    fn contextPlan(rule: ContextRule) Plan {
        const vector = VectorContext.of(rule);
        const anchor = ContextAnchor.of(rule);
        if (vector != null and (anchor == null or vector.?.cost() < anchor.?.cost(rule))) return .{ .context_vector = vector.? };
        if (anchor) |found| return .{ .context_anchored = found };
        return .context;
    }

    fn find(self: *const SiteFinder, sequence: []const u8, out: []usize) usize {
        if (self.plan == .none) return 0;
        return @call(.never_inline, findPlanned, .{ self, sequence, out });
    }

    fn findPlanned(self: *const SiteFinder, sequence: []const u8, out: []usize) usize {
        return switch (self.plan) {
            .none => 0,
            .after_k => findSitesAfterLetters("K", sequence, out),
            .after_kr => findSitesAfterLetters("KR", sequence, out),
            .residue_sets => |sets| findSitesSimdSets(self.rule.pockets, sets.cut, sets.restrict, sequence, out),
            .residue => findSitesResidueGeneric(self.rule.pockets, sequence, out, 0, 0),
            .context_vector => |*vector| findSitesVectorContext(self.rule.context, vector, sequence, out),
            .context_anchored => |anchor| findSitesAnchoredContext(self.rule.context, anchor, sequence, out),
            .context => findSitesGenericContext(self.rule.context, sequence, out, 1, 0),
        };
    }

    pub fn boundaries(self: *const SiteFinder, allocator: std.mem.Allocator, buffer: *std.ArrayList(usize), sequence: []const u8) error{ OutOfMemory, RecordTooLarge }![]const usize {
        try buffer.resize(allocator, @max(std.math.add(usize, sequence.len, 1) catch return error.RecordTooLarge, 2));
        const slots = buffer.items;
        const count = if (sequence.len == 0) 0 else self.find(sequence, slots[1..]);
        slots[0] = 0;
        slots[count + 1] = sequence.len;
        return slots[0 .. count + 2];
    }
};

const SIMD_CHUNK: usize = 32;
const SimdBytes = @Vector(SIMD_CHUNK, u8);
const K_SET = fasta.Set.init("K");
const KR_SET = fasta.Set.init("KR");

fn findSitesAfterLetters(comptime letters: []const u8, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var pos: usize = 0;
    while (sequence.len - pos >= SIMD_CHUNK) {
        const chunk: SimdBytes = sequence[pos..][0..SIMD_CHUNK].*;
        var hits: @Vector(SIMD_CHUNK, bool) = @splat(false);
        inline for (letters) |letter| hits = hits | (chunk == @as(SimdBytes, @splat(letter)));
        var mask = laneMask(hits);
        while (mask != 0) {
            const offset: usize = @intCast(@ctz(mask));
            const site = pos + offset + 1;
            if (site < sequence.len) {
                out[count] = site;
                count += 1;
            }
            mask &= mask - 1;
        }
        pos += SIMD_CHUNK;
    }
    while (pos < sequence.len) : (pos += 1) {
        var hit = false;
        inline for (letters) |letter| hit = hit or sequence[pos] == letter;
        if (!hit) continue;
        const site = pos + 1;
        if (site < sequence.len) {
            out[count] = site;
            count += 1;
        }
    }
    return count;
}

const VectorContext = struct {
    const max_width = 4;
    const max_shifts = 2 * max_width;
    const max_compares = 32;
    const max_sets = 16;
    const max_patterns = 16;
    const max_alternatives = 4;
    const max_rejects = 4;

    const Compare = struct { shift: u8, letter: u8 };
    const SetPlan = struct { compares: u32, negate: bool };
    const PatternPlan = struct { sets: u16 };
    const AlternativePlan = struct { match: u8, rejects: u16 };

    shift_count: usize = 0,
    shifts: [max_shifts]isize = undefined,
    compare_count: usize = 0,
    compares: [max_compares]Compare = undefined,
    set_count: usize = 0,
    sets: [max_sets]SetPlan = undefined,
    pattern_count: usize = 0,
    patterns: [max_patterns]PatternPlan = undefined,
    alternative_count: usize = 0,
    alternatives: [max_alternatives]AlternativePlan = undefined,
    rejects: u16 = 0,
    reach_before: usize = 0,
    reach_after: usize = 0,

    fn of(rule: ContextRule) ?VectorContext {
        if (rule.alternatives.len > max_alternatives or rule.reject.len > max_rejects) return null;
        var plan: VectorContext = .{ .alternative_count = rule.alternatives.len };
        for (rule.alternatives, 0..) |alternative, index| {
            if (alternative.reject.len > max_rejects) return null;
            var rejects: u16 = 0;
            for (alternative.reject) |pattern| rejects |= @as(u16, 1) << (plan.addPattern(pattern) orelse return null);
            plan.alternatives[index] = .{ .match = plan.addPattern(alternative.match) orelse return null, .rejects = rejects };
        }
        for (rule.reject) |pattern| plan.rejects |= @as(u16, 1) << (plan.addPattern(pattern) orelse return null);
        return plan;
    }

    fn addPattern(self: *VectorContext, pattern: Pattern) ?u4 {
        if (pattern.anchor != .none) return null;
        if (pattern.before.len > max_width or pattern.after.len > max_width) return null;
        var sets: u16 = 0;
        for (pattern.before, 0..) |set, offset| sets |= @as(u16, 1) << (self.addSet(set, -@as(isize, @intCast(offset))) orelse return null);
        for (pattern.after, 0..) |set, offset| sets |= @as(u16, 1) << (self.addSet(set, @as(isize, @intCast(offset)) + 1) orelse return null);
        self.reach_before = @max(self.reach_before, pattern.before.len);
        self.reach_after = @max(self.reach_after, pattern.after.len);
        for (self.patterns[0..self.pattern_count], 0..) |existing, index| {
            if (existing.sets == sets) return @intCast(index);
        }
        if (self.pattern_count == max_patterns) return null;
        self.patterns[self.pattern_count] = .{ .sets = sets };
        self.pattern_count += 1;
        return @intCast(self.pattern_count - 1);
    }

    fn addSet(self: *VectorContext, set: fasta.Set, shift: isize) ?u4 {
        var negate = false;
        const list = ResidueList.of(set) orelse blk: {
            negate = true;
            break :blk ResidueList.of(fasta.ALL.without(set)) orelse return null;
        };
        var compares: u32 = 0;
        for (list.bytes[0..list.len]) |letter| compares |= @as(u32, 1) << (self.addCompare(shift, letter) orelse return null);
        for (self.sets[0..self.set_count], 0..) |existing, index| {
            if (existing.compares == compares and existing.negate == negate) return @intCast(index);
        }
        if (self.set_count == max_sets) return null;
        self.sets[self.set_count] = .{ .compares = compares, .negate = negate };
        self.set_count += 1;
        return @intCast(self.set_count - 1);
    }

    fn addCompare(self: *VectorContext, shift: isize, letter: u8) ?u5 {
        const shift_index = for (self.shifts[0..self.shift_count], 0..) |existing, index| {
            if (existing == shift) break index;
        } else blk: {
            self.shifts[self.shift_count] = shift;
            self.shift_count += 1;
            break :blk self.shift_count - 1;
        };
        for (self.compares[0..self.compare_count], 0..) |existing, index| {
            if (existing.shift == shift_index and existing.letter == letter) return @intCast(index);
        }
        if (self.compare_count == max_compares) return null;
        self.compares[self.compare_count] = .{ .shift = @intCast(shift_index), .letter = letter };
        self.compare_count += 1;
        return @intCast(self.compare_count - 1);
    }

    fn cost(self: *const VectorContext) f64 {
        var terms: usize = 0;
        for (self.sets[0..self.set_count]) |set| terms += @popCount(set.compares);
        for (self.patterns[0..self.pattern_count]) |pattern| terms += @popCount(pattern.sets);
        return 7 + 0.6 * @as(f64, @floatFromInt(self.compare_count)) + 3.4 * @as(f64, @floatFromInt(terms));
    }

    inline fn siteMask(self: *const VectorContext, sequence: []const u8, pos: usize) u32 {
        var chunks: [max_shifts]SimdBytes = undefined;
        for (self.shifts[0..self.shift_count], 0..) |shift, index| {
            chunks[index] = sequence[@as(usize, @intCast(@as(isize, @intCast(pos)) + shift))..][0..SIMD_CHUNK].*;
        }
        var equal: [max_compares]u32 = undefined;
        for (self.compares[0..self.compare_count], 0..) |letter_compare, index| {
            equal[index] = laneMask(chunks[letter_compare.shift] == @as(SimdBytes, @splat(letter_compare.letter)));
        }
        var set_masks: [max_sets]u32 = undefined;
        for (self.sets[0..self.set_count], 0..) |set, index| {
            var mask: u32 = 0;
            var rest = set.compares;
            while (rest != 0) : (rest &= rest - 1) mask |= equal[@ctz(rest)];
            set_masks[index] = if (set.negate) ~mask else mask;
        }
        var pattern_masks: [max_patterns]u32 = undefined;
        for (self.patterns[0..self.pattern_count], 0..) |pattern, index| {
            var mask: u32 = ~@as(u32, 0);
            var rest = pattern.sets;
            while (rest != 0) : (rest &= rest - 1) mask &= set_masks[@ctz(rest)];
            pattern_masks[index] = mask;
        }
        var accepted: u32 = 0;
        for (self.alternatives[0..self.alternative_count]) |alternative| {
            var mask = pattern_masks[alternative.match];
            var rest = alternative.rejects;
            while (rest != 0) : (rest &= rest - 1) mask &= ~pattern_masks[@ctz(rest)];
            accepted |= mask;
        }
        var rest = self.rejects;
        while (rest != 0) : (rest &= rest - 1) accepted &= ~pattern_masks[@ctz(rest)];
        return accepted;
    }
};

fn findSitesVectorContext(rule: ContextRule, vector: *const VectorContext, sequence: []const u8, out: []usize) usize {
    const first = @max(vector.reach_before, 1) - 1;
    const tail = @max(vector.reach_after, 1);
    var count = findSitesGenericContextBetween(rule, sequence, out, 1, @min(first + 1, sequence.len), 0);
    var pos = first;
    while (pos + SIMD_CHUNK + tail <= sequence.len) : (pos += SIMD_CHUNK) {
        var mask = vector.siteMask(sequence, pos);
        while (mask != 0) : (mask &= mask - 1) {
            out[count] = pos + @ctz(mask) + 1;
            count += 1;
        }
    }
    return findSitesGenericContext(rule, sequence, out, pos + 1, count);
}

const RESIDUE_FREQUENCY = blk: {
    var table: [26]f64 = @splat(0);
    for ([_]struct { u8, f64 }{
        .{ 'A', 0.0825 }, .{ 'R', 0.0553 }, .{ 'N', 0.0406 }, .{ 'D', 0.0546 }, .{ 'C', 0.0138 },
        .{ 'Q', 0.0393 }, .{ 'E', 0.0672 }, .{ 'G', 0.0707 }, .{ 'H', 0.0227 }, .{ 'I', 0.0591 },
        .{ 'L', 0.0965 }, .{ 'K', 0.0580 }, .{ 'M', 0.0241 }, .{ 'F', 0.0386 }, .{ 'P', 0.0474 },
        .{ 'S', 0.0665 }, .{ 'T', 0.0536 }, .{ 'W', 0.0110 }, .{ 'Y', 0.0292 }, .{ 'V', 0.0686 },
    }) |entry| table[entry[0] - 'A'] = entry[1];
    break :blk table;
};

const ContextAnchor = struct {
    before: ResidueList,
    after: ResidueList,

    fn of(rule: ContextRule) ?ContextAnchor {
        var before = fasta.Set{};
        var after = fasta.Set{};
        for (rule.alternatives) |alternative| {
            const match = &alternative.match;
            if (match.before.len == 0 and match.after.len == 0) return null;
            const use_before = match.after.len == 0 or
                (match.before.len != 0 and match.before[0].count() <= match.after[0].count());
            if (use_before) before = before.with(match.before[0]) else after = after.with(match.after[0]);
        }
        return .{
            .before = ResidueList.of(before) orelse return null,
            .after = ResidueList.of(after) orelse return null,
        };
    }

    inline fn candidates(self: *const ContextAnchor, sequence: []const u8, pos: usize) u32 {
        var mask: u32 = 0;
        if (self.before.len != 0) mask |= self.before.matches(sequence[pos..][0..SIMD_CHUNK].*);
        if (self.after.len != 0) mask |= self.after.matches(sequence[pos + 1 ..][0..SIMD_CHUNK].*);
        return mask;
    }

    fn cost(self: *const ContextAnchor, rule: ContextRule) f64 {
        var positions: usize = 0;
        for (rule.alternatives) |alternative| {
            positions += alternative.match.before.len + alternative.match.after.len;
            for (alternative.reject) |pattern| positions += pattern.before.len + pattern.after.len;
        }
        for (rule.reject) |pattern| positions += pattern.before.len + pattern.after.len;
        const expected = 32 * (frequencyOf(&self.before) + frequencyOf(&self.after));
        return expected * (12 + 2.2 * @as(f64, @floatFromInt(positions)));
    }

    fn frequencyOf(list: *const ResidueList) f64 {
        var total: f64 = 0;
        for (list.bytes[0..list.len]) |byte| {
            if (byte >= 'A' and byte <= 'Z') total += RESIDUE_FREQUENCY[byte - 'A'];
        }
        return total;
    }
};

fn findSitesAnchoredContext(rule: ContextRule, anchor: ContextAnchor, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var pos: usize = 0;
    while (sequence.len - pos > SIMD_CHUNK) : (pos += SIMD_CHUNK) {
        var mask = anchor.candidates(sequence, pos);
        while (mask != 0) : (mask &= mask - 1) {
            const bond = pos + @ctz(mask) + 1;
            if (!contextAccepts(rule, sequence, bond)) continue;
            out[count] = bond;
            count += 1;
        }
    }
    return findSitesGenericContext(rule, sequence, out, pos + 1, count);
}

fn findSitesGenericContext(rule: ContextRule, sequence: []const u8, out: []usize, from: usize, already: usize) usize {
    return findSitesGenericContextBetween(rule, sequence, out, from, sequence.len, already);
}

fn findSitesGenericContextBetween(rule: ContextRule, sequence: []const u8, out: []usize, from: usize, end: usize, already: usize) usize {
    var count = already;
    var bond = @max(from, 1);
    while (bond < end) : (bond += 1) {
        if (!contextAccepts(rule, sequence, bond)) continue;
        out[count] = bond;
        count += 1;
    }
    return count;
}

inline fn contextAccepts(rule: ContextRule, sequence: []const u8, bond: usize) bool {
    var accepted = false;
    for (rule.alternatives) |alternative| {
        if (!patternMatches(alternative.match, sequence, bond)) continue;
        var rejected = false;
        for (alternative.reject) |pattern| {
            if (patternMatches(pattern, sequence, bond)) {
                rejected = true;
                break;
            }
        }
        if (!rejected) {
            accepted = true;
            break;
        }
    }
    if (!accepted) return false;
    for (rule.reject) |pattern| {
        if (patternMatches(pattern, sequence, bond)) return false;
    }
    return true;
}

fn patternMatches(pattern: Pattern, sequence: []const u8, bond: usize) bool {
    if (bond < pattern.before.len or sequence.len - bond < pattern.after.len) return false;
    if (pattern.anchor == .start and bond != pattern.before.len) return false;
    for (pattern.before, 0..) |*set, offset| {
        if (!set.containsLetter(sequence[bond - 1 - offset])) return false;
    }
    for (pattern.after, 0..) |*set, offset| {
        if (!set.containsLetter(sequence[bond + offset])) return false;
    }
    return true;
}

fn findSitesResidueGeneric(rule: PocketRule, sequence: []const u8, out: []usize, from: usize, count: usize) usize {
    return scanResidueSets(rule.direction, rule.cut, rule.restrict, sequence, out, from, count);
}

const ResidueList = struct {
    const capacity = 10;

    bytes: [capacity]u8 = undefined,
    len: usize = 0,

    fn of(set: fasta.Set) ?ResidueList {
        if (set.count() > capacity) return null;
        var list: ResidueList = .{};
        var letters: [26]u8 = undefined;
        for (set.members(&letters)) |letter| {
            list.bytes[list.len] = letter;
            list.len += 1;
        }
        return list;
    }

    inline fn matches(self: *const ResidueList, chunk: SimdBytes) u32 {
        var found: @Vector(SIMD_CHUNK, bool) = @splat(false);
        for (self.bytes[0..self.len]) |byte| found = found | (chunk == @as(SimdBytes, @splat(byte)));
        return laneMask(found);
    }
};

inline fn laneMask(lanes: @Vector(SIMD_CHUNK, bool)) u32 {
    const bits: @Vector(SIMD_CHUNK, u1) = @select(
        u1,
        lanes,
        @as(@Vector(SIMD_CHUNK, u1), @splat(1)),
        @as(@Vector(SIMD_CHUNK, u1), @splat(0)),
    );
    return @bitCast(bits);
}

fn findSitesSimdSets(rule: PocketRule, cut: ResidueList, restrict: ResidueList, sequence: []const u8, out: []usize) usize {
    var count: usize = 0;
    var pos: usize = 0;
    switch (rule.direction) {
        .after => {
            while (sequence.len - pos > SIMD_CHUNK) : (pos += SIMD_CHUNK) {
                var mask = cut.matches(sequence[pos..][0..SIMD_CHUNK].*);
                if (mask == 0) continue;
                if (restrict.len != 0) mask &= ~restrict.matches(sequence[pos + 1 ..][0..SIMD_CHUNK].*);
                while (mask != 0) : (mask &= mask - 1) {
                    out[count] = pos + @ctz(mask) + 1;
                    count += 1;
                }
            }
        },
        .before => {
            pos = 1;
            while (sequence.len >= pos and sequence.len - pos >= SIMD_CHUNK) : (pos += SIMD_CHUNK) {
                const chunk: SimdBytes = sequence[pos..][0..SIMD_CHUNK].*;
                var mask = cut.matches(chunk) & ~restrict.matches(chunk);
                while (mask != 0) : (mask &= mask - 1) {
                    out[count] = pos + @ctz(mask);
                    count += 1;
                }
            }
        },
    }
    return findSitesResidueGeneric(rule, sequence, out, pos, count);
}

fn scanResidueSets(direction: Direction, cut: fasta.Set, restrict: fasta.Set, sequence: []const u8, out: []usize, from: usize, already: usize) usize {
    var count = already;
    switch (direction) {
        .after => {
            var index = from;
            while (index < sequence.len) : (index += 1) {
                if (!cut.contains(sequence[index])) continue;
                const site = index + 1;
                if (site >= sequence.len or restrict.contains(sequence[site])) continue;
                out[count] = site;
                count += 1;
            }
        },
        .before => {
            var index = @max(from, 1);
            while (index < sequence.len) : (index += 1) {
                if (!cut.contains(sequence[index]) or restrict.contains(sequence[index])) continue;
                out[count] = index;
                count += 1;
            }
        },
    }
    return count;
}

// --- Rule files ---

pub fn compile(
    allocator: std.mem.Allocator,
    bytes: []const u8,
    diagnostic: ?*definition.Diagnostic,
) (error{ InvalidRuleFile, RuleFileTooLarge } || std.mem.Allocator.Error)!OwnedRule {
    if (diagnostic) |detail| detail.* = .{};
    if (bytes.len > MAX_BYTES) return error.RuleFileTooLarge;
    var arena = std.heap.ArenaAllocator.init(allocator);
    errdefer arena.deinit();
    const rule_allocator = arena.allocator();

    var scanner = std.json.Scanner.initCompleteInput(rule_allocator, bytes);
    defer scanner.deinit();
    var position: std.json.Diagnostics = .{};
    if (diagnostic != null) scanner.enableDiagnostics(&position);
    const value = std.json.parseFromTokenSourceLeaky(
        std.json.Value,
        rule_allocator,
        &scanner,
        .{},
    ) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => |cause| {
            if (diagnostic) |detail| detail.* = .{ .position = .{ .line = position.getLine(), .column = position.getColumn() }, .cause = cause };
            return error.InvalidRuleFile;
        },
    };
    const compiled = compileRuleDocument(rule_allocator, &value, diagnostic) catch |err| {
        if (err == error.InvalidRuleFile) if (diagnostic) |detail| definition.locate(rule_allocator, bytes, detail);
        return err;
    };
    return .{
        .arena = arena,
        .label = compiled.label,
        .rule = compiled.rule,
    };
}

fn compileValue(
    allocator: std.mem.Allocator,
    value: *const std.json.Value,
    diagnostic: ?*definition.Diagnostic,
) (error{InvalidRuleFile} || std.mem.Allocator.Error)!OwnedRule {
    if (diagnostic) |detail| detail.* = .{};
    var arena = std.heap.ArenaAllocator.init(allocator);
    errdefer arena.deinit();
    const rule_allocator = arena.allocator();
    const compiled = try compileRuleDocument(rule_allocator, value, diagnostic);
    const label = try rule_allocator.dupe(u8, compiled.label);
    return .{
        .arena = arena,
        .label = label,
        .rule = compiled.rule,
    };
}

fn write(jw: anytype, profile: Profile) !void {
    try jw.beginObject();
    try jw.objectField("schema");
    try jw.write(RULE_FILE_SCHEMA);
    try jw.objectField("name");
    if (std.mem.eql(u8, profile.canonical_id, catalog.CUSTOM_NAME)) {
        const pocket = profile.rule.pockets;
        var buffer: [80]u8 = undefined;
        var name = std.Io.Writer.fixed(&buffer);
        name.print("custom-{s}-", .{@tagName(pocket.direction)}) catch unreachable;
        writeLetters(&name, pocket.cut) catch unreachable;
        if (pocket.restrict.bits != 0) {
            name.writeAll("-restrict-") catch unreachable;
            writeLetters(&name, pocket.restrict) catch unreachable;
        }
        try jw.write(name.buffered());
    } else {
        try jw.write(profile.canonical_id);
    }
    try jw.objectField("kind");
    try jw.write(@tagName(profile.rule));
    try jw.objectField("alphabet");
    try jw.write(RULE_FILE_ALPHABET);
    try jw.objectField("boundary");
    try jw.write("internal");
    switch (profile.rule) {
        .pockets => |pocket| {
            try jw.objectField("direction");
            try jw.write(@tagName(pocket.direction));
            try jw.objectField("cut");
            try writeSet(jw, pocket.cut);
            try jw.objectField("restrict");
            try writeSet(jw, pocket.restrict);
        },
        .context => |context| {
            try jw.objectField("accept");
            try jw.beginArray();
            for (context.alternatives) |alternative| {
                try jw.beginObject();
                try writePatternFields(jw, alternative.match);
                try jw.objectField("reject");
                try writePatterns(jw, alternative.reject);
                try jw.endObject();
            }
            try jw.endArray();
            try jw.objectField("reject");
            try writePatterns(jw, context.reject);
        },
        .no_cleavage => {},
    }
    try jw.endObject();
}

fn writePatterns(jw: anytype, patterns: []const Pattern) !void {
    try jw.beginArray();
    for (patterns) |pattern| {
        try jw.beginObject();
        try writePatternFields(jw, pattern);
        try jw.endObject();
    }
    try jw.endArray();
}

fn writePatternFields(jw: anytype, pattern: Pattern) !void {
    for ([_][]const u8{ "before", "after" }, [_][]const fasta.Set{ pattern.before, pattern.after }) |key, sets| {
        try jw.objectField(key);
        try jw.beginArray();
        for (sets) |set| {
            if (set.bits == 0) try jw.write(.{ .include = "A", .exclude = "A" }) else try writeSet(jw, set);
        }
        try jw.endArray();
    }
    try jw.objectField("anchor");
    try jw.write(@tagName(pattern.anchor));
}

fn writeSet(jw: anytype, set: fasta.Set) !void {
    var buffer: [26]u8 = undefined;
    var letters = std.Io.Writer.fixed(&buffer);
    writeLetters(&letters, set) catch unreachable;
    try jw.write(letters.buffered());
}

fn writeLetters(writer: *std.Io.Writer, set: fasta.Set) std.Io.Writer.Error!void {
    var letter: u8 = 'A';
    while (letter <= 'Z') : (letter += 1) {
        if (set.contains(letter)) try writer.writeByte(letter);
    }
}

const RULE_FILE_SCHEMA = "zpx.rule.v1";
const RULE_FILE_ALPHABET = fasta.LETTERS;
const MAX_RULE_FILE_ALTERNATIVES: usize = 64;
const MAX_RULE_FILE_PATTERNS: usize = 128;
const MAX_RULE_FILE_WIDTH: usize = 8;

const RULE_FILE_POCKET_KEYS = [_][]const u8{
    "schema",
    "name",
    "kind",
    "alphabet",
    "boundary",
    "direction",
    "cut",
    "restrict",
};
const RULE_FILE_CONTEXT_KEYS = [_][]const u8{
    "schema",
    "name",
    "kind",
    "alphabet",
    "boundary",
    "accept",
    "reject",
};
const RULE_FILE_NO_CLEAVAGE_KEYS = [_][]const u8{
    "schema",
    "name",
    "kind",
    "alphabet",
    "boundary",
};

const RuleDocument = struct {
    label: []const u8,
    rule: Rule,
};

fn compileRuleDocument(
    rule_allocator: std.mem.Allocator,
    value: *const std.json.Value,
    diagnostic: ?*definition.Diagnostic,
) (error{InvalidRuleFile} || std.mem.Allocator.Error)!RuleDocument {
    const object = try ruleFileObject(value, "$", diagnostic);

    const schema = try ruleFileString(&object, "schema", diagnostic);
    if (!std.mem.eql(u8, schema, RULE_FILE_SCHEMA)) return invalidRuleField(diagnostic, "schema", "expected zpx.rule.v1");

    const label = try ruleFileString(&object, "name", diagnostic);
    validateRuleLabel(label) catch return invalidRuleField(diagnostic, "name", "expected 1 through 128 bytes without ASCII whitespace or control bytes");
    if (reservedName(label)) return invalidRuleField(diagnostic, "name", "names a catalog profile or custom; a rule file takes a name of its own");

    const alphabet = try ruleFileString(&object, "alphabet", diagnostic);
    if (!std.mem.eql(u8, alphabet, RULE_FILE_ALPHABET)) return invalidRuleField(diagnostic, "alphabet", "expected ABCDEFGHIJKLMNOPQRSTUVWXYZ");

    const boundary = try ruleFileString(&object, "boundary", diagnostic);
    if (!std.mem.eql(u8, boundary, "internal")) return invalidRuleField(diagnostic, "boundary", "expected internal");

    const kind = std.meta.stringToEnum(std.meta.Tag(Rule), try ruleFileString(&object, "kind", diagnostic)) orelse
        return invalidRuleField(diagnostic, "kind", "expected pockets, context, or no_cleavage");
    try validateRuleFileKeys(&object, switch (kind) {
        .pockets => &RULE_FILE_POCKET_KEYS,
        .context => &RULE_FILE_CONTEXT_KEYS,
        .no_cleavage => &RULE_FILE_NO_CLEAVAGE_KEYS,
    }, diagnostic);
    const rule: Rule = switch (kind) {
        .pockets => try parsePocketRule(&object, diagnostic),
        .context => try parseContextRule(rule_allocator, &object, diagnostic),
        .no_cleavage => .no_cleavage,
    };

    return .{ .label = label, .rule = rule };
}

fn invalidRuleField(diagnostic: ?*definition.Diagnostic, key: ?[]const u8, message: []const u8) error{InvalidRuleFile} {
    definition.recordField(diagnostic, key, message);
    return error.InvalidRuleFile;
}

fn ruleFileObject(value: *const std.json.Value, key: ?[]const u8, diagnostic: ?*definition.Diagnostic) error{InvalidRuleFile}!std.json.ObjectMap {
    return switch (value.*) {
        .object => |object| object,
        else => invalidRuleField(diagnostic, key, "expected an object"),
    };
}

fn ruleFileString(
    object: *const std.json.ObjectMap,
    key: []const u8,
    diagnostic: ?*definition.Diagnostic,
) error{InvalidRuleFile}![]const u8 {
    const value = object.get(key) orelse return invalidRuleField(diagnostic, key, "required field");
    return switch (value) {
        .string => |text| text,
        else => invalidRuleField(diagnostic, key, "expected a string"),
    };
}

fn ruleFileOptionalString(
    object: *const std.json.ObjectMap,
    key: []const u8,
    diagnostic: ?*definition.Diagnostic,
) error{InvalidRuleFile}!?[]const u8 {
    const value = object.get(key) orelse return null;
    return switch (value) {
        .string => |text| text,
        else => invalidRuleField(diagnostic, key, "expected a string"),
    };
}

fn ruleFileArray(
    object: *const std.json.ObjectMap,
    key: []const u8,
    required: bool,
    diagnostic: ?*definition.Diagnostic,
) error{InvalidRuleFile}![]const std.json.Value {
    const value = object.get(key) orelse {
        if (required) return invalidRuleField(diagnostic, key, "required field");
        return &.{};
    };
    return switch (value) {
        .array => |array| array.items,
        else => invalidRuleField(diagnostic, key, "expected an array"),
    };
}

fn validateRuleFileKeys(
    object: *const std.json.ObjectMap,
    allowed: []const []const u8,
    diagnostic: ?*definition.Diagnostic,
) error{InvalidRuleFile}!void {
    if (definition.unknownKey(object, allowed)) |key| return invalidRuleField(diagnostic, key, "unknown field");
}

fn parsePocketRule(
    object: *const std.json.ObjectMap,
    diagnostic: ?*definition.Diagnostic,
) error{InvalidRuleFile}!Rule {
    const direction_name = try ruleFileString(object, "direction", diagnostic);
    const direction = if (std.mem.eql(u8, direction_name, "after"))
        Direction.after
    else if (std.mem.eql(u8, direction_name, "before"))
        Direction.before
    else
        return invalidRuleField(diagnostic, "direction", "expected after or before");
    const cut = try ruleFileString(object, "cut", diagnostic);
    const restrict = try ruleFileOptionalString(object, "restrict", diagnostic) orelse "";
    if (cut.len == 0) return invalidRuleField(diagnostic, "cut", "expected a nonempty residue set");
    try validateRuleResidues(cut, "cut", diagnostic);
    try validateRuleResidues(restrict, "restrict", diagnostic);
    return .{ .pockets = .{ .direction = direction, .cut = fasta.Set.init(cut), .restrict = fasta.Set.init(restrict) } };
}

fn parseContextRule(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    diagnostic: ?*definition.Diagnostic,
) (error{InvalidRuleFile} || std.mem.Allocator.Error)!Rule {
    const alternatives = try ruleFileArray(object, "accept", true, diagnostic);
    if (alternatives.len == 0 or alternatives.len > MAX_RULE_FILE_ALTERNATIVES) {
        return invalidRuleField(diagnostic, "accept", "expected 1 through 64 alternatives");
    }

    var parsed_alternatives: std.ArrayList(ContextAlternative) = .empty;
    var pattern_count: usize = 0;
    for (alternatives, 0..) |*alternative_value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) definition.prependKey(diagnostic, "accept", index);
        const match = try parseRulePattern(allocator, alternative_value, true, diagnostic);
        const alternative_object = try ruleFileObject(alternative_value, null, diagnostic);
        const local_reject = try parseRulePatterns(
            allocator,
            &alternative_object,
            "reject",
            &pattern_count,
            diagnostic,
        );
        try addRulePattern(&pattern_count, diagnostic);
        try parsed_alternatives.append(allocator, .{
            .match = match,
            .reject = local_reject,
        });
    }

    const global_reject = try parseRulePatterns(allocator, object, "reject", &pattern_count, diagnostic);
    const alternative_slice = try parsed_alternatives.toOwnedSlice(allocator);
    return .{ .context = .{
        .alternatives = alternative_slice,
        .reject = global_reject,
    } };
}

fn parseRulePatterns(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    key: []const u8,
    pattern_count: *usize,
    diagnostic: ?*definition.Diagnostic,
) (error{InvalidRuleFile} || std.mem.Allocator.Error)![]const Pattern {
    const values = try ruleFileArray(object, key, false, diagnostic);
    if (values.len > MAX_RULE_FILE_PATTERNS) return invalidRuleField(diagnostic, key, "expected at most 128 patterns in the whole rule");

    var patterns: std.ArrayList(Pattern) = .empty;
    for (values, 0..) |*value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) definition.prependKey(diagnostic, key, index);
        const pattern = try parseRulePattern(allocator, value, false, diagnostic);
        try addRulePattern(pattern_count, diagnostic);
        try patterns.append(allocator, pattern);
    }
    return patterns.toOwnedSlice(allocator);
}

fn parseRulePattern(
    allocator: std.mem.Allocator,
    value: *const std.json.Value,
    allow_reject: bool,
    diagnostic: ?*definition.Diagnostic,
) (error{InvalidRuleFile} || std.mem.Allocator.Error)!Pattern {
    const object = try ruleFileObject(value, null, diagnostic);
    const allowed: []const []const u8 = if (allow_reject)
        &.{ "before", "after", "anchor", "reject" }
    else
        &.{ "before", "after", "anchor" };
    try validateRuleFileKeys(&object, allowed, diagnostic);
    const before = try parseRuleSets(allocator, &object, "before", diagnostic);
    const after = try parseRuleSets(allocator, &object, "after", diagnostic);
    const anchor_name = try ruleFileOptionalString(&object, "anchor", diagnostic) orelse "none";
    const anchor = if (std.mem.eql(u8, anchor_name, "none"))
        PatternAnchor.none
    else if (std.mem.eql(u8, anchor_name, "start"))
        PatternAnchor.start
    else
        return invalidRuleField(diagnostic, "anchor", "expected none or start");
    if (anchor == .start and before.len == 0) return invalidRuleField(diagnostic, "anchor", "start requires a nonempty before array");
    return .{ .before = before, .after = after, .anchor = anchor };
}

fn parseRuleSets(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    key: []const u8,
    diagnostic: ?*definition.Diagnostic,
) (error{InvalidRuleFile} || std.mem.Allocator.Error)![]const fasta.Set {
    const values = try ruleFileArray(object, key, false, diagnostic);
    if (values.len > MAX_RULE_FILE_WIDTH) return invalidRuleField(diagnostic, key, "expected at most 8 positions");

    var sets: std.ArrayList(fasta.Set) = .empty;
    for (values, 0..) |*value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) definition.prependKey(diagnostic, key, index);
        try sets.append(allocator, try parseRuleSet(value, diagnostic));
    }
    return sets.toOwnedSlice(allocator);
}

fn parseRuleSet(value: *const std.json.Value, diagnostic: ?*definition.Diagnostic) error{InvalidRuleFile}!fasta.Set {
    return switch (value.*) {
        .string => |include| blk: {
            if (include.len == 0) return invalidRuleField(diagnostic, null, "expected a nonempty residue set");
            try validateRuleResidues(include, null, diagnostic);
            break :blk fasta.Set.init(include);
        },
        .object => |object| blk: {
            try validateRuleFileKeys(&object, &.{ "include", "exclude" }, diagnostic);
            const include = try ruleFileString(&object, "include", diagnostic);
            const exclude = try ruleFileOptionalString(&object, "exclude", diagnostic) orelse "";
            if (include.len == 0) return invalidRuleField(diagnostic, "include", "expected a nonempty residue set");
            try validateRuleResidues(include, "include", diagnostic);
            try validateRuleResidues(exclude, "exclude", diagnostic);
            break :blk fasta.Set.init(include).without(fasta.Set.init(exclude));
        },
        else => invalidRuleField(diagnostic, null, "expected a residue string or an include/exclude object"),
    };
}

fn addRulePattern(pattern_count: *usize, diagnostic: ?*definition.Diagnostic) error{InvalidRuleFile}!void {
    pattern_count.* += 1;
    if (pattern_count.* > MAX_RULE_FILE_PATTERNS) return invalidRuleField(diagnostic, null, "expected at most 128 patterns in the whole rule");
}

fn validateRuleResidues(bytes: []const u8, key: ?[]const u8, diagnostic: ?*definition.Diagnostic) error{InvalidRuleFile}!void {
    validateResidues(bytes) catch return invalidRuleField(diagnostic, key, "expected at most 26 uppercase A-Z bytes");
}

fn validateRuleLabel(label: []const u8) error{InvalidRuleFile}!void {
    if (label.len == 0 or label.len > 128) return error.InvalidRuleFile;
    for (label) |byte| {
        if (byte < 0x21 or byte == 0x7f) return error.InvalidRuleFile;
    }
}

// --- Comparison ---

pub const Format = enum {
    tsv,
    count,
};

pub const Summary = struct {
    records: u64 = 0,
    residues: u64 = 0,
    first_sites: u64 = 0,
    second_sites: u64 = 0,
    first_only: u64 = 0,
    second_only: u64 = 0,
};

const CONTEXT_WIDTH = 4;

const Difference = struct {
    bond: usize,
    cut_by_first: bool,
};

const Differences = struct {
    first: []const usize,
    second: []const usize,
    i: usize = 0,
    j: usize = 0,

    fn next(self: *Differences) ?Difference {
        while (true) {
            const a = if (self.i < self.first.len) self.first[self.i] else std.math.maxInt(usize);
            const b = if (self.j < self.second.len) self.second[self.j] else std.math.maxInt(usize);
            if (a == b) {
                if (a == std.math.maxInt(usize)) return null;
                self.i += 1;
                self.j += 1;
                continue;
            }
            if (a < b) {
                self.i += 1;
                return .{ .bond = a, .cut_by_first = true };
            }
            self.j += 1;
            return .{ .bond = b, .cut_by_first = false };
        }
    }
};

pub const CompareRequest = struct {
    input: []const u8,
    first: Profile,
    second: Profile,
    format: Format = .tsv,
};

pub fn compare(allocator: std.mem.Allocator, io: std.Io, request: CompareRequest, writer: *std.Io.Writer, failure: *Failure) !Summary {
    if (std.mem.eql(u8, request.first.canonical_id, request.second.canonical_id)) {
        failure.identifier = .init(request.first.canonical_id);
        return error.SameRuleNames;
    }
    var opened = try streams.openInput(allocator, io, request.input, 0, .strict, failure);
    defer opened.deinit();
    return compareReader(allocator, &opened.reader, request.first, request.second, request.format, writer) catch |err| {
        failure.* = opened.stopped(err == error.RecordTooLarge);
        return err;
    };
}

pub fn compareReader(
    allocator: std.mem.Allocator,
    reader: *fasta.Reader,
    first: Profile,
    second: Profile,
    format: Format,
    writer: *std.Io.Writer,
) !Summary {
    if (std.mem.eql(u8, first.canonical_id, second.canonical_id)) return error.SameRuleNames;
    var first_sites: std.ArrayList(usize) = .empty;
    defer first_sites.deinit(allocator);
    var second_sites: std.ArrayList(usize) = .empty;
    defer second_sites.deinit(allocator);

    const first_finder = SiteFinder.init(first.rule);
    const second_finder = SiteFinder.init(second.rule);
    var counts: Summary = .{};
    var wrote_header = false;
    while (try reader.next()) |record| {
        try digest.addCounter(&counts.records, 1);
        try digest.addCounter(&counts.residues, record.sequence.len);
        const sequence = record.sequence;
        if (sequence.len == 0) continue;
        const a = try first_finder.boundaries(allocator, &first_sites, sequence);
        const b = try second_finder.boundaries(allocator, &second_sites, sequence);
        try digest.addCounter(&counts.first_sites, a.len - 2);
        try digest.addCounter(&counts.second_sites, b.len - 2);

        var differences = Differences{ .first = a[1 .. a.len - 1], .second = b[1 .. b.len - 1] };
        if (format == .tsv) try tsv.checkField(record.identifier);
        while (differences.next()) |difference| {
            try digest.addCounter(if (difference.cut_by_first) &counts.first_only else &counts.second_only, 1);
            if (format != .tsv) continue;
            if (!wrote_header) {
                try writer.writeAll("record\tidentifier\tbond\tcut_by\tcontext\n");
                wrote_header = true;
            }
            const bond = difference.bond;
            const left = sequence[bond -| CONTEXT_WIDTH..bond];
            const right = sequence[bond..@min(sequence.len, bond + CONTEXT_WIDTH)];
            const rule = if (difference.cut_by_first) first.canonical_id else second.canonical_id;
            try writer.print("{d}\t{s}\t{d}\t{s}\t{s}|{s}\n", .{ record.number, record.identifier, bond, rule, left, right });
        }
    }
    if (format == .count) {
        try writer.print("records={d}\tresidues={d}\tfirst_sites={d}\tsecond_sites={d}\tfirst_only={d}\tsecond_only={d}\n", .{
            counts.records,      counts.residues,   counts.first_sites,
            counts.second_sites, counts.first_only, counts.second_only,
        });
    }
    return counts;
}

// --- The rules job ---

pub fn writeCatalog(writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try writer.writeAll("name\tkind\tsummary\tsources\n");
    for (catalogIds()) |name| {
        const profile = resolve(name) catch unreachable;
        try writer.print("{s}\t{s}\t{s}\t", .{ name, @tagName(profile.rule), profile.summary.? });
        const evidence = profile.evidence;
        var written: usize = 0;
        for (evidence, 0..) |record, index| {
            for (evidence[0..index]) |earlier| {
                if (std.mem.eql(u8, earlier.source, record.source)) break;
            } else {
                if (written > 0) try writer.writeByte(',');
                try writer.writeAll(record.source);
                written += 1;
            }
        }
        try writer.writeByte('\n');
    }
}

pub fn writeExplanation(writer: *std.Io.Writer, profile: Profile, settings: ?*const Definition) std.Io.Writer.Error!void {
    try writer.print("profile: {s}\n", .{profile.canonical_id});
    if (profile.summary) |summary| try writer.print("summary: {s}\n", .{summary});
    try writer.writeAll("rule:\n");
    try writeRule(writer, profile.rule);
    try writer.writeAll("evidence:\n");
    for (profile.evidence, 0..) |evidence, index| {
        try writer.print("  [{d}]\n", .{index});
        try writer.print("    class: {s}\n", .{@tagName(evidence.class)});
        try writer.print("    relation: {s}\n", .{@tagName(evidence.relation)});
        try writer.print("    source: {s}\n", .{evidence.source});
        try writer.print("    selector: {s}\n", .{evidence.selector});
        try writer.print("    revision: {s}\n", .{evidence.revision});
        try writer.print("    expression: {s}\n", .{evidence.expression});
        try writer.print("    note: {s}\n", .{evidence.note});
    }
    if (settings) |set| try writeSettings(writer, set);
}

fn writeSettings(writer: *std.Io.Writer, set: *const Definition) !void {
    try writer.writeAll("settings:\n");
    try writer.print("  specificity: {s}\n", .{@tagName(set.specificity)});
    if (set.specificity == .none) {
        try writer.writeAll("  missed: not applied\n");
    } else {
        try writer.print("  missed: {d}\n", .{set.missed});
    }
    if (set.length.max) |max| {
        try writer.print("  length: {d}:{d}\n", .{ set.length.min, max });
    } else {
        try writer.print("  length: {d}:\n", .{set.length.min});
    }
    try writer.print("  initiator_met: {}\n", .{set.initiator_met});
    try writer.print("  ambiguity: {s}\n", .{@tagName(set.ambiguity)});
    if (set.mass) |window| {
        try writer.writeAll("  mass: ");
        try mass.formatDaltons(window.min, writer);
        try writer.writeAll(":");
        if (window.max) |max| try mass.formatDaltons(max, writer);
        try writer.writeAll("\n");
    }
    const plan = &set.modifications;
    var texts: [2 * mods.MAX_DECLARATIONS][]const u8 = undefined;
    for (plan.declarationTexts(.fixed, &texts)) |text| try writer.print("  fixed: {s}\n", .{text});
    for (plan.declarationTexts(.variable, &texts)) |text| try writer.print("  variable: {s}\n", .{text});
    if (plan.hasVariable()) try writer.print("  max_variable: {d}\n", .{plan.max_variable});
    if (!plan.isEmpty()) try writer.print("  strict_sites: {}\n", .{plan.strict_sites});
    if (set.decoys) |decoys| try writer.print("  decoys: {s}, collisions {s}\n", .{ @tagName(decoys.method), @tagName(decoys.collisions) });
    if (set.identity) |policy| try writer.print("  identity: {s}\n", .{@tagName(policy)});
}

fn writeRule(writer: *std.Io.Writer, compiled: Rule) !void {
    switch (compiled) {
        .pockets => |rule| {
            try writer.writeAll("  kind: pockets\n");
            try writer.print("  direction: {s}\n", .{@tagName(rule.direction)});
            try writer.writeAll("  cut: ");
            try writeByteSet(writer, rule.cut);
            try writer.writeByte('\n');
            try writer.writeAll("  restrict: ");
            try writeByteSet(writer, rule.restrict);
            try writer.writeByte('\n');
        },
        .context => |rule| {
            try writer.writeAll("  kind: context\n");
            for (rule.alternatives, 0..) |alternative, index| {
                try writePatternExplanation(writer, "accept", index, alternative.match);
                var label_buffer: [32]u8 = undefined;
                const label = std.fmt.bufPrint(&label_buffer, "accept[{d}].reject", .{index}) catch unreachable;
                for (alternative.reject, 0..) |pattern, reject_index| try writePatternExplanation(writer, label, reject_index, pattern);
            }
            for (rule.reject, 0..) |pattern, index| {
                try writePatternExplanation(writer, "reject", index, pattern);
            }
            try writer.writeAll(
                "  context order: nearest to the bond first on each side\n" ++
                    "  example: MQD|A uses before=[[D],[Q],[M]] after=[[A]]\n" ++
                    "  anchor=start requires before to reach the protein start\n" ++
                    "  rejection: local reject blocks its accept alternative; global reject blocks every alternative\n" ++
                    "  example: a second accept for WK|P permits that cut despite a local reject for K|P, but a global reject for K|P blocks it\n",
            );
        },
        .no_cleavage => try writer.writeAll("  kind: no_cleavage\n"),
    }
}

fn writePatternExplanation(
    writer: *std.Io.Writer,
    label: []const u8,
    index: usize,
    pattern: Pattern,
) !void {
    try writer.print("  {s}[{d}]: before=", .{ label, index });
    try writeByteSetList(writer, pattern.before);
    try writer.writeAll(" after=");
    try writeByteSetList(writer, pattern.after);
    try writer.print(" anchor={s}\n", .{@tagName(pattern.anchor)});
}

fn writeByteSetList(writer: *std.Io.Writer, sets: []const fasta.Set) !void {
    try writer.writeByte('[');
    for (sets, 0..) |set, index| {
        if (index > 0) try writer.writeByte(',');
        try writeByteSet(writer, set);
    }
    try writer.writeByte(']');
}

fn writeByteSet(writer: *std.Io.Writer, set: fasta.Set) !void {
    try writer.writeByte('[');
    try writeLetters(writer, set);
    try writer.writeByte(']');
}

// --- Tests ---

test "[failure] - [rule file]: a document over 1 MiB is refused before it is read" {
    const bytes = try std.testing.allocator.alloc(u8, MAX_BYTES + 1);
    defer std.testing.allocator.free(bytes);
    @memset(bytes, ' ');
    var owned: ?OwnedRule = null;
    try std.testing.expectError(error.RuleFileTooLarge, load(std.testing.allocator, .{ .document = bytes }, &owned, null));
    try std.testing.expectEqual(null, owned);
    @memset(bytes[MAX_BYTES..], 'x');
    try std.testing.expectError(error.InvalidRuleFile, compile(std.testing.allocator, bytes[0..MAX_BYTES], null));
}

fn findSites(rule: Rule, sequence: []const u8, out: []usize) usize {
    const finder = SiteFinder.init(rule);
    return finder.find(sequence, out);
}

fn setsEql(left: []const fasta.Set, right: []const fasta.Set) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_set, right_set| {
        if (!left_set.eql(right_set)) return false;
    }
    return true;
}

fn patternsEql(left: Pattern, right: Pattern) bool {
    return left.anchor == right.anchor and
        setsEql(left.before, right.before) and setsEql(left.after, right.after);
}

fn alternativesEql(left: []const ContextAlternative, right: []const ContextAlternative) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_alternative, right_alternative| {
        if (!patternsEql(left_alternative.match, right_alternative.match)) return false;
        if (left_alternative.reject.len != right_alternative.reject.len) return false;
        for (left_alternative.reject, right_alternative.reject) |left_pattern, right_pattern| {
            if (!patternsEql(left_pattern, right_pattern)) return false;
        }
    }
    return true;
}

fn patternsEqlSlices(left: []const Pattern, right: []const Pattern) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_pattern, right_pattern| {
        if (!patternsEql(left_pattern, right_pattern)) return false;
    }
    return true;
}

fn eqlCanonical(left: []const u8, right: []const u8) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_byte, right_byte| {
        if (std.ascii.toLower(left_byte) != std.ascii.toLower(right_byte)) return false;
    }
    return true;
}

fn representationEql(left: Rule, right: Rule) bool {
    return switch (left) {
        .no_cleavage => right == .no_cleavage,
        .pockets => |left_rule| switch (right) {
            .pockets => |right_rule| left_rule.direction == right_rule.direction and
                left_rule.cut.eql(right_rule.cut) and left_rule.restrict.eql(right_rule.restrict),
            else => false,
        },
        .context => |left_rule| switch (right) {
            .context => |right_rule| alternativesEql(left_rule.alternatives, right_rule.alternatives) and
                patternsEqlSlices(left_rule.reject, right_rule.reject),
            else => false,
        },
    };
}

fn findProfileEntry(canonical_id: []const u8) usize {
    for (catalog.PROFILES, 0..) |entry, index| {
        if (std.mem.eql(u8, entry.canonical_id, canonical_id)) return index;
    }
    unreachable;
}

fn writtenAndRead(allocator: std.mem.Allocator, profile: Profile, text: *std.Io.Writer.Allocating) !OwnedRule {
    var jw: std.json.Stringify = .{ .writer = &text.writer };
    try write(&jw, profile);
    return compile(allocator, text.written(), null);
}

const SOURCES = [_][]const u8{
    "Bioconductor cleaver",  "ExPASy PeptideCutter", "OpenMS Enzymes.xml", "Pyteomics expasy_rules",
    "Pyteomics psims_rules", "Sage adapter",         "project",
};

test "[failure] - [profile resolver]: rejects source-qualified selectors" {
    for ([_][]const u8{
        "pyteomics:trypsin",
        "peptidecutter:trypsin",
        "cleaver:trypsin",
        "openms:Trypsin",
        "sage:trypsin",
    }) |selector| {
        try std.testing.expectError(error.UnknownProfile, resolve(selector));
    }
}

test "[failure] - [profile resolver]: rejects non-canonical selector case" {
    const profile = try resolve("trypsin");
    try std.testing.expectEqualStrings("trypsin", profile.canonical_id);
    try std.testing.expectError(error.UnknownProfile, resolve("Trypsin"));
}

test "[failure] - [custom rule]: rejects empty, conflicting, oversized, and non-ASCII residue sets" {
    try std.testing.expectError(error.EmptyCustomRule, compileCustom("", "", ""));
    try std.testing.expectError(error.ConflictingRuleDirections, compileCustom("K", "D", ""));
    try std.testing.expectError(error.RuleTooLong, compileCustom("ABCDEFGHIJKLMNOPQRSTUVWXYZK", "", ""));
    try std.testing.expectError(error.InvalidRuleResidue, compileCustom("k", "", ""));
    const maximum = try compileCustom("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "", "");
    try std.testing.expectEqualStrings("custom", maximum.canonical_id);
}

test "[unit] - [profile resolver]: each profile has its rule's kind" {
    try std.testing.expectEqual(.pockets, std.meta.activeTag((try resolve("lys-c")).rule));
    try std.testing.expectEqual(.context, std.meta.activeTag((try resolve("trypsin")).rule));
    try std.testing.expectEqual(.pockets, std.meta.activeTag((try resolve("trypsin-no-proline")).rule));
    try std.testing.expectEqual(.context, std.meta.activeTag((try resolve("formic-acid")).rule));
    try std.testing.expectEqual(.no_cleavage, std.meta.activeTag((try resolve("no-cleavage")).rule));
}

test "[property] - [rule catalog]: canonical definitions do not duplicate rule representations" {
    for (catalog.PROFILES, 0..) |left, left_index| {
        const left_semantic = left.rule;
        for (catalog.PROFILES[left_index + 1 ..]) |right| {
            const right_semantic = right.rule;
            try std.testing.expect(!representationEql(left_semantic, right_semantic));
        }
    }
}

test "[property] - [profile catalog]: every source mapping identifies its rule" {
    for (catalog.PROFILES, 0..) |entry, index| {
        try std.testing.expect(std.mem.indexOfScalar(u8, entry.canonical_id, ':') == null);
        try std.testing.expect(entry.evidence.len > 0);
        for (catalog.PROFILES[index + 1 ..]) |other| {
            try std.testing.expect(!eqlCanonical(entry.canonical_id, other.canonical_id));
        }
        for (entry.evidence) |evidence| {
            try std.testing.expect(evidence.source.len > 0);
            try std.testing.expect(evidence.selector.len > 0);
            try std.testing.expect(evidence.revision.len > 0);
            try std.testing.expect(evidence.expression.len > 0);
        }
    }
}

test "[unit] - [profile catalog]: records equivalences and intentional differences" {
    const cnbr = catalog.PROFILES[findProfileEntry("cnbr-with-x")];
    try std.testing.expectEqual(@as(usize, 2), cnbr.evidence.len);
    try std.testing.expectEqual(EvidenceRelation.equivalent, cnbr.evidence[1].relation);

    const arg_c = catalog.PROFILES[findProfileEntry("arg-c-with-x-no-proline")];
    try std.testing.expectEqual(@as(usize, 2), arg_c.evidence.len);
    try std.testing.expectEqual(EvidenceRelation.equivalent, arg_c.evidence[1].relation);

    const trypsin = catalog.PROFILES[findProfileEntry("trypsin")].rule;
    const trypsin_exceptions =
        catalog.PROFILES[findProfileEntry("trypsin-with-exceptions")].rule;
    const trypsin_x = catalog.PROFILES[findProfileEntry("trypsin-with-x")].rule;
    const trypsin_x_permissive =
        catalog.PROFILES[findProfileEntry("trypsin-with-x-no-proline")].rule;
    try std.testing.expect(!representationEql(trypsin, trypsin_exceptions));
    try std.testing.expect(!representationEql(trypsin_x, trypsin_x_permissive));
}

test "[unit] - [profile catalog]: keeps source rule representations separate" {
    const pyteomics_lysc = catalog.PROFILES[findProfileEntry("lys-c")].rule;
    const cleaver_lysc =
        catalog.PROFILES[findProfileEntry("lys-c-followed-by-residue")].rule;
    const openms_iodo = catalog.PROFILES[findProfileEntry("iodosobenzoate")].rule;
    const cleaver_iodo =
        catalog.PROFILES[findProfileEntry("iodosobenzoate-followed-by-residue")].rule;
    const pyteomics_pepsin = catalog.PROFILES[findProfileEntry("pepsin-ph2")].rule;
    const cleaver_pepsin =
        catalog.PROFILES[findProfileEntry("pepsin-ph2-start-anchored")].rule;

    try std.testing.expect(!representationEql(pyteomics_lysc, cleaver_lysc));
    try std.testing.expect(!representationEql(openms_iodo, cleaver_iodo));
    try std.testing.expect(!representationEql(pyteomics_pepsin, cleaver_pepsin));
    try std.testing.expectEqual(@as(usize, 2), catalog.PROFILES[findProfileEntry("lys-c")].evidence.len);
    try std.testing.expectEqual(
        @as(usize, 1),
        catalog.PROFILES[findProfileEntry("lys-c-followed-by-residue")].evidence.len,
    );
}

test "[unit] - [context kernel]: applies local rejection before alternatives" {
    const blocked = [_]Pattern{
        .{
            .before = &.{fasta.Set.init("K")},
            .after = &.{fasta.Set.init("P")},
        },
    };
    const alternatives = [_]ContextAlternative{
        .{
            .match = .{ .before = &.{fasta.Set.init("K")} },
            .reject = blocked[0..],
        },
        .{
            .match = .{
                .before = &.{ fasta.Set.init("K"), fasta.Set.init("W") },
                .after = &.{fasta.Set.init("P")},
            },
        },
    };
    const rule = ContextRule{
        .alternatives = alternatives[0..],
    };
    var sites: [16]usize = undefined;
    const count = findSitesGenericContext(rule, "AKPAWKP", &sites, 1, 0);
    try std.testing.expectEqualSlices(usize, &.{6}, sites[0..count]);
}

test "[property] - [context kernel]: shape-specialized evaluation matches generic evaluation" {
    const resolved = try resolve("trypsin-with-exceptions");
    const sequence = "WAKRPAKXRMKRPWKRPAKCDKDACKHACRKARRH" ** 4;
    var specialized_sites: [256]usize = undefined;
    var generic_sites: [256]usize = undefined;
    const specialized_count = findSites(resolved.rule, sequence, &specialized_sites);
    const generic_count = switch (resolved.rule) {
        .context => |rule| findSitesGenericContext(rule, sequence, &generic_sites, 1, 0),
        else => unreachable,
    };
    try std.testing.expectEqual(generic_count, specialized_count);
    try std.testing.expectEqualSlices(
        usize,
        generic_sites[0..generic_count],
        specialized_sites[0..specialized_count],
    );
}

test "[edge] - [context rules]: Cleaver pepsin preserves start-of-sequence alternatives" {
    const anchored = try resolve("pepsin-ph2-start-anchored");
    const pyteomics = try resolve("pepsin-ph2");
    var anchored_sites: [8]usize = undefined;
    var pyteomics_sites: [8]usize = undefined;

    const anchored_count = findSites(anchored.rule, "AALQ", &anchored_sites);
    const pyteomics_count = findSites(pyteomics.rule, "AALQ", &pyteomics_sites);

    try std.testing.expectEqualSlices(usize, &.{2}, anchored_sites[0..anchored_count]);
    try std.testing.expectEqual(@as(usize, 0), pyteomics_count);
}

test "[property] - [residue kernel]: chunked set scans match the scalar scan" {
    var prng = std.Random.DefaultPrng.init(0x51d5);
    const random = prng.random();
    const letters = "ACDEFGHIKLMNPQRSTVWY";
    var sequence: [3 * SIMD_CHUNK + 5]u8 = undefined;
    var expected: [sequence.len]usize = undefined;
    var actual: [sequence.len]usize = undefined;
    for (0..4000) |round| {
        const alphabet = letters[0 .. 2 + random.uintLessThan(usize, letters.len - 1)];
        const len = random.uintLessThan(usize, sequence.len + 1);
        for (sequence[0..len]) |*byte| byte.* = alphabet[random.uintLessThan(usize, alphabet.len)];

        var cut_bytes: [ResidueList.capacity + 1]u8 = undefined;
        var cut_len: usize = undefined;
        if (round % 8 == 0) {
            cut_len = ResidueList.capacity + 1;
            const offset = random.uintLessThan(usize, letters.len - cut_len + 1);
            @memcpy(cut_bytes[0..cut_len], letters[offset..][0..cut_len]);
        } else {
            cut_len = 1 + random.uintLessThan(usize, ResidueList.capacity);
            for (cut_bytes[0..cut_len]) |*byte| byte.* = letters[random.uintLessThan(usize, letters.len)];
        }
        var restrict_bytes: [ResidueList.capacity]u8 = undefined;
        const restrict_len = random.uintLessThan(usize, ResidueList.capacity + 1);
        for (restrict_bytes[0..restrict_len]) |*byte| byte.* = alphabet[random.uintLessThan(usize, alphabet.len)];

        const rule = PocketRule{
            .direction = if (random.boolean()) .after else .before,
            .cut = fasta.Set.init(cut_bytes[0..cut_len]),
            .restrict = fasta.Set.init(restrict_bytes[0..restrict_len]),
        };
        const want = scanResidueSets(rule.direction, rule.cut, rule.restrict, sequence[0..len], &expected, 0, 0);
        const got = findSites(.{ .pockets = rule }, sequence[0..len], &actual);
        try std.testing.expectEqualSlices(usize, expected[0..want], actual[0..got]);
    }
}

test "[property] - [context sites]: the chunked, anchored, and per-bond paths agree on every catalog context rule" {
    var prng = std.Random.DefaultPrng.init(0xc0de);
    const random = prng.random();
    var vector_rules: usize = 0;
    for (catalogIds()) |name| {
        const profile = resolve(name) catch continue;
        if (profile.rule != .context) continue;
        vector_rules += @intFromBool(try expectContextPathsAgree(profile.rule.context, random));
    }
    try std.testing.expectEqual(@as(usize, 31), vector_rules);

    const p_set = [_]fasta.Set{fasta.Set.init("P")};
    const not_p = [_]fasta.Set{fasta.ALL.without(fasta.Set.init("P"))};
    const k_set = [_]fasta.Set{fasta.Set.init("K")};
    const r_set = [_]fasta.Set{fasta.Set.init("R")};
    const complements = [_]ContextRule{
        .{ .alternatives = &.{
            .{ .match = .{ .before = &k_set, .after = &not_p } },
            .{ .match = .{ .before = &r_set, .after = &p_set } },
        } },
        .{ .alternatives = &.{.{ .match = .{ .before = &k_set } }}, .reject = &.{ .{ .after = &not_p }, .{ .before = &p_set } } },
    };
    for (complements) |rule| try std.testing.expect(try expectContextPathsAgree(rule, random));
}

fn expectContextPathsAgree(rule: ContextRule, random: std.Random) !bool {
    var sequence: [300]u8 = undefined;
    var expected: [300]usize = undefined;
    var actual: [300]usize = undefined;
    const alphabets = [_][]const u8{ fasta.LETTERS, "DEKPRGW", "KRPWM", "DEVHQIL", "AFILMVYW" };
    const vector = VectorContext.of(rule);
    const anchor = ContextAnchor.of(rule);
    for (0..300) |_| {
        const len = random.uintLessThan(usize, sequence.len + 1);
        const alphabet = alphabets[random.uintLessThan(usize, alphabets.len)];
        for (sequence[0..len]) |*byte| byte.* = alphabet[random.uintLessThan(usize, alphabet.len)];
        const s = sequence[0..len];
        const count = findSitesGenericContext(rule, s, &expected, 1, 0);
        if (vector) |*plan| {
            const got = findSitesVectorContext(rule, plan, s, &actual);
            try std.testing.expectEqualSlices(usize, expected[0..count], actual[0..got]);
        }
        if (anchor) |found| {
            const got = findSitesAnchoredContext(rule, found, s, &actual);
            try std.testing.expectEqualSlices(usize, expected[0..count], actual[0..got]);
        }
    }
    return vector != null;
}

test "[property] - [custom rule file]: every catalog rule, written as a rule object, compiles back to itself" {
    const allocator = std.testing.allocator;
    for (catalogIds()) |name| {
        const profile = try resolve(name);
        var text: std.Io.Writer.Allocating = .init(allocator);
        defer text.deinit();
        var read = try writtenAndRead(allocator, .{ .canonical_id = "copy", .rule = profile.rule, .summary = profile.summary, .evidence = profile.evidence }, &text);
        defer read.deinit();
        try std.testing.expectEqualStrings("copy", read.label);
        try std.testing.expectEqualDeep(profile.rule, read.rule);
        try std.testing.expect(std.mem.indexOfScalar(u8, text.written(), '\n') == null);
        var again: std.Io.Writer.Allocating = .init(allocator);
        defer again.deinit();
        var reread = try writtenAndRead(allocator, read.profile(), &again);
        defer reread.deinit();
        try std.testing.expectEqualStrings(text.written(), again.written());
    }
}

test "[unit] - [custom rule file]: a flag rule is written under a name made from its residues, an empty position as a residue less itself" {
    const allocator = std.testing.allocator;
    const cases = [_]struct { profile: Profile, text: []const u8 }{
        .{
            .profile = try compileCustom("RK", "", "P"),
            .text = "{\"schema\":\"zpx.rule.v1\",\"name\":\"custom-after-KR-restrict-P\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"KR\",\"restrict\":\"P\"}",
        },
        .{
            .profile = try compileCustom("", "D", ""),
            .text = "{\"schema\":\"zpx.rule.v1\",\"name\":\"custom-before-D\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"before\",\"cut\":\"D\",\"restrict\":\"\"}",
        },
    };
    for (cases) |case| {
        var text: std.Io.Writer.Allocating = .init(allocator);
        defer text.deinit();
        var read = try writtenAndRead(allocator, case.profile, &text);
        defer read.deinit();
        try std.testing.expectEqualStrings(case.text, text.written());
        try std.testing.expectEqualDeep(case.profile.rule, read.rule);
    }

    var empty = try compile(allocator,
        \\{"schema":"zpx.rule.v1","name":"never","kind":"context","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
        \\ "accept":[{"before":[{"include":"KR","exclude":"RK"}],"after":["A"],"anchor":"start"}]}
    , null);
    defer empty.deinit();
    var text: std.Io.Writer.Allocating = .init(allocator);
    defer text.deinit();
    var read = try writtenAndRead(allocator, empty.profile(), &text);
    defer read.deinit();
    try std.testing.expectEqualStrings(
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"never\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\"," ++
            "\"accept\":[{\"before\":[{\"include\":\"A\",\"exclude\":\"A\"}],\"after\":[\"A\"],\"anchor\":\"start\",\"reject\":[]}],\"reject\":[]}",
        text.written(),
    );
    try std.testing.expectEqualDeep(empty.rule, read.rule);
}

test "[unit] - [custom rule file]: compiles pockets into the canonical rule" {
    const text =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "openms-trypsin",
        \\  "kind": "pockets",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "direction": "after",
        \\  "cut": "KRX",
        \\  "restrict": "P"
        \\}
    ;
    var owned = try compile(std.testing.allocator, text, null);
    defer owned.deinit();

    try std.testing.expectEqualStrings("openms-trypsin", owned.profile().canonical_id);
    try std.testing.expectEqualDeep(Rule{ .pockets = .{ .direction = .after, .cut = fasta.Set.init("KRX"), .restrict = fasta.Set.init("P") } }, owned.rule);
}

test "[unit] - [custom rule file]: compiles fixed-width alternatives and exclusions" {
    const text =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "caspase3",
        \\  "kind": "context",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "accept": [
        \\    {
        \\      "before": ["D", "Q", "M"],
        \\      "after": [
        \\        {
        \\          "include": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\          "exclude": "PEDQKR"
        \\        }
        \\      ]
        \\    }
        \\  ],
        \\  "reject": []
        \\}
    ;
    var owned = try compile(std.testing.allocator, text, null);
    defer owned.deinit();

    switch (owned.rule) {
        .context => |context| {
            try std.testing.expectEqual(@as(usize, 1), context.alternatives.len);
            try std.testing.expectEqual(@as(usize, 3), context.alternatives[0].match.before.len);
            try std.testing.expectEqual(@as(usize, 1), context.alternatives[0].match.after.len);
            try std.testing.expect(
                context.alternatives[0].match.after[0].eql(
                    fasta.ALL.without(fasta.Set.init("PEDQKR")),
                ),
            );
        },
        else => try std.testing.expect(false),
    }
}

test "[unit] - [custom rule file]: preserves explicit start anchors" {
    const text =
        \\{
        \\  "schema": "zpx.rule.v1",
        \\  "name": "start-anchored",
        \\  "kind": "context",
        \\  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        \\  "boundary": "internal",
        \\  "accept": [
        \\    {
        \\      "before": ["A", "A"],
        \\      "after": ["L", "Q"],
        \\      "anchor": "start"
        \\    }
        \\  ]
        \\}
    ;
    var owned = try compile(std.testing.allocator, text, null);
    defer owned.deinit();

    switch (owned.rule) {
        .context => |context| {
            try std.testing.expectEqual(@as(usize, 1), context.alternatives.len);
            try std.testing.expectEqual(PatternAnchor.start, context.alternatives[0].match.anchor);
        },
        else => try std.testing.expect(false),
    }
}

test "[failure] - [custom rule file]: owns diagnostic fields and resets reused details" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"diagnostic","kind":"no_cleavage","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal"
    ;
    const long_key = "x" ** 129;
    var diagnostic: definition.Diagnostic = .{};
    for ([_]usize{ 0, 128, 129 }) |length| {
        var buffer: [1024]u8 = undefined;
        const text = try std.fmt.bufPrint(&buffer, "{s},\"{s}\":true}}", .{ prefix, long_key[0..length] });
        try std.testing.expectError(error.InvalidRuleFile, compile(std.testing.allocator, text, &diagnostic));
        @memset(&buffer, 0xdd);
        const copied = diagnostic;
        diagnostic = .{};
        try std.testing.expectEqualStrings(if (length == 0) "[\"\"]" else long_key[0..@min(length, 128)], copied.field.?.slice());
        try std.testing.expectEqual(length > 128, copied.field.?.truncated);
        if (length > 128) try std.testing.expect(copied.position == null) else try std.testing.expectEqual(@as(u64, prefix.len + 2), copied.position.?.column);
        try std.testing.expectEqualStrings("unknown field", copied.message.?);
    }

    try std.testing.expectError(error.InvalidRuleFile, compile(std.testing.allocator, "{\n]", &diagnostic));
    try std.testing.expectEqual(@as(u64, 2), diagnostic.position.?.line);
    try std.testing.expectEqual(@as(u64, 1), diagnostic.position.?.column);
    try std.testing.expectEqual(error.SyntaxError, diagnostic.cause.?);
    var owned = try compile(std.testing.allocator, prefix ++ "}", &diagnostic);
    defer owned.deinit();
    try std.testing.expect(diagnostic.field == null);
    try std.testing.expect(diagnostic.message == null);
    try std.testing.expect(diagnostic.cause == null);
    try std.testing.expect(diagnostic.position == null);
    try std.testing.expectError(error.OutOfMemory, compile(std.testing.failing_allocator, prefix ++ "}", &diagnostic));
    try std.testing.expect(diagnostic.cause == null);
    try std.testing.expect(diagnostic.field == null);
}

test "[failure] - [custom rule file]: rejects unbounded or malformed rule dialects" {
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"malformed","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const invalid_documents = [_][]const u8{
        "null",
        "{\"schema\":",
        prefix ++ "\"kind\":\"no_cleavage\"}{}",
        prefix ++ "\"kind\":\"no_cleavage\",\"schema\":\"zpx.rule.v1\"}",
        prefix ++ "\"kind\":false}",
        prefix ++ "\"kind\":\"pockets\",\"direction\":\"after\",\"cut\":\"K\",\"restrict\":null}",
        prefix ++ "\"kind\":\"context\",\"accept\":[17]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{\"include\":17}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[{\"include\":\"K\",\"exclude\":false}]}]}",
        prefix ++ "\"kind\":\"context\",\"accept\":[{}],\"reject\":false}",
        "{}",
        "{\"schema\":\"zpx.rule.v0\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"regex\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\",\"regex\":\"K(?=A)\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ACD\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"D\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"terminal\",\"direction\":\"after\",\"cut\":\"D\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"k\"}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"K\",\"accept\":[]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"accept\":[]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[\"K\"],\"after\":[],\"anchor\":\"middle\"}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[],\"after\":[],\"anchor\":\"start\"}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"context\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"accept\":[{\"before\":[\"K\",\"R\",\"D\",\"E\",\"F\",\"G\",\"H\",\"I\",\"L\"],\"after\":[]}]}",
        "{\"schema\":\"zpx.rule.v1\",\"name\":\"x\",\"kind\":\"no_cleavage\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"cut\":\"K\"}",
    };
    for (invalid_documents) |text| {
        try std.testing.expectError(
            error.InvalidRuleFile,
            compile(std.testing.allocator, text, null),
        );
    }
}

test "[unit] - [rule comparison]: yields the bonds in one site list only, in order" {
    var differences = Differences{ .first = &.{ 2, 5, 9, 12 }, .second = &.{ 3, 5, 12, 14 } };
    const expected = [_]Difference{
        .{ .bond = 2, .cut_by_first = true },
        .{ .bond = 3, .cut_by_first = false },
        .{ .bond = 9, .cut_by_first = true },
        .{ .bond = 14, .cut_by_first = false },
    };
    for (expected) |difference| try std.testing.expectEqual(difference, differences.next().?);
    try std.testing.expect(differences.next() == null);
    var none = Differences{ .first = &.{}, .second = &.{} };
    try std.testing.expect(none.next() == null);
}

test "[unit] - [profile listing]: one row per profile, its sources split into the seven source names" {
    var buffer: [16384]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeCatalog(&writer);
    var lines = std.mem.splitScalar(u8, writer.buffered(), '\n');
    try std.testing.expectEqualStrings("name\tkind\tsummary\tsources", lines.next().?);
    try std.testing.expectEqualStrings(
        "trypsin\tcontext\tafter KR; block P; allow WKP and MRP\tPyteomics expasy_rules,Sage adapter",
        lines.next().?,
    );
    lines.reset();
    _ = lines.next();
    var seen = [_]bool{false} ** SOURCES.len;
    var rows: usize = 0;
    var pockets: usize = 0;
    var contexts: usize = 0;
    var no_cleavage: usize = 0;
    var evidence_total: usize = 0;
    while (lines.next()) |line| {
        if (line.len == 0) continue;
        rows += 1;
        var fields = std.mem.splitScalar(u8, line, '\t');
        const profile = try resolve(fields.next().?);
        switch (profile.rule) {
            .pockets => pockets += 1,
            .context => contexts += 1,
            .no_cleavage => no_cleavage += 1,
        }
        evidence_total += profile.evidence.len;
        try std.testing.expectEqualStrings(@tagName(profile.rule), fields.next().?);
        try std.testing.expectEqualStrings(profile.summary.?, fields.next().?);
        var named: usize = 0;
        var sources = std.mem.splitScalar(u8, fields.next().?, ',');
        while (sources.next()) |source| : (named += 1) {
            const index = for (SOURCES, 0..) |known, i| {
                if (std.mem.eql(u8, known, source)) break i;
            } else return error.TestUnexpectedResult;
            seen[index] = true;
            var records: usize = 0;
            for (profile.evidence) |record| records += @intFromBool(std.mem.eql(u8, record.source, source));
            try std.testing.expect(records > 0);
            try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, line[std.mem.lastIndexOfScalar(u8, line, '\t').?..], source));
        }
        try std.testing.expect(named > 0);
        try std.testing.expect(fields.next() == null);
    }
    try std.testing.expectEqual(@as(usize, 73), rows);
    try std.testing.expectEqual(@as(usize, 39), pockets);
    try std.testing.expectEqual(@as(usize, 33), contexts);
    try std.testing.expectEqual(@as(usize, 1), no_cleavage);
    try std.testing.expectEqual(@as(usize, 7), SOURCES.len);
    try std.testing.expectEqual(@as(usize, 87), evidence_total);
    for (seen) |found| try std.testing.expect(found);
}

test "[unit] - [profile inspection]: a catalog profile explains with its summary, rule, and every source record" {
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const profile = try resolve("trypsin-no-proline");
    try writeExplanation(&writer, profile, null);
    const text = writer.buffered();
    try std.testing.expect(std.mem.startsWith(
        u8,
        text,
        "profile: trypsin-no-proline\n" ++
            "summary: after KR; no next-residue restriction\n" ++
            "rule:\n" ++
            "  kind: pockets\n" ++
            "  direction: after\n" ++
            "  cut: [KR]\n" ++
            "  restrict: []\n" ++
            "evidence:\n" ++
            "  [0]\n" ++
            "    class: project_owned\n" ++
            "    relation: exact\n" ++
            "    source: project\n" ++
            "    selector: project:trypsin_p\n" ++
            "    revision: zpx\n" ++
            "    expression: cut after KR\n" ++
            "    note: \n" ++
            "  [1]\n",
    ));
    try std.testing.expectEqual(profile.evidence.len, std.mem.count(u8, text, "    class: "));
    try std.testing.expect(std.mem.indexOf(u8, text, "policy:") == null);
    try std.testing.expect(std.mem.indexOf(u8, text, "settings:") == null);
}

test "[unit] - [profile inspection]: a definition's settings follow, with its decoys and identity when it states them" {
    const trypsin = try resolve("trypsin");
    var buffer: [4096]u8 = undefined;
    const open = try definition.init(.{ .rule = trypsin, .missed = 2, .length = .{ .min = 7 } }, null);
    var writer = std.Io.Writer.fixed(&buffer);
    try writeExplanation(&writer, trypsin, &open);
    try std.testing.expect(std.mem.endsWith(u8, writer.buffered(), "settings:\n  specificity: full\n  missed: 2\n  length: 7:\n  initiator_met: false\n  ambiguity: skip\n"));
    const stated = try definition.init(.{ .rule = trypsin, .decoys = .{ .method = .none }, .identity = .exact }, null);
    writer = std.Io.Writer.fixed(&buffer);
    try writeExplanation(&writer, trypsin, &stated);
    try std.testing.expect(std.mem.endsWith(u8, writer.buffered(), "  ambiguity: skip\n  decoys: none, collisions flag\n  identity: exact\n"));
    const none = try definition.init(.{ .rule = trypsin, .specificity = .none }, null);
    writer = std.Io.Writer.fixed(&buffer);
    try writeExplanation(&writer, trypsin, &none);
    try std.testing.expect(std.mem.indexOf(u8, writer.buffered(), "settings:\n  specificity: none\n  missed: not applied\n") != null);
}

test "[unit] - [profile inspection]: a flag rule explains with no summary and the project's record alone" {
    var buffer: [1024]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeExplanation(&writer, try compileCustom("", "DP", "P"), null);
    try std.testing.expectEqualStrings(
        "profile: custom\n" ++
            "rule:\n" ++
            "  kind: pockets\n" ++
            "  direction: before\n" ++
            "  cut: [DP]\n" ++
            "  restrict: [P]\n" ++
            "evidence:\n" ++
            "  [0]\n" ++
            "    class: project_owned\n" ++
            "    relation: exact\n" ++
            "    source: project\n" ++
            "    selector: custom\n" ++
            "    revision: zpx\n" ++
            "    expression: bounded pockets, contexts, or no cleavage\n" ++
            "    note: executable custom input; no comparator is implied\n",
        writer.buffered(),
    );
}
