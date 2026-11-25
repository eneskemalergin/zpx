//! Cleavage rules: the catalog of named profiles with their source evidence, rules from residue
//! flags, and the `zpx.rule.v1` rule-file compiler with its field diagnostics.

const std = @import("std");

const document = @import("../document.zig");
const residue = @import("../residue.zig");
pub const file = @import("file.zig");
const catalog = @import("catalog.zig");

pub const Direction = enum {
    after,
    before,
};

pub const PocketRule = struct {
    direction: Direction,
    cut: residue.Set,
    restrict: residue.Set = .{},
};

pub const PatternAnchor = enum {
    none,
    start,
};

pub const Pattern = struct {
    before: []const residue.Set = &.{},
    after: []const residue.Set = &.{},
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

    pub fn forEachSet(self: Rule, context: anytype, comptime visit: fn (@TypeOf(context), residue.Set) void) void {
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

    fn visitPattern(pattern: Pattern, context: anytype, comptime visit: fn (@TypeOf(context), residue.Set) void) void {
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

pub const RuleDefinition = struct {
    canonical_id: []const u8,
    summary: []const u8,
    rule: ?Rule,
    evidence: []const Evidence,
};

pub const Profile = struct {
    canonical_id: []const u8,
    definition: *const RuleDefinition,
    rule: Rule,

    pub fn summary(self: Profile) ?[]const u8 {
        return if (self.definition == &catalog.CUSTOM) null else self.definition.summary;
    }

    pub fn jsonStringify(self: Profile, jw: anytype) !void {
        if (self.summary() != null) return jw.write(self.canonical_id);
        try file.write(jw, self);
    }
};

pub const OwnedRule = struct {
    arena: std.heap.ArenaAllocator,
    label: []const u8,
    rule: Rule,

    pub fn profile(self: *const OwnedRule) Profile {
        return .{
            .canonical_id = self.label,
            .definition = &catalog.CUSTOM,
            .rule = self.rule,
        };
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

pub const FLAG_RULE_NAME = catalog.CUSTOM.canonical_id;

pub fn reservedName(name: []const u8) bool {
    if (std.mem.eql(u8, name, FLAG_RULE_NAME)) return true;
    _ = resolve(name) catch return false;
    return true;
}

pub fn resolve(name: []const u8) ResolveError!Profile {
    for (catalog.DEFINITIONS[0..]) |*definition| {
        if (!std.mem.eql(u8, name, definition.canonical_id)) continue;
        return .{
            .canonical_id = definition.canonical_id,
            .definition = definition,
            .rule = definition.rule.?,
        };
    }
    return error.UnknownProfile;
}

pub fn compileCustom(
    cut_after: []const u8,
    cut_before: []const u8,
    restrict: []const u8,
) ResolveError!Profile {
    if (cut_after.len > 0 and cut_before.len > 0) return error.ConflictingRuleDirections;
    if (cut_after.len == 0 and cut_before.len == 0) return error.EmptyCustomRule;
    try validateResidues(cut_after);
    try validateResidues(cut_before);
    try validateResidues(restrict);
    const direction: Direction = if (cut_after.len > 0) .after else .before;
    const cut = if (cut_after.len > 0) cut_after else cut_before;
    return .{
        .canonical_id = catalog.CUSTOM.canonical_id,
        .definition = &catalog.CUSTOM,
        .rule = catalog.residueSemantic(direction, cut, restrict),
    };
}

const CATALOG_IDS = ids: {
    var ids: [catalog.DEFINITIONS.len][]const u8 = undefined;
    for (catalog.DEFINITIONS, 0..) |definition, index| ids[index] = definition.canonical_id;
    break :ids ids;
};

pub fn validateResidues(bytes: []const u8) ResolveError!void {
    if (bytes.len > 26) return error.RuleTooLong;
    for (bytes) |byte| {
        if (byte < 'A' or byte > 'Z') return error.InvalidRuleResidue;
    }
}

test {
    _ = file;
}

fn eqlCanonical(left: []const u8, right: []const u8) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_byte, right_byte| {
        if (std.ascii.toLower(left_byte) != std.ascii.toLower(right_byte)) return false;
    }
    return true;
}

fn patternsEql(left: Pattern, right: Pattern) bool {
    return left.anchor == right.anchor and
        setsEql(left.before, right.before) and setsEql(left.after, right.after);
}

fn setsEql(left: []const residue.Set, right: []const residue.Set) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_set, right_set| {
        if (!left_set.eql(right_set)) return false;
    }
    return true;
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

fn patternsEqlSlices(left: []const Pattern, right: []const Pattern) bool {
    if (left.len != right.len) return false;
    for (left, right) |left_pattern, right_pattern| {
        if (!patternsEql(left_pattern, right_pattern)) return false;
    }
    return true;
}

fn findDefinition(canonical_id: []const u8) usize {
    for (catalog.DEFINITIONS, 0..) |definition, index| {
        if (std.mem.eql(u8, definition.canonical_id, canonical_id)) return index;
    }
    unreachable;
}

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
    try std.testing.expectEqual(.pockets, std.meta.activeTag((try resolve("lys-c")).definition.rule.?));
    try std.testing.expectEqual(.context, std.meta.activeTag((try resolve("trypsin")).rule));
    try std.testing.expectEqual(.pockets, std.meta.activeTag((try resolve("trypsin-no-proline")).rule));
    try std.testing.expectEqual(.context, std.meta.activeTag((try resolve("formic-acid")).rule));
    try std.testing.expectEqual(.no_cleavage, std.meta.activeTag((try resolve("no-cleavage")).rule));
}

test "[property] - [rule catalog]: canonical definitions do not duplicate rule representations" {
    for (catalog.DEFINITIONS, 0..) |left, left_index| {
        const left_semantic = left.rule orelse unreachable;
        for (catalog.DEFINITIONS[left_index + 1 ..]) |right| {
            const right_semantic = right.rule orelse unreachable;
            try std.testing.expect(!representationEql(left_semantic, right_semantic));
        }
    }
}

test "[property] - [profile catalog]: every source mapping identifies its rule" {
    for (catalog.DEFINITIONS, 0..) |definition, index| {
        try std.testing.expect(std.mem.indexOfScalar(u8, definition.canonical_id, ':') == null);
        try std.testing.expect(definition.rule != null);
        try std.testing.expect(definition.evidence.len > 0);
        for (catalog.DEFINITIONS[index + 1 ..]) |other| {
            try std.testing.expect(!eqlCanonical(definition.canonical_id, other.canonical_id));
        }
        for (definition.evidence) |evidence| {
            try std.testing.expect(evidence.source.len > 0);
            try std.testing.expect(evidence.selector.len > 0);
            try std.testing.expect(evidence.revision.len > 0);
            try std.testing.expect(evidence.expression.len > 0);
        }
    }
}

test "[unit] - [profile catalog]: records equivalences and intentional differences" {
    const cnbr = catalog.DEFINITIONS[findDefinition("cnbr-with-x")];
    try std.testing.expectEqual(@as(usize, 2), cnbr.evidence.len);
    try std.testing.expectEqual(EvidenceRelation.equivalent, cnbr.evidence[1].relation);

    const arg_c = catalog.DEFINITIONS[findDefinition("arg-c-with-x-no-proline")];
    try std.testing.expectEqual(@as(usize, 2), arg_c.evidence.len);
    try std.testing.expectEqual(EvidenceRelation.equivalent, arg_c.evidence[1].relation);

    const trypsin = catalog.DEFINITIONS[findDefinition("trypsin")].rule orelse unreachable;
    const trypsin_exceptions =
        catalog.DEFINITIONS[findDefinition("trypsin-with-exceptions")].rule orelse unreachable;
    const trypsin_x = catalog.DEFINITIONS[findDefinition("trypsin-with-x")].rule orelse unreachable;
    const trypsin_x_permissive =
        catalog.DEFINITIONS[findDefinition("trypsin-with-x-no-proline")].rule orelse unreachable;
    try std.testing.expect(!representationEql(trypsin, trypsin_exceptions));
    try std.testing.expect(!representationEql(trypsin_x, trypsin_x_permissive));
}

test "[unit] - [profile catalog]: keeps source rule representations separate" {
    const pyteomics_lysc = catalog.DEFINITIONS[findDefinition("lys-c")].rule orelse unreachable;
    const cleaver_lysc =
        catalog.DEFINITIONS[findDefinition("lys-c-followed-by-residue")].rule orelse unreachable;
    const openms_iodo = catalog.DEFINITIONS[findDefinition("iodosobenzoate")].rule orelse unreachable;
    const cleaver_iodo =
        catalog.DEFINITIONS[findDefinition("iodosobenzoate-followed-by-residue")].rule orelse unreachable;
    const pyteomics_pepsin = catalog.DEFINITIONS[findDefinition("pepsin-ph2")].rule orelse unreachable;
    const cleaver_pepsin =
        catalog.DEFINITIONS[findDefinition("pepsin-ph2-start-anchored")].rule orelse unreachable;

    try std.testing.expect(!representationEql(pyteomics_lysc, cleaver_lysc));
    try std.testing.expect(!representationEql(openms_iodo, cleaver_iodo));
    try std.testing.expect(!representationEql(pyteomics_pepsin, cleaver_pepsin));
    try std.testing.expectEqual(@as(usize, 2), catalog.DEFINITIONS[findDefinition("lys-c")].evidence.len);
    try std.testing.expectEqual(
        @as(usize, 1),
        catalog.DEFINITIONS[findDefinition("lys-c-followed-by-residue")].evidence.len,
    );
}
