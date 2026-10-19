//! Cleavage rules: the catalog of named profiles with their source evidence, rules from residue
//! flags, the `zpx.rule.v1` rule-file compiler with its field diagnostics, and the text that lists
//! and explains rules.

const std = @import("std");

const document = @import("document");
const residue = @import("residue");
/// The `zpx.rule.v1` rule file.
pub const file = @import("file.zig");
const catalog = @import("catalog.zig");

/// The side of a residue on which a cleavage bond occurs.
pub const Direction = enum {
    after,
    before,
};

/// A pocket rule: a cut after (or before) each residue in `cut`, unless the residue after the
/// bond is in `restrict`.
pub const PocketRule = struct {
    direction: Direction,
    cut: residue.Set,
    restrict: residue.Set = .{},
};

/// Boundary anchor applied to a fixed-width context pattern.
pub const PatternAnchor = enum {
    none,
    start,
};

/// A fixed-width predicate around a candidate cleavage bond.
pub const Pattern = struct {
    /// Membership sets nearest-to-farthest on the left side of the bond.
    before: []const residue.Set = &.{},
    /// Membership sets nearest-to-farthest on the right side of the bond.
    after: []const residue.Set = &.{},
    /// Requires the left context to begin at the sequence start.
    anchor: PatternAnchor = .none,
};

/// One accepted context alternative and its local exclusions.
pub const ContextAlternative = struct {
    match: Pattern,
    reject: []const Pattern = &.{},
};

/// A fixed-width context rule: a cut where some alternative matches and no rejection does.
pub const ContextRule = struct {
    alternatives: []const ContextAlternative,
    reject: []const Pattern = &.{},
};

/// A cleavage rule, independent of profile identity and provenance. Its tag is the rule's kind,
/// as a `zpx.rule.v1` file names it. `cleavage.SiteFinder` chooses how to find its sites.
pub const Rule = union(enum) {
    pockets: PocketRule,
    context: ContextRule,
    no_cleavage,

    /// Calls `visit(context, set)` for every residue set the rule names: its cut and restrict
    /// sets; each accepted alternative's positions, then its rejections' positions; then the
    /// global rejections' positions, each pattern's `before` sets before its `after` sets.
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

/// Identifies why a source or peer record is attached to a rule.
pub const EvidenceClass = enum {
    primary_semantic,
    implementation_exact,
    project_owned,
    peer_comparator,
};

/// Describes how the evidence relates to the canonical semantic rule.
pub const EvidenceRelation = enum {
    exact,
    equivalent,
    variant,
};

/// A source or peer mapping attached to one canonical semantic rule.
pub const Evidence = struct {
    class: EvidenceClass,
    relation: EvidenceRelation,
    source: []const u8,
    selector: []const u8,
    revision: []const u8,
    expression: []const u8,
    note: []const u8 = "",
};

/// One catalogued source rule; different definitions may produce the same internal sites.
pub const RuleDefinition = struct {
    canonical_id: []const u8,
    summary: []const u8,
    /// Null only for the custom definition: a custom rule lives in its `OwnedRule`.
    rule: ?Rule,
    evidence: []const Evidence,
};

/// A resolved rule view. Catalog profiles borrow static storage; custom profiles
/// borrow their owning `OwnedRule` and remain valid only while that owner lives.
pub const Profile = struct {
    canonical_id: []const u8,
    definition: *const RuleDefinition,
    rule: Rule,
};

/// Owns one parsed custom rule file and its rule.
pub const OwnedRule = struct {
    arena: std.heap.ArenaAllocator,
    label: []const u8,
    rule: Rule,

    /// Returns a borrowed profile valid until `deinit` is called.
    pub fn profile(self: *const OwnedRule) Profile {
        return .{
            .canonical_id = self.label,
            .definition = &catalog.CUSTOM,
            .rule = self.rule,
        };
    }

    /// Releases the parsed rule and all compiled rule storage.
    pub fn deinit(self: *OwnedRule) void {
        self.arena.deinit();
        self.* = undefined;
    }
};

/// Why a rule could not be resolved or compiled: a name no profile has, flag rules that give no
/// residues or both directions, residues outside A to Z or more than 26 of them, or a rule file
/// that `rules.file` refuses (its diagnostic says where).
pub const ResolveError = error{
    UnknownProfile,
    EmptyCustomRule,
    ConflictingRuleDirections,
    InvalidRuleResidue,
    RuleTooLong,
    InvalidRuleFile,
};

/// Every built-in profile's canonical name, in catalog order.
pub fn catalogIds() []const []const u8 {
    return &CATALOG_IDS;
}

/// Whether `name` is taken: a catalog profile's canonical name, or `custom`, the name of flag rules.
pub fn reservedName(name: []const u8) bool {
    if (std.mem.eql(u8, name, catalog.CUSTOM.canonical_id)) return true;
    _ = resolve(name) catch return false;
    return true;
}

/// Resolves one canonical rule name exactly as listed by the catalog.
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

/// Compiles a bounded after- or before-residue rule once before digestion.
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

// --- Catalog output ---

/// Writes the canonical rule catalog and its source or peer evidence.
pub fn writeCatalog(writer: *std.Io.Writer) !void {
    try writer.writeAll("name\tkind\tsummary\tevidence\n");
    for (catalog.DEFINITIONS) |definition| {
        try writeDefinition(writer, definition);
    }
}

/// Writes the profile's name, summary, and compiled rule.
pub fn writeRule(writer: *std.Io.Writer, profile: Profile) !void {
    try writer.print("profile: {s}\n", .{profile.canonical_id});
    try writer.print("summary: {s}\n", .{profile.definition.summary});
    try writer.writeAll("rule:\n");
    try writeRuleExplanation(writer, profile.rule);
}

/// Writes the sources the profile was checked against, one block each.
pub fn writeEvidence(writer: *std.Io.Writer, profile: Profile) !void {
    try writer.writeAll("evidence:\n");
    for (profile.definition.evidence, 0..) |evidence, index| {
        try writer.print("  [{d}]\n", .{index});
        try writer.print("    class: {s}\n", .{@tagName(evidence.class)});
        try writer.print("    relation: {s}\n", .{@tagName(evidence.relation)});
        try writer.print("    source: {s}\n", .{evidence.source});
        try writer.print("    selector: {s}\n", .{evidence.selector});
        try writer.print("    revision: {s}\n", .{evidence.revision});
        try writer.print("    expression: {s}\n", .{evidence.expression});
        try writer.print("    note: {s}\n", .{evidence.note});
    }
}

/// Refuses residue text that is longer than 26 bytes or holds a byte outside A to Z.
pub fn validateResidues(bytes: []const u8) ResolveError!void {
    if (bytes.len > 26) return error.RuleTooLong;
    for (bytes) |byte| {
        if (byte < 'A' or byte > 'Z') return error.InvalidRuleResidue;
    }
}

fn writeDefinition(writer: *std.Io.Writer, definition: RuleDefinition) !void {
    try writer.writeAll(definition.canonical_id);
    try writer.writeAll("\t");
    try writer.writeAll(@tagName(definition.rule.?));
    try writer.writeAll("\t");
    try writer.writeAll(definition.summary);
    try writer.writeAll("\t");
    for (definition.evidence, 0..) |evidence, index| {
        if (index > 0) try writer.writeAll(";");
        try writer.print("{s}:{s}:{s}@{s}={s}[{s},{s}]", .{
            @tagName(evidence.class),
            evidence.source,
            evidence.selector,
            evidence.revision,
            evidence.expression,
            @tagName(evidence.relation),
            evidence.note,
        });
    }
    try writer.writeAll("\n");
}

fn writeRuleExplanation(writer: *std.Io.Writer, compiled: Rule) !void {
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

fn writeByteSetList(writer: *std.Io.Writer, sets: []const residue.Set) !void {
    try writer.writeByte('[');
    for (sets, 0..) |set, index| {
        if (index > 0) try writer.writeByte(',');
        try writeByteSet(writer, set);
    }
    try writer.writeByte(']');
}

fn writeByteSet(writer: *std.Io.Writer, set: residue.Set) !void {
    try writer.writeByte('[');
    var byte: u8 = 'A';
    while (byte <= 'Z') : (byte += 1) {
        if (set.contains(byte)) try writer.writeByte(byte);
    }
    try writer.writeByte(']');
}

// --- Tests ---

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

test "[unit] - [profile catalog]: writes canonical metadata and source evidence" {
    var buffer: [32768]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeCatalog(&writer);
    const text = writer.buffered();
    try std.testing.expect(std.mem.startsWith(
        u8,
        text,
        "name\tkind\tsummary\tevidence\n" ++
            "trypsin\tcontext\tafter KR; block P; allow WKP and MRP\t",
    ));
    try std.testing.expect(std.mem.indexOf(u8, text, "Pyteomics expasy_rules:pyteomics:trypsin@5.0.1") != null);
    try std.testing.expect(std.mem.indexOf(u8, text, "OpenMS Enzymes.xml:Trypsin") != null);
    var lines = std.mem.splitScalar(u8, text, '\n');
    _ = lines.next();
    while (lines.next()) |line| {
        if (line.len == 0) continue;
        var fields = std.mem.splitScalar(u8, line, '\t');
        var field_count: usize = 0;
        while (fields.next() != null) field_count += 1;
        try std.testing.expectEqual(@as(usize, 4), field_count);
    }
    try std.testing.expectEqual(@as(usize, 73), catalog.DEFINITIONS.len);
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
