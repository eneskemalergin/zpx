//! The `zpx.rule.v1` rule file: one cleavage rule as JSON (pockets, contexts, or no cleavage),
//! compiled to a `rules.Rule`, or refused with the field path and the reason.

const std = @import("std");

const document = @import("document");
const residue = @import("residue");
const rules = @import("rules.zig");

/// Parses and compiles one bounded `zpx.rule.v1` JSON rule.
/// Resets `diagnostic` and fills it on invalid input when supplied.
pub fn compile(
    allocator: std.mem.Allocator,
    bytes: []const u8,
    diagnostic: ?*document.Diagnostic,
) (ResolveError || std.mem.Allocator.Error)!OwnedRule {
    if (diagnostic) |detail| detail.* = .{};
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
        else => {
            if (diagnostic) |detail| {
                detail.line = position.getLine();
                detail.column = position.getColumn();
                detail.cause = err;
            }
            return error.InvalidRuleFile;
        },
    };
    const compiled = try compileRuleDocument(rule_allocator, &value, diagnostic);
    return .{
        .arena = arena,
        .label = compiled.label,
        .rule = compiled.rule,
    };
}

/// Compiles one `zpx.rule.v1` rule from an already parsed JSON value, such as a rule
/// embedded in another document. The result owns copies of everything it keeps; `value`
/// stays borrowed only for the call. Resets `diagnostic` and fills it on invalid input.
pub fn compileValue(
    allocator: std.mem.Allocator,
    value: *const std.json.Value,
    diagnostic: ?*document.Diagnostic,
) (ResolveError || std.mem.Allocator.Error)!OwnedRule {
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

/// Writes a rule as one `zpx.rule.v1` object through the JSON writer `jw`, every field written
/// out, residue sets as their letters in order. `compileValue` reads it back to the same rule.
/// A rule file keeps its name; a flag rule, named `custom` like every other, is written under a
/// name made from its residues (`custom-after-KR-restrict-P`), since a rule object needs a name
/// of its own.
pub fn write(jw: anytype, profile: rules.Profile) !void {
    try jw.beginObject();
    try jw.objectField("schema");
    try jw.write(RULE_FILE_SCHEMA);
    try jw.objectField("name");
    if (std.mem.eql(u8, profile.canonical_id, rules.FLAG_RULE_NAME)) {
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
    for ([_][]const u8{ "before", "after" }, [_][]const residue.Set{ pattern.before, pattern.after }) |key, sets| {
        try jw.objectField(key);
        try jw.beginArray();
        for (sets) |set| {
            // A position no residue matches has no letters to write: it is one residue less itself.
            if (set.bits == 0) try jw.write(.{ .include = "A", .exclude = "A" }) else try writeSet(jw, set);
        }
        try jw.endArray();
    }
    try jw.objectField("anchor");
    try jw.write(@tagName(pattern.anchor));
}

/// Writes the set's letters, A to Z, as a JSON string.
fn writeSet(jw: anytype, set: residue.Set) !void {
    var buffer: [26]u8 = undefined;
    var letters = std.Io.Writer.fixed(&buffer);
    writeLetters(&letters, set) catch unreachable;
    try jw.write(letters.buffered());
}

fn writeLetters(writer: *std.Io.Writer, set: residue.Set) std.Io.Writer.Error!void {
    var letter: u8 = 'A';
    while (letter <= 'Z') : (letter += 1) {
        if (set.contains(letter)) try writer.writeByte(letter);
    }
}

const ContextAlternative = rules.ContextAlternative;
const Direction = rules.Direction;
const OwnedRule = rules.OwnedRule;
const Pattern = rules.Pattern;
const PatternAnchor = rules.PatternAnchor;
const ResolveError = rules.ResolveError;
const Rule = rules.Rule;

const RULE_FILE_SCHEMA = "zpx.rule.v1";
const RULE_FILE_ALPHABET = residue.LETTERS;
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

// Validates one rule object. Context patterns are allocated with `rule_allocator`;
// the returned label borrows `value`.
fn compileRuleDocument(
    rule_allocator: std.mem.Allocator,
    value: *const std.json.Value,
    diagnostic: ?*document.Diagnostic,
) (ResolveError || std.mem.Allocator.Error)!RuleDocument {
    const object = try ruleFileObject(value, "$", diagnostic);

    const schema = try ruleFileString(&object, "schema", diagnostic);
    if (!std.mem.eql(u8, schema, RULE_FILE_SCHEMA)) return invalidRuleField(diagnostic, "schema", "expected zpx.rule.v1");

    const label = try ruleFileString(&object, "name", diagnostic);
    validateRuleLabel(label) catch return invalidRuleField(diagnostic, "name", "expected 1 through 128 bytes without ASCII whitespace or control bytes");
    // A profile's name promises its behavior, and flag rules are named `custom`.
    if (rules.reservedName(label)) return invalidRuleField(diagnostic, "name", "names a catalog profile or custom; a rule file takes a name of its own");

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

fn invalidRuleField(diagnostic: ?*document.Diagnostic, key: ?[]const u8, message: []const u8) error{InvalidRuleFile} {
    document.recordField(diagnostic, key, message);
    return error.InvalidRuleFile;
}

fn ruleFileObject(value: *const std.json.Value, key: ?[]const u8, diagnostic: ?*document.Diagnostic) ResolveError!std.json.ObjectMap {
    return switch (value.*) {
        .object => |object| object,
        else => invalidRuleField(diagnostic, key, "expected an object"),
    };
}

fn ruleFileString(
    object: *const std.json.ObjectMap,
    key: []const u8,
    diagnostic: ?*document.Diagnostic,
) ResolveError![]const u8 {
    const value = object.get(key) orelse return invalidRuleField(diagnostic, key, "required field");
    return switch (value) {
        .string => |text| text,
        else => invalidRuleField(diagnostic, key, "expected a string"),
    };
}

fn ruleFileOptionalString(
    object: *const std.json.ObjectMap,
    key: []const u8,
    diagnostic: ?*document.Diagnostic,
) ResolveError!?[]const u8 {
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
    diagnostic: ?*document.Diagnostic,
) ResolveError![]const std.json.Value {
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
    diagnostic: ?*document.Diagnostic,
) ResolveError!void {
    if (document.unknownKey(object, allowed)) |key| return invalidRuleField(diagnostic, key, "unknown field");
}

fn parsePocketRule(
    object: *const std.json.ObjectMap,
    diagnostic: ?*document.Diagnostic,
) (ResolveError || std.mem.Allocator.Error)!Rule {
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
    return .{ .pockets = .{ .direction = direction, .cut = residue.Set.init(cut), .restrict = residue.Set.init(restrict) } };
}

fn parseContextRule(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    diagnostic: ?*document.Diagnostic,
) (ResolveError || std.mem.Allocator.Error)!Rule {
    const alternatives = try ruleFileArray(object, "accept", true, diagnostic);
    if (alternatives.len == 0 or alternatives.len > MAX_RULE_FILE_ALTERNATIVES) {
        return invalidRuleField(diagnostic, "accept", "expected 1 through 64 alternatives");
    }

    var parsed_alternatives: std.ArrayList(ContextAlternative) = .empty;
    var pattern_count: usize = 0;
    for (alternatives, 0..) |*alternative_value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) document.prependKey(diagnostic, "accept", index);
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
    diagnostic: ?*document.Diagnostic,
) (ResolveError || std.mem.Allocator.Error)![]const Pattern {
    const values = try ruleFileArray(object, key, false, diagnostic);
    if (values.len > MAX_RULE_FILE_PATTERNS) return invalidRuleField(diagnostic, key, "expected at most 128 patterns in the whole rule");

    var patterns: std.ArrayList(Pattern) = .empty;
    for (values, 0..) |*value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) document.prependKey(diagnostic, key, index);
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
    diagnostic: ?*document.Diagnostic,
) (ResolveError || std.mem.Allocator.Error)!Pattern {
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
    diagnostic: ?*document.Diagnostic,
) (ResolveError || std.mem.Allocator.Error)![]const residue.Set {
    const values = try ruleFileArray(object, key, false, diagnostic);
    if (values.len > MAX_RULE_FILE_WIDTH) return invalidRuleField(diagnostic, key, "expected at most 8 positions");

    var sets: std.ArrayList(residue.Set) = .empty;
    for (values, 0..) |*value, index| {
        errdefer |err| if (err == error.InvalidRuleFile) document.prependKey(diagnostic, key, index);
        try sets.append(allocator, try parseRuleSet(value, diagnostic));
    }
    return sets.toOwnedSlice(allocator);
}

fn parseRuleSet(value: *const std.json.Value, diagnostic: ?*document.Diagnostic) ResolveError!residue.Set {
    return switch (value.*) {
        .string => |include| blk: {
            if (include.len == 0) return invalidRuleField(diagnostic, null, "expected a nonempty residue set");
            try validateRuleResidues(include, null, diagnostic);
            break :blk residue.Set.init(include);
        },
        .object => |object| blk: {
            try validateRuleFileKeys(&object, &.{ "include", "exclude" }, diagnostic);
            const include = try ruleFileString(&object, "include", diagnostic);
            const exclude = try ruleFileOptionalString(&object, "exclude", diagnostic) orelse "";
            if (include.len == 0) return invalidRuleField(diagnostic, "include", "expected a nonempty residue set");
            try validateRuleResidues(include, "include", diagnostic);
            try validateRuleResidues(exclude, "exclude", diagnostic);
            break :blk residue.Set.init(include).without(residue.Set.init(exclude));
        },
        else => invalidRuleField(diagnostic, null, "expected a residue string or an include/exclude object"),
    };
}

/// Counts one more pattern of the rule; the whole rule holds at most `MAX_RULE_FILE_PATTERNS`.
fn addRulePattern(pattern_count: *usize, diagnostic: ?*document.Diagnostic) ResolveError!void {
    pattern_count.* += 1;
    if (pattern_count.* > MAX_RULE_FILE_PATTERNS) return invalidRuleField(diagnostic, null, "expected at most 128 patterns in the whole rule");
}

fn validateRuleResidues(bytes: []const u8, key: ?[]const u8, diagnostic: ?*document.Diagnostic) ResolveError!void {
    rules.validateResidues(bytes) catch return invalidRuleField(diagnostic, key, "expected at most 26 uppercase A-Z bytes");
}

fn validateRuleLabel(label: []const u8) ResolveError!void {
    if (label.len == 0 or label.len > 128) return error.InvalidRuleFile;
    for (label) |byte| {
        if (byte < 0x21 or byte == 0x7f) return error.InvalidRuleFile;
    }
}

// --- Tests ---

/// Writes `profile` as a rule object and compiles the text back; the caller releases the rule.
fn writtenAndRead(allocator: std.mem.Allocator, profile: rules.Profile, text: *std.Io.Writer.Allocating) !OwnedRule {
    var jw: std.json.Stringify = .{ .writer = &text.writer };
    try write(&jw, profile);
    return compile(allocator, text.written(), null);
}

test "[property] - [custom rule file]: every catalog rule, written as a rule object, compiles back to itself" {
    const allocator = std.testing.allocator;
    for (rules.catalogIds()) |name| {
        const profile = try rules.resolve(name);
        // Under another name: a rule object may not take a profile's.
        var text: std.Io.Writer.Allocating = .init(allocator);
        defer text.deinit();
        var read = try writtenAndRead(allocator, .{ .canonical_id = "copy", .definition = profile.definition, .rule = profile.rule }, &text);
        defer read.deinit();
        try std.testing.expectEqualStrings("copy", read.label);
        try std.testing.expectEqualDeep(profile.rule, read.rule);
        // One line, and the same text again from the rule read back.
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
    const cases = [_]struct { profile: rules.Profile, text: []const u8 }{
        .{
            .profile = try rules.compileCustom("RK", "", "P"),
            .text = "{\"schema\":\"zpx.rule.v1\",\"name\":\"custom-after-KR-restrict-P\",\"kind\":\"pockets\",\"alphabet\":\"ABCDEFGHIJKLMNOPQRSTUVWXYZ\",\"boundary\":\"internal\",\"direction\":\"after\",\"cut\":\"KR\",\"restrict\":\"P\"}",
        },
        .{
            .profile = try rules.compileCustom("", "D", ""),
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

    // A position whose exclusions leave no residue matches nothing, and is written so it reads back.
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
    try std.testing.expectEqualDeep(Rule{ .pockets = .{ .direction = .after, .cut = residue.Set.init("KRX"), .restrict = residue.Set.init("P") } }, owned.rule);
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
                    residue.ALL.without(residue.Set.init("PEDQKR")),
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
    var diagnostic: document.Diagnostic = .{};
    for ([_]usize{ 0, 128, 129 }) |length| {
        var buffer: [1024]u8 = undefined;
        const text = try std.fmt.bufPrint(&buffer, "{s},\"{s}\":true}}", .{ prefix, long_key[0..length] });
        try std.testing.expectError(error.InvalidRuleFile, compile(std.testing.allocator, text, &diagnostic));
        @memset(&buffer, 0xdd);
        const copied = diagnostic;
        diagnostic = .{};
        try std.testing.expectEqualStrings(if (length == 0) "[\"\"]" else long_key[0..@min(length, 128)], copied.field().?);
        try std.testing.expectEqual(length > 128, copied.field_truncated);
        try std.testing.expectEqualStrings("unknown field", copied.message.?);
    }

    try std.testing.expectError(error.InvalidRuleFile, compile(std.testing.allocator, "{\n]", &diagnostic));
    try std.testing.expectEqual(@as(u64, 2), diagnostic.line);
    try std.testing.expectEqual(@as(u64, 1), diagnostic.column);
    try std.testing.expectEqual(error.SyntaxError, diagnostic.cause.?);
    var owned = try compile(std.testing.allocator, prefix ++ "}", &diagnostic);
    defer owned.deinit();
    try std.testing.expect(diagnostic.field() == null);
    try std.testing.expect(diagnostic.message == null);
    try std.testing.expect(diagnostic.cause == null);
    try std.testing.expectEqual(@as(u64, 0), diagnostic.line);
    try std.testing.expectEqual(@as(u64, 0), diagnostic.column);
    try std.testing.expectError(error.OutOfMemory, compile(std.testing.failing_allocator, prefix ++ "}", &diagnostic));
    try std.testing.expect(diagnostic.cause == null);
    try std.testing.expect(diagnostic.field() == null);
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
