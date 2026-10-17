//! Parses `zpx.definition.v2` and `zpx.definition.v1` documents: one complete digest set
//! definition in one JSON file. Version 2 declares modifications in ProForma 2.1's global form
//! (`fixed`, `variable`, `max_variable`); version 1's `fixed_mods` read as fixed mass deltas.
//!
//! Unknown fields and duplicate keys are rejected; omitted optional fields take the same defaults
//! as the command-line options.

const std = @import("std");

const cleavage = @import("cleavage");
const mass = @import("mass");
const mods = @import("mods");
const rules = @import("rules");

pub const SCHEMA = "zpx.definition.v2";
pub const SCHEMA_V1 = "zpx.definition.v1";

/// The largest document read from a file, in bytes.
pub const MAX_BYTES: usize = 1 << 20;

/// A parsed definition. `profile` borrows `owned_rule` when the rule is inline; release with `deinit`.
pub const Definition = struct {
    owned_rule: ?rules.OwnedRule = null,
    profile: rules.Profile,
    specificity: cleavage.Specificity = .full,
    missed: usize = 0,
    min_len: usize = 1,
    max_len: usize = std.math.maxInt(usize),
    initiator_met: bool = false,
    mass: ?mass.Window = null,
    modifications: mods.Plan = .{},

    pub fn deinit(self: *Definition) void {
        if (self.owned_rule) |*rule| rule.deinit();
        self.* = undefined;
    }
};

pub const Error = error{InvalidDefinitionFile} || std.mem.Allocator.Error;

const KEYS = [_][]const u8{ "schema", "rule", "specificity", "missed", "length", "initiator_met", "mass", "fixed", "variable", "max_variable", "strict_sites" };
const KEYS_V1 = [_][]const u8{ "schema", "rule", "specificity", "missed", "length", "initiator_met", "mass", "fixed_mods" };
const LENGTH_KEYS = [_][]const u8{ "min", "max" };
const MASS_KEYS = LENGTH_KEYS;

/// Parses one definition document. Resets `diagnostic` and fills it on invalid input.
pub fn parse(
    allocator: std.mem.Allocator,
    bytes: []const u8,
    diagnostic: ?*rules.RuleFileDiagnostic,
) Error!Definition {
    if (diagnostic) |detail| detail.* = .{};
    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const document_allocator = arena.allocator();

    var scanner = std.json.Scanner.initCompleteInput(document_allocator, bytes);
    defer scanner.deinit();
    var position: std.json.Diagnostics = .{};
    if (diagnostic != null) scanner.enableDiagnostics(&position);
    // Numbers stay as their text, so masses parse exactly.
    const value = std.json.parseFromTokenSourceLeaky(std.json.Value, document_allocator, &scanner, .{ .parse_numbers = false }) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        else => {
            if (diagnostic) |detail| {
                detail.line = position.getLine();
                detail.column = position.getColumn();
                detail.cause = err;
            }
            return error.InvalidDefinitionFile;
        },
    };
    const object = switch (value) {
        .object => |object| object,
        else => return invalid(diagnostic, "$", "expected an object"),
    };
    const schema = object.get("schema") orelse return invalid(diagnostic, "schema", "required field");
    const version: u8 = if (schema != .string)
        return invalid(diagnostic, "schema", "expected zpx.definition.v2 or zpx.definition.v1")
    else if (std.mem.eql(u8, schema.string, SCHEMA))
        2
    else if (std.mem.eql(u8, schema.string, SCHEMA_V1))
        1
    else
        return invalid(diagnostic, "schema", "expected zpx.definition.v2 or zpx.definition.v1");
    try rejectUnknownKeys(&object, if (version == 2) KEYS[0..] else KEYS_V1[0..], null, diagnostic);

    const rule_value = object.get("rule") orelse return invalid(diagnostic, "rule", "required field");
    var result: Definition = switch (rule_value) {
        .string => |name| .{
            .profile = rules.resolve(name) catch return invalid(diagnostic, "rule", "expected a supported profile name"),
        },
        .object => blk: {
            const owned = rules.compileRuleValue(allocator, &rule_value, diagnostic) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => {
                    rules.prependRuleKey(diagnostic, "rule");
                    return error.InvalidDefinitionFile;
                },
            };
            break :blk .{ .owned_rule = owned, .profile = undefined };
        },
        else => return invalid(diagnostic, "rule", "expected a profile name or a zpx.rule.v1 object"),
    };
    errdefer if (result.owned_rule) |*rule| rule.deinit();
    if (result.owned_rule) |*rule| result.profile = rule.profile();

    if (object.get("specificity")) |field| {
        if (field != .string) return invalid(diagnostic, "specificity", "expected full, semi, or none");
        result.specificity = std.meta.stringToEnum(cleavage.Specificity, field.string) orelse
            return invalid(diagnostic, "specificity", "expected full, semi, or none");
    }
    if (object.get("missed")) |field| {
        if (result.specificity == .none) return invalid(diagnostic, "missed", "does not apply to specificity none");
        result.missed = try unsigned(field, null, "missed", 0, diagnostic);
    }
    if (object.get("length")) |field| {
        const length = switch (field) {
            .object => |length| length,
            else => return invalid(diagnostic, "length", "expected an object"),
        };
        try rejectUnknownKeys(&length, LENGTH_KEYS[0..], "length", diagnostic);
        if (length.get("min")) |min| result.min_len = try unsigned(min, "length", "min", 1, diagnostic);
        if (length.get("max")) |max| {
            if (max != .null) result.max_len = try unsigned(max, "length", "max", 1, diagnostic);
        }
        if (result.max_len < result.min_len) return invalidIn(diagnostic, "length", "max", "expected null or at least min");
    }
    if (object.get("initiator_met")) |field| {
        if (field != .bool) return invalid(diagnostic, "initiator_met", "expected true or false");
        result.initiator_met = field.bool;
    }
    if (object.get("mass")) |field| {
        const bounds = switch (field) {
            .object => |bounds| bounds,
            else => return invalid(diagnostic, "mass", "expected an object"),
        };
        try rejectUnknownKeys(&bounds, MASS_KEYS[0..], "mass", diagnostic);
        var window = mass.Window{};
        if (bounds.get("min")) |min| window.min = try daltons(min, "min", diagnostic);
        if (bounds.get("max")) |max| {
            if (max != .null) window.max = try daltons(max, "max", diagnostic);
        }
        if (window.max < window.min) return invalidIn(diagnostic, "mass", "max", "expected null or at least min");
        result.mass = window;
    }
    if (object.get("fixed_mods")) |field| {
        const entries = switch (field) {
            .object => |entries| entries,
            else => return invalid(diagnostic, "fixed_mods", "expected an object"),
        };
        if (result.mass == null) return invalid(diagnostic, "fixed_mods", "requires mass");
        var list: [26]mass.Fixed = undefined;
        if (entries.count() > list.len) return invalid(diagnostic, "fixed_mods", "expected at most one modification per residue");
        var iterator = entries.iterator();
        var count: usize = 0;
        var delta_texts: [26][]const u8 = undefined;
        while (iterator.next()) |entry| : (count += 1) {
            const text = switch (entry.value_ptr.*) {
                .number_string => |text| text,
                else => return invalidIn(diagnostic, "fixed_mods", entry.key_ptr.*, "expected a number of daltons"),
            };
            delta_texts[count] = text;
            list[count] = .{
                .residues = entry.key_ptr.*,
                .delta = mass.parseSignedDaltons(text) catch
                    return invalidIn(diagnostic, "fixed_mods", entry.key_ptr.*, "expected at most nine decimal places"),
            };
        }
        _ = mass.Residues.standard().withFixed(list[0..count]) catch
            return invalid(diagnostic, "fixed_mods", "expected residues A-Z with masses, each modified once, staying positive");
        // Each entry is a fixed mass delta on its residues: `[+DELTA]@R,S`.
        for (list[0..count], 0..) |fixed, index| {
            var buffer: [96]u8 = undefined;
            var text = std.Io.Writer.fixed(&buffer);
            const number = delta_texts[index];
            text.print("[{s}{s}]@", .{ if (number[0] == '-') "" else "+", number }) catch unreachable;
            for (fixed.residues, 0..) |letter, at| {
                if (at > 0) text.writeByte(',') catch unreachable;
                text.writeByte(letter) catch unreachable;
            }
            result.modifications.add(.fixed, text.buffered()) catch
                return invalid(diagnostic, "fixed_mods", "expected residues A-Z with masses, each modified once, staying positive");
        }
    }
    if (version == 2) try parseModifications(&object, &result.modifications, diagnostic);
    if (result.mass) |*window| window.residues = result.modifications.residues();
    return result;
}

/// Reads `fixed`, `variable`, `max_variable`, and `strict_sites`: arrays of `[TERM]@POSITIONS`
/// strings, the limit, which is required with variable modifications and refused without them,
/// and whether positions must be within Unimod's sites.
fn parseModifications(object: *const std.json.ObjectMap, plan: *mods.Plan, diagnostic: ?*rules.RuleFileDiagnostic) error{InvalidDefinitionFile}!void {
    for ([_]struct { []const u8, mods.Kind }{ .{ "fixed", .fixed }, .{ "variable", .variable } }) |field| {
        const value = object.get(field[0]) orelse continue;
        const list = switch (value) {
            .array => |list| list,
            else => return invalid(diagnostic, field[0], "expected an array of [TERM]@POSITIONS strings"),
        };
        for (list.items) |item| {
            const text = switch (item) {
                .string => |text| text,
                else => return invalid(diagnostic, field[0], "expected an array of [TERM]@POSITIONS strings"),
            };
            plan.add(field[1], text) catch |err| return invalid(diagnostic, field[0], modificationMessage(err));
        }
    }
    if (plan.residueWithoutMass() != null) return invalid(diagnostic, "fixed", "leaves a residue weighing zero or less");
    if (object.get("max_variable")) |field| {
        if (!plan.hasVariable()) return invalid(diagnostic, "max_variable", "requires variable modifications");
        const limit = try unsigned(field, null, "max_variable", 0, diagnostic);
        plan.setMaxVariable(limit) catch return invalid(diagnostic, "max_variable", "expected 0 to 5");
    } else if (plan.hasVariable()) {
        return invalid(diagnostic, "max_variable", "required with variable modifications");
    }
    if (object.get("strict_sites")) |field| {
        if (field != .bool) return invalid(diagnostic, "strict_sites", "expected true or false");
        if (field.bool) {
            if (plan.outsideUnimodSites() != null) return invalid(diagnostic, "strict_sites", "a modification is declared outside its Unimod sites");
        }
    }
}

/// What is wrong with a modification, for diagnostics.
pub fn modificationMessage(err: mods.PlanError) []const u8 {
    return switch (err) {
        error.InvalidModification => "expected [TERM]@POSITIONS: a Unimod name or accession, a formula, or a signed mass, then residues or termini",
        error.UnknownModification => "names no Unimod record",
        error.ConflictingFixedModifications => "two fixed modifications on one position",
        error.CappedFixedModification => "a fixed modification takes no cap",
        error.RepeatedModification => "declared twice",
        error.TooManyModifications => "too many modifications",
        error.InvalidVariableLimit => "expected 0 to 5",
    };
}

fn daltons(value: std.json.Value, key: []const u8, diagnostic: ?*rules.RuleFileDiagnostic) error{InvalidDefinitionFile}!mass.Mass {
    const message = "expected a non-negative number of daltons with at most nine decimal places";
    const text = switch (value) {
        .number_string => |text| text,
        else => return invalidIn(diagnostic, "mass", key, message),
    };
    return mass.parseDaltons(text) catch invalidIn(diagnostic, "mass", key, message);
}

fn unsigned(
    value: std.json.Value,
    parent: ?[]const u8,
    key: []const u8,
    minimum: usize,
    diagnostic: ?*rules.RuleFileDiagnostic,
) error{InvalidDefinitionFile}!usize {
    const message = if (minimum == 0) "expected a non-negative integer" else "expected a positive integer";
    // An integer that fits i64, written without a fraction or exponent; -0 is not one.
    const number = switch (value) {
        .number_string => |text| if (std.json.Scanner.isNumberFormattedLikeAnInteger(text))
            std.fmt.parseInt(i64, text, 10) catch return invalidIn(diagnostic, parent, key, message)
        else
            return invalidIn(diagnostic, parent, key, message),
        else => return invalidIn(diagnostic, parent, key, message),
    };
    if (number < minimum) return invalidIn(diagnostic, parent, key, message);
    return std.math.cast(usize, number) orelse return invalidIn(diagnostic, parent, key, message);
}

fn rejectUnknownKeys(
    object: *const std.json.ObjectMap,
    allowed: []const []const u8,
    parent: ?[]const u8,
    diagnostic: ?*rules.RuleFileDiagnostic,
) error{InvalidDefinitionFile}!void {
    var iterator = object.iterator();
    while (iterator.next()) |entry| {
        for (allowed) |key| {
            if (std.mem.eql(u8, entry.key_ptr.*, key)) break;
        } else {
            return invalidIn(diagnostic, parent, entry.key_ptr.*, "unknown field");
        }
    }
}

fn invalid(diagnostic: ?*rules.RuleFileDiagnostic, key: []const u8, message: []const u8) error{InvalidDefinitionFile} {
    return invalidIn(diagnostic, null, key, message);
}

// Records `key` (under `parent` when nested) so the reported path reads like `length.max`.
fn invalidIn(
    diagnostic: ?*rules.RuleFileDiagnostic,
    parent: ?[]const u8,
    key: []const u8,
    message: []const u8,
) error{InvalidDefinitionFile} {
    rules.recordRuleField(diagnostic, key, message);
    if (parent) |name| rules.prependRuleKey(diagnostic, name);
    return error.InvalidDefinitionFile;
}
