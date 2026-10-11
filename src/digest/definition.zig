//! Parses `zpx.definition.v1` documents: one complete digest set definition in one JSON file.
//!
//! The contract is `plan/docs/digest.md`. Unknown fields and duplicate keys are rejected;
//! omitted optional fields take the same defaults as the command-line options.

const std = @import("std");

const cleavage = @import("cleavage");
const rules = @import("rules");

pub const SCHEMA = "zpx.definition.v1";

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

    pub fn deinit(self: *Definition) void {
        if (self.owned_rule) |*rule| rule.deinit();
        self.* = undefined;
    }
};

pub const Error = error{InvalidDefinitionFile} || std.mem.Allocator.Error;

const KEYS = [_][]const u8{ "schema", "rule", "specificity", "missed", "length", "initiator_met" };
const LENGTH_KEYS = [_][]const u8{ "min", "max" };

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
    const value = std.json.parseFromTokenSourceLeaky(std.json.Value, document_allocator, &scanner, .{}) catch |err| switch (err) {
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
    try rejectUnknownKeys(&object, KEYS[0..], null, diagnostic);

    const schema = object.get("schema") orelse return invalid(diagnostic, "schema", "required field");
    if (schema != .string or !std.mem.eql(u8, schema.string, SCHEMA)) return invalid(diagnostic, "schema", "expected zpx.definition.v1");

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
    return result;
}

fn unsigned(
    value: std.json.Value,
    parent: ?[]const u8,
    key: []const u8,
    minimum: usize,
    diagnostic: ?*rules.RuleFileDiagnostic,
) error{InvalidDefinitionFile}!usize {
    const message = if (minimum == 0) "expected a non-negative integer" else "expected a positive integer";
    const number = switch (value) {
        .integer => |number| number,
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
