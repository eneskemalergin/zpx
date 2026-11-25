//! The set definition: the one value that decides a peptide set, its validator, its file, and the
//! canonical text every output records it by.
//!
//! - The set definition: `Definition` with every field that decides a set, `init`, the one
//!   validator, and the `zpx.definition.v3` file; `zpx.definition.v2`, without `decoys` and
//!   `identity`, is still read. Omitted fields take the command line's defaults. `init` takes a rule
//!   file's rule from its fields only when it succeeds; a `Fault` borrows the fields' declaration
//!   texts.
//! - Document diagnostics: for the JSON documents zpx reads, rule files and definition files,
//!   where a document was refused, by position or by field path, and why.

const std = @import("std");

const digest = @import("digest.zig");
const overlap = @import("overlap.zig");
const mass = @import("mass.zig");
const mods = @import("mods.zig");
const rules = @import("rules.zig");
const decoy = @import("decoy.zig");

// --- The set definition ---

pub const SCHEMA = "zpx.definition.v3";
pub const SCHEMA_V2 = "zpx.definition.v2";

pub const MAX_BYTES: usize = 1 << 20;

pub const Ambiguity = enum { skip, reject };

pub const AMBIGUITY_CODES = "BJXZ";

pub const Length = struct {
    min: usize = 1,
    max: usize = std.math.maxInt(usize),
};

pub const Decoys = struct {
    method: Method = .@"enzyme-reverse",
    collisions: Collisions = .flag,

    pub const Method = enum { @"enzyme-reverse", none };
    pub const Collisions = enum { flag };
};

pub const Definition = struct {
    rule: rules.Profile,
    specificity: digest.Specificity = .full,
    missed: usize = 0,
    length: Length = .{},
    initiator_met: bool = false,
    ambiguity: Ambiguity = .skip,
    mass: ?mass.Window = null,
    modifications: mods.Plan = .{},
    decoys: ?Decoys = null,
    identity: ?overlap.Policy = null,
    residue_masses: mass.Residues = .standard(),
    owned_rule: ?rules.OwnedRule = null,

    pub fn residues(self: *const Definition) *const mass.Residues {
        return &self.residue_masses;
    }

    pub fn rejects(self: *const Definition, sequence: []const u8) bool {
        return self.ambiguity == .reject and std.mem.indexOfAny(u8, sequence, AMBIGUITY_CODES) != null;
    }

    pub fn admits(self: *const Definition, decoys: Decoys, policy: overlap.Policy) error{ RuleWithoutCleavageSide, IlMassMismatch }!void {
        if (decoys.method != .none and decoy.cleavageOf(self.rule.rule) == null) return error.RuleWithoutCleavageSide;
        if (policy == .il and self.residue_masses.of('I') != self.residue_masses.of('L')) return error.IlMassMismatch;
    }

    pub fn fill(self: *Definition, decoys: Decoys, policy: overlap.Policy) error{ RuleWithoutCleavageSide, IlMassMismatch }!void {
        const used_decoys = self.decoys orelse decoys;
        const used_policy = self.identity orelse policy;
        try self.admits(used_decoys, used_policy);
        self.decoys = used_decoys;
        self.identity = used_policy;
    }

    pub fn jsonStringify(self: *const Definition, jw: anytype) !void {
        try jw.beginObject();
        try jw.objectField("schema");
        try jw.write(SCHEMA);
        try jw.objectField("rule");
        try jw.write(self.rule);
        try jw.objectField("specificity");
        try jw.write(@tagName(self.specificity));
        try jw.objectField("missed");
        try jw.write(if (self.specificity == .none) null else @as(?usize, self.missed));
        try jw.objectField("length");
        try jw.write(.{ .min = self.length.min, .max = if (self.length.max == std.math.maxInt(usize)) null else @as(?usize, self.length.max) });
        try jw.objectField("initiator_met");
        try jw.write(self.initiator_met);
        try jw.objectField("ambiguity");
        try jw.write(@tagName(self.ambiguity));
        try jw.objectField("mass");
        if (self.mass) |window| {
            try jw.beginObject();
            try jw.objectField("min");
            try writeDaltons(jw, window.min);
            try jw.objectField("max");
            if (window.max) |max| try writeDaltons(jw, max) else try jw.write(null);
            try jw.endObject();
        } else try jw.write(null);
        const plan = &self.modifications;
        var texts: [2 * mods.MAX_DECLARATIONS][]const u8 = undefined;
        for ([_]mods.Kind{ .fixed, .variable }) |kind| {
            try jw.objectField(@tagName(kind));
            try jw.write(plan.declarationTexts(kind, &texts));
        }
        try jw.objectField("max_variable");
        try jw.write(if (plan.hasVariable()) @as(?u8, plan.max_variable) else null);
        try jw.objectField("strict_sites");
        try jw.write(plan.strict_sites);
        try jw.objectField("decoys");
        if (self.decoys) |decoys| {
            try jw.write(.{ .method = @tagName(decoys.method), .collisions = @tagName(decoys.collisions) });
        } else try jw.write(null);
        try jw.objectField("identity");
        try jw.write(if (self.identity) |policy| @as(?[]const u8, @tagName(policy)) else null);
        try jw.endObject();
    }

    pub fn deinit(self: *Definition) void {
        if (self.owned_rule) |*rule| rule.deinit();
        self.* = undefined;
    }
};

fn writeDaltons(jw: anytype, value: mass.Mass) !void {
    try jw.beginWriteRaw();
    try mass.formatDaltons(value, jw.writer);
    jw.endWriteRaw();
}

pub fn write(set: *const Definition, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try std.json.Stringify.value(set, .{}, writer);
}

pub fn writeLine(set: *const Definition, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try writer.writeByte('#');
    try write(set, writer);
    try writer.writeByte('\n');
}

pub const Declaration = struct {
    kind: mods.Kind,
    text: []const u8,
};

pub const Fields = struct {
    rule: rules.Profile,
    owned_rule: ?rules.OwnedRule = null,
    specificity: digest.Specificity = .full,
    missed: ?usize = null,
    length: Length = .{},
    initiator_met: bool = false,
    ambiguity: Ambiguity = .skip,
    mass: ?mass.Window = null,
    modifications: []const Declaration = &.{},
    max_variable: ?usize = null,
    strict_sites: bool = false,
    decoys: ?Decoys = null,
    identity: ?overlap.Policy = null,
};

pub const Error = error{
    InvalidLength,
    MissedWithNonSpecific,
    InvalidMass,
    InvalidModification,
    UnknownModification,
    LimitWithoutVariable,
    VariableWithoutLimit,
    InvalidVariableLimit,
    ResidueWithoutMass,
    OutsideUnimodSites,
    RuleWithoutCleavageSide,
    IlMassMismatch,
};

pub const Fault = struct {
    parent: ?[]const u8 = null,
    key: []const u8 = "",
    message: []const u8 = "",
    declaration: ?[]const u8 = null,
};

pub fn init(fields: Fields, fault: ?*Fault) Error!Definition {
    if (fault) |detail| detail.* = .{};
    if (fields.missed != null and fields.specificity == .none) return refuse(fault, error.MissedWithNonSpecific, null, "missed", "does not apply to specificity none", null);
    if (fields.length.min == 0) return refuse(fault, error.InvalidLength, "length", "min", "expected a positive integer", null);
    if (fields.length.max < fields.length.min) return refuse(fault, error.InvalidLength, "length", "max", "expected null or at least min", null);
    if (fields.mass) |window| {
        if (window.max) |max| if (max < window.min) return refuse(fault, error.InvalidMass, "mass", "max", "expected null or at least min", null);
    }
    var result: Definition = .{
        .rule = fields.rule,
        .specificity = fields.specificity,
        .missed = fields.missed orelse 0,
        .length = fields.length,
        .initiator_met = fields.initiator_met,
        .ambiguity = fields.ambiguity,
        .mass = fields.mass,
        .decoys = fields.decoys,
        .identity = fields.identity,
    };
    const plan = &result.modifications;
    for (fields.modifications) |declaration| {
        plan.add(declaration.kind, declaration.text) catch |err| {
            const named = if (err == error.UnknownModification) error.UnknownModification else error.InvalidModification;
            return refuse(fault, named, null, @tagName(declaration.kind), modificationMessage(err), declaration.text);
        };
    }
    plan.finish(fields.max_variable, fields.strict_sites) catch |err| return switch (err) {
        error.LimitWithoutVariable => refuse(fault, err, null, "max_variable", "requires variable modifications", null),
        error.VariableWithoutLimit => refuse(fault, err, null, "max_variable", "required with variable modifications", null),
        error.InvalidVariableLimit => refuse(fault, err, null, "max_variable", "expected 0 to 5", null),
        error.ResidueWithoutMass => refuse(fault, err, null, "fixed", "leaves a residue weighing zero or less", given(fields, plan.residueWithoutMass())),
        error.OutsideUnimodSites => refuse(fault, err, null, "strict_sites", "a modification is declared outside its Unimod sites", given(fields, plan.outsideUnimodSites())),
    };
    result.residue_masses = try plan.residues();
    if (fields.decoys != null or fields.identity != null) {
        result.admits(fields.decoys orelse .{ .method = .none }, fields.identity orelse .exact) catch |err| return switch (err) {
            error.RuleWithoutCleavageSide => refuse(fault, err, "decoys", "method", "needs a rule whose cleavage residues sit on one side", null),
            error.IlMassMismatch => refuse(fault, err, null, "identity", "il needs I and L to weigh the same after fixed modifications", null),
        };
    }
    result.owned_rule = fields.owned_rule;
    return result;
}

fn refuse(fault: ?*Fault, err: Error, parent: ?[]const u8, key: []const u8, message: []const u8, declaration: ?[]const u8) Error {
    if (fault) |detail| detail.* = .{ .parent = parent, .key = key, .message = message, .declaration = declaration };
    return err;
}

fn given(fields: Fields, text: ?[]const u8) ?[]const u8 {
    const wanted = text orelse return null;
    for (fields.modifications) |declaration| {
        if (std.mem.eql(u8, declaration.text, wanted)) return declaration.text;
    }
    return null;
}

pub const ParseError = error{InvalidDefinitionFile} || std.mem.Allocator.Error;

pub fn parse(
    allocator: std.mem.Allocator,
    bytes: []const u8,
    diagnostic: ?*Diagnostic,
) ParseError!Definition {
    if (diagnostic) |detail| detail.* = .{};
    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const document_allocator = arena.allocator();

    var scanner = std.json.Scanner.initCompleteInput(document_allocator, bytes);
    defer scanner.deinit();
    var position: std.json.Diagnostics = .{};
    if (diagnostic != null) scanner.enableDiagnostics(&position);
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
    const expected = "expected zpx.definition.v3 or zpx.definition.v2";
    if (schema != .string) return invalid(diagnostic, "schema", expected);
    const current = std.mem.eql(u8, schema.string, SCHEMA);
    if (!current and !std.mem.eql(u8, schema.string, SCHEMA_V2)) {
        const retired = std.mem.eql(u8, schema.string, "zpx.definition.v1");
        return invalid(diagnostic, "schema", if (retired) "zpx.definition.v1 is no longer read; write zpx.definition.v3" else expected);
    }
    try rejectUnknownKeys(&object, if (current) KEYS[0..] else KEYS_V2[0..], null, diagnostic);

    const rule_value = object.get("rule") orelse return invalid(diagnostic, "rule", "required field");
    var owned_rule: ?rules.OwnedRule = null;
    errdefer if (owned_rule) |*rule| rule.deinit();
    const profile = switch (rule_value) {
        .string => |name| rules.resolve(name) catch return invalid(diagnostic, "rule", "expected a supported profile name"),
        .object => blk: {
            owned_rule = rules.compileValue(allocator, &rule_value, diagnostic) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => {
                    prependKey(diagnostic, "rule", null);
                    return error.InvalidDefinitionFile;
                },
            };
            break :blk owned_rule.?.profile();
        },
        else => return invalid(diagnostic, "rule", "expected a profile name or a zpx.rule.v1 object"),
    };
    var fields: Fields = .{ .rule = profile };

    if (object.get("specificity")) |field| {
        if (field != .string) return invalid(diagnostic, "specificity", "expected full, semi, or none");
        fields.specificity = std.meta.stringToEnum(digest.Specificity, field.string) orelse
            return invalid(diagnostic, "specificity", "expected full, semi, or none");
    }
    if (stated(&object, "missed", current)) |field| fields.missed = try unsigned(field, null, "missed", 0, diagnostic);
    if (object.get("length")) |field| {
        const length = switch (field) {
            .object => |length| length,
            else => return invalid(diagnostic, "length", "expected an object"),
        };
        try rejectUnknownKeys(&length, LENGTH_KEYS[0..], "length", diagnostic);
        if (length.get("min")) |min| {
            const zero = min == .number_string and std.mem.eql(u8, min.number_string, "0");
            fields.length.min = if (zero) 0 else try unsigned(min, "length", "min", 1, diagnostic);
        }
        if (length.get("max")) |max| {
            if (max != .null) fields.length.max = try unsigned(max, "length", "max", 1, diagnostic);
        }
    }
    if (object.get("initiator_met")) |field| {
        if (field != .bool) return invalid(diagnostic, "initiator_met", "expected true or false");
        fields.initiator_met = field.bool;
    }
    if (object.get("ambiguity")) |field| {
        if (field != .string) return invalid(diagnostic, "ambiguity", "expected skip or reject");
        fields.ambiguity = std.meta.stringToEnum(Ambiguity, field.string) orelse
            return invalid(diagnostic, "ambiguity", "expected skip or reject");
    }
    if (stated(&object, "mass", current)) |field| {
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
        fields.mass = window;
    }
    var declarations: std.ArrayList(Declaration) = .empty;
    try parseModifications(document_allocator, &object, current, &fields, &declarations, diagnostic);
    fields.modifications = declarations.items;
    if (stated(&object, "decoys", current)) |field| switch (field) {
        .object => |decoys| {
            try rejectUnknownKeys(&decoys, DECOYS_KEYS[0..], "decoys", diagnostic);
            var given_decoys: Decoys = .{};
            if (decoys.get("method")) |method| {
                if (method != .string) return invalidIn(diagnostic, "decoys", "method", "expected enzyme-reverse or none");
                given_decoys.method = std.meta.stringToEnum(Decoys.Method, method.string) orelse
                    return invalidIn(diagnostic, "decoys", "method", "expected enzyme-reverse or none");
            }
            if (decoys.get("collisions")) |collisions| {
                if (collisions != .string) return invalidIn(diagnostic, "decoys", "collisions", "expected flag");
                given_decoys.collisions = std.meta.stringToEnum(Decoys.Collisions, collisions.string) orelse
                    return invalidIn(diagnostic, "decoys", "collisions", "expected flag");
            }
            fields.decoys = given_decoys;
        },
        else => return invalid(diagnostic, "decoys", "expected an object or null"),
    };
    if (stated(&object, "identity", current)) |field| switch (field) {
        .string => |name| fields.identity = std.meta.stringToEnum(overlap.Policy, name) orelse
            return invalid(diagnostic, "identity", "expected exact, il, or null"),
        else => return invalid(diagnostic, "identity", "expected exact, il, or null"),
    };

    fields.owned_rule = owned_rule;
    var fault: Fault = .{};
    const result = init(fields, &fault) catch return invalidIn(diagnostic, fault.parent, fault.key, fault.message);
    owned_rule = null;
    return result;
}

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

const KEYS_V2 = [_][]const u8{ "schema", "rule", "specificity", "missed", "length", "initiator_met", "mass", "fixed", "variable", "max_variable", "strict_sites", "ambiguity" };
const KEYS = KEYS_V2 ++ [_][]const u8{ "decoys", "identity" };
const DECOYS_KEYS = [_][]const u8{ "method", "collisions" };
const LENGTH_KEYS = [_][]const u8{ "min", "max" };
const MASS_KEYS = LENGTH_KEYS;

fn parseModifications(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    current: bool,
    fields: *Fields,
    declarations: *std.ArrayList(Declaration),
    diagnostic: ?*Diagnostic,
) ParseError!void {
    for ([_]mods.Kind{ .fixed, .variable }) |kind| {
        const value = object.get(@tagName(kind)) orelse continue;
        const list = switch (value) {
            .array => |list| list,
            else => return invalid(diagnostic, @tagName(kind), "expected an array of [TERM]@POSITIONS strings"),
        };
        for (list.items) |item| {
            const text = switch (item) {
                .string => |text| text,
                else => return invalid(diagnostic, @tagName(kind), "expected an array of [TERM]@POSITIONS strings"),
            };
            try declarations.append(allocator, .{ .kind = kind, .text = text });
        }
    }
    if (stated(object, "max_variable", current)) |field| fields.max_variable = try unsigned(field, null, "max_variable", 0, diagnostic);
    if (object.get("strict_sites")) |field| fields.strict_sites = switch (field) {
        .bool => |value| value,
        else => return invalid(diagnostic, "strict_sites", "expected true or false"),
    };
}

fn stated(object: *const std.json.ObjectMap, key: []const u8, current: bool) ?std.json.Value {
    const value = object.get(key) orelse return null;
    return if (current and value == .null) null else value;
}

fn daltons(value: std.json.Value, key: []const u8, diagnostic: ?*Diagnostic) error{InvalidDefinitionFile}!mass.Mass {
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
    diagnostic: ?*Diagnostic,
) error{InvalidDefinitionFile}!usize {
    const message = if (minimum == 0) "expected a non-negative integer" else "expected a positive integer";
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
    diagnostic: ?*Diagnostic,
) error{InvalidDefinitionFile}!void {
    if (unknownKey(object, allowed)) |key| return invalidIn(diagnostic, parent, key, "unknown field");
}

fn invalid(diagnostic: ?*Diagnostic, key: []const u8, message: []const u8) error{InvalidDefinitionFile} {
    return invalidIn(diagnostic, null, key, message);
}

fn invalidIn(
    diagnostic: ?*Diagnostic,
    parent: ?[]const u8,
    key: []const u8,
    message: []const u8,
) error{InvalidDefinitionFile} {
    recordField(diagnostic, key, message);
    if (parent) |name| prependKey(diagnostic, name, null);
    return error.InvalidDefinitionFile;
}

// --- Document diagnostics ---

pub const Diagnostic = struct {
    line: u64 = 0,
    column: u64 = 0,
    cause: ?anyerror = null,
    message: ?[]const u8 = null,
    field_bytes: [128]u8 = undefined,
    field_len: ?usize = null,
    field_truncated: bool = false,

    pub fn field(self: *const Diagnostic) ?[]const u8 {
        return self.field_bytes[0 .. self.field_len orelse return null];
    }
};

pub fn prependKey(diagnostic: ?*Diagnostic, key: []const u8, index: ?usize) void {
    const detail = diagnostic orelse return;
    const previous = detail.*;
    const recorded = previous.field() orelse "";
    const suffix = if (std.mem.eql(u8, recorded, "$")) "" else recorded;
    const separator = if (suffix.len != 0 and suffix[0] != '[') "." else "";
    var writer = std.Io.Writer.fixed(&detail.field_bytes);
    const written = if (index) |at|
        writer.print("{s}[{d}]{s}{s}", .{ key, at, separator, suffix })
    else
        writer.print("{s}{s}{s}", .{ key, separator, suffix });
    written catch {
        detail.field_truncated = true;
    };
    detail.field_len = writer.end;
}

pub fn recordField(diagnostic: ?*Diagnostic, key: ?[]const u8, message: []const u8) void {
    if (diagnostic) |detail| {
        detail.message = message;
        detail.field_len = null;
        detail.field_truncated = false;
        if (key) |name| {
            var writer = std.Io.Writer.fixed(&detail.field_bytes);
            writeField(&writer, name) catch {
                detail.field_truncated = true;
            };
            detail.field_len = writer.end;
        }
    }
}

pub fn unknownKey(object: *const std.json.ObjectMap, allowed: []const []const u8) ?[]const u8 {
    var iterator = object.iterator();
    while (iterator.next()) |entry| {
        for (allowed) |key| {
            if (std.mem.eql(u8, entry.key_ptr.*, key)) break;
        } else return entry.key_ptr.*;
    }
    return null;
}

fn writeField(writer: *std.Io.Writer, key: []const u8) std.Io.Writer.Error!void {
    const plain = blk: {
        if (std.mem.eql(u8, key, "$")) break :blk true;
        if (key.len == 0 or !(std.ascii.isAlphabetic(key[0]) or key[0] == '_')) break :blk false;
        for (key[1..]) |byte| {
            if (!(std.ascii.isAlphanumeric(byte) or byte == '_')) break :blk false;
        }
        break :blk true;
    };
    if (plain) return writer.writeAll(key);
    try writer.writeByte('[');
    try std.json.Stringify.value(key, .{}, writer);
    try writer.writeByte(']');
}
