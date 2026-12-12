//! The set definition: the one value that decides a peptide set, its validator, its file, and the
//! canonical text every output records it by.
//!
//! - The set definition: `Definition` with every field that decides a set, `init`, the one
//!   validator, and the `zpx.definition.v3` file; `zpx.definition.v2`, without `decoys` and
//!   `identity`, is also read. Omitted fields take the command line's defaults. `init` takes a rule
//!   file's rule from its fields only when it succeeds; a `Fault` borrows the fields' declaration
//!   texts. `slotMasses` gives the mass at each slot of a peptidoform, `len + 2` of them: what sits
//!   on the N-terminal group, each residue with its modification, and what sits on the C-terminal
//!   group. Their sum and `mass.WATER` is the peptidoform's mass, to the nanodalton. A placed
//!   modification takes the place of a fixed one there, and a letter without a mass counts zero.
//! - Document diagnostics: for the JSON documents zpx reads, rule files and definition files,
//!   where a document was refused and why: the field path, at most 128 bytes; the one-based
//!   position, from the scanner for a syntax error and, for a field error, from a second scan of
//!   the bytes along the path to its key, made only when the document fails (`locate`, whose
//!   allocations are never freed one by one, so it takes the document's arena), and null when a
//!   field has no key in the document; the scanner's error; and a static message.

const std = @import("std");

const digest = @import("digest.zig");
const overlap = @import("overlap.zig");
const mass = @import("mass.zig");
const mods = @import("mods.zig");
const rules = @import("rules.zig");
const decoy = @import("decoy.zig");
const Position = @import("failure.zig").Position;
const Text = @import("failure.zig").Text;

// --- The set definition ---

const SCHEMA = "zpx.definition.v3";
const SCHEMA_V2 = "zpx.definition.v2";

pub const MAX_BYTES: usize = 1 << 20;

pub const Ambiguity = enum { skip, reject };

const AMBIGUITY_CODES = "BJXZ";

pub const Length = struct {
    min: usize = 1,
    max: ?usize = null,
};

pub const Decoys = struct {
    method: Method = .@"enzyme-reverse",
    collisions: CollisionPolicy = .flag,

    pub const Method = enum { @"enzyme-reverse", @"both-ends-reverse", none };
    pub const CollisionPolicy = enum { flag };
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

    pub fn rejects(self: *const Definition, sequence: []const u8) bool {
        return self.ambiguity == .reject and std.mem.indexOfAny(u8, sequence, AMBIGUITY_CODES) != null;
    }

    pub fn slotMasses(self: *const Definition, residues: []const u8, placement: *const mods.Placement, out: []mass.Delta) []mass.Delta {
        const plain = comptime mass.Residues.standard();
        const slots = out[0 .. residues.len + 2];
        slots[0] = 0;
        for (slots[1..][0..residues.len], residues) |*slot, letter| slot.* = @intCast(self.residue_masses.of(letter));
        slots[residues.len + 1] = 0;
        for (placement.slots[0..placement.len], placement.ids[0..placement.len]) |at, id| {
            const residue = if (at == 0 or at > residues.len) 0 else plain.of(residues[at - 1]);
            slots[at] = @as(mass.Delta, @intCast(residue)) + self.modifications.modification(id).delta;
        }
        return slots;
    }

    pub fn admits(self: *const Definition, decoys: Decoys, policy: overlap.Policy) error{ RuleWithoutCleavageSide, IlMassMismatch }!void {
        if (decoys.method == .@"enzyme-reverse" and decoy.cleavageOf(self.rule.rule) == null) return error.RuleWithoutCleavageSide;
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
        try jw.write(if (self.specificity == .none) null else fileCount(self.missed));
        try jw.objectField("length");
        try jw.write(.{ .min = fileCount(self.length.min), .max = if (self.length.max) |max| fileCount(max) else null });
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

pub const Error = mods.Plan.AddError || error{
    InvalidLength,
    MissedWithNonSpecific,
    InvertedMass,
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
    if (fields.length.max) |max| if (max < fields.length.min) return refuse(fault, error.InvalidLength, "length", "max", "expected null or at least min", null);
    if (fields.mass) |window| {
        if (window.max) |max| if (max < window.min) return refuse(fault, error.InvertedMass, "mass", "max", "expected null or at least min", null);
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
        plan.add(declaration.kind, declaration.text) catch |err| return refuse(fault, err, null, @tagName(declaration.kind), modificationMessage(err), declaration.text);
    }
    plan.finish(fields.max_variable, fields.strict_sites) catch |err| return switch (err) {
        error.LimitWithoutVariable => refuse(fault, err, null, "max_variable", "requires variable modifications", null),
        error.VariableWithoutLimit => refuse(fault, err, null, "max_variable", "required with variable modifications", null),
        error.InvalidVariableLimit => refuse(fault, err, null, "max_variable", "expected 0 to 5", null),
        error.ResidueWithoutMass => refuse(fault, err, null, "fixed", "leaves a residue weighing zero or less", declaredText(fields, plan.residueWithoutMass())),
        error.OutsideUnimodSites => refuse(fault, err, null, "strict_sites", "a modification is declared outside its Unimod sites", declaredText(fields, plan.outsideUnimodSites())),
    };
    result.residue_masses = try plan.residueMasses();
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

fn declaredText(fields: Fields, text: ?[]const u8) ?[]const u8 {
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
        else => |cause| {
            if (diagnostic) |detail| detail.* = .{ .position = .{ .line = position.getLine(), .column = position.getColumn() }, .cause = cause };
            return error.InvalidDefinitionFile;
        },
    };
    return fromValue(allocator, document_allocator, value, diagnostic) catch |err| {
        if (err == error.InvalidDefinitionFile) if (diagnostic) |detail| locate(document_allocator, bytes, detail);
        return err;
    };
}

fn fromValue(
    allocator: std.mem.Allocator,
    document_allocator: std.mem.Allocator,
    value: std.json.Value,
    diagnostic: ?*Diagnostic,
) ParseError!Definition {
    const object = switch (value) {
        .object => |object| object,
        else => return invalid(diagnostic, "$", "expected an object"),
    };
    const schema = object.get("schema") orelse return invalid(diagnostic, "schema", "required field");
    const expected = "expected zpx.definition.v3 or zpx.definition.v2";
    if (schema != .string) return invalid(diagnostic, "schema", expected);
    const current_schema = std.mem.eql(u8, schema.string, SCHEMA);
    if (!current_schema and !std.mem.eql(u8, schema.string, SCHEMA_V2)) {
        const retired = std.mem.eql(u8, schema.string, "zpx.definition.v1");
        return invalid(diagnostic, "schema", if (retired) "zpx.definition.v1 is not read; write zpx.definition.v3" else expected);
    }
    try rejectUnknownKeys(&object, if (current_schema) KEYS[0..] else KEYS_V2[0..], null, diagnostic);

    const rule_value = object.get("rule") orelse return invalid(diagnostic, "rule", "required field");
    var owned_rule: ?rules.OwnedRule = null;
    errdefer if (owned_rule) |*rule| rule.deinit();
    const profile = switch (rule_value) {
        .string => |name| rules.load(allocator, .{ .profile = name }, &owned_rule, null) catch return invalid(diagnostic, "rule", "expected a supported profile name"),
        .object => rules.load(allocator, .{ .value = &rule_value }, &owned_rule, diagnostic) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            else => {
                prependKey(diagnostic, "rule", null);
                return error.InvalidDefinitionFile;
            },
        },
        else => return invalid(diagnostic, "rule", "expected a profile name or a zpx.rule.v1 object"),
    };
    var fields: Fields = .{ .rule = profile };

    if (object.get("specificity")) |field| fields.specificity = try choice(digest.Specificity, field, null, "specificity", "expected full, semi, or none", diagnostic);
    if (stated(&object, "missed", current_schema)) |field| fields.missed = try unsigned(field, null, "missed", 0, diagnostic);
    if (object.get("length")) |field| {
        const length = switch (field) {
            .object => |length| length,
            else => return invalid(diagnostic, "length", "expected an object"),
        };
        try rejectUnknownKeys(&length, RANGE_KEYS[0..], "length", diagnostic);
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
    if (object.get("ambiguity")) |field| fields.ambiguity = try choice(Ambiguity, field, null, "ambiguity", "expected skip or reject", diagnostic);
    if (stated(&object, "mass", current_schema)) |field| {
        const bounds = switch (field) {
            .object => |bounds| bounds,
            else => return invalid(diagnostic, "mass", "expected an object"),
        };
        try rejectUnknownKeys(&bounds, RANGE_KEYS[0..], "mass", diagnostic);
        var window = mass.Window{};
        if (bounds.get("min")) |min| window.min = try daltons(min, "min", diagnostic);
        if (bounds.get("max")) |max| {
            if (max != .null) window.max = try daltons(max, "max", diagnostic);
        }
        fields.mass = window;
    }
    var declarations: std.ArrayList(Declaration) = .empty;
    try parseModifications(document_allocator, &object, current_schema, &fields, &declarations, diagnostic);
    fields.modifications = declarations.items;
    if (stated(&object, "decoys", current_schema)) |field| switch (field) {
        .object => |decoys| {
            try rejectUnknownKeys(&decoys, DECOYS_KEYS[0..], "decoys", diagnostic);
            var given_decoys: Decoys = .{};
            if (decoys.get("method")) |method| given_decoys.method = try choice(Decoys.Method, method, "decoys", "method", "expected enzyme-reverse, both-ends-reverse, or none", diagnostic);
            if (decoys.get("collisions")) |collisions| given_decoys.collisions = try choice(Decoys.CollisionPolicy, collisions, "decoys", "collisions", "expected flag", diagnostic);
            fields.decoys = given_decoys;
        },
        else => return invalid(diagnostic, "decoys", "expected an object or null"),
    };
    if (stated(&object, "identity", current_schema)) |field| fields.identity = try choice(overlap.Policy, field, null, "identity", "expected exact, il, or null", diagnostic);

    fields.owned_rule = owned_rule;
    var fault: Fault = .{};
    const result = init(fields, &fault) catch {
        if (fault.declaration) |text| {
            var counts = [2]usize{ 0, 0 };
            for (fields.modifications) |declaration| {
                const slot: usize = @intFromBool(declaration.kind == .variable);
                if (declaration.text.ptr == text.ptr and declaration.text.len == text.len) {
                    recordField(diagnostic, null, fault.message);
                    prependKey(diagnostic, @tagName(declaration.kind), counts[slot]);
                    return error.InvalidDefinitionFile;
                }
                counts[slot] += 1;
            }
        }
        return invalidIn(diagnostic, fault.parent, fault.key, fault.message);
    };
    owned_rule = null;
    return result;
}

fn fileCount(count: usize) u64 {
    return @min(count, std.math.maxInt(i64));
}

fn modificationMessage(err: mods.Plan.AddError) []const u8 {
    return switch (err) {
        error.InvalidModification, error.InvalidComposition => "expected [TERM]@POSITIONS: a Unimod name or accession, a formula, or a signed mass, then residues or termini",
        error.InvalidAccession => "UNIMOD: takes an accession number, such as UNIMOD:35",
        error.UnknownModification => "names no Unimod record",
        error.RepeatedPosition => "names one position twice",
        error.InvalidCap => "a cap ^N takes 1 to 5",
        error.InvalidDelta => "a mass delta takes at most nine decimals",
        error.DeltaTooLarge => "a mass delta lies within 576,460,752 Da of zero",
        error.ConflictingFixedModifications => "two fixed modifications on one position",
        error.CappedFixedModification => "a fixed modification takes no cap",
        error.RepeatedModification => "declared twice; one declaration lists every site, as in [Phospho]@S,T,Y",
        error.TooManyModifications => "too many modifications",
        error.ModificationTextTooLong => "the declarations hold more than 4,096 bytes of text",
    };
}

const KEYS_V2 = [_][]const u8{ "schema", "rule", "specificity", "missed", "length", "initiator_met", "mass", "fixed", "variable", "max_variable", "strict_sites", "ambiguity" };
const KEYS = KEYS_V2 ++ [_][]const u8{ "decoys", "identity" };
const DECOYS_KEYS = [_][]const u8{ "method", "collisions" };
const RANGE_KEYS = [_][]const u8{ "min", "max" };

fn parseModifications(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    current_schema: bool,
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
    if (stated(object, "max_variable", current_schema)) |field| fields.max_variable = try unsigned(field, null, "max_variable", 0, diagnostic);
    if (object.get("strict_sites")) |field| fields.strict_sites = switch (field) {
        .bool => |value| value,
        else => return invalid(diagnostic, "strict_sites", "expected true or false"),
    };
}

fn stated(object: *const std.json.ObjectMap, key: []const u8, current_schema: bool) ?std.json.Value {
    const value = object.get(key) orelse return null;
    return if (current_schema and value == .null) null else value;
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

fn choice(comptime T: type, value: std.json.Value, parent: ?[]const u8, key: []const u8, message: []const u8, diagnostic: ?*Diagnostic) error{InvalidDefinitionFile}!T {
    if (value == .string) if (std.meta.stringToEnum(T, value.string)) |found| return found;
    return invalidIn(diagnostic, parent, key, message);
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

pub const SyntaxError = error{
    SyntaxError,
    UnexpectedEndOfInput,
    BufferUnderrun,
    ValueTooLong,
    UnexpectedToken,
    InvalidNumber,
    InvalidCharacter,
    Overflow,
    InvalidEnumTag,
    DuplicateField,
    UnknownField,
    MissingField,
    LengthMismatch,
};

pub const Diagnostic = struct {
    position: ?Position = null,
    cause: ?SyntaxError = null,
    message: ?[]const u8 = null,
    field: ?Text = null,
};

pub fn prependKey(diagnostic: ?*Diagnostic, key: []const u8, index: ?usize) void {
    const detail = diagnostic orelse return;
    const previous = detail.field orelse Text{};
    const suffix = if (std.mem.eql(u8, previous.slice(), "$")) "" else previous.slice();
    const separator = if (suffix.len != 0 and suffix[0] != '[') "." else "";
    var field: Text = .{ .truncated = previous.truncated };
    var writer = std.Io.Writer.fixed(&field.bytes);
    const written = if (index) |at|
        writer.print("{s}[{d}]{s}{s}", .{ key, at, separator, suffix })
    else
        writer.print("{s}{s}{s}", .{ key, separator, suffix });
    written catch {
        field.truncated = true;
    };
    field.len = @intCast(writer.end);
    detail.field = field;
}

pub fn recordField(diagnostic: ?*Diagnostic, key: ?[]const u8, message: []const u8) void {
    const detail = diagnostic orelse return;
    detail.message = message;
    detail.field = null;
    const name = key orelse return;
    var field: Text = .{};
    var writer = std.Io.Writer.fixed(&field.bytes);
    writeField(&writer, name) catch {
        field.truncated = true;
    };
    field.len = @intCast(writer.end);
    detail.field = field;
}

pub fn locate(allocator: std.mem.Allocator, bytes: []const u8, diagnostic: *Diagnostic) void {
    if (diagnostic.position != null) return;
    const field = diagnostic.field orelse return;
    if (field.truncated) return;
    var scanner = std.json.Scanner.initCompleteInput(allocator, bytes);
    defer scanner.deinit();
    const offset = (pathOffset(allocator, &scanner, field.slice()) catch return) orelse return;
    const line_start = if (std.mem.lastIndexOfScalar(u8, bytes[0..offset], '\n')) |newline| newline + 1 else 0;
    diagnostic.position = .{ .line = std.mem.count(u8, bytes[0..offset], "\n") + 1, .column = offset - line_start + 1 };
}

const Segment = union(enum) { key: []const u8, index: usize };

fn pathOffset(allocator: std.mem.Allocator, scanner: *std.json.Scanner, path: []const u8) !?usize {
    _ = try scanner.peekNextTokenType();
    var at = scanner.cursor;
    var rest: []const u8 = if (std.mem.eql(u8, path, "$")) "" else path;
    while (rest.len > 0) {
        switch (try nextSegment(allocator, &rest)) {
            .key => |name| {
                if (try scanner.next() != .object_begin) return null;
                while (try scanner.peekNextTokenType() != .object_end) {
                    const key_at = scanner.cursor;
                    const key = switch (try scanner.nextAlloc(allocator, .alloc_if_needed)) {
                        .string, .allocated_string => |text| text,
                        else => return null,
                    };
                    if (std.mem.eql(u8, key, name)) {
                        if (rest.len == 0) return key_at;
                        _ = try scanner.peekNextTokenType();
                        at = scanner.cursor;
                        break;
                    }
                    try scanner.skipValue();
                } else return null;
            },
            .index => |wanted| {
                if (try scanner.next() != .array_begin) return null;
                var index: usize = 0;
                while (try scanner.peekNextTokenType() != .array_end) : (index += 1) {
                    if (index == wanted) break;
                    try scanner.skipValue();
                } else return null;
                at = scanner.cursor;
            },
        }
    }
    return at;
}

fn nextSegment(allocator: std.mem.Allocator, rest: *[]const u8) !Segment {
    var text = rest.*;
    if (text[0] == '.') text = text[1..];
    if (text.len == 0) return error.InvalidPath;
    if (text[0] != '[') {
        const end = std.mem.indexOfAny(u8, text, ".[") orelse text.len;
        rest.* = text[end..];
        return .{ .key = text[0..end] };
    }
    if (text.len > 1 and text[1] == '"') {
        var end: usize = 2;
        while (end < text.len and text[end] != '"') : (end += 1) {
            if (text[end] == '\\') end += 1;
        }
        if (end + 1 >= text.len or text[end + 1] != ']') return error.InvalidPath;
        rest.* = text[end + 2 ..];
        return .{ .key = try std.json.parseFromSliceLeaky([]const u8, allocator, text[1 .. end + 1], .{}) };
    }
    const close = std.mem.indexOfScalar(u8, text, ']') orelse return error.InvalidPath;
    rest.* = text[close + 1 ..];
    return .{ .index = std.fmt.parseUnsigned(usize, text[1..close], 10) catch return error.InvalidPath };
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
