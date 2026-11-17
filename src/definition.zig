//! The set definition: one value with every setting that decides a peptide set, the one
//! validator that makes it from options, a file, or a caller's fields, and the definition file.
//!
//! `zpx.definition.v2` and `zpx.definition.v1` documents hold one complete definition in one JSON
//! file. Version 2 declares modifications in ProForma 2.1's global form (`fixed`, `variable`,
//! `max_variable`); version 1's `fixed_mods` read as fixed mass deltas. Unknown fields and
//! duplicate keys are rejected; omitted optional fields take the same defaults as the
//! command-line options.

const std = @import("std");

const cleavage = @import("cleavage");
const document = @import("document");
const identity = @import("identity");
const mass = @import("mass");
const mods = @import("mods");
const rules = @import("rules");
const transform = @import("transform");

pub const SCHEMA = "zpx.definition.v2";
pub const SCHEMA_V1 = "zpx.definition.v1";

/// The largest document read from a file, in bytes.
pub const MAX_BYTES: usize = 1 << 20;

/// What a set does with the ambiguity codes B, J, X, and Z, which have no mass: `skip` leaves out
/// each span that needs a mass and holds one; `reject` leaves out every record holding one.
pub const Ambiguity = enum { skip, reject };

pub const AMBIGUITY_CODES = "BJXZ";

/// The lengths of a set's peptides, both inclusive; `maxInt` sets no maximum.
pub const Length = struct {
    min: usize = 1,
    max: usize = std.math.maxInt(usize),
};

/// The peptide-level decoys of a set: how each target's decoy is made, and what happens to a
/// decoy whose residues equal a target's.
pub const Decoys = struct {
    method: Method = .@"enzyme-reverse",
    collisions: Collisions = .flag,

    /// `enzyme-reverse` reverses a target's residues with its cleavage-side residue kept in
    /// place; `none` makes no decoys.
    pub const Method = enum { @"enzyme-reverse", none };
    /// `flag` keeps the decoy and marks it.
    pub const Collisions = enum { flag };
};

/// One peptide set: the rule, how spans relate to its sites, the limits, the mass window, the
/// modifications, the peptide-level decoys, and the identity policy. Made by `init` or `parse`
/// alone, so every definition a job receives is valid; release with `deinit`.
pub const Definition = struct {
    /// Borrows `owned_rule` when the rule came from a rule file or an inline rule object.
    rule: rules.Profile,
    specificity: cleavage.Specificity = .full,
    /// The most sites inside a span; not applied under `none`.
    missed: usize = 0,
    length: Length = .{},
    initiator_met: bool = false,
    ambiguity: Ambiguity = .skip,
    /// Keeps only peptides whose mass is in the window; null keeps every mass.
    mass: ?mass.Window = null,
    modifications: mods.Plan = .{},
    /// Null when not stated: a job that makes peptide-level decoys then uses its own default.
    decoys: ?Decoys = null,
    /// Null when not stated: a job that compares peptides then uses its own default.
    identity: ?identity.Policy = null,
    /// The residue masses the window weighs by: the standard residues shifted by the fixed
    /// modifications on residues anywhere.
    residue_masses: mass.Residues = .standard(),
    owned_rule: ?rules.OwnedRule = null,

    /// The residue masses of the set, fixed modifications on residues anywhere included.
    pub fn residues(self: *const Definition) *const mass.Residues {
        return &self.residue_masses;
    }

    /// Whether the set leaves `sequence` out whole: under `reject`, a record holding an
    /// ambiguity code.
    pub fn rejects(self: *const Definition, sequence: []const u8) bool {
        return self.ambiguity == .reject and std.mem.indexOfAny(u8, sequence, AMBIGUITY_CODES) != null;
    }

    /// Whether the set can have these peptide-level decoys and this identity policy: generated
    /// decoys need a rule whose cleavage residues sit on one side, and `il` needs I and L to
    /// weigh the same after fixed modifications. `init` checks the stated ones; a job checks the
    /// defaults it adds to a definition that states none.
    pub fn admits(self: *const Definition, decoys: Decoys, policy: identity.Policy) error{ RuleWithoutCleavageSide, IlMassMismatch }!void {
        if (decoys.method != .none and transform.cleavageOf(self.rule.rule) == null) return error.RuleWithoutCleavageSide;
        if (policy == .il and self.residue_masses.of('I') != self.residue_masses.of('L')) return error.IlMassMismatch;
    }

    /// States the decoys and the identity policy a job uses where the definition states none,
    /// so the definition records them. Fails as `admits` does, changing nothing.
    pub fn fill(self: *Definition, decoys: Decoys, policy: identity.Policy) error{ RuleWithoutCleavageSide, IlMassMismatch }!void {
        const used_decoys = self.decoys orelse decoys;
        const used_policy = self.identity orelse policy;
        try self.admits(used_decoys, used_policy);
        self.decoys = used_decoys;
        self.identity = used_policy;
    }

    pub fn deinit(self: *Definition) void {
        if (self.owned_rule) |*rule| rule.deinit();
        self.* = undefined;
    }
};

/// One modification declaration as given: `[TERM]@POSITIONS`, fixed or variable.
pub const Declaration = struct {
    kind: mods.Kind,
    text: []const u8,
};

/// A definition's values before validation, from options, a file, or a library caller.
pub const Fields = struct {
    rule: rules.Profile,
    /// The rule file's rule that `rule` borrows. `init` moves it into the definition when it
    /// succeeds; when it fails, the caller still owns it.
    owned_rule: ?rules.OwnedRule = null,
    specificity: cleavage.Specificity = .full,
    /// Null when not stated; stated under `none`, it is refused.
    missed: ?usize = null,
    length: Length = .{},
    initiator_met: bool = false,
    ambiguity: Ambiguity = .skip,
    mass: ?mass.Window = null,
    /// In the order declared; the texts are copied.
    modifications: []const Declaration = &.{},
    /// Required with variable modifications, refused without them.
    max_variable: ?usize = null,
    strict_sites: bool = false,
    decoys: ?Decoys = null,
    identity: ?identity.Policy = null,
};

/// Why a definition is refused. Each error concerns one field, which `Fault` names.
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

/// The field a refused definition fails on, as a definition file names it (`parent.key`, or
/// `key` alone), and what is wrong with it; the command line names the option from the error.
pub const Fault = struct {
    parent: ?[]const u8 = null,
    key: []const u8 = "",
    message: []const u8 = "",
    /// The declaration at fault, when the field is a modification: borrowed from the fields.
    declaration: ?[]const u8 = null,
};

/// Makes a definition from `fields`, the one validator every front end calls. It refuses a
/// length minimum of 0 or a maximum below it, missed cleavages stated for non-specific spans, an
/// inverted mass window, modifications their own checks refuse, stated generated decoys under a
/// rule with no cleavage side, and a stated `il` identity when I and L weigh differently. On a
/// refusal `fault` names the field. Allocates nothing.
pub fn init(fields: Fields, fault: ?*Fault) Error!Definition {
    if (fault) |detail| detail.* = .{};
    if (fields.missed != null and fields.specificity == .none) return refuse(fault, error.MissedWithNonSpecific, null, "missed", "does not apply to specificity none", null);
    if (fields.length.min == 0) return refuse(fault, error.InvalidLength, "length", "min", "expected a positive integer", null);
    if (fields.length.max < fields.length.min) return refuse(fault, error.InvalidLength, "length", "max", "expected null or at least min", null);
    if (fields.mass) |window| {
        if (window.max < window.min) return refuse(fault, error.InvalidMass, "mass", "max", "expected null or at least min", null);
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
    result.residue_masses = plan.residues();
    if (fields.decoys != null or fields.identity != null) {
        // An unstated one is checked with a value that admits every set.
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

/// The caller's own text of the declaration `text`, which the plan under construction holds a
/// copy of that does not outlive a refusal.
fn given(fields: Fields, text: ?[]const u8) ?[]const u8 {
    const wanted = text orelse return null;
    for (fields.modifications) |declaration| {
        if (std.mem.eql(u8, declaration.text, wanted)) return declaration.text;
    }
    return null;
}

/// A definition file refused, the diagnostic naming the field and why, or memory exhausted.
pub const ParseError = error{InvalidDefinitionFile} || std.mem.Allocator.Error;

/// Parses one definition document. Resets `diagnostic` and fills it on invalid input.
pub fn parse(
    allocator: std.mem.Allocator,
    bytes: []const u8,
    diagnostic: ?*document.Diagnostic,
) ParseError!Definition {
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
    var owned_rule: ?rules.OwnedRule = null;
    errdefer if (owned_rule) |*rule| rule.deinit();
    const profile = switch (rule_value) {
        .string => |name| rules.resolve(name) catch return invalid(diagnostic, "rule", "expected a supported profile name"),
        .object => blk: {
            owned_rule = rules.file.compileValue(allocator, &rule_value, diagnostic) catch |err| switch (err) {
                error.OutOfMemory => return error.OutOfMemory,
                else => {
                    document.prependKey(diagnostic, "rule", null);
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
        fields.specificity = std.meta.stringToEnum(cleavage.Specificity, field.string) orelse
            return invalid(diagnostic, "specificity", "expected full, semi, or none");
    }
    if (object.get("missed")) |field| fields.missed = try unsigned(field, null, "missed", 0, diagnostic);
    if (object.get("length")) |field| {
        const length = switch (field) {
            .object => |length| length,
            else => return invalid(diagnostic, "length", "expected an object"),
        };
        try rejectUnknownKeys(&length, LENGTH_KEYS[0..], "length", diagnostic);
        // A minimum of 0 is the validator's to refuse, in its order among the other settings.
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
        fields.mass = window;
    }
    var declarations: std.ArrayList(Declaration) = .empty;
    if (version == 1) {
        try parseFixedMods(document_allocator, &object, fields.mass != null, &declarations, diagnostic);
    } else {
        try parseModifications(document_allocator, &object, &fields, &declarations, diagnostic);
    }
    fields.modifications = declarations.items;

    fields.owned_rule = owned_rule;
    var fault: Fault = .{};
    const result = init(fields, &fault) catch {
        // Version 1 names its one modification field, with one message for every fault of it.
        if (version == 1 and std.mem.eql(u8, fault.key, "fixed")) return invalid(diagnostic, "fixed_mods", FIXED_MODS_MESSAGE);
        return invalidIn(diagnostic, fault.parent, fault.key, fault.message);
    };
    // The definition owns the rule now.
    owned_rule = null;
    return result;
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

const KEYS = [_][]const u8{ "schema", "rule", "specificity", "missed", "length", "initiator_met", "mass", "fixed", "variable", "max_variable", "strict_sites", "ambiguity" };
const KEYS_V1 = [_][]const u8{ "schema", "rule", "specificity", "missed", "length", "initiator_met", "mass", "fixed_mods" };
const LENGTH_KEYS = [_][]const u8{ "min", "max" };
const MASS_KEYS = LENGTH_KEYS;

/// Reads `fixed`, `variable`, `max_variable`, and `strict_sites` into `fields` and
/// `declarations`: arrays of `[TERM]@POSITIONS` strings, the limit, and whether positions must be
/// within Unimod's sites. The texts borrow the parsed document.
fn parseModifications(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    fields: *Fields,
    declarations: *std.ArrayList(Declaration),
    diagnostic: ?*document.Diagnostic,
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
    if (object.get("max_variable")) |field| fields.max_variable = try unsigned(field, null, "max_variable", 0, diagnostic);
    if (object.get("strict_sites")) |field| fields.strict_sites = switch (field) {
        .bool => |value| value,
        else => return invalid(diagnostic, "strict_sites", "expected true or false"),
    };
}

const FIXED_MODS_MESSAGE = "expected residues A-Z with masses, each modified once, staying positive";

/// Reads version 1's `fixed_mods` into `declarations`: each entry, residue letters with a signed
/// mass, is the fixed modification `[+DELTA]@R,S` on its residues. It needs a mass window.
fn parseFixedMods(
    allocator: std.mem.Allocator,
    object: *const std.json.ObjectMap,
    has_mass: bool,
    declarations: *std.ArrayList(Declaration),
    diagnostic: ?*document.Diagnostic,
) ParseError!void {
    const field = object.get("fixed_mods") orelse return;
    const entries = switch (field) {
        .object => |entries| entries,
        else => return invalid(diagnostic, "fixed_mods", "expected an object"),
    };
    if (!has_mass) return invalid(diagnostic, "fixed_mods", "requires mass");
    var iterator = entries.iterator();
    while (iterator.next()) |entry| {
        const residues = entry.key_ptr.*;
        const number = switch (entry.value_ptr.*) {
            .number_string => |text| text,
            else => return invalidIn(diagnostic, "fixed_mods", residues, "expected a number of daltons"),
        };
        _ = mass.parseSignedDaltons(number) catch
            return invalidIn(diagnostic, "fixed_mods", residues, "expected at most nine decimal places");
        var text: std.Io.Writer.Allocating = .init(allocator);
        text.writer.print("[{s}{s}]@", .{ if (number[0] == '-') "" else "+", number }) catch return error.OutOfMemory;
        for (residues, 0..) |letter, at| {
            if (at > 0) text.writer.writeByte(',') catch return error.OutOfMemory;
            text.writer.writeByte(letter) catch return error.OutOfMemory;
        }
        try declarations.append(allocator, .{ .kind = .fixed, .text = text.written() });
    }
}

fn daltons(value: std.json.Value, key: []const u8, diagnostic: ?*document.Diagnostic) error{InvalidDefinitionFile}!mass.Mass {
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
    diagnostic: ?*document.Diagnostic,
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
    diagnostic: ?*document.Diagnostic,
) error{InvalidDefinitionFile}!void {
    if (document.unknownKey(object, allowed)) |key| return invalidIn(diagnostic, parent, key, "unknown field");
}

fn invalid(diagnostic: ?*document.Diagnostic, key: []const u8, message: []const u8) error{InvalidDefinitionFile} {
    return invalidIn(diagnostic, null, key, message);
}

// Records `key` (under `parent` when nested) so the reported path reads like `length.max`.
fn invalidIn(
    diagnostic: ?*document.Diagnostic,
    parent: ?[]const u8,
    key: []const u8,
    message: []const u8,
) error{InvalidDefinitionFile} {
    document.recordField(diagnostic, key, message);
    if (parent) |name| document.prependKey(diagnostic, name, null);
    return error.InvalidDefinitionFile;
}
