//! What every command shares: its diagnostic, opening inputs and recording where they failed,
//! the scratch place, the rule and set options, and reading rule and definition files.

const std = @import("std");

const cli = @import("cli");
const cleavage = @import("cleavage");
const definition = @import("definition");
const document = @import("document");
const digest = @import("digest");
const inputs = @import("inputs");
const mass = @import("mass");
const mods = @import("mods");
const rules = @import("rules");
const spill = @import("spill");

/// Failure details from a command. Paths and option values borrow the argument slices.
pub const Diagnostic = struct {
    source: ?[]const u8 = null,
    value: ?[]const u8 = null,
    line: u64 = 0,
    column: u64 = 0,
    byte: ?u8 = null,
    /// The zero-based number of the input record that stopped the job.
    record: ?usize = null,
    cause: ?anyerror = null,
    rule: document.Diagnostic = .{},
};

/// Opens a FASTA input, input `input` of the job, reading strictly; records the path and cause in
/// `diagnostic` when it cannot.
pub fn openInput(allocator: std.mem.Allocator, io: std.Io, path: []const u8, input: u16, diagnostic: ?*Diagnostic) !inputs.Opened {
    return inputs.openPath(allocator, io, path, input, .strict) catch |err| {
        if (err == error.OutOfMemory) return error.OutOfMemory;
        describeInput(.{ .input = 0, .cause = err }, path, diagnostic);
        return error.InputOpenFailed;
    };
}

/// The parent of every job's scratch directory: `$TMPDIR` when `main` finds it set, else
/// `/var/tmp`. Never `/tmp`, which many systems hold in memory.
pub var scratch_parent: []const u8 = "/var/tmp";

/// Where a job spills: memory with `--in-memory`, else a directory under `scratch_parent`.
pub fn scratchPlace(in_memory: bool) spill.Place {
    return if (in_memory) .memory else .{ .disk = scratch_parent };
}

/// Fills `diagnostic` from a failed scratch directory: its path and the cause.
pub fn describeScratch(scratch: *const spill.Scratch, diagnostic: ?*Diagnostic) void {
    const detail = diagnostic orelse return;
    detail.source = scratch.path;
    detail.cause = scratch.cause;
}

/// Fills `diagnostic` from where a job stopped in `job_inputs`, when it stopped in one.
pub fn describeFailure(failure: inputs.Failure, job_inputs: []const inputs.Input, diagnostic: ?*Diagnostic) void {
    const index = failure.input orelse return;
    describeInput(failure, job_inputs[index].path, diagnostic);
}

/// Records where `opened` failed, when the failure was in the input. `InputTooLarge` from a
/// record the reader returned (a protein whose mass sum overflows) names that record.
pub fn recordInputFailure(opened: *const inputs.Opened, path: []const u8, err: anyerror, diagnostic: ?*Diagnostic) void {
    var failure: inputs.Failure = opened.failure(0) orelse .{};
    if (failure.input == null and err == error.InputTooLarge and opened.reader.count() > 0) {
        failure = .{ .input = 0, .record = opened.reader.count() - 1 };
    }
    describeInput(failure, path, diagnostic);
}

/// Parses the rule options that `zpx rules --explain` takes: one rule (residue flags or a rule
/// file) or a definition file, and nothing else.
pub fn parseInspection(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    owned_rule: *?rules.OwnedRule,
    owned_definition: *?definition.Definition,
    diagnostic: ?*Diagnostic,
) !digest.Options {
    var unused: mods.Plan = .{};
    return (try parseOptions(allocator, io, args, owned_rule, owned_definition, &unused, .inspection, diagnostic)).options;
}

/// The options that name a cleavage rule: a profile, a rule file, or a custom residue rule.
pub const RuleOptions = struct {
    profile_name: ?[]const u8 = null,
    rule_file: ?[]const u8 = null,
    cut_after: ?[]const u8 = null,
    cut_before: ?[]const u8 = null,
    restrict: ?[]const u8 = null,

    /// Takes `arg` and its value when `arg` is one of these options; false when it is not.
    pub fn take(self: *RuleOptions, arg: []const u8, args: *cli.Args) !bool {
        const options = [_]struct { []const u8, *?[]const u8 }{
            .{ "--digest", &self.profile_name },
            .{ "--rule-file", &self.rule_file },
            .{ "--cut-after", &self.cut_after },
            .{ "--cut-before", &self.cut_before },
            .{ "--restrict", &self.restrict },
        };
        for (options) |option| {
            if (!std.mem.eql(u8, arg, option[0])) continue;
            if (option[1].* != null) return error.RepeatedOption;
            option[1].* = try args.requireValue();
            return true;
        }
        return false;
    }

    /// Whether any rule option was given.
    pub fn given(self: RuleOptions) bool {
        return self.profile_name != null or self.rule_file != null or self.custom();
    }

    fn custom(self: RuleOptions) bool {
        return self.cut_after != null or self.cut_before != null or self.restrict != null;
    }

    /// The rule the options name, or null when none was given. One rule file, one custom rule,
    /// or one profile; `owned` holds a rule file's rule, which the profile borrows.
    pub fn resolve(self: RuleOptions, allocator: std.mem.Allocator, io: std.Io, owned: *?rules.OwnedRule, diagnostic: ?*Diagnostic) !?rules.Profile {
        if (self.rule_file) |path| {
            if (self.profile_name != null or self.custom()) return error.ConflictingProfileRule;
            return try loadRuleFile(allocator, io, path, owned, diagnostic);
        }
        if (self.custom()) {
            if (self.profile_name != null) return error.ConflictingProfileRule;
            return try rules.compileCustom(self.cut_after orelse "", self.cut_before orelse "", self.restrict orelse "");
        }
        const name = self.profile_name orelse return null;
        return rules.resolve(name) catch |err| {
            if (diagnostic) |detail| detail.value = name;
            return err;
        };
    }
};

/// Takes `arg` and its path into `list` when `arg` is one of the role options: `--contaminants`,
/// `--entrapment`, or `--decoy-input`, each repeatable; false when it is not.
pub fn takeRoleInput(list: *inputs.Inputs, arg: []const u8, args: *cli.Args) !bool {
    const role: inputs.Role = if (std.mem.eql(u8, arg, "--contaminants"))
        .contaminant
    else if (std.mem.eql(u8, arg, "--entrapment"))
        .entrapment
    else if (std.mem.eql(u8, arg, "--decoy-input"))
        .decoy
    else
        return false;
    try list.add(.{ .path = try args.requireValue(), .role = role });
    return true;
}

/// A job's FASTA input, as given, and the digest options that apply to it.
pub const Request = struct {
    input: []const u8,
    options: digest.Options,
};

/// Reads and compiles a `zpx.rule.v1` file; `owned` holds the rule the profile borrows.
pub fn loadRuleFile(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    owned: *?rules.OwnedRule,
    diagnostic: ?*Diagnostic,
) !rules.Profile {
    errdefer if (diagnostic) |detail| {
        detail.source = path;
    };
    const bytes = try readDocument(allocator, io, path, .rule_file, diagnostic);
    defer allocator.free(bytes);
    owned.* = rules.file.compile(allocator, bytes, if (diagnostic) |detail| &detail.rule else null) catch |err| {
        notePosition(diagnostic);
        return err;
    };
    return owned.*.?.profile();
}

/// Reads and parses a definition file (v2 or v1) into `owned`, which the result borrows.
pub fn loadDefinition(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    owned: *?definition.Definition,
    diagnostic: ?*Diagnostic,
) !*const definition.Definition {
    errdefer if (diagnostic) |detail| {
        detail.source = path;
    };
    const bytes = try readDocument(allocator, io, path, .definition, diagnostic);
    defer allocator.free(bytes);
    owned.* = definition.parse(allocator, bytes, if (diagnostic) |detail| &detail.rule else null) catch |err| {
        notePosition(diagnostic);
        return err;
    };
    return &owned.*.?;
}

/// Fills `diagnostic` from where a job stopped in the input at `path`, when it stopped in one.
fn describeInput(failure: inputs.Failure, path: []const u8, diagnostic: ?*Diagnostic) void {
    if (failure.input == null) return;
    const detail = diagnostic orelse return;
    detail.source = path;
    detail.line = failure.line;
    detail.column = failure.column;
    detail.byte = failure.byte;
    detail.cause = failure.cause;
    detail.record = failure.record;
}

// --- Option parsing ---

/// What a request is for: `digest` output, `inspection` of a rule (`zpx rules --explain`), or a
/// whole `set` with no digest output format (`zpx space`).
pub const Mode = enum { digest, inspection, set };

/// The rule, digestion, and modification options of a set and the input they apply to, read one
/// argument at a time, so a command can take its own options in the same pass. `plan` receives
/// the modifications given as options.
pub const SetOptions = struct {
    plan: *mods.Plan,
    input: ?[]const u8 = null,
    rule: RuleOptions = .{},
    missed: usize = 0,
    min_len: usize = 1,
    max_len: usize = std.math.maxInt(usize),
    format: digest.Format = .tsv,
    specificity: cleavage.Specificity = .full,
    specificity_seen: bool = false,
    initiator_met: bool = false,
    missed_seen: bool = false,
    length_seen: bool = false,
    format_seen: bool = false,
    definition_path: ?[]const u8 = null,
    mass_window: ?mass.Window = null,
    max_variable: ?usize = null,
    strict_sites: bool = false,
    ambiguity: ?digest.Ambiguity = null,

    /// Takes `arg`, and its value from `args` when it has one: a set option or the input.
    pub fn take(self: *SetOptions, arg: []const u8, args: *cli.Args, diagnostic: ?*Diagnostic) !void {
        if (try self.rule.take(arg, args)) return;
        if (std.mem.eql(u8, arg, "--missed")) {
            if (self.missed_seen) return error.RepeatedOption;
            self.missed_seen = true;
            self.missed = try parseDecimal(usize, try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--length")) {
            if (self.length_seen) return error.RepeatedOption;
            self.length_seen = true;
            const bounds = try parseLength(try args.requireValue());
            self.min_len = bounds.min;
            self.max_len = bounds.max;
        } else if (std.mem.eql(u8, arg, "--mass")) {
            if (self.mass_window != null) return error.RepeatedOption;
            self.mass_window = try parseMass(try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--fixed") or std.mem.eql(u8, arg, "--variable")) {
            const value = try args.requireValue();
            self.plan.add(if (arg[2] == 'f') .fixed else .variable, value) catch |err| {
                if (diagnostic) |detail| {
                    detail.value = value;
                    detail.rule.message = definition.modificationMessage(err);
                }
                return if (err == error.UnknownModification) error.UnknownModification else error.InvalidModification;
            };
        } else if (std.mem.eql(u8, arg, "--strict-sites")) {
            if (self.strict_sites) return error.RepeatedOption;
            self.strict_sites = true;
        } else if (std.mem.eql(u8, arg, "--max-variable")) {
            if (self.max_variable != null) return error.RepeatedOption;
            self.max_variable = try parseDecimal(usize, try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--format")) {
            if (self.format_seen) return error.RepeatedOption;
            self.format_seen = true;
            self.format = std.meta.stringToEnum(digest.Format, try args.requireValue()) orelse return error.InvalidFormat;
        } else if (std.mem.eql(u8, arg, "--specificity")) {
            if (self.specificity_seen) return error.RepeatedOption;
            self.specificity_seen = true;
            const name = try args.requireValue();
            self.specificity = std.meta.stringToEnum(cleavage.Specificity, name) orelse return error.InvalidSpecificity;
        } else if (std.mem.eql(u8, arg, "--definition")) {
            if (self.definition_path != null) return error.RepeatedOption;
            self.definition_path = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--initiator-met")) {
            if (self.initiator_met) return error.RepeatedOption;
            self.initiator_met = true;
        } else if (std.mem.eql(u8, arg, "--ambiguity")) {
            if (self.ambiguity != null) return error.RepeatedOption;
            self.ambiguity = std.meta.stringToEnum(digest.Ambiguity, try args.requireValue()) orelse return error.InvalidAmbiguity;
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            if (self.input != null) return error.UnexpectedArgument;
            self.input = arg;
        }
    }

    /// The request, once every argument is taken: the options checked against each other and
    /// against `mode`, and the rule or definition file loaded.
    pub fn finish(
        self: *const SetOptions,
        allocator: std.mem.Allocator,
        io: std.Io,
        owned_rule: *?rules.OwnedRule,
        owned_definition: *?definition.Definition,
        mode: Mode,
        diagnostic: ?*Diagnostic,
    ) !Request {
        const plan = self.plan;
        const mass_seen = self.mass_window != null or !plan.isEmpty() or self.max_variable != null or self.strict_sites;
        if (mode == .inspection and (self.input != null or self.missed_seen or self.length_seen or self.format_seen or self.specificity_seen or self.initiator_met or mass_seen or self.ambiguity != null)) {
            return error.SettingsWithExplain;
        }
        plan.finish(self.max_variable, self.strict_sites) catch |err| {
            // Name the declaration at fault.
            if (diagnostic) |detail| detail.value = switch (err) {
                error.ResidueWithoutMass => plan.residueWithoutMass(),
                error.OutsideUnimodSites => plan.outsideUnimodSites(),
                else => null,
            };
            return err;
        };
        if (self.specificity == .none and self.missed_seen) return error.MissedWithNonSpecific;
        // `zpx digest` reads one input; `zpx space` takes its own.
        const input_value = if (mode == .digest) self.input orelse return error.MissingInput else "";
        if (self.definition_path) |path| {
            if (self.rule.given() or self.missed_seen or self.length_seen or self.specificity_seen or self.initiator_met or mass_seen or self.ambiguity != null) {
                return error.ConflictingDefinition;
            }
            const parsed = try loadDefinition(allocator, io, path, owned_definition, diagnostic);
            if (mode == .digest) try digest.checkFormat(&parsed.modifications, parsed.set.mass != null, self.format);
            return .{ .input = input_value, .options = .{ .set = parsed.set, .modifications = &parsed.modifications, .format = self.format } };
        }
        if (mode == .digest) try digest.checkFormat(plan, self.mass_window != null, self.format);
        const profile = try self.rule.resolve(allocator, io, owned_rule, diagnostic) orelse return error.MissingDigest;
        return .{ .input = input_value, .options = .{
            .set = .{
                .profile = profile,
                .specificity = self.specificity,
                .missed = self.missed,
                .min_len = self.min_len,
                .max_len = self.max_len,
                .initiator_met = self.initiator_met,
                .mass = self.mass_window,
                .ambiguity = self.ambiguity orelse .skip,
            },
            .modifications = if (plan.isEmpty()) null else plan,
            .format = self.format,
        } };
    }
};

/// `text` as a decimal number: digits alone, no sign or separator, and fitting `T`.
pub fn parseDecimal(comptime T: type, text: []const u8) error{InvalidValue}!T {
    if (text.len == 0) return error.InvalidValue;
    for (text) |byte| if (byte < '0' or byte > '9') return error.InvalidValue;
    return std.fmt.parseUnsigned(T, text, 10) catch error.InvalidValue;
}

const MAX_RULE_FILE_BYTES: usize = 1 << 20;

fn parseOptions(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    owned_rule: *?rules.OwnedRule,
    owned_definition: *?definition.Definition,
    plan: *mods.Plan,
    mode: Mode,
    diagnostic: ?*Diagnostic,
) !Request {
    var options = SetOptions{ .plan = plan };
    while (args.next()) |arg| try options.take(arg, args, diagnostic);
    return options.finish(allocator, io, owned_rule, owned_definition, mode, diagnostic);
}

/// The JSON documents a job reads: a `zpx.rule.v1` rule and a set definition.
const Document = enum { rule_file, definition };

/// Reads a whole document of `kind`, failing with that kind's error when it cannot be opened or
/// read or is larger than the kind allows.
fn readDocument(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    comptime kind: Document,
    diagnostic: ?*Diagnostic,
) (error{
    RuleFileOpenFailed,
    RuleFileReadFailed,
    RuleFileTooLarge,
    DefinitionFileOpenFailed,
    DefinitionFileReadFailed,
    DefinitionFileTooLarge,
} || std.mem.Allocator.Error)![]u8 {
    const limit = switch (kind) {
        .rule_file => MAX_RULE_FILE_BYTES,
        .definition => definition.MAX_BYTES,
    };
    const file = std.Io.Dir.cwd().openFile(io, path, .{}) catch |err| {
        if (diagnostic) |detail| detail.cause = err;
        return if (kind == .rule_file) error.RuleFileOpenFailed else error.DefinitionFileOpenFailed;
    };
    defer file.close(io);

    var read_buffer: [8192]u8 = undefined;
    var file_reader = std.Io.File.readerStreaming(file, io, &read_buffer);
    // Allow an EOF check after exactly the maximum document size.
    const too_large = if (kind == .rule_file) error.RuleFileTooLarge else error.DefinitionFileTooLarge;
    const bytes = file_reader.interface.allocRemaining(allocator, .limited(limit + 1)) catch |err| return switch (err) {
        error.OutOfMemory => error.OutOfMemory,
        error.StreamTooLong => too_large,
        else => blk: {
            if (diagnostic) |detail| detail.cause = file_reader.err;
            break :blk if (kind == .rule_file) error.RuleFileReadFailed else error.DefinitionFileReadFailed;
        },
    };
    errdefer allocator.free(bytes);
    if (bytes.len > limit) return too_large;
    return bytes;
}

/// Copies where a document's parse failed, and why, from the rule diagnostic to the job's.
fn notePosition(diagnostic: ?*Diagnostic) void {
    const detail = diagnostic orelse return;
    detail.line = detail.rule.line;
    detail.column = detail.rule.column;
    detail.cause = detail.rule.cause;
}

fn parseMass(text: []const u8) error{InvalidMass}!mass.Window {
    const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidMass;
    const min = try mass.parseDaltons(text[0..colon]);
    const max = if (colon + 1 == text.len) std.math.maxInt(mass.Mass) else try mass.parseDaltons(text[colon + 1 ..]);
    if (min > max) return error.InvalidMass;
    return .{ .min = min, .max = max };
}

const LengthBounds = struct {
    min: usize,
    max: usize,
};

fn parseLength(text: []const u8) error{InvalidLength}!LengthBounds {
    const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidLength;
    if (colon == 0) return error.InvalidLength;
    const min = parseDecimal(usize, text[0..colon]) catch return error.InvalidLength;
    const max = if (colon + 1 == text.len)
        std.math.maxInt(usize)
    else
        parseDecimal(usize, text[colon + 1 ..]) catch return error.InvalidLength;
    try cleavage.checkLengths(min, max);
    return .{ .min = min, .max = max };
}
