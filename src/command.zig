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

/// Failure details from a command. Paths and option values borrow the argument slices, except
/// a scratch directory's path, which the diagnostic copies: the scratch frees its own with the job.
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
    scratch_path: [std.fs.max_path_bytes]u8 = undefined,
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

/// Where a job spills: memory with `--in-memory`, else a directory under `parent`, the scratch
/// parent `main` resolves.
pub fn scratchPlace(parent: []const u8, in_memory: bool) spill.Place {
    return if (in_memory) .memory else .{ .disk = parent };
}

/// Fills `diagnostic` from a failed scratch directory: its path and the cause.
pub fn describeScratch(scratch: *const spill.Scratch, diagnostic: ?*Diagnostic) void {
    const detail = diagnostic orelse return;
    const len = @min(scratch.path.len, detail.scratch_path.len);
    @memcpy(detail.scratch_path[0..len], scratch.path[0..len]);
    detail.source = detail.scratch_path[0..len];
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
/// file) or a definition file, and nothing else. `owned` holds the definition the request borrows.
pub fn parseInspection(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    owned: *?definition.Definition,
    diagnostic: ?*Diagnostic,
) !Request {
    var options = SetOptions{};
    while (args.next()) |arg| try options.take(arg, args, diagnostic);
    return options.finish(allocator, io, owned, .inspection, diagnostic);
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

/// A job's FASTA input, as given, its set definition, and the digest output format.
pub const Request = struct {
    input: []const u8,
    definition: *const definition.Definition,
    format: digest.Format,
    /// Whether the definition came from a definition file, not from options.
    from_file: bool,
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

/// Reads and parses a definition file into `owned`, which the result borrows.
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
/// argument at a time, so a command can take its own options in the same pass. The values are
/// collected as given; `finish` hands them to the one validator.
pub const SetOptions = struct {
    input: ?[]const u8 = null,
    rule: RuleOptions = .{},
    missed: ?usize = null,
    length: ?definition.Length = null,
    format: ?digest.Format = null,
    specificity: ?cleavage.Specificity = null,
    initiator_met: bool = false,
    definition_path: ?[]const u8 = null,
    mass_window: ?mass.Window = null,
    max_variable: ?usize = null,
    strict_sites: bool = false,
    ambiguity: ?definition.Ambiguity = null,
    /// The modifications in the order given: one more than a definition holds, so the validator
    /// refuses the one too many.
    declarations: [2 * mods.MAX_DECLARATIONS + 1]definition.Declaration = undefined,
    declaration_count: usize = 0,

    /// Takes `arg`, and its value from `args` when it has one: a set option or the input.
    pub fn take(self: *SetOptions, arg: []const u8, args: *cli.Args, diagnostic: ?*Diagnostic) !void {
        if (try self.rule.take(arg, args)) return;
        if (std.mem.eql(u8, arg, "--missed")) {
            if (self.missed != null) return error.RepeatedOption;
            self.missed = try parseDecimal(usize, try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--length")) {
            if (self.length != null) return error.RepeatedOption;
            self.length = try parseLength(try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--mass")) {
            if (self.mass_window != null) return error.RepeatedOption;
            self.mass_window = try parseMass(try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--fixed") or std.mem.eql(u8, arg, "--variable")) {
            const value = try args.requireValue();
            if (self.declaration_count == self.declarations.len) {
                if (diagnostic) |detail| {
                    detail.value = value;
                    detail.rule.message = definition.modificationMessage(error.TooManyModifications);
                }
                return error.InvalidModification;
            }
            self.declarations[self.declaration_count] = .{ .kind = if (arg[2] == 'f') .fixed else .variable, .text = value };
            self.declaration_count += 1;
        } else if (std.mem.eql(u8, arg, "--strict-sites")) {
            if (self.strict_sites) return error.RepeatedOption;
            self.strict_sites = true;
        } else if (std.mem.eql(u8, arg, "--max-variable")) {
            if (self.max_variable != null) return error.RepeatedOption;
            self.max_variable = try parseDecimal(usize, try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--format")) {
            if (self.format != null) return error.RepeatedOption;
            self.format = std.meta.stringToEnum(digest.Format, try args.requireValue()) orelse return error.InvalidFormat;
        } else if (std.mem.eql(u8, arg, "--specificity")) {
            if (self.specificity != null) return error.RepeatedOption;
            self.specificity = std.meta.stringToEnum(cleavage.Specificity, try args.requireValue()) orelse return error.InvalidSpecificity;
        } else if (std.mem.eql(u8, arg, "--definition")) {
            if (self.definition_path != null) return error.RepeatedOption;
            self.definition_path = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--initiator-met")) {
            if (self.initiator_met) return error.RepeatedOption;
            self.initiator_met = true;
        } else if (std.mem.eql(u8, arg, "--ambiguity")) {
            if (self.ambiguity != null) return error.RepeatedOption;
            self.ambiguity = std.meta.stringToEnum(definition.Ambiguity, try args.requireValue()) orelse return error.InvalidAmbiguity;
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            if (self.input != null) return error.UnexpectedArgument;
            self.input = arg;
        }
    }

    /// Whether an option that states a setting of the set was given, the rule aside.
    fn settingsGiven(self: *const SetOptions) bool {
        return self.missed != null or self.length != null or self.specificity != null or self.initiator_met or self.ambiguity != null or
            self.mass_window != null or self.declaration_count > 0 or self.max_variable != null or self.strict_sites;
    }

    /// The request, once every argument is taken: the options checked against `mode`, and the
    /// definition made by the validator from them, or read from the definition file. `owned`
    /// holds the definition, which the request borrows.
    pub fn finish(
        self: *const SetOptions,
        allocator: std.mem.Allocator,
        io: std.Io,
        owned: *?definition.Definition,
        mode: Mode,
        diagnostic: ?*Diagnostic,
    ) !Request {
        if (mode == .inspection and (self.input != null or self.format != null or self.settingsGiven())) return error.SettingsWithExplain;
        // `zpx digest` reads one input; `zpx space` takes its own.
        const input_value = if (mode == .digest) self.input orelse return error.MissingInput else "";
        const format = self.format orelse .tsv;
        if (self.definition_path) |path| {
            if (self.rule.given() or self.settingsGiven()) return error.ConflictingDefinition;
            const parsed = try loadDefinition(allocator, io, path, owned, diagnostic);
            if (mode == .digest) try digest.checkFormat(parsed, format);
            return .{ .input = input_value, .definition = parsed, .format = format, .from_file = true };
        }
        var owned_rule: ?rules.OwnedRule = null;
        errdefer if (owned_rule) |*rule| rule.deinit();
        const profile = try self.rule.resolve(allocator, io, &owned_rule, diagnostic) orelse return error.MissingDigest;
        var fault: definition.Fault = .{};
        owned.* = definition.init(.{
            .rule = profile,
            .owned_rule = owned_rule,
            .specificity = self.specificity orelse .full,
            .missed = self.missed,
            .length = self.length orelse .{},
            .initiator_met = self.initiator_met,
            .ambiguity = self.ambiguity orelse .skip,
            .mass = self.mass_window,
            .modifications = self.declarations[0..self.declaration_count],
            .max_variable = self.max_variable,
            .strict_sites = self.strict_sites,
        }, &fault) catch |err| {
            // A modification at fault is named, with what is wrong with it when it is its own text.
            if (diagnostic) |detail| {
                detail.value = fault.declaration;
                if (err == error.InvalidModification or err == error.UnknownModification) detail.rule.message = fault.message;
            }
            return err;
        };
        // The definition owns the rule now.
        owned_rule = null;
        const made = &owned.*.?;
        if (mode == .digest) try digest.checkFormat(made, format);
        return .{ .input = input_value, .definition = made, .format = format, .from_file = false };
    }
};

/// `text` as a decimal number: digits alone, no sign or separator, and fitting `T`.
pub fn parseDecimal(comptime T: type, text: []const u8) error{InvalidValue}!T {
    if (text.len == 0) return error.InvalidValue;
    for (text) |byte| if (byte < '0' or byte > '9') return error.InvalidValue;
    return std.fmt.parseUnsigned(T, text, 10) catch error.InvalidValue;
}

const MAX_RULE_FILE_BYTES: usize = 1 << 20;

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

/// `MIN:MAX` in daltons, `MAX` optional. The validator checks their order.
fn parseMass(text: []const u8) error{InvalidMass}!mass.Window {
    const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidMass;
    const min = try mass.parseDaltons(text[0..colon]);
    const max = if (colon + 1 == text.len) std.math.maxInt(mass.Mass) else try mass.parseDaltons(text[colon + 1 ..]);
    return .{ .min = min, .max = max };
}

/// `MIN:MAX` in residues, `MAX` optional. The validator checks their values.
fn parseLength(text: []const u8) error{InvalidLength}!definition.Length {
    const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidLength;
    if (colon == 0) return error.InvalidLength;
    const min = parseDecimal(usize, text[0..colon]) catch return error.InvalidLength;
    const max = if (colon + 1 == text.len)
        std.math.maxInt(usize)
    else
        parseDecimal(usize, text[colon + 1 ..]) catch return error.InvalidLength;
    return .{ .min = min, .max = max };
}
