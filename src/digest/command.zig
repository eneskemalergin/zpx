//! Parses `zpx digest` arguments, opens its files, and runs the digest job. Its argument
//! parsing, input roles, document reading, and diagnostics serve the other commands too.

const std = @import("std");

const cli = @import("cli");
const cleavage = @import("cleavage");
const decoy = @import("decoy");
const definition = @import("definition");
const digest = @import("digest");
const fasta = @import("fasta");
const mass = @import("mass");
const mods = @import("mods");
const rules = @import("rules");
const spill = @import("spill");

/// Failure details from `run`. Paths and option values borrow the argument slices.
pub const Diagnostic = struct {
    source: ?[]const u8 = null,
    value: ?[]const u8 = null,
    line: u64 = 0,
    column: u64 = 0,
    byte: ?u8 = null,
    /// The zero-based number of the input record that stopped the job.
    record: ?usize = null,
    cause: ?anyerror = null,
    rule: rules.RuleFileDiagnostic = .{},
};

const HELP_TEXT =
    "Usage: zpx digest INPUT RULE [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]\n" ++
    "                  [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites] [--ambiguity skip|reject]\n" ++
    "                  [--format tsv|fasta|count|forms]\n" ++
    "       zpx digest INPUT --definition PATH [--format tsv|fasta|count|forms]\n" ++
    "\n" ++
    "Cuts every protein of INPUT at the rule's sites and writes the peptides the options admit.\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "RULE is --digest NAME (a catalog profile; zpx rules --list shows them, zpx rules --explain NAME one of them), --cut-after RESIDUES or --cut-before RESIDUES with optional --restrict RESIDUES, or --rule-file PATH.\n" ++
    "Defaults: --specificity full --missed 0 --length 1: --ambiguity skip --format tsv\n" ++
    "\n" ++
    "--specificity full keeps peptides whose both ends are cleavage sites or protein ends; semi needs one such end; none keeps every substring.\n" ++
    "--missed N includes peptides with 0 through N internal cleavage sites; it does not apply to --specificity none.\n" ++
    "--length MIN:MAX is inclusive; MIN is at least 1, and an empty MAX is unbounded.\n" ++
    "--initiator-met also starts peptides after a protein-initial M; that bond is not a cleavage site and never counts as missed.\n" ++
    "--mass MIN:MAX keeps peptides whose neutral monoisotopic mass, residues plus water, is MIN to MAX daltons inclusive; an empty MAX is unbounded. Peptides holding B, J, X, or Z have no mass and are left out.\n" ++
    "--ambiguity skip leaves out only the peptides that need a mass and hold B, J, X, or Z; reject leaves out every record holding one, with or without --mass.\n" ++
    "Masses are exact decimals with at most nine places; residue masses sum AME2020 monoisotopic element masses.\n" ++
    "\n" ++
    "MOD is a ProForma 2.1 global modification without its angle brackets: [TERM]@POSITIONS, and for a variable one optionally ^N.\n" ++
    "TERM is a Unimod name (Oxidation, optionally U:Oxidation), a Unimod accession (UNIMOD:35), a formula (Formula:C2H3NO, isotopes as [13C2]), or a signed mass in daltons (+15.994915).\n" ++
    "POSITIONS lists residues and termini: M, S,T,Y, N-term, C-term, N-term:Q (a Q at the peptide's start), Protein-N-term, Protein-C-term, Protein-N-term:M.\n" ++
    "--fixed MOD places the modification on every position it matches; --variable MOD makes it optional there. Each repeats.\n" ++
    "A position takes at most one modification; a variable one placed on a fixed one's position replaces it.\n" ++
    "--max-variable N (0 to 5) is the most variable modifications one peptidoform carries; it is required with --variable.\n" ++
    "A variable MOD ending in ^N (1 to 5), as [Phospho]@S,T,Y^2, carries at most N of that modification in one peptidoform.\n" ++
    "--strict-sites refuses a Unimod modification on a position none of its Unimod specificities covers.\n" ++
    "Unimod is the snapshot of 2026-02-17; modification masses sum AME2020 element masses over each composition.\n" ++
    "\n" ++
    "--format tsv writes one row per peptide occurrence: record, identifier, start, end, missed, peptide.\n" ++
    "--format fasta writes one record per peptide occurrence, headed by the protein's identifier.\n" ++
    "--format forms writes one row per peptidoform: record, identifier, start, end, missed, the ProForma 2.1 peptidoform with every modification inline, and its mass with nine decimals; --mass applies to that mass.\n" ++
    "--format count writes one line: records, residues, sites (internal cleavage sites), and peptides (occurrences written); with --mass, skipped (peptides left out for B, J, X, or Z); with --ambiguity reject, rejected (records). Modifications other than fixed ones on residues anywhere add skipped, peptidoforms, modifiable (peptides a variable modification may take), and most_forms (the most forms of one peptide).\n" ++
    "tsv and fasta write peptides, not peptidoforms: they take fixed modifications on residues anywhere, and only with --mass, whose masses those modifications shift. Other modifications need forms or count.\n" ++
    "Rows come in input order, then by start, then by end; a peptide that occurs twice is written twice.\n" ++
    "Lowercase letters are read as uppercase; A-Z are literal residues, not wildcards.\n" ++
    "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
    "Output from a failed command may be partial and must be discarded.\n" ++
    "\n" ++
    "Profile names are case-sensitive: trypsin, not Trypsin.\n" ++
    "For --cut-after, --restrict blocks a cut when the next residue is one of its residues; for --cut-before, when the cut residue is.\n" ++
    "--rule-file PATH reads a zpx.rule.v1 JSON rule: residue pockets, or contexts of several positions with exceptions. Regular expressions are not accepted.\n" ++
    "--definition PATH reads the rule and every digestion setting from one zpx.definition.v2 (or v1) JSON file; only --format may accompany it.\n";

// --- Command ---

pub fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    writer: *std.Io.Writer,
    diagnostic: ?*Diagnostic,
) !digest.Counts {
    if (diagnostic) |detail| detail.* = .{};
    var owned_rule: ?rules.OwnedRule = null;
    defer if (owned_rule) |*rule| rule.deinit();
    var owned_definition: ?definition.Definition = null;
    defer if (owned_definition) |*parsed| parsed.deinit();
    var plan: mods.Plan = .{};

    if (try args.help(writer, HELP_TEXT)) return .{};

    const request = try parseOptions(allocator, io, args, &owned_rule, &owned_definition, &plan, .digest, diagnostic);
    var reader = try openInput(allocator, io, request.input, diagnostic);
    defer reader.deinit();
    return digest.runReader(allocator, &reader, request.options, writer) catch |err| {
        recordInputFailure(&reader, request.input, err, diagnostic);
        return err;
    };
}

/// Opens a FASTA input, recording the path and cause in `diagnostic` when it cannot.
pub fn openInput(allocator: std.mem.Allocator, io: std.Io, input: []const u8, diagnostic: ?*Diagnostic) !fasta.Reader {
    var failure: fasta.Failure = .{};
    return fasta.openInput(allocator, io, input, 0, &failure) catch |err| {
        describeInput(failure, input, diagnostic);
        return err;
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

/// Fills `diagnostic` from where a job stopped in `inputs`, when it stopped in one.
pub fn describeFailure(failure: fasta.Failure, inputs: []const decoy.Input, diagnostic: ?*Diagnostic) void {
    const index = failure.input orelse return;
    describeInput(failure, inputs[index].path, diagnostic);
}

/// Fills `diagnostic` from where a job stopped in the input at `path`, when it stopped in one.
fn describeInput(failure: fasta.Failure, path: []const u8, diagnostic: ?*Diagnostic) void {
    if (failure.input == null) return;
    const detail = diagnostic orelse return;
    detail.source = path;
    detail.line = failure.line;
    detail.column = failure.column;
    detail.byte = failure.byte;
    detail.cause = failure.cause;
    detail.record = failure.record;
}

/// Records where `reader` failed, when the failure was in the input. `InputTooLarge` from a
/// record the reader returned (a protein whose mass sum overflows) names that record.
pub fn recordInputFailure(reader: *const fasta.Reader, input: []const u8, err: anyerror, diagnostic: ?*Diagnostic) void {
    var failure: fasta.Failure = .{};
    reader.recordFailure(0, &failure);
    if (failure.input == null and err == error.InputTooLarge and reader.ordinal > 0) {
        failure = .{ .input = 0, .record = reader.ordinal - 1 };
    }
    describeInput(failure, input, diagnostic);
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

/// A global job's inputs: the target, and the inputs `--contaminants`, `--entrapment`, and
/// `--decoy-input` add, each repeatable, `decoy.max_report_inputs` in all.
pub const Inputs = struct {
    list: [decoy.max_report_inputs]decoy.Input = undefined,
    /// The target takes the first slot once it is known.
    len: usize = 1,

    /// Takes `arg` and its path when `arg` is one of the role options; false when it is not.
    pub fn take(self: *Inputs, arg: []const u8, args: *cli.Args) !bool {
        const role: decoy.InputRole = if (std.mem.eql(u8, arg, "--contaminants"))
            .contaminant
        else if (std.mem.eql(u8, arg, "--entrapment"))
            .entrapment
        else if (std.mem.eql(u8, arg, "--decoy-input"))
            .decoy
        else
            return false;
        if (self.len == self.list.len) return error.TooManyInputs;
        self.list[self.len] = .{ .path = try args.requireValue(), .role = role };
        self.len += 1;
        return true;
    }

    /// Sets the target and puts the inputs in reading order: the target, contaminants,
    /// entrapment, then decoy inputs, each role's in argument order.
    pub fn finish(self: *Inputs, target: []const u8) void {
        self.list[0] = .{ .path = target, .role = .target };
        std.sort.insertion(decoy.Input, self.list[1..self.len], {}, struct {
            fn less(_: void, a: decoy.Input, b: decoy.Input) bool {
                return @intFromEnum(a.role) < @intFromEnum(b.role);
            }
        }.less);
    }

    pub fn items(self: *const Inputs) []const decoy.Input {
        return self.list[0..self.len];
    }

    /// How many of the inputs are standard input (`-`).
    pub fn standardInputs(self: *const Inputs) usize {
        return decoy.standardInputs(self.items());
    }
};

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
    owned.* = rules.compileRuleFile(allocator, bytes, if (diagnostic) |detail| &detail.rule else null) catch |err| {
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

// --- Option parsing ---

const MAX_RULE_FILE_BYTES: usize = 1 << 20;

/// Which command the options are for: `digest` checks them against its output format,
/// `inspection` takes a rule alone, and `set` takes a whole set definition for a global job.
/// What a request is for: `digest` output, `inspection` of a rule (`zpx rules --explain`), or a
/// whole `set` with no digest output format (`zpx space`).
pub const Mode = enum { digest, inspection, set };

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
        const input_value = if (mode == .inspection) "" else self.input orelse return error.MissingInput;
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

/// Writes the digestion settings a definition sets, every default made explicit.
pub fn writeSettings(writer: *std.Io.Writer, options: digest.Options) !void {
    const set = options.set;
    try writer.writeAll("settings:\n");
    try writer.print("  specificity: {s}\n", .{@tagName(set.specificity)});
    if (set.specificity == .none) {
        try writer.writeAll("  missed: not applied\n");
    } else {
        try writer.print("  missed: {d}\n", .{set.missed});
    }
    if (set.max_len == std.math.maxInt(usize)) {
        try writer.print("  length: {d}:\n", .{set.min_len});
    } else {
        try writer.print("  length: {d}:{d}\n", .{ set.min_len, set.max_len });
    }
    try writer.print("  initiator_met: {}\n", .{set.initiator_met});
    try writer.print("  ambiguity: {s}\n", .{@tagName(set.ambiguity)});
    if (set.mass) |window| {
        try writer.writeAll("  mass: ");
        try mass.formatDaltons(window.min, writer);
        try writer.writeAll(":");
        if (window.max != std.math.maxInt(mass.Mass)) try mass.formatDaltons(window.max, writer);
        try writer.writeAll("\n");
    }
    const plan = options.modifications orelse return;
    var texts: [2 * mods.max_declarations][]const u8 = undefined;
    for (plan.declarationTexts(.fixed, &texts)) |text| try writer.print("  fixed: {s}\n", .{text});
    for (plan.declarationTexts(.variable, &texts)) |text| try writer.print("  variable: {s}\n", .{text});
    if (plan.hasVariable()) try writer.print("  max_variable: {d}\n", .{plan.max_variable});
    if (!plan.isEmpty()) try writer.print("  strict_sites: {}\n", .{plan.strict_sites});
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

/// `text` as a decimal number: digits alone, no sign or separator, and fitting `T`.
pub fn parseDecimal(comptime T: type, text: []const u8) error{InvalidValue}!T {
    if (text.len == 0) return error.InvalidValue;
    for (text) |byte| if (byte < '0' or byte > '9') return error.InvalidValue;
    return std.fmt.parseUnsigned(T, text, 10) catch error.InvalidValue;
}
