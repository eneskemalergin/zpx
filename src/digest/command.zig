//! Parses `zpx digest` arguments, opens its files, and runs the digest job.

const std = @import("std");

const cli = @import("cli");
const cleavage = @import("cleavage");
const definition = @import("definition");
const digest = @import("digest");
const fasta = @import("fasta");
const mass = @import("mass");
const rules = @import("rules");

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
    "Usage: zpx digest INPUT --digest NAME [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX [--fixed-mods MODS]] [--format tsv|fasta|count]\n" ++
    "       zpx digest INPUT --definition PATH [--format tsv|fasta|count]\n" ++
    "\n" ++
    "INPUT is a FASTA path or - for standard input.\n" ++
    "Defaults: --specificity full --missed 0 --length 1: --format tsv\n" ++
    "--specificity full keeps peptides whose both ends are cleavage sites or protein ends; semi needs one such end; none keeps every substring.\n" ++
    "--missed N includes peptides with 0 through N internal cleavage sites; it does not apply to --specificity none.\n" ++
    "--length MIN:MAX is inclusive; MIN is at least 1, and an empty MAX is unbounded.\n" ++
    "--initiator-met also starts peptides after a protein-initial M; that bond is not a cleavage site and never counts as missed.\n" ++
    "--mass MIN:MAX keeps peptides whose neutral monoisotopic mass, residues plus water, is MIN to MAX daltons inclusive; an empty MAX is unbounded.\n" ++
    "With --mass, peptides containing B, J, X, or Z have no mass and are left out.\n" ++
    "--fixed-mods RESIDUES:DELTA[,RESIDUES:DELTA...] adds DELTA daltons to each listed residue for --mass, for example C:57.021464; a residue takes at most one.\n" ++
    "Masses are exact decimals with at most nine places; residue masses sum AME2020 monoisotopic element masses.\n" ++
    "No empty peptides are emitted.\n" ++
    "Lowercase ASCII is uppercased. A-Z are literal residues, not wildcards.\n" ++
    "TSV preserves duplicate occurrences in input, start, then end order.\n" ++
    "FASTA emits one record per accepted occurrence using the input identifier token as its header.\n" ++
    "FASTA preserves duplicate occurrences in input, start, then end order.\n" ++
    "Record numbers and coordinates are zero-based; spans use [start, end) in normalized proteins.\n" ++
    "Count output reports records, residues, internal sites, and accepted occurrences; with --mass, also the occurrences skipped for holding B, J, X, or Z.\n" ++
    "Output from a failed command may be partial and must be discarded.\n" ++
    "\n" ++
    "Profile names are case-sensitive canonical identities. Use zpx rules --list for the catalog or zpx rules --explain NAME for one rule.\n" ++
    "Custom rules use --cut-after RESIDUES or --cut-before RESIDUES, with optional --restrict RESIDUES.\n" ++
    "Complex custom rules use --rule-file PATH with the bounded zpx.rule.v1 JSON format.\n" ++
    "--definition PATH reads the rule and every digestion setting from one zpx.definition.v1 JSON file; only --format may accompany it.\n" ++
    "For --cut-after, --restrict excludes the next residue; for --cut-before, it excludes the cut residue.\n" ++
    "Custom rules are bounded residue sets or fixed-width contexts; arbitrary regular expressions are not accepted.\n";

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

    if (args.peek()) |first| {
        if (std.mem.eql(u8, first, "--help")) {
            _ = args.next();
            try args.requireEnd();
            try writer.writeAll(HELP_TEXT);
            return .{};
        }
    }

    const options = try parseOptions(allocator, io, args, &owned_rule, &owned_definition, false, diagnostic);
    var reader = try openInput(allocator, io, options.input, diagnostic);
    defer reader.deinit();
    return digest.runReader(allocator, &reader, options, writer) catch |err| {
        recordInputFailure(&reader, options.input, diagnostic);
        return err;
    };
}

/// Opens a FASTA input, recording the path and cause in `diagnostic` when it cannot.
pub fn openInput(allocator: std.mem.Allocator, io: std.Io, input: []const u8, diagnostic: ?*Diagnostic) !fasta.Reader {
    return fasta.Reader.open(allocator, io, input) catch |err| {
        if (diagnostic) |detail| {
            detail.source = input;
            detail.cause = err;
        }
        return if (err == error.OutOfMemory) error.OutOfMemory else error.InputOpenFailed;
    };
}

/// Records where `reader` failed, when the failure was in the input.
pub fn recordInputFailure(reader: *const fasta.Reader, input: []const u8, diagnostic: ?*Diagnostic) void {
    if (reader.failure == null) return;
    const detail = diagnostic orelse return;
    detail.source = input;
    detail.line = reader.line_number;
    detail.column = reader.failure_column;
    detail.byte = reader.failure_byte;
    if (reader.owned_file_reader) |file_reader| detail.cause = file_reader.err;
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
    return parseOptions(allocator, io, args, owned_rule, owned_definition, true, diagnostic);
}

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
    const bytes = readBoundedFile(allocator, io, path, MAX_RULE_FILE_BYTES, diagnostic) catch |err| return switch (err) {
        error.FileOpenFailed => error.RuleFileOpenFailed,
        error.FileReadFailed => error.RuleFileReadFailed,
        error.FileTooLarge => error.RuleFileTooLarge,
        error.OutOfMemory => error.OutOfMemory,
    };
    defer allocator.free(bytes);
    owned.* = rules.compileRuleFile(allocator, bytes, if (diagnostic) |detail| &detail.rule else null) catch |err| {
        if (diagnostic) |detail| {
            detail.line = detail.rule.line;
            detail.column = detail.rule.column;
            detail.cause = detail.rule.cause;
        }
        return err;
    };
    return owned.*.?.profile();
}

/// Reads and parses a `zpx.definition.v1` file into `owned`, which the result borrows.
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
    const bytes = readBoundedFile(allocator, io, path, definition.MAX_BYTES, diagnostic) catch |err| return switch (err) {
        error.FileOpenFailed => error.DefinitionFileOpenFailed,
        error.FileReadFailed => error.DefinitionFileReadFailed,
        error.FileTooLarge => error.DefinitionFileTooLarge,
        error.OutOfMemory => error.OutOfMemory,
    };
    defer allocator.free(bytes);
    owned.* = definition.parse(allocator, bytes, if (diagnostic) |detail| &detail.rule else null) catch |err| {
        if (diagnostic) |detail| {
            detail.line = detail.rule.line;
            detail.column = detail.rule.column;
            detail.cause = detail.rule.cause;
        }
        return err;
    };
    return &owned.*.?;
}

// --- Option parsing ---

const MAX_RULE_FILE_BYTES: usize = 1 << 20;

fn parseOptions(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    owned_rule: *?rules.OwnedRule,
    owned_definition: *?definition.Definition,
    inspection: bool,
    diagnostic: ?*Diagnostic,
) !digest.Options {
    var input: ?[]const u8 = null;
    var profile_name: ?[]const u8 = null;
    var rule_file: ?[]const u8 = null;
    var missed: usize = 0;
    var min_len: usize = 1;
    var max_len: usize = std.math.maxInt(usize);
    var format: digest.Format = .tsv;
    var specificity: cleavage.Specificity = .full;
    var specificity_seen = false;
    var initiator_met = false;
    var cut_after: ?[]const u8 = null;
    var cut_before: ?[]const u8 = null;
    var restrict: ?[]const u8 = null;
    var missed_seen = false;
    var length_seen = false;
    var format_seen = false;
    var cut_after_seen = false;
    var cut_before_seen = false;
    var restrict_seen = false;
    var rule_file_seen = false;
    var definition_path: ?[]const u8 = null;
    var mass_window: ?mass.Window = null;
    var fixed_mods: ?mass.Residues = null;

    while (args.next()) |arg| {
        if (std.mem.eql(u8, arg, "--digest")) {
            if (profile_name != null) return error.RepeatedOption;
            profile_name = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--rule-file")) {
            if (rule_file_seen) return error.RepeatedOption;
            rule_file_seen = true;
            rule_file = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--missed")) {
            if (missed_seen) return error.RepeatedOption;
            missed_seen = true;
            missed = try parseUnsigned(try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--length")) {
            if (length_seen) return error.RepeatedOption;
            length_seen = true;
            const bounds = try parseLength(try args.requireValue());
            min_len = bounds.min;
            max_len = bounds.max;
        } else if (std.mem.eql(u8, arg, "--mass")) {
            if (mass_window != null) return error.RepeatedOption;
            mass_window = try parseMass(try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--fixed-mods")) {
            if (fixed_mods != null) return error.RepeatedOption;
            fixed_mods = try parseFixedMods(try args.requireValue());
        } else if (std.mem.eql(u8, arg, "--format")) {
            if (format_seen) return error.RepeatedOption;
            format_seen = true;
            const name = try args.requireValue();
            if (std.mem.eql(u8, name, "tsv")) {
                format = .tsv;
            } else if (std.mem.eql(u8, name, "fasta")) {
                format = .fasta;
            } else if (std.mem.eql(u8, name, "count")) {
                format = .count;
            } else {
                return error.InvalidFormat;
            }
        } else if (std.mem.eql(u8, arg, "--specificity")) {
            if (specificity_seen) return error.RepeatedOption;
            specificity_seen = true;
            const name = try args.requireValue();
            specificity = std.meta.stringToEnum(cleavage.Specificity, name) orelse return error.InvalidSpecificity;
        } else if (std.mem.eql(u8, arg, "--definition")) {
            if (definition_path != null) return error.RepeatedOption;
            definition_path = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--initiator-met")) {
            if (initiator_met) return error.RepeatedOption;
            initiator_met = true;
        } else if (std.mem.eql(u8, arg, "--cut-after")) {
            if (cut_after_seen) return error.RepeatedOption;
            cut_after_seen = true;
            cut_after = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--cut-before")) {
            if (cut_before_seen) return error.RepeatedOption;
            cut_before_seen = true;
            cut_before = try args.requireValue();
        } else if (std.mem.eql(u8, arg, "--restrict")) {
            if (restrict_seen) return error.RepeatedOption;
            restrict_seen = true;
            restrict = try args.requireValue();
        } else if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
            return error.UnknownOption;
        } else {
            if (input != null) return error.UnexpectedArgument;
            input = arg;
        }
    }

    const mass_seen = mass_window != null or fixed_mods != null;
    if (inspection and (input != null or missed_seen or length_seen or format_seen or specificity_seen or initiator_met or mass_seen)) {
        return error.UnexpectedArgument;
    }
    if (fixed_mods) |residues| {
        if (mass_window == null) return error.FixedModsWithoutMass;
        mass_window.?.residues = residues;
    }
    if (specificity == .none and missed_seen) return error.MissedWithNonSpecific;
    const input_value = if (inspection) "" else input orelse return error.MissingInput;
    const has_custom = cut_after != null or cut_before != null or restrict != null;
    if (definition_path) |path| {
        if (profile_name != null or rule_file != null or has_custom or missed_seen or length_seen or specificity_seen or initiator_met or mass_seen) {
            return error.ConflictingDefinition;
        }
        const parsed = try loadDefinition(allocator, io, path, owned_definition, diagnostic);
        return .{
            .input = input_value,
            .profile = parsed.profile,
            .specificity = parsed.specificity,
            .initiator_met = parsed.initiator_met,
            .missed = parsed.missed,
            .min_len = parsed.min_len,
            .max_len = parsed.max_len,
            .mass = parsed.mass,
            .format = format,
        };
    }
    const profile = if (rule_file) |path| blk: {
        if (profile_name != null or has_custom) return error.ConflictingProfileRule;
        break :blk try loadRuleFile(allocator, io, path, owned_rule, diagnostic);
    } else if (has_custom) blk: {
        if (profile_name != null) return error.ConflictingProfileRule;
        break :blk try rules.compileCustom(
            cut_after orelse "",
            cut_before orelse "",
            restrict orelse "",
        );
    } else blk: {
        const profile_value = profile_name orelse return error.MissingDigest;
        break :blk rules.resolve(profile_value) catch |err| {
            if (diagnostic) |detail| detail.value = profile_value;
            return err;
        };
    };
    return .{
        .input = input_value,
        .profile = profile,
        .specificity = specificity,
        .initiator_met = initiator_met,
        .missed = missed,
        .min_len = min_len,
        .max_len = max_len,
        .mass = mass_window,
        .format = format,
    };
}

fn readBoundedFile(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    limit: usize,
    diagnostic: ?*Diagnostic,
) (error{ FileOpenFailed, FileReadFailed, FileTooLarge } || std.mem.Allocator.Error)![]u8 {
    const file = std.Io.Dir.cwd().openFile(io, path, .{}) catch |err| {
        if (diagnostic) |detail| detail.cause = err;
        return error.FileOpenFailed;
    };
    defer file.close(io);

    var read_buffer: [8192]u8 = undefined;
    var file_reader = std.Io.File.readerStreaming(file, io, &read_buffer);
    // Allow an EOF check after exactly the maximum document size.
    const bytes = file_reader.interface.allocRemaining(allocator, .limited(limit + 1)) catch |err| return switch (err) {
        error.OutOfMemory => error.OutOfMemory,
        error.StreamTooLong => error.FileTooLarge,
        else => blk: {
            if (diagnostic) |detail| detail.cause = file_reader.err;
            break :blk error.FileReadFailed;
        },
    };
    errdefer allocator.free(bytes);
    if (bytes.len > limit) return error.FileTooLarge;
    return bytes;
}

/// Writes the digestion settings a definition sets, every default made explicit.
pub fn writeSettings(writer: *std.Io.Writer, options: digest.Options) !void {
    try writer.writeAll("settings:\n");
    try writer.print("  specificity: {s}\n", .{@tagName(options.specificity)});
    if (options.specificity == .none) {
        try writer.writeAll("  missed: not applied\n");
    } else {
        try writer.print("  missed: {d}\n", .{options.missed});
    }
    if (options.max_len == std.math.maxInt(usize)) {
        try writer.print("  length: {d}:\n", .{options.min_len});
    } else {
        try writer.print("  length: {d}:{d}\n", .{ options.min_len, options.max_len });
    }
    try writer.print("  initiator_met: {}\n", .{options.initiator_met});
    if (options.mass) |window| {
        try writer.writeAll("  mass: ");
        try mass.formatDaltons(window.min, writer);
        try writer.writeAll(":");
        if (window.max != std.math.maxInt(mass.Mass)) try mass.formatDaltons(window.max, writer);
        try writer.writeAll("\n");
        const standard = mass.Residues.standard();
        for (window.residues.masses, standard.masses, 'A'..) |modified, base, letter| {
            if (modified == base) continue;
            try writer.print("  fixed_mod: {c}:{c}", .{ @as(u8, @intCast(letter)), @as(u8, if (modified > base) '+' else '-') });
            try mass.formatDaltons(if (modified > base) modified - base else base - modified, writer);
            try writer.writeAll("\n");
        }
    }
}

fn parseMass(text: []const u8) error{InvalidMass}!mass.Window {
    const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidMass;
    const min = try mass.parseDaltons(text[0..colon]);
    const max = if (colon + 1 == text.len) std.math.maxInt(mass.Mass) else try mass.parseDaltons(text[colon + 1 ..]);
    if (min > max) return error.InvalidMass;
    return .{ .min = min, .max = max };
}

/// The largest list: each entry names at least one residue, and no residue twice.
const MAX_FIXED_MODS = 26;

fn parseFixedMods(text: []const u8) error{InvalidModification}!mass.Residues {
    var list: [MAX_FIXED_MODS]mass.Fixed = undefined;
    var count: usize = 0;
    var entries = std.mem.splitScalar(u8, text, ',');
    while (entries.next()) |entry| {
        if (count == list.len) return error.InvalidModification;
        const colon = std.mem.indexOfScalar(u8, entry, ':') orelse return error.InvalidModification;
        list[count] = .{
            .residues = entry[0..colon],
            .delta = mass.parseSignedDaltons(entry[colon + 1 ..]) catch return error.InvalidModification,
        };
        count += 1;
    }
    return mass.Residues.standard().withFixed(list[0..count]);
}

const LengthBounds = struct {
    min: usize,
    max: usize,
};

fn parseLength(text: []const u8) error{InvalidLength}!LengthBounds {
    const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidLength;
    if (colon == 0) return error.InvalidLength;
    const min = parseUnsigned(text[0..colon]) catch return error.InvalidLength;
    const max = if (colon + 1 == text.len)
        std.math.maxInt(usize)
    else
        parseUnsigned(text[colon + 1 ..]) catch return error.InvalidLength;
    if (min == 0 or min > max) return error.InvalidLength;
    return .{ .min = min, .max = max };
}

fn parseUnsigned(text: []const u8) error{InvalidValue}!usize {
    if (text.len == 0) return error.InvalidValue;
    var value: usize = 0;
    for (text) |byte| {
        if (byte < '0' or byte > '9') return error.InvalidValue;
        const digit: usize = byte - '0';
        if (value > (std.math.maxInt(usize) - digit) / 10) return error.InvalidValue;
        value = value * 10 + digit;
    }
    return value;
}
