//! Every failure a job or the command line can end with: what it is, where, and how it prints.
//!
//! - Catalog: a code, `fault.reason`, names one kind of problem; several errors may share one,
//!   each with its own text. The fault decides the exit status: 2 for argument syntax and
//!   settings, 1 for input, limits, the system, and zpx's own defects. Every error a command can
//!   return has one row, so no failure prints as a bare error name.
//! - Failure: the facts of the one failure a job stops on, each filled once by the layer that
//!   knows it: the path and value it was given, the reader's position and byte, the record it was
//!   on (counted from 0), a document's field and message, and the system's cause. For a scratch
//!   failure the path is the parent given, and `made` the name of the directory zpx made in it.
//!   A path and a value borrow from the request, which outlives the job; a field is copied, at
//!   most 128 bytes. A `Failure` takes at most 256 bytes, owned by the caller, and nothing in
//!   filling or writing it allocates. `write` prints the error's text and each fact it holds.

const std = @import("std");

// --- Catalog ---

pub const Fault = enum { usage, settings, input, limit, system, internal };

pub const Code = enum {
    @"usage.unknown-option",
    @"usage.missing-value",
    @"usage.repeated-option",
    @"usage.unexpected-argument",
    @"usage.missing-input",
    @"usage.missing-rule",
    @"usage.mode",
    @"usage.needs",
    @"usage.not-applicable",
    @"usage.conflict",
    @"usage.stdin",
    @"settings.choice",
    @"settings.number",
    @"settings.range",
    @"settings.length",
    @"settings.mass-text",
    @"settings.mass-range",
    @"settings.profile",
    @"settings.residues",
    @"settings.cleavage-side",
    @"settings.same-rule",
    @"settings.missed",
    @"settings.modification",
    @"settings.formula",
    @"settings.unknown-modification",
    @"settings.repeated-modification",
    @"settings.fixed-clash",
    @"settings.fixed-cap",
    @"settings.outside-sites",
    @"settings.weightless",
    @"settings.needs-mass",
    @"settings.needs-forms",
    @"settings.il-mass",
    @"settings.tag",
    @"settings.rule-file",
    @"settings.definition-file",
    @"input.sequence-before-header",
    @"input.empty-identifier",
    @"input.identifier-byte",
    @"input.description-byte",
    @"input.sequence-byte",
    @"input.decoy-tag",
    @"input.changed",
    @"input.protein-mass",
    @"input.peptide-length",
    @"limit.records",
    @"limit.record-size",
    @"limit.space-size",
    @"limit.sort-record",
    @"limit.offset",
    @"limit.count",
    @"limit.inputs",
    @"limit.tags",
    @"limit.modifications",
    @"limit.file-size",
    @"system.open",
    @"system.read",
    @"system.write",
    @"system.scratch",
    @"system.memory",
    @"internal.plan-mismatch",
    @"internal.field",
    @"internal.call-order",

    pub fn fault(code: Code) Fault {
        const name = @tagName(code);
        inline for (comptime std.enums.values(Fault)) |each| {
            if (std.mem.startsWith(u8, name, @tagName(each)) and name[@tagName(each).len] == '.') return each;
        }
        unreachable;
    }
};

pub fn exitStatus(fault: Fault) u8 {
    return switch (fault) {
        .usage, .settings => 2,
        .input, .limit, .system, .internal => 1,
    };
}

pub const Description = struct { code: Code, text: []const u8 };

pub fn describe(err: anyerror) ?Description {
    inline for (ROWS) |row| {
        if (err == row[0]) return .{ .code = row[1], .text = row[2] };
    }
    return null;
}

const ROWS = [_]struct { anyerror, Code, []const u8 }{
    .{ error.UnknownOption, .@"usage.unknown-option", "unknown option" },
    .{ error.MissingOptionValue, .@"usage.missing-value", "missing option value" },
    .{ error.RepeatedOption, .@"usage.repeated-option", "repeated option" },
    .{ error.UnexpectedArgument, .@"usage.unexpected-argument", "unexpected argument" },
    .{ error.MissingInput, .@"usage.missing-input", "missing FASTA input" },
    .{ error.MissingDigest, .@"usage.missing-rule", "missing rule: --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES" },
    .{ error.MissingDecoyRule, .@"usage.missing-rule", "decoy method needs a rule" },
    .{ error.MissingMode, .@"usage.mode", "missing --list, --explain, or --mass" },
    .{ error.MissingRulesMode, .@"usage.mode", "missing --list, --explain, or --compare" },
    .{ error.ConflictingModes, .@"usage.mode", "choose one of --list, --explain, and --mass" },
    .{ error.MissingComparedRules, .@"usage.mode", "--compare takes two rules, then INPUT" },
    .{ error.MassOptionsWithoutMass, .@"usage.needs", "--tolerance and --combinations need --mass" },
    .{ error.EntrapmentTagWithoutCopies, .@"usage.needs", "--entrapment-tag needs --entrapment-copies" },
    .{ error.OverlapWithoutReport, .@"usage.needs", "--overlap needs --report" },
    .{ error.DecoyTagWithoutDefinition, .@"usage.needs", "--decoy-tag needs --definition" },
    .{ error.VariableWithoutLimit, .@"usage.needs", "variable modifications need --max-variable" },
    .{ error.LimitWithoutVariable, .@"usage.needs", "--max-variable needs variable modifications" },
    .{ error.SeedWithoutShuffle, .@"usage.not-applicable", "--seed applies only to shuffle and entrapment generation" },
    .{ error.InitiatorNotKept, .@"usage.not-applicable", "--keep-initiator applies only to reverse and shuffle" },
    .{ error.UnexpectedDecoyRule, .@"usage.not-applicable", "decoy method takes no rule" },
    .{ error.SettingsWithExplain, .@"usage.not-applicable", "--explain takes a rule alone, or a definition file" },
    .{ error.DecoyInputWithDecoys, .@"usage.not-applicable", "--decoy-input needs --decoys none" },
    .{ error.ConflictingProfileRule, .@"usage.conflict", "profile and custom rule are both specified" },
    .{ error.ConflictingDefinition, .@"usage.conflict", "definition file and digestion options are both specified" },
    .{ error.StatedInDefinition, .@"usage.conflict", "the definition file gives this setting" },
    .{ error.ConflictingDecoySettings, .@"usage.conflict", "the decoy method and entrapment name different rules or seeds" },
    .{ error.RepeatedStandardInput, .@"usage.stdin", "standard input given for more than one input" },
    .{ error.InvalidFormat, .@"settings.choice", "invalid output format" },
    .{ error.InvalidSpecificity, .@"settings.choice", "invalid specificity" },
    .{ error.InvalidAmbiguity, .@"settings.choice", "invalid ambiguity policy" },
    .{ error.InvalidMethod, .@"settings.choice", "invalid decoy method" },
    .{ error.InvalidOrder, .@"settings.choice", "invalid output order" },
    .{ error.InvalidTaggedPolicy, .@"settings.choice", "invalid tagged-record policy" },
    .{ error.InvalidIdentity, .@"settings.choice", "invalid identity policy" },
    .{ error.InvalidCombinations, .@"settings.choice", "--combinations must be 1 or 2" },
    .{ error.InvalidValue, .@"settings.number", "invalid numeric value" },
    .{ error.InvalidVariableLimit, .@"settings.range", "--max-variable must be 0 to 5" },
    .{ error.InvalidEntrapmentCopies, .@"settings.range", "entrapment copies must be 1 to 16" },
    .{ error.InvalidLength, .@"settings.length", "invalid length range" },
    .{ error.InvalidDaltons, .@"settings.mass-text", "invalid mass: expected daltons, at most nine decimals" },
    .{ error.InvalidMass, .@"settings.mass-text", "invalid mass range" },
    .{ error.InvertedMass, .@"settings.mass-range", "invalid mass range" },
    .{ error.UnknownProfile, .@"settings.profile", "unknown digest profile" },
    .{ error.EmptyCustomRule, .@"settings.residues", "empty custom rule" },
    .{ error.InvalidRuleResidue, .@"settings.residues", "custom rule has invalid residue set" },
    .{ error.RuleTooLong, .@"settings.residues", "custom rule residue set is too long" },
    .{ error.ConflictingRuleDirections, .@"settings.residues", "custom rule has conflicting directions" },
    .{ error.RuleWithoutCleavageSide, .@"settings.cleavage-side", "rule has no single cleavage side" },
    .{ error.SameRuleNames, .@"settings.same-rule", "the compared rules share a name" },
    .{ error.MissedWithNonSpecific, .@"settings.missed", "missed cleavages do not apply to non-specific digestion" },
    .{ error.InvalidModification, .@"settings.modification", "invalid modification" },
    .{ error.InvalidComposition, .@"settings.formula", "invalid modification" },
    .{ error.UnknownModification, .@"settings.unknown-modification", "unknown modification" },
    .{ error.RepeatedModification, .@"settings.repeated-modification", "invalid modification" },
    .{ error.ConflictingFixedModifications, .@"settings.fixed-clash", "invalid modification" },
    .{ error.CappedFixedModification, .@"settings.fixed-cap", "invalid modification" },
    .{ error.OutsideUnimodSites, .@"settings.outside-sites", "modification declared outside its Unimod sites" },
    .{ error.ResidueWithoutMass, .@"settings.weightless", "fixed modification leaves a residue weighing zero or less" },
    .{ error.FixedModsWithoutMass, .@"settings.needs-mass", "fixed modifications change span output only with a mass range" },
    .{ error.ModificationsNeedForms, .@"settings.needs-forms", "variable and terminal modifications need --format forms or count" },
    .{ error.IlMassMismatch, .@"settings.il-mass", "identity il needs I and L to weigh the same after fixed modifications" },
    .{ error.InvalidTag, .@"settings.tag", "invalid decoy tag" },
    .{ error.InvalidRuleFile, .@"settings.rule-file", "invalid rule file" },
    .{ error.InvalidDefinitionFile, .@"settings.definition-file", "invalid definition file" },
    .{ error.SequenceBeforeHeader, .@"input.sequence-before-header", "sequence before FASTA header" },
    .{ error.EmptyIdentifier, .@"input.empty-identifier", "empty FASTA identifier" },
    .{ error.InvalidIdentifierByte, .@"input.identifier-byte", "invalid FASTA identifier byte" },
    .{ error.InvalidDescriptionByte, .@"input.description-byte", "invalid FASTA description byte" },
    .{ error.InvalidSequenceByte, .@"input.sequence-byte", "invalid FASTA sequence byte" },
    .{ error.TaggedInput, .@"input.decoy-tag", "input record already carries a decoy tag" },
    .{ error.InputChangedDuringCheck, .@"input.changed", "an input changed between the check's two reads" },
    .{ error.ProteinTooHeavy, .@"input.protein-mass", "input too large" },
    .{ error.PeptideTooLong, .@"input.peptide-length", "a peptide is longer than 65,534 residues" },
    .{ error.TooManyRecords, .@"limit.records", "an input holds more than 2^32 - 1 records" },
    .{ error.RecordTooLarge, .@"limit.record-size", "input too large" },
    .{ error.SpaceTooLarge, .@"limit.space-size", "input too large" },
    .{ error.SortRecordTooLarge, .@"limit.sort-record", "input too large" },
    .{ error.OffsetTooLarge, .@"limit.offset", "input too large" },
    .{ error.CounterOverflow, .@"limit.count", "a count passed 2^64 - 1" },
    .{ error.Overflow, .@"limit.count", "a count passed 2^64 - 1" },
    .{ error.TooManyInputs, .@"limit.inputs", "too many inputs" },
    .{ error.TooManyTags, .@"limit.tags", "too many tags" },
    .{ error.TooManyModifications, .@"limit.modifications", "invalid modification" },
    .{ error.RuleFileTooLarge, .@"limit.file-size", "rule file is too large" },
    .{ error.DefinitionFileTooLarge, .@"limit.file-size", "definition file is too large" },
    .{ error.InputOpenFailed, .@"system.open", "cannot open FASTA input" },
    .{ error.RuleFileOpenFailed, .@"system.open", "cannot open rule file" },
    .{ error.DefinitionFileOpenFailed, .@"system.open", "cannot open definition file" },
    .{ error.ReadFailed, .@"system.read", "FASTA read failed" },
    .{ error.RuleFileReadFailed, .@"system.read", "rule file read failed" },
    .{ error.DefinitionFileReadFailed, .@"system.read", "definition file read failed" },
    .{ error.WriteFailed, .@"system.write", "output write failed" },
    .{ error.ReportWriteFailed, .@"system.write", "cannot write report" },
    .{ error.ScratchFailed, .@"system.scratch", "scratch directory failed" },
    .{ error.OutOfMemory, .@"system.memory", "out of memory" },
    .{ error.PlanMismatch, .@"internal.plan-mismatch", "internal error: the build differs from its plan" },
    .{ error.InvalidField, .@"internal.field", "invalid tabular output field" },
    .{ error.AlreadyPlanned, .@"internal.call-order", "internal error: a call out of order" },
    .{ error.EntrapmentBeforeBegin, .@"internal.call-order", "internal error: a call out of order" },
    .{ error.EntrapmentOutOfOrder, .@"internal.call-order", "internal error: a call out of order" },
    .{ error.TargetAfterFinish, .@"internal.call-order", "internal error: a call out of order" },
    .{ error.TargetSideAfterEntrapment, .@"internal.call-order", "internal error: a call out of order" },
    .{ error.GroupPastMemory, .@"internal.call-order", "internal error: a call out of order" },
};

// --- Failure ---

pub const Position = struct { line: u64, column: u64 };

pub const Text = struct {
    bytes: [CAPACITY]u8 = undefined,
    len: u8 = 0,
    truncated: bool = false,

    pub const CAPACITY = 128;

    pub fn init(given: []const u8) Text {
        const len = @min(given.len, CAPACITY);
        var result: Text = .{ .len = @intCast(len), .truncated = given.len > CAPACITY };
        @memcpy(result.bytes[0..len], given[0..len]);
        return result;
    }

    pub fn slice(self: *const Text) []const u8 {
        return self.bytes[0..self.len];
    }
};

pub const Failure = struct {
    path: ?[]const u8 = null,
    made: ?[20]u8 = null,
    value: ?[]const u8 = null,
    position: ?Position = null,
    byte: ?u8 = null,
    record: ?u64 = null,
    field: ?Text = null,
    message: ?[]const u8 = null,
    cause: ?anyerror = null,

    pub fn write(self: *const Failure, err: anyerror, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        const text = if (describe(err)) |described| described.text else @errorName(err);
        try writer.print("error: {s}", .{text});
        if (self.value) |value| try writer.print(": \"{f}\"", .{std.zig.fmtString(value)});
        try writer.writeByte('\n');
        if (self.path) |path| {
            try writer.print("  source: \"{f}", .{std.zig.fmtString(path)});
            if (self.made) |*name| try writer.print("{s}{s}", .{ if (path.len == 0 or path[path.len - 1] == '/') "" else "/", name });
            try writer.writeByte('"');
            if (self.position) |at| try writer.print(":{d}:{d}", .{ at.line, at.column });
            try writer.writeByte('\n');
        }
        if (self.byte) |byte| try writer.print("  byte: 0x{x:0>2}\n", .{byte});
        if (self.record) |record| try writer.print("  record: {d}\n", .{record});
        if (self.field) |*field| try writer.print("  field: \"{f}\"{s}\n", .{ std.zig.fmtString(field.slice()), if (field.truncated) " (truncated)" else "" });
        if (self.message) |message| try writer.print("  detail: {s}\n", .{message});
        if (self.cause) |cause| try writer.print("  cause: {s}\n", .{@errorName(cause)});
    }
};

// --- Tests ---

test "[unit] - [failures]: every code has a row, no error two, and each fault its exit status" {
    @setEvalBranchQuota(100_000);
    var used = std.EnumSet(Code){};
    inline for (ROWS, 0..) |row, index| {
        used.insert(row[1]);
        inline for (ROWS[0..index]) |earlier| {
            if (earlier[0] == row[0]) @compileError("two rows for one error: " ++ @errorName(row[0]));
        }
    }
    try std.testing.expectEqual(std.enums.values(Code).len, used.count());
    try std.testing.expectEqual(Fault.limit, Code.@"limit.inputs".fault());
    try std.testing.expectEqual(@as(u8, 1), exitStatus(Code.@"limit.tags".fault()));
    try std.testing.expectEqual(@as(u8, 2), exitStatus(Code.@"settings.choice".fault()));
    try std.testing.expectEqual(@as(u8, 2), exitStatus(Code.@"usage.stdin".fault()));
    try std.testing.expectEqual(@as(?Description, null), describe(error.MissingExecutableArgument));
}

test "[unit] - [failures]: a failure writes its text, then each fact it holds on its own line" {
    var buffer: [512]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    const full: Failure = .{
        .path = "in put.fa",
        .value = "x\"y",
        .position = .{ .line = 4, .column = 2 },
        .byte = 0x01,
        .record = 3,
        .field = Text.init("rule.after"),
        .message = "expects letters",
        .cause = error.FileNotFound,
    };
    try full.write(error.UnknownOption, &writer);
    try std.testing.expectEqualStrings(
        "error: unknown option: \"x\\\"y\"\n  source: \"in put.fa\":4:2\n  byte: 0x01\n  record: 3\n" ++
            "  field: \"rule.after\"\n  detail: expects letters\n  cause: FileNotFound\n",
        writer.buffered(),
    );

    for ([_][]const u8{ "/var/tmp", "/var/tmp/" }) |parent| {
        writer = std.Io.Writer.fixed(&buffer);
        const scratch: Failure = .{ .path = parent, .made = "zpx-0123456789abcdef".*, .cause = error.AccessDenied };
        try scratch.write(error.ScratchFailed, &writer);
        try std.testing.expectEqualStrings("error: scratch directory failed\n  source: \"/var/tmp/zpx-0123456789abcdef\"\n  cause: AccessDenied\n", writer.buffered());
    }

    writer = std.Io.Writer.fixed(&buffer);
    const long: Failure = .{ .field = Text.init("a" ** 130) };
    try long.write(error.MissingExecutableArgument, &writer);
    try std.testing.expectEqualStrings("error: MissingExecutableArgument\n  field: \"" ++ "a" ** 128 ++ "\" (truncated)\n", writer.buffered());
}

test "[unit] - [failures]: a failure is fixed memory, at most 256 bytes" {
    try std.testing.expect(@sizeOf(Failure) <= 256);
}
