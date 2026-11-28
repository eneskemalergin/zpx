//! Every failure a job or the command line can end with: its code, the fault it is, and its text.
//!
//! A code, `fault.reason`, names one kind of problem; several errors may share one, each with its
//! own text. The fault decides the exit status: 2 for argument syntax and settings, 1 for input,
//! limits, the system, and zpx's own defects. Every error a command can return has one row, so no
//! failure prints as a bare error name.

const std = @import("std");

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
