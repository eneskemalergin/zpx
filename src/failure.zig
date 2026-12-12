//! Every failure a job or the command line can end with: what it is, where, and how it prints.
//!
//! - Catalog: a code, `fault.reason`, names one kind of problem; several errors may share one,
//!   each with its own text. The fault decides the exit status: 2 for argument syntax and
//!   settings, 1 for input, limits, the system, and zpx's own defects. Every error a command can
//!   return has one row, so no failure prints as a bare error name. A row's text is a template:
//!   `{name}` prints a fact of the failure, and `{PREFIX name}` prints the prefix and the fact
//!   only when the fact is known. A failure whose fix is known carries a hint, and zpx's own
//!   defects one that asks for a report.
//! - Failure: the facts of the one failure a job stops on, each filled once by the layer that
//!   knows it: the option, path, and value it was given, the reader's position and byte, the
//!   record it was on (counted from 0) and its identifier, a document's field, a message, a
//!   suggestion, and the system's cause. For a scratch failure the path is the parent given, and
//!   `made` the name of the directory zpx made in it. An option, a message, and a suggestion are
//!   static; a path and a value borrow from the request, which outlives the job; an identifier
//!   and a field are copied, at most 128 bytes each. A `Failure` takes at most 512 bytes, owned
//!   by the caller, and nothing in filling or writing it allocates.
//! - The line: `write` prints `zpx: [WHERE: ]FAULT error: WHAT [CODE]`, then `  hint: HOW` where a
//!   fix is known, in plain text. WHERE is the path, with `:LINE:COLUMN` when known, or for a fault
//!   other than usage the option and its value. A path or a value prints as given, quoted only when
//!   it is empty or holds a space, a quote, a backslash, a control byte, bytes that are not UTF-8,
//!   or for a path a colon, with `\"`, `\\`, and `\xNN` escapes; standard input prints as
//!   `(standard input)`. A record prints from 1 with its identifier, the first 64 bytes of a longer
//!   one followed by `...` and its length; a visible byte as its character, `'1'`, else as `0x01`;
//!   a system cause in words. `Suggestion` finds the name within two edits of one given, for
//!   `did you mean`.
//! - Report text: `ReportText` puts input text, an identifier or a path, into a JSON report as a
//!   string; text that is not UTF-8 takes the line's escapes, `\\` and `\xNN`, so the field
//!   stays a string and still names every byte.

const std = @import("std");

// --- Catalog ---

pub const Fault = enum { usage, settings, input, limit, system, internal };

pub const Code = enum {
    @"usage.unknown-command",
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
    @"usage.output",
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
    @"internal.undescribed",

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

pub const Description = struct { code: Code, template: []const u8 };

pub fn describe(err: anyerror) ?Description {
    inline for (ROWS) |row| {
        if (err == row[0]) return .{ .code = row[1], .template = row[2] };
    }
    return null;
}

const ROWS = [_]struct { anyerror, Code, []const u8 }{
    .{ error.UnknownCommand, .@"usage.unknown-command", "unknown command {value}" },
    .{ error.UnknownOption, .@"usage.unknown-option", "unknown option {value}{; suggestion}" },
    .{ error.MissingOptionValue, .@"usage.missing-value", "{value} needs a value" },
    .{ error.RepeatedOption, .@"usage.repeated-option", "{value} given twice" },
    .{ error.UnexpectedArgument, .@"usage.unexpected-argument", "unexpected argument {value}{; message}" },
    .{ error.MissingInput, .@"usage.missing-input", "no FASTA input given" },
    .{ error.MissingDigest, .@"usage.missing-rule", "no rule given; use --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES; without an enzyme, use --specificity none" },
    .{ error.MissingDecoyRule, .@"usage.missing-rule", "{option}{ value} needs a rule" },
    .{ error.EntrapmentWithoutRule, .@"usage.missing-rule", "--entrapment-copies needs the rule of the search, such as --digest trypsin; for a search without an enzyme, use --digest no-cleavage" },
    .{ error.MissingMode, .@"usage.mode", "choose one of --list, --explain, or --mass" },
    .{ error.MissingRulesMode, .@"usage.mode", "choose one of --list, --explain, or --compare" },
    .{ error.ConflictingModes, .@"usage.mode", "{option} and {value} given together; choose one" },
    .{ error.MissingComparedRules, .@"usage.mode", "--compare takes two rules, then INPUT" },
    .{ error.MassOptionsWithoutMass, .@"usage.needs", "{option} needs --mass" },
    .{ error.EntrapmentTagWithoutCopies, .@"usage.needs", "--entrapment-tag needs --entrapment-copies" },
    .{ error.OverlapWithoutReport, .@"usage.needs", "--overlap needs --report" },
    .{ error.MzpithosWithoutOutput, .@"usage.needs", "--format mzpithos needs --output" },
    .{ error.DecoyTagWithoutDefinition, .@"usage.needs", "--decoy-tag needs --definition" },
    .{ error.VariableWithoutLimit, .@"usage.needs", "--variable needs --max-variable" },
    .{ error.LimitWithoutVariable, .@"usage.needs", "--max-variable needs --variable" },
    .{ error.SeedWithoutShuffle, .@"usage.not-applicable", "--seed applies only to --method shuffle and entrapment" },
    .{ error.InitiatorNotKept, .@"usage.not-applicable", "--keep-initiator applies only to reverse and shuffle{; got value}" },
    .{ error.UnexpectedDecoyRule, .@"usage.not-applicable", "--method {value} takes no rule{; got option}" },
    .{ error.SettingsWithExplain, .@"usage.not-applicable", "--explain takes a rule alone, or a definition file" },
    .{ error.DecoyInputWithDecoys, .@"usage.not-applicable", "--decoy-input needs --decoys none" },
    .{ error.OutputWithoutMzpithos, .@"usage.not-applicable", "--output applies only to --format mzpithos" },
    .{ error.ConflictingProfileRule, .@"usage.conflict", "{option} and {value} given together; choose one rule" },
    .{ error.ConflictingDefinition, .@"usage.conflict", "{option} given with --definition; the file states the settings" },
    .{ error.StatedInDefinition, .@"usage.conflict", "{option} given, and the definition file states it" },
    .{ error.ConflictingDecoySettings, .@"usage.conflict", "the decoy method and entrapment name different rules or seeds" },
    .{ error.RepeatedStandardInput, .@"usage.stdin", "standard input (-) given for two inputs" },
    .{ error.OutputNotRegularFile, .@"usage.output", "--output needs a regular file or a path that names nothing yet{; got value}" },
    .{ error.OutputIsInput, .@"usage.output", "{option} is {value}, a file this job reads" },
    .{ error.InvalidChoice, .@"settings.choice", "{message}" },
    .{ error.InvalidValue, .@"settings.number", "expected a non-negative integer" },
    .{ error.InvalidVariableLimit, .@"settings.range", "expected 0 to 5" },
    .{ error.InvalidEntrapmentCopies, .@"settings.range", "expected 1 to 16" },
    .{ error.InvalidLength, .@"settings.length", "{message}" },
    .{ error.NonSpecificWithoutMaximum, .@"settings.length", "a set without an enzyme needs a longest peptide, such as --length 8:12 for HLA class I or 12:25 for class II" },
    .{ error.LengthAboveLimit, .@"settings.length", "peptidoforms and the search space hold peptides of at most 65,534 residues" },
    .{ error.InvalidDaltons, .@"settings.mass-text", "expected daltons, with at most nine decimals" },
    .{ error.InvalidMass, .@"settings.mass-text", "expected MIN:MAX in daltons, with at most nine decimals" },
    .{ error.InvertedMass, .@"settings.mass-range", "{message}" },
    .{ error.UnknownProfile, .@"settings.profile", "no profile has this name{; suggestion}" },
    .{ error.EmptyCustomRule, .@"settings.residues", "a custom rule needs --cut-after or --cut-before" },
    .{ error.InvalidRuleResidue, .@"settings.residues", "{byte} is no residue; residues are A to Z" },
    .{ error.RuleTooLong, .@"settings.residues", "a residue set holds at most 26 letters" },
    .{ error.ConflictingRuleDirections, .@"settings.residues", "--cut-after and --cut-before given together; a custom rule cuts on one side" },
    .{ error.RuleWithoutCleavageSide, .@"settings.cleavage-side", "needs a rule whose cuts sit on one side" },
    .{ error.SameRuleNames, .@"settings.same-rule", "both compared rules are named {identifier}" },
    .{ error.MissedWithNonSpecific, .@"settings.missed", "missed cleavages do not apply to --specificity none" },
    .{ error.InvalidModification, .@"settings.modification", "expected [TERM]@POSITIONS, such as [Oxidation]@M" },
    .{ error.RepeatedPosition, .@"settings.modification", "names one position twice" },
    .{ error.InvalidCap, .@"settings.modification", "a cap ^N takes 1 to 5" },
    .{ error.InvalidDelta, .@"settings.modification", "a mass delta takes at most nine decimals" },
    .{ error.DeltaTooLarge, .@"settings.modification", "a mass delta lies within 576,460,752 Da of zero" },
    .{ error.InvalidAccession, .@"settings.modification", "UNIMOD: takes an accession number, such as UNIMOD:35" },
    .{ error.InvalidComposition, .@"settings.formula", "expected elements with counts, such as Formula:C2H3NO" },
    .{ error.UnknownModification, .@"settings.unknown-modification", "no Unimod record has this name{; suggestion}" },
    .{ error.RepeatedModification, .@"settings.repeated-modification", "declared twice; one declaration lists every site, as in [Phospho]@S,T,Y" },
    .{ error.ConflictingFixedModifications, .@"settings.fixed-clash", "a position already carries another fixed modification" },
    .{ error.CappedFixedModification, .@"settings.fixed-cap", "a fixed modification takes no cap" },
    .{ error.OutsideUnimodSites, .@"settings.outside-sites", "Unimod lists no such site for it, and --strict-sites is on" },
    .{ error.ResidueWithoutMass, .@"settings.weightless", "leaves a residue weighing zero or less" },
    .{ error.FixedModsWithoutMass, .@"settings.needs-mass", "a fixed modification changes span output only with --mass" },
    .{ error.ModificationsNeedForms, .@"settings.needs-forms", "variable and terminal modifications need --format forms or count" },
    .{ error.IlMassMismatch, .@"settings.il-mass", "I and L weigh differently after the fixed modifications" },
    .{ error.InvalidTag, .@"settings.tag", "a tag is 1 to 64 bytes, with no space or control byte" },
    .{ error.InvalidRuleFile, .@"settings.rule-file", "{field}{: message}{invalid JSON: cause}" },
    .{ error.InvalidDefinitionFile, .@"settings.definition-file", "{field}{: message}{invalid JSON: cause}" },
    .{ error.SequenceBeforeHeader, .@"input.sequence-before-header", "sequence before the first header" },
    .{ error.EmptyIdentifier, .@"input.empty-identifier", "{record} has an empty identifier" },
    .{ error.InvalidIdentifierByte, .@"input.identifier-byte", "identifier byte {byte}{, in record}" },
    .{ error.InvalidDescriptionByte, .@"input.description-byte", "description byte {byte}{, in record}" },
    .{ error.InvalidSequenceByte, .@"input.sequence-byte", "byte {byte} is not a residue{, in record}" },
    .{ error.TaggedInput, .@"input.decoy-tag", "{record} already carries the decoy tag {value}" },
    .{ error.InputChangedDuringCheck, .@"input.changed", "the file changed between check's two reads" },
    .{ error.ProteinTooHeavy, .@"input.protein-mass", "{record} weighs more than 2^64 nanodaltons" },
    .{ error.PeptideTooLong, .@"input.peptide-length", "{record} holds a peptide longer than 65,534 residues" },
    .{ error.TooManyRecords, .@"limit.records", "more than 4,294,967,295 records" },
    .{ error.RecordTooLarge, .@"limit.record-size", "{record} is too long to hold" },
    .{ error.SpaceTooLarge, .@"limit.space-size", "the space holds more than 4,294,967,295 proteins" },
    .{ error.SpaceFileTooLarge, .@"limit.space-size", "the search-space file holds more than 4,294,967,295 peptides, repeated occurrences, or forms of one peptide" },
    .{ error.SortRecordTooLarge, .@"limit.sort-record", "a sort record past 4 GiB" },
    .{ error.OffsetTooLarge, .@"limit.offset", "a record offset or number too large to hold" },
    .{ error.CounterOverflow, .@"limit.count", "a count passed 2^64 - 1" },
    .{ error.Overflow, .@"limit.count", "a count passed 2^64 - 1" },
    .{ error.TooManyInputs, .@"limit.inputs", "more than 64 inputs given" },
    .{ error.TooManyTags, .@"limit.tags", "more than 16 tags given" },
    .{ error.TooManyModifications, .@"limit.modifications", "more than 32 fixed or 32 variable modifications declared" },
    .{ error.ModificationTextTooLong, .@"limit.modifications", "the declarations hold more than 4,096 bytes of text" },
    .{ error.RuleFileTooLarge, .@"limit.file-size", "a rule file holds at most 1 MiB" },
    .{ error.DefinitionFileTooLarge, .@"limit.file-size", "a definition file holds at most 1 MiB" },
    .{ error.InputOpenFailed, .@"system.open", "cannot open{: cause}" },
    .{ error.RuleFileOpenFailed, .@"system.open", "cannot open{: cause}" },
    .{ error.DefinitionFileOpenFailed, .@"system.open", "cannot open{: cause}" },
    .{ error.ReadFailed, .@"system.read", "read failed{: cause}" },
    .{ error.RuleFileReadFailed, .@"system.read", "read failed{: cause}" },
    .{ error.DefinitionFileReadFailed, .@"system.read", "read failed{: cause}" },
    .{ error.WriteFailed, .@"system.write", "cannot write the output{: cause}" },
    .{ error.ReportWriteFailed, .@"system.write", "cannot write the report{: cause}" },
    .{ error.ScratchFailed, .@"system.scratch", "{message}{: cause}" },
    .{ error.OutOfMemory, .@"system.memory", "out of memory" },
    .{ error.PlanMismatch, .@"internal.plan-mismatch", "the search space build differs from its plan" },
    .{ error.InvalidField, .@"internal.field", "a table field held a tab or control byte" },
    .{ error.AlreadyPlanned, .@"internal.call-order", "the library was called out of order" },
    .{ error.EntrapmentBeforeBegin, .@"internal.call-order", "the library was called out of order" },
    .{ error.EntrapmentOutOfOrder, .@"internal.call-order", "the library was called out of order" },
    .{ error.TargetAfterFinish, .@"internal.call-order", "the library was called out of order" },
    .{ error.TargetSideAfterEntrapment, .@"internal.call-order", "the library was called out of order" },
    .{ error.GroupPastMemory, .@"internal.call-order", "the library was called out of order" },
};

// --- Failure ---

pub const Position = struct { line: u64, column: u64 };

pub const Text = struct {
    bytes: [CAPACITY]u8 = undefined,
    len: u8 = 0,
    truncated: bool = false,
    full_len: u32 = 0,

    const CAPACITY = 128;

    pub fn init(given: []const u8) Text {
        const len = @min(given.len, CAPACITY);
        var result: Text = .{ .len = @intCast(len), .truncated = given.len > CAPACITY, .full_len = std.math.cast(u32, given.len) orelse std.math.maxInt(u32) };
        @memcpy(result.bytes[0..len], given[0..len]);
        return result;
    }

    pub fn slice(self: *const Text) []const u8 {
        return self.bytes[0..self.len];
    }
};

pub const Failure = struct {
    option: ?[]const u8 = null,
    path: ?[]const u8 = null,
    made: ?[20]u8 = null,
    value: ?[]const u8 = null,
    position: ?Position = null,
    byte: ?u8 = null,
    record: ?u64 = null,
    identifier: ?Text = null,
    field: ?Text = null,
    message: ?[]const u8 = null,
    suggestion: ?[]const u8 = null,
    cause: ?anyerror = null,

    pub fn write(self: *const Failure, err: anyerror, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        const described = describe(err) orelse return writer.print("zpx: internal error: {s} [internal.undescribed]\n  hint: {s}\n", .{ @errorName(err), hint(.@"internal.undescribed").? });
        const fault = described.code.fault();
        try writer.writeAll("zpx: ");
        if (try self.writeWhere(fault, writer)) try writer.writeAll(": ");
        try writer.print("{s} error: ", .{@tagName(fault)});
        try self.writeWhat(described.template, writer);
        try writer.print(" [{s}]\n", .{@tagName(described.code)});
        if (hint(described.code)) |text| try writer.print("  hint: {s}\n", .{text});
    }

    fn writeWhere(self: *const Failure, fault: Fault, writer: *std.Io.Writer) std.Io.Writer.Error!bool {
        if (self.path) |path| {
            if (self.made) |*name| {
                const separator = if (path.len == 0 or path[path.len - 1] == '/') "" else "/";
                const quoted = needsQuotes(path, .path);
                if (quoted) try writer.writeByte('"');
                try writeEscaped(path, writer);
                try writer.print("{s}{s}", .{ separator, name });
                if (quoted) try writer.writeByte('"');
            } else {
                try writePath(path, writer);
            }
            if (self.position) |at| try writer.print(":{d}:{d}", .{ at.line, at.column });
            return true;
        }
        if (fault == .usage) return false;
        const option = self.option orelse return false;
        try writer.writeAll(option);
        if (self.value) |value| {
            try writer.writeByte(' ');
            try writeQuoted(value, .value, writer);
        }
        return true;
    }

    fn writeWhat(self: *const Failure, template: []const u8, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        var rest = template;
        while (std.mem.indexOfScalar(u8, rest, '{')) |open| {
            try writer.writeAll(rest[0..open]);
            const close = std.mem.indexOfScalarPos(u8, rest, open, '}').?;
            const inner = rest[open + 1 .. close];
            const space = std.mem.lastIndexOfScalar(u8, inner, ' ');
            const name = if (space) |at| inner[at + 1 ..] else inner;
            const prefix = if (space) |at| inner[0 .. at + 1] else "";
            try self.writeFact(name, prefix, writer);
            rest = rest[close + 1 ..];
        }
        try writer.writeAll(rest);
    }

    fn writeFact(self: *const Failure, name: []const u8, prefix: []const u8, writer: *std.Io.Writer) std.Io.Writer.Error!void {
        if (std.mem.eql(u8, name, "record")) {
            const record = self.record orelse {
                if (prefix.len == 0) try writer.writeAll("a record");
                return;
            };
            try writer.print("{s}record {d}", .{ prefix, record + 1 });
            const identifier = self.identifier orelse return;
            if (identifier.len == 0) return;
            try writer.writeAll(" (");
            var cut: usize = @min(identifier.len, IDENTIFIER_SHOWN);
            while (cut > 0 and cut < identifier.len and identifier.bytes[cut] & 0xc0 == 0x80) cut -= 1;
            const shown = identifier.slice()[0..cut];
            try writeEscaped(shown, writer);
            if (identifier.full_len > shown.len) {
                try writer.writeAll("...; ");
                try writeCount(identifier.full_len, writer);
                try writer.writeAll(" bytes");
            }
            return writer.writeByte(')');
        }
        if (std.mem.eql(u8, name, "identifier")) {
            const identifier = self.identifier orelse return;
            try writer.writeAll(prefix);
            return writeEscaped(identifier.slice(), writer);
        }
        if (std.mem.eql(u8, name, "value")) {
            const value = self.value orelse return;
            try writer.writeAll(prefix);
            return writeQuoted(value, .value, writer);
        }
        if (std.mem.eql(u8, name, "option")) {
            const option = self.option orelse return;
            return writer.print("{s}{s}", .{ prefix, option });
        }
        if (std.mem.eql(u8, name, "byte")) {
            const byte = self.byte orelse return;
            try writer.writeAll(prefix);
            if (byte > ' ' and byte < 0x7f) return writer.print("'{c}'", .{byte});
            return writer.print("0x{x:0>2}", .{byte});
        }
        if (std.mem.eql(u8, name, "field")) {
            const field = self.field orelse return;
            try writer.print("{s}\"", .{prefix});
            try writeEscaped(field.slice(), writer);
            return writer.writeAll(if (field.truncated) "...\"" else "\"");
        }
        if (std.mem.eql(u8, name, "message")) {
            const message = self.message orelse return;
            return writer.print("{s}{s}", .{ prefix, message });
        }
        if (std.mem.eql(u8, name, "suggestion")) {
            const suggestion = self.suggestion orelse return;
            return writer.print("{s}did you mean {s}?", .{ prefix, suggestion });
        }
        if (std.mem.eql(u8, name, "cause")) {
            const cause = self.cause orelse return;
            try writer.writeAll(prefix);
            return writeCause(cause, writer);
        }
        unreachable;
    }
};

const IDENTIFIER_SHOWN = 64;

fn hint(code: Code) ?[]const u8 {
    return switch (code) {
        .@"input.decoy-tag" => "pass --tagged pass, or give its decoys with --decoy-input",
        .@"input.changed" => "do not write to an input while check runs",
        .@"input.peptide-length" => "bound the peptide length, such as --length 7:50",
        .@"system.scratch" => "set TMPDIR to another disk, or pass --in-memory",
        .@"internal.plan-mismatch", .@"internal.field", .@"internal.call-order", .@"internal.undescribed" => "this is a zpx bug; please report it with `zpx --version` and the command",
        else => null,
    };
}

const Quoting = enum { path, value };

fn needsQuotes(text: []const u8, kind: Quoting) bool {
    if (text.len == 0 or !std.unicode.utf8ValidateSlice(text)) return true;
    for (text) |byte| {
        if (byte <= ' ' or byte == 0x7f or byte == '"' or byte == '\\' or (byte == ':' and kind == .path)) return true;
    }
    return false;
}

pub fn writePath(path: []const u8, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    if (std.mem.eql(u8, path, "-")) return writer.writeAll("(standard input)");
    try writeQuoted(path, .path, writer);
}

fn writeQuoted(text: []const u8, kind: Quoting, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    if (!needsQuotes(text, kind)) return writer.writeAll(text);
    try writer.writeByte('"');
    try writeEscaped(text, writer);
    try writer.writeByte('"');
}

fn writeEscaped(text: []const u8, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    const valid = std.unicode.utf8ValidateSlice(text);
    for (text) |byte| {
        if (byte == '"' or byte == '\\') {
            try writer.print("\\{c}", .{byte});
        } else if (byte < ' ' or byte == 0x7f or (byte >= 0x80 and !valid)) {
            try writer.print("\\x{x:0>2}", .{byte});
        } else {
            try writer.writeByte(byte);
        }
    }
}

pub const ReportText = struct {
    bytes: []const u8,

    pub fn jsonStringify(self: ReportText, jw: anytype) !void {
        if (std.unicode.utf8ValidateSlice(self.bytes)) return jw.write(self.bytes);
        try jw.beginWriteRaw();
        try jw.writer.writeByte('"');
        for (self.bytes) |byte| switch (byte) {
            '"' => try jw.writer.writeAll("\\\""),
            '\\' => try jw.writer.writeAll("\\\\\\\\"),
            ' '...'!', '#'...'[', ']'...'~' => try jw.writer.writeByte(byte),
            else => try jw.writer.print("\\\\x{x:0>2}", .{byte}),
        };
        try jw.writer.writeByte('"');
        jw.endWriteRaw();
    }
};

fn writeCount(count: u64, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    var digits: [20]u8 = undefined;
    const text = std.fmt.bufPrint(&digits, "{d}", .{count}) catch unreachable;
    for (text, 0..) |digit, index| {
        if (index > 0 and (text.len - index) % 3 == 0) try writer.writeByte(',');
        try writer.writeByte(digit);
    }
}

const CAUSES = [_]struct { anyerror, []const u8 }{
    .{ error.FileNotFound, "no such file" },
    .{ error.IsDir, "is a directory" },
    .{ error.NotDir, "not a directory" },
    .{ error.AccessDenied, "permission denied" },
    .{ error.PermissionDenied, "permission denied" },
    .{ error.NoSpaceLeft, "no space left on device" },
    .{ error.InputOutput, "input/output error" },
    .{ error.ChecksumMismatch, "the data read back is not the data written" },
    .{ error.ReadOnlyFileSystem, "read-only file system" },
    .{ error.DiskQuota, "disk quota exceeded" },
    .{ error.FileTooBig, "file too large" },
    .{ error.NameTooLong, "name too long" },
    .{ error.SymLinkLoop, "too many symbolic links" },
    .{ error.BrokenPipe, "broken pipe" },
};

fn writeCause(cause: anyerror, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    for (CAUSES) |known| {
        if (cause == known[0]) return writer.writeAll(known[1]);
    }
    for (@errorName(cause), 0..) |letter, index| {
        if (std.ascii.isUpper(letter) and index > 0) try writer.writeByte(' ');
        try writer.writeByte(std.ascii.toLower(letter));
    }
}

pub const Suggestion = struct {
    given: []const u8,
    best: ?[]const u8 = null,
    distance: usize = MAX_EDITS + 1,

    const MAX_EDITS = 2;

    pub fn consider(self: *Suggestion, name: []const u8) void {
        const found = editDistance(self.given, name, self.distance - 1) orelse return;
        if (found == 0) return;
        self.best = name;
        self.distance = found;
    }

    fn editDistance(a: []const u8, b: []const u8, bound: usize) ?usize {
        if (b.len >= MAX_NAME_BYTES or a.len >= MAX_NAME_BYTES) return null;
        if ((if (a.len > b.len) a.len - b.len else b.len - a.len) > bound) return null;
        var previous: [MAX_NAME_BYTES]usize = undefined;
        var current: [MAX_NAME_BYTES]usize = undefined;
        for (0..b.len + 1) |column| previous[column] = column;
        for (a, 1..) |from, row| {
            current[0] = row;
            var smallest = current[0];
            for (b, 1..) |to, column| {
                const replaced = previous[column - 1] + @intFromBool(from != to);
                current[column] = @min(replaced, @min(previous[column], current[column - 1]) + 1);
                smallest = @min(smallest, current[column]);
            }
            if (smallest > bound) return null;
            @memcpy(previous[0 .. b.len + 1], current[0 .. b.len + 1]);
        }
        return if (previous[b.len] <= bound) previous[b.len] else null;
    }

    const MAX_NAME_BYTES = 64;
};

// --- Tests ---

test "[unit] - [failures]: every code has a row, no error two, and each fault its exit status" {
    @setEvalBranchQuota(100_000);
    var used = std.EnumSet(Code){};
    used.insert(.@"internal.undescribed");
    inline for (ROWS, 0..) |row, index| {
        used.insert(row[1]);
        inline for (ROWS[0..index]) |earlier| {
            if (earlier[0] == row[0]) @compileError("two rows for one error: " ++ @errorName(row[0]));
        }
    }
    try std.testing.expectEqual(std.enums.values(Code).len, used.count());
    try std.testing.expectEqual(Fault.limit, Code.@"limit.inputs".fault());
    try std.testing.expectEqual(@as(u8, 1), exitStatus(Code.@"limit.tags".fault()));
    try std.testing.expectEqual(@as(u8, 1), exitStatus(Code.@"input.sequence-byte".fault()));
    try std.testing.expectEqual(@as(u8, 1), exitStatus(Code.@"system.open".fault()));
    try std.testing.expectEqual(@as(u8, 2), exitStatus(Code.@"settings.choice".fault()));
    try std.testing.expectEqual(@as(u8, 2), exitStatus(Code.@"usage.stdin".fault()));
    try std.testing.expectEqual(@as(u8, 1), exitStatus(Code.@"internal.field".fault()));
}

test "[unit] - [failures]: a failure writes one line, where, its fault, what, and its code, then its hint" {
    var buffer: [512]u8 = undefined;
    const Case = struct { failure: Failure, err: anyerror, line: []const u8 };
    const cases = [_]Case{
        .{ .failure = .{ .path = "bad.fa", .position = .{ .line = 4, .column = 4 }, .byte = '1', .record = 1, .identifier = Text.init("P2") }, .err = error.InvalidSequenceByte, .line = "zpx: bad.fa:4:4: input error: byte '1' is not a residue, in record 2 (P2) [input.sequence-byte]\n" },
        .{ .failure = .{ .path = "run 2/x y.fa", .position = .{ .line = 7, .column = 4 }, .byte = 0x01, .record = 2, .identifier = Text.init("P\x01Q") }, .err = error.InvalidIdentifierByte, .line = "zpx: \"run 2/x y.fa\":7:4: input error: identifier byte 0x01, in record 3 (P\\x01Q) [input.identifier-byte]\n" },
        .{ .failure = .{ .path = "-", .position = .{ .line = 1, .column = 1 } }, .err = error.SequenceBeforeHeader, .line = "zpx: (standard input):1:1: input error: sequence before the first header [input.sequence-before-header]\n" },
        .{ .failure = .{ .path = "a\x01b.fa", .cause = error.FileNotFound }, .err = error.InputOpenFailed, .line = "zpx: \"a\\x01b.fa\": system error: cannot open: no such file [system.open]\n" },
        .{ .failure = .{ .path = "a:b.fa", .cause = error.FileNotFound }, .err = error.InputOpenFailed, .line = "zpx: \"a:b.fa\": system error: cannot open: no such file [system.open]\n" },
        .{ .failure = .{ .path = "custom.json", .position = .{ .line = 3, .column = 14 }, .field = Text.init("k" ** 130), .message = "expected pockets, context, or no_cleavage" }, .err = error.InvalidRuleFile, .line = "zpx: custom.json:3:14: settings error: \"" ++ "k" ** 128 ++ "...\": expected pockets, context, or no_cleavage [settings.rule-file]\n" },
        .{ .failure = .{ .path = "tagged.fa", .record = 0, .identifier = Text.init("rev_P1"), .value = "rev_" }, .err = error.TaggedInput, .line = "zpx: tagged.fa: input error: record 1 (rev_P1) already carries the decoy tag rev_ [input.decoy-tag]\n  hint: pass --tagged pass, or give its decoys with --decoy-input\n" },
        .{ .failure = .{ .path = "big.fa", .record = 1, .identifier = Text.init("A" ** 70) }, .err = error.RecordTooLarge, .line = "zpx: big.fa: limit error: record 2 (" ++ "A" ** 64 ++ "...; 70 bytes) is too long to hold [limit.record-size]\n" },
        .{ .failure = .{ .option = "--format", .value = "bogus", .message = "expected tsv, fasta, count, or forms" }, .err = error.InvalidChoice, .line = "zpx: --format bogus: settings error: expected tsv, fasta, count, or forms [settings.choice]\n" },
        .{ .failure = .{ .option = "--tag", .value = "rev P" }, .err = error.InvalidTag, .line = "zpx: --tag \"rev P\": settings error: a tag is 1 to 64 bytes, with no space or control byte [settings.tag]\n" },
        .{ .failure = .{ .value = "--digets", .suggestion = "--digest" }, .err = error.UnknownOption, .line = "zpx: usage error: unknown option --digets; did you mean --digest? [usage.unknown-option]\n" },
        .{ .failure = .{ .path = "custom.json", .position = .{ .line = 3, .column = 14 }, .field = Text.init("kind"), .message = "expected pockets, context, or no_cleavage" }, .err = error.InvalidRuleFile, .line = "zpx: custom.json:3:14: settings error: \"kind\": expected pockets, context, or no_cleavage [settings.rule-file]\n" },
        .{ .failure = .{ .path = "custom.json", .position = .{ .line = 2, .column = 1 }, .cause = error.SyntaxError }, .err = error.InvalidRuleFile, .line = "zpx: custom.json:2:1: settings error: invalid JSON: syntax error [settings.rule-file]\n" },
        .{ .failure = .{ .path = "/var/tmp", .made = "zpx-0123456789abcdef".*, .message = "scratch failed", .cause = error.NoSpaceLeft }, .err = error.ScratchFailed, .line = "zpx: /var/tmp/zpx-0123456789abcdef: system error: scratch failed: no space left on device [system.scratch]\n  hint: set TMPDIR to another disk, or pass --in-memory\n" },
        .{ .failure = .{ .cause = error.ConnectionResetByPeer }, .err = error.WriteFailed, .line = "zpx: system error: cannot write the output: connection reset by peer [system.write]\n" },
        .{ .failure = .{}, .err = error.PlanMismatch, .line = "zpx: internal error: the search space build differs from its plan [internal.plan-mismatch]\n  hint: this is a zpx bug; please report it with `zpx --version` and the command\n" },
        .{ .failure = .{}, .err = error.MissingExecutableArgument, .line = "zpx: internal error: MissingExecutableArgument [internal.undescribed]\n  hint: this is a zpx bug; please report it with `zpx --version` and the command\n" },
        .{ .failure = .{ .path = "db.fa" }, .err = error.InputChangedDuringCheck, .line = "zpx: db.fa: input error: the file changed between check's two reads [input.changed]\n  hint: do not write to an input while check runs\n" },
        .{ .failure = .{ .path = "long.fa", .record = 4 }, .err = error.PeptideTooLong, .line = "zpx: long.fa: input error: record 5 holds a peptide longer than 65,534 residues [input.peptide-length]\n  hint: bound the peptide length, such as --length 7:50\n" },
        .{ .failure = .{ .path = "big.fa" }, .err = error.TooManyRecords, .line = "zpx: big.fa: limit error: more than 4,294,967,295 records [limit.records]\n" },
        .{ .failure = .{}, .err = error.SpaceTooLarge, .line = "zpx: limit error: the space holds more than 4,294,967,295 proteins [limit.space-size]\n" },
        .{ .failure = .{}, .err = error.SortRecordTooLarge, .line = "zpx: limit error: a sort record past 4 GiB [limit.sort-record]\n" },
        .{ .failure = .{ .path = "in.fa" }, .err = error.OffsetTooLarge, .line = "zpx: in.fa: limit error: a record offset or number too large to hold [limit.offset]\n" },
        .{ .failure = .{}, .err = error.CounterOverflow, .line = "zpx: limit error: a count passed 2^64 - 1 [limit.count]\n" },
        .{ .failure = .{}, .err = error.ModificationTextTooLong, .line = "zpx: limit error: the declarations hold more than 4,096 bytes of text [limit.modifications]\n" },
        .{ .failure = .{}, .err = error.DeltaTooLarge, .line = "zpx: settings error: a mass delta lies within 576,460,752 Da of zero [settings.modification]\n" },
        .{ .failure = .{}, .err = error.OutOfMemory, .line = "zpx: system error: out of memory [system.memory]\n" },
        .{ .failure = .{}, .err = error.InvalidField, .line = "zpx: internal error: a table field held a tab or control byte [internal.field]\n  hint: this is a zpx bug; please report it with `zpx --version` and the command\n" },
        .{ .failure = .{}, .err = error.AlreadyPlanned, .line = "zpx: internal error: the library was called out of order [internal.call-order]\n  hint: this is a zpx bug; please report it with `zpx --version` and the command\n" },
    };
    for (cases) |case| {
        var writer = std.Io.Writer.fixed(&buffer);
        try case.failure.write(case.err, &writer);
        try std.testing.expectEqualStrings(case.line, writer.buffered());
    }
}

test "[unit] - [failures]: a suggestion is the nearest other name within two edits, and none past them" {
    const names = [_][]const u8{ "--digest", "--definition", "--missed", "trypsin", "lys-c" };
    for ([_][2]?[]const u8{ .{ "--digets", "--digest" }, .{ "--misssed", "--missed" }, .{ "Trypsin", "trypsin" }, .{ "trypsine", "trypsin" }, .{ "--bogus", null }, .{ "lysc", "lys-c" }, .{ "ly", null }, .{ "trypsin", null } }) |case| {
        var suggestion: Suggestion = .{ .given = case[0].? };
        for (names) |name| suggestion.consider(name);
        if (case[1]) |wanted| try std.testing.expectEqualStrings(wanted, suggestion.best.?) else try std.testing.expect(suggestion.best == null);
    }
}

test "[unit] - [failures]: a failure fits in 512 bytes" {
    try std.testing.expect(@sizeOf(Failure) <= 512);
}
