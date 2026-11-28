//! The `zpx` command: one invocation runs one job, and `main` turns its outcome into output and
//! an exit status.
//!
//! - Dispatch: `main` makes buffered writers for standard output (64 KiB, written at the file's
//!   current offset) and standard error, takes the scratch parent from `TMPDIR` (`/var/tmp` when
//!   it is unset or empty), runs the command the first argument names, prints the
//!   failure a job stopped on, and exits: 0 success, 1 failure, 2 usage error, 3 when `check`
//!   logs a problem, 141 when the reader closes standard output early. The library's catalog
//!   (`zpx.failure`) gives each error its text and its status.
//! - Arguments: the argument cursor, the exit statuses, and one parser. A command states its
//!   grammar as a table: each option's name, how its value parses (a flag, text, a number, one
//!   of an enum's names, daltons, a range), and the field it fills, and its positional; `parse`
//!   walks the arguments once against it and names the argument of any syntax error.
//! - Shared options: what every command shares: the scratch place on disk or in memory, the
//!   rule, role, and set option tables, and reading rule and definition files, whose place and
//!   position a failure names.
//! - One part per command, `zpx digest`, `rules`, `decoy`, `check`, `mods`, and `space`: each
//!   parses its arguments into its job's library call and writes what the job returns. `check`
//!   reads its inputs leniently; `space` writes the table, its counts, or its plan.

const std = @import("std");

const zpx = @import("zpx");
const Failure = zpx.failure.Failure;

// --- Dispatch ---

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    var cursor = cli.Args.init(args);
    _ = cursor.next() orelse return error.MissingExecutableArgument;

    var stdout_buffer: [64 * 1024]u8 = undefined;
    var stdout_writer = std.Io.File.stdout().writerStreaming(init.io, &stdout_buffer);

    var stderr_buffer: [4096]u8 = undefined;
    var stderr_writer = std.Io.File.stderr().writerStreaming(init.io, &stderr_buffer);

    var exit_code = try dispatch(
        init.gpa,
        init.io,
        &cursor,
        scratchParent(init.environ_map.get("TMPDIR")),
        &stdout_writer.interface,
        &stderr_writer.interface,
    );
    const flushed = if (stdout_writer.interface.flush()) true else |_| false;
    if (stdout_writer.err) |err| if (err == error.BrokenPipe) std.process.exit(@intFromEnum(cli.Status.closed));
    if (!flushed) {
        if (exit_code == .success) {
            (Failure{}).write(error.WriteFailed, &stderr_writer.interface) catch {};
        }
        exit_code = .failure;
    }
    stderr_writer.interface.flush() catch {
        exit_code = .failure;
    };

    if (exit_code != .success) std.process.exit(@intFromEnum(exit_code));
}

const USAGE_TEXT =
    "Usage: zpx COMMAND [OPTIONS]\n" ++
    "       zpx --help | --version\n" ++
    "\n" ++
    "Turns protein FASTA into exactly defined peptide sets.\n" ++
    "\n" ++
    "Commands:\n" ++
    "  digest   digest proteins into peptides or peptidoforms under one rule and its limits\n" ++
    "  rules    list the cleavage rules, explain one, or compare two on a database\n" ++
    "  decoy    write a target-decoy protein database, with entrapment proteins and a report\n" ++
    "  check    report a database's records, residues, malformed records, duplicates, and decoy tags\n" ++
    "  mods     look up Unimod modifications by name, accession, or mass\n" ++
    "  space    build the target-decoy search space of one set definition\n" ++
    "\n" ++
    "Run zpx COMMAND --help for its options.\n" ++
    "Exit status: 0 success, 1 failure, 2 usage error, 3 when check finds malformed records, 141 when the reader closes the output early.\n";

fn scratchParent(tmpdir: ?[]const u8) []const u8 {
    const directory = tmpdir orelse return "/var/tmp";
    return if (directory.len > 0) directory else "/var/tmp";
}

fn dispatch(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    scratch_parent: []const u8,
    stdout: *std.Io.Writer,
    stderr: *std.Io.Writer,
) !cli.Status {
    const first = args.next() orelse {
        try stdout.writeAll(USAGE_TEXT);
        return .success;
    };

    const help = std.mem.eql(u8, first, "--help");
    if (help or std.mem.eql(u8, first, "--version")) {
        if (args.next()) |extra| {
            try stderr.print("error: unexpected argument: {s}\n{s}", .{ extra, USAGE_TEXT });
            return .usage;
        }
        if (help) try stdout.writeAll(USAGE_TEXT) else try stdout.print("{f}\n", .{zpx.version});
        return .success;
    }

    inline for (COMMANDS) |entry| {
        if (std.mem.eql(u8, first, entry[0])) {
            var failure: Failure = .{};
            const spills = @typeInfo(@TypeOf(entry[1])).@"fn".params.len == 6;
            const outcome = (if (spills) entry[1](allocator, io, args, scratch_parent, stdout, &failure) else entry[1](allocator, io, args, stdout, &failure)) catch |err| {
                if (failure.value == null and cli.namesArgument(err)) failure.value = args.last;
                try failure.write(err, stderr);
                return exitStatus(err);
            };
            return if (@TypeOf(outcome) == bool and !outcome) .findings else .success;
        }
    }

    const what = if (first.len > 0 and first[0] == '-') "option" else "command";
    try stderr.print("error: unknown {s}: {s}\n{s}", .{ what, first, USAGE_TEXT });
    return .usage;
}

const COMMANDS = .{
    .{ "digest", digest_command.run },
    .{ "rules", rules_command.run },
    .{ "decoy", decoy_command.run },
    .{ "check", check_command.run },
    .{ "mods", mods_command.run },
    .{ "space", space_command.run },
};

fn exitStatus(err: anyerror) cli.Status {
    const described = zpx.failure.describe(err) orelse return .failure;
    return if (zpx.failure.exitStatus(described.code.fault()) == 2) .usage else .failure;
}

// --- Arguments ---

pub const cli = struct {
    const definition = zpx.definition;
    const fasta = zpx.fasta;
    const mass = zpx.mass;
    const mods = zpx.mods;

    pub const Status = enum(u8) {
        success = 0,
        failure = 1,
        usage = 2,
        findings = 3,
        closed = 141,
    };

    pub const Error = error{
        MissingOptionValue,
        UnexpectedArgument,
    };

    pub fn namesArgument(err: anyerror) bool {
        return err == error.UnknownOption or err == error.UnexpectedArgument or err == error.RepeatedOption or err == error.MissingOptionValue;
    }

    pub const Args = struct {
        values: []const []const u8,
        index: usize = 0,
        last: ?[]const u8 = null,

        pub fn init(values: []const []const u8) Args {
            return .{ .values = values };
        }

        pub fn next(self: *Args) ?[]const u8 {
            if (self.index == self.values.len) return null;
            const value = self.values[self.index];
            self.index += 1;
            self.last = value;
            return value;
        }

        pub fn peek(self: *const Args) ?[]const u8 {
            if (self.index == self.values.len) return null;
            return self.values[self.index];
        }

        pub fn requireValue(self: *Args) Error![]const u8 {
            return self.next() orelse error.MissingOptionValue;
        }

        pub fn help(self: *Args, writer: *std.Io.Writer, text: []const u8) !bool {
            const first = self.peek() orelse return false;
            if (!std.mem.eql(u8, first, "--help")) return false;
            _ = self.next();
            try self.requireEnd();
            try writer.writeAll(text);
            return true;
        }

        pub fn requireEnd(self: *Args) Error!void {
            if (self.next() != null) return error.UnexpectedArgument;
        }
    };

    pub const Value = union(enum) {
        flag,
        text,
        texts,
        number,
        choice: type,
        daltons,
        signed_daltons,
        length,
        mass,
        declaration: mods.Kind,
        input: fasta.Role,
    };

    pub const Option = struct { name: []const u8, value: Value, field: []const u8 };

    pub const Grammar = struct { options: []const Option, positional: ?Option = null, required: bool = false };

    pub fn within(comptime prefix: []const u8, comptime options: []const Option) [options.len]Option {
        var result: [options.len]Option = undefined;
        for (options, &result) |option, *out| {
            out.* = option;
            out.field = prefix ++ "." ++ option.field;
        }
        return result;
    }

    pub fn parse(comptime grammar: Grammar, allocator: std.mem.Allocator, args: *Args, request: anytype, failure: *Failure) !void {
        var positionals: usize = 0;
        while (args.next()) |arg| {
            if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
                if (!try takeOption(grammar.options, allocator, arg, args, request, failure)) {
                    failure.value = arg;
                    return error.UnknownOption;
                }
                continue;
            }
            const positional = grammar.positional orelse {
                failure.value = arg;
                return error.UnexpectedArgument;
            };
            const slot = fieldPtr(request, positional.field);
            switch (positional.value) {
                .text => {
                    if (slot.* != null) {
                        failure.value = arg;
                        return error.UnexpectedArgument;
                    }
                    slot.* = arg;
                },
                .input => |role| try slot.add(.{ .path = arg, .role = role }),
                else => comptime unreachable,
            }
            positionals += 1;
        }
        if (grammar.required and positionals == 0) return error.MissingInput;
    }

    fn takeOption(comptime options: []const Option, allocator: std.mem.Allocator, arg: []const u8, args: *Args, request: anytype, failure: *Failure) !bool {
        inline for (options) |option| {
            if (std.mem.eql(u8, arg, option.name)) {
                try take(option, allocator, args, fieldPtr(request, option.field), failure);
                return true;
            }
        }
        return false;
    }

    fn take(comptime option: Option, allocator: std.mem.Allocator, args: *Args, slot: anytype, failure: *Failure) !void {
        switch (option.value) {
            .flag => {
                if (slot.*) return repeated(option, failure);
                slot.* = true;
                return;
            },
            .texts => return slot.append(allocator, try valueOf(option, args, failure)),
            .declaration => |kind| return slot.append(allocator, .{ .kind = kind, .text = try valueOf(option, args, failure) }),
            .input => |role| return slot.add(.{ .path = try valueOf(option, args, failure), .role = role }),
            else => {},
        }
        if (slot.* != null) return repeated(option, failure);
        const text = try valueOf(option, args, failure);
        errdefer failure.* = .{ .option = option.name, .value = text, .message = comptime accepted(option.value) };
        slot.* = switch (option.value) {
            .text => text,
            .number => saturate(@typeInfo(@TypeOf(slot.*)).optional.child, try parseDecimal(u64, text)),
            .choice => |Choice| std.meta.stringToEnum(Choice, text) orelse return error.InvalidChoice,
            .daltons => mass.parseDaltons(text) catch return error.InvalidDaltons,
            .signed_daltons => mass.parseSignedDaltons(text) catch return error.InvalidDaltons,
            .length => try parseLength(text),
            .mass => try parseMass(text),
            else => comptime unreachable,
        };
    }

    fn valueOf(comptime option: Option, args: *Args, failure: *Failure) error{MissingOptionValue}![]const u8 {
        return args.next() orelse {
            failure.value = option.name;
            return error.MissingOptionValue;
        };
    }

    fn repeated(comptime option: Option, failure: *Failure) error{RepeatedOption} {
        failure.value = option.name;
        return error.RepeatedOption;
    }

    fn accepted(comptime value: Value) ?[]const u8 {
        const Choice = switch (value) {
            .choice => |Choice| Choice,
            else => return null,
        };
        const names = std.meta.fieldNames(Choice);
        var text: []const u8 = "expected " ++ names[0];
        for (names[1..], 1..) |name, index| text = text ++ (if (names.len == 2) " or " else if (index + 1 == names.len) ", or " else ", ") ++ name;
        return text;
    }

    fn saturate(comptime T: type, number: u64) T {
        return std.math.cast(T, number) orelse std.math.maxInt(T);
    }

    fn FieldOf(comptime T: type, comptime path: []const u8) type {
        const dot = std.mem.indexOfScalar(u8, path, '.') orelse return @FieldType(T, path);
        return FieldOf(@FieldType(T, path[0..dot]), path[dot + 1 ..]);
    }

    fn fieldPtr(base: anytype, comptime path: []const u8) *FieldOf(@TypeOf(base.*), path) {
        const dot = comptime std.mem.indexOfScalar(u8, path, '.');
        if (dot) |at| return fieldPtr(&@field(base, path[0..at]), path[at + 1 ..]);
        return &@field(base, path);
    }

    pub fn parseDecimal(comptime T: type, text: []const u8) error{InvalidValue}!T {
        if (text.len == 0) return error.InvalidValue;
        for (text) |byte| if (byte < '0' or byte > '9') return error.InvalidValue;
        return std.fmt.parseUnsigned(T, text, 10) catch error.InvalidValue;
    }

    fn parseMass(text: []const u8) error{InvalidMass}!mass.Window {
        const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidMass;
        const min = try mass.parseDaltons(text[0..colon]);
        const max: ?mass.Mass = if (colon + 1 == text.len) null else try mass.parseDaltons(text[colon + 1 ..]);
        return .{ .min = min, .max = max };
    }

    fn parseLength(text: []const u8) error{InvalidLength}!definition.Length {
        const colon = std.mem.indexOfScalar(u8, text, ':') orelse return error.InvalidLength;
        if (colon == 0) return error.InvalidLength;
        const min = parseDecimal(usize, text[0..colon]) catch return error.InvalidLength;
        const max = if (colon + 1 == text.len) null else parseDecimal(usize, text[colon + 1 ..]) catch return error.InvalidLength;
        return .{ .min = min, .max = max };
    }
};

// --- Shared options ---

pub const command = struct {
    const digest = zpx.digest;
    const definition = zpx.definition;
    const mass = zpx.mass;
    const rules = zpx.rules;
    const spill = zpx.spill;

    pub fn scratchPlace(parent: []const u8, in_memory: bool) spill.Place {
        return if (in_memory) .memory else .{ .disk = parent };
    }

    pub const ROLE_OPTIONS = [_]cli.Option{
        .{ .name = "--contaminants", .value = .{ .input = .contaminant }, .field = "inputs" },
        .{ .name = "--entrapment", .value = .{ .input = .entrapment }, .field = "inputs" },
        .{ .name = "--decoy-input", .value = .{ .input = .decoy }, .field = "inputs" },
    };

    pub const RuleOptions = struct {
        profile_name: ?[]const u8 = null,
        rule_file: ?[]const u8 = null,
        cut_after: ?[]const u8 = null,
        cut_before: ?[]const u8 = null,
        restrict: ?[]const u8 = null,

        pub const OPTIONS = [_]cli.Option{
            .{ .name = "--digest", .value = .text, .field = "profile_name" },
            .{ .name = "--rule-file", .value = .text, .field = "rule_file" },
            .{ .name = "--cut-after", .value = .text, .field = "cut_after" },
            .{ .name = "--cut-before", .value = .text, .field = "cut_before" },
            .{ .name = "--restrict", .value = .text, .field = "restrict" },
        };

        pub fn given(self: RuleOptions) bool {
            return self.profile_name != null or self.rule_file != null or self.custom();
        }

        fn custom(self: RuleOptions) bool {
            return self.cut_after != null or self.cut_before != null or self.restrict != null;
        }

        pub fn resolve(self: RuleOptions, allocator: std.mem.Allocator, io: std.Io, owned: *?rules.OwnedRule, failure: *Failure) !?rules.Profile {
            if (self.rule_file) |path| {
                if (self.profile_name != null or self.custom()) return error.ConflictingProfileRule;
                return try loadRuleFile(allocator, io, path, owned, failure);
            }
            if (self.custom()) {
                if (self.profile_name != null) return error.ConflictingProfileRule;
                return try rules.load(allocator, .{ .residues = .{ .after = self.cut_after orelse "", .before = self.cut_before orelse "", .restrict = self.restrict orelse "" } }, owned, null);
            }
            const name = self.profile_name orelse return null;
            return rules.load(allocator, .{ .profile = name }, owned, null) catch |err| {
                failure.value = name;
                return err;
            };
        }
    };

    pub fn loadRuleFile(
        allocator: std.mem.Allocator,
        io: std.Io,
        path: []const u8,
        owned: *?rules.OwnedRule,
        failure: *Failure,
    ) !rules.Profile {
        errdefer failure.path = path;
        const bytes = try readDocument(allocator, io, path, .rule_file, failure);
        defer allocator.free(bytes);
        var document: definition.Diagnostic = .{};
        return rules.load(allocator, .{ .file = bytes }, owned, &document) catch |err| {
            noteDocument(&document, failure);
            return err;
        };
    }

    pub fn loadDefinition(
        allocator: std.mem.Allocator,
        io: std.Io,
        path: []const u8,
        owned: *?definition.Definition,
        failure: *Failure,
    ) !*const definition.Definition {
        errdefer failure.path = path;
        const bytes = try readDocument(allocator, io, path, .definition, failure);
        defer allocator.free(bytes);
        var document: definition.Diagnostic = .{};
        owned.* = definition.parse(allocator, bytes, &document) catch |err| {
            noteDocument(&document, failure);
            return err;
        };
        return &owned.*.?;
    }

    pub const SetOptions = struct {
        rule: RuleOptions = .{},
        missed: ?usize = null,
        length: ?definition.Length = null,
        specificity: ?digest.Specificity = null,
        initiator_met: bool = false,
        definition_path: ?[]const u8 = null,
        mass_window: ?mass.Window = null,
        max_variable: ?usize = null,
        strict_sites: bool = false,
        ambiguity: ?definition.Ambiguity = null,
        declarations: std.ArrayList(definition.Declaration) = .empty,

        pub const OPTIONS = cli.within("rule", &RuleOptions.OPTIONS) ++ [_]cli.Option{
            .{ .name = "--missed", .value = .number, .field = "missed" },
            .{ .name = "--length", .value = .length, .field = "length" },
            .{ .name = "--mass", .value = .mass, .field = "mass_window" },
            .{ .name = "--fixed", .value = .{ .declaration = .fixed }, .field = "declarations" },
            .{ .name = "--variable", .value = .{ .declaration = .variable }, .field = "declarations" },
            .{ .name = "--strict-sites", .value = .flag, .field = "strict_sites" },
            .{ .name = "--max-variable", .value = .number, .field = "max_variable" },
            .{ .name = "--specificity", .value = .{ .choice = digest.Specificity }, .field = "specificity" },
            .{ .name = "--definition", .value = .text, .field = "definition_path" },
            .{ .name = "--initiator-met", .value = .flag, .field = "initiator_met" },
            .{ .name = "--ambiguity", .value = .{ .choice = definition.Ambiguity }, .field = "ambiguity" },
        };

        pub const Made = struct { definition: *const definition.Definition, from_file: bool };

        pub fn deinit(self: *SetOptions, allocator: std.mem.Allocator) void {
            self.declarations.deinit(allocator);
        }

        pub fn settingsGiven(self: *const SetOptions) bool {
            return self.missed != null or self.length != null or self.specificity != null or self.initiator_met or self.ambiguity != null or
                self.mass_window != null or self.declarations.items.len > 0 or self.max_variable != null or self.strict_sites;
        }

        pub fn finish(
            self: *const SetOptions,
            allocator: std.mem.Allocator,
            io: std.Io,
            owned: *?definition.Definition,
            failure: *Failure,
        ) !Made {
            if (self.definition_path) |path| {
                if (self.rule.given() or self.settingsGiven()) return error.ConflictingDefinition;
                return .{ .definition = try loadDefinition(allocator, io, path, owned, failure), .from_file = true };
            }
            var owned_rule: ?rules.OwnedRule = null;
            errdefer if (owned_rule) |*rule| rule.deinit();
            const profile = try self.rule.resolve(allocator, io, &owned_rule, failure) orelse return error.MissingDigest;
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
                .modifications = self.declarations.items,
                .max_variable = self.max_variable,
                .strict_sites = self.strict_sites,
            }, &fault) catch |err| {
                failure.value = fault.declaration;
                switch (err) {
                    error.InvalidModification, error.InvalidComposition, error.UnknownModification, error.RepeatedModification, error.ConflictingFixedModifications, error.CappedFixedModification, error.TooManyModifications => failure.message = fault.message,
                    else => {},
                }
                return err;
            };
            owned_rule = null;
            return .{ .definition = &owned.*.?, .from_file = false };
        }
    };

    const Document = enum { rule_file, definition };

    fn readDocument(
        allocator: std.mem.Allocator,
        io: std.Io,
        path: []const u8,
        comptime kind: Document,
        failure: *Failure,
    ) (error{
        RuleFileOpenFailed,
        RuleFileReadFailed,
        RuleFileTooLarge,
        DefinitionFileOpenFailed,
        DefinitionFileReadFailed,
        DefinitionFileTooLarge,
    } || std.mem.Allocator.Error)![]u8 {
        const limit = switch (kind) {
            .rule_file => rules.MAX_BYTES,
            .definition => definition.MAX_BYTES,
        };
        const file = std.Io.Dir.cwd().openFile(io, path, .{}) catch |err| {
            failure.cause = err;
            return if (kind == .rule_file) error.RuleFileOpenFailed else error.DefinitionFileOpenFailed;
        };
        defer file.close(io);

        var read_buffer: [8192]u8 = undefined;
        var file_reader = std.Io.File.readerStreaming(file, io, &read_buffer);
        const too_large = if (kind == .rule_file) error.RuleFileTooLarge else error.DefinitionFileTooLarge;
        const bytes = file_reader.interface.allocRemaining(allocator, .limited(limit + 1)) catch |err| return switch (err) {
            error.OutOfMemory => error.OutOfMemory,
            error.StreamTooLong => too_large,
            else => blk: {
                failure.cause = file_reader.err;
                break :blk if (kind == .rule_file) error.RuleFileReadFailed else error.DefinitionFileReadFailed;
            },
        };
        errdefer allocator.free(bytes);
        if (bytes.len > limit) return too_large;
        return bytes;
    }

    fn noteDocument(document: *const definition.Diagnostic, failure: *Failure) void {
        failure.position = document.position;
        failure.cause = document.cause;
        failure.field = document.field;
        failure.message = document.message;
    }
};

// --- zpx digest ---

pub const digest_command = struct {
    const fasta = zpx.fasta;
    const definition = zpx.definition;
    const digest = zpx.digest;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        writer: *std.Io.Writer,
        given: ?*Failure,
    ) !digest.Summary {
        var unused: Failure = .{};
        const failure = given orelse &unused;
        failure.* = .{};
        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();

        if (try args.help(writer, HELP_TEXT)) return .{};

        var arguments: Arguments = .{};
        defer arguments.set.deinit(allocator);
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);
        const made = try arguments.set.finish(allocator, io, &owned_definition, failure);
        return digest.run(allocator, io, .{ .input = arguments.input.?, .definition = made.definition, .format = arguments.format orelse .tsv }, writer, failure);
    }

    const Arguments = struct {
        input: ?[]const u8 = null,
        set: command.SetOptions = .{},
        format: ?digest.Format = null,
    };

    const GRAMMAR = cli.Grammar{
        .options = &(cli.within("set", &command.SetOptions.OPTIONS) ++ [_]cli.Option{.{ .name = "--format", .value = .{ .choice = digest.Format }, .field = "format" }}),
        .positional = .{ .name = "INPUT", .value = .text, .field = "input" },
        .required = true,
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
        "--missed N includes peptides with 0 through N internal cleavage sites; it is refused with --specificity none.\n" ++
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
        "The tsv and forms tables start with one line above the column header: # and the whole set definition as a zpx.definition.v3 document, every default written out. Saved as a file, without the #, it is a definition that gives the same peptides. A reader of the table skips lines that start with #. An output without rows has neither line.\n" ++
        "--format fasta writes one record per peptide occurrence, headed by the protein's identifier.\n" ++
        "--format forms writes one row per peptidoform: record, identifier, start, end, missed, the ProForma 2.1 peptidoform with every modification inline, and its mass with nine decimals; --mass applies to that mass.\n" ++
        "--format count writes one line: records, residues, sites (internal cleavage sites), and occurrences (spans written); with --mass, skipped (occurrences left out for B, J, X, or Z); with --ambiguity reject, rejected (records). Modifications other than fixed ones on residues anywhere add skipped, peptidoforms, modifiable (occurrences a variable modification may take), and most_forms (the most forms of one occurrence).\n" ++
        "tsv and fasta write peptides, not peptidoforms: they take fixed modifications on residues anywhere, and only with --mass, whose masses those modifications shift. Other modifications need forms or count.\n" ++
        "Rows come in input order, then by start, then by end; a peptide that occurs twice is written twice.\n" ++
        "Lowercase letters are read as uppercase; A-Z are literal residues, not wildcards.\n" ++
        "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
        "Output from a failed command may be partial and must be discarded.\n" ++
        "\n" ++
        "Profile names are case-sensitive: trypsin, not Trypsin.\n" ++
        "For --cut-after, --restrict blocks a cut when the residue after the bond is one of its residues; for --cut-before, when the cut residue itself, the one after the bond, is.\n" ++
        "--rule-file PATH reads a zpx.rule.v1 JSON rule: residue pockets, or contexts of several positions with exceptions. Regular expressions are not accepted.\n" ++
        "--definition PATH reads the rule and every digestion setting from one zpx.definition.v3 (or v2) JSON file; only --format may accompany it. Its decoys and identity fields, which zpx space reads, are checked against the rule and the modifications here too. A definition with variable or terminal modifications needs --format forms or count, and one with fixed modifications on residues needs a mass window for tsv or fasta.\n";
};

// --- zpx rules ---

pub const rules_command = struct {
    const rules = zpx.rules;
    const definition = zpx.definition;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        writer: *std.Io.Writer,
        given: ?*Failure,
    ) !void {
        var unused: Failure = .{};
        const failure = given orelse &unused;
        failure.* = .{};
        if (try args.help(writer, HELP_TEXT)) return;
        const request = args.next() orelse return error.MissingRulesMode;
        if (std.mem.eql(u8, request, "--list")) {
            try args.requireEnd();
            return rules.writeCatalog(writer);
        }
        if (std.mem.eql(u8, request, "--explain")) return explain(allocator, io, args, writer, failure);
        if (std.mem.eql(u8, request, "--compare")) return compareRules(allocator, io, args, writer, failure);
        if (request.len > 0 and request[0] == '-') return error.UnknownOption;
        return error.UnexpectedArgument;
    }

    const HELP_TEXT =
        "Usage: zpx rules --list\n" ++
        "       zpx rules --explain NAME\n" ++
        "       zpx rules --explain --digest NAME\n" ++
        "       zpx rules --explain --rule-file PATH\n" ++
        "       zpx rules --explain --cut-after RESIDUES|--cut-before RESIDUES [--restrict RESIDUES]\n" ++
        "       zpx rules --explain --definition PATH\n" ++
        "       zpx rules --compare NAME|FILE NAME|FILE INPUT [--format tsv|count]\n" ++
        "\n" ++
        "--list writes the profile catalog as TSV: name; kind, as a rule file names it (pockets: cuts at listed residues, with optional blocking residues; context: cuts by patterns of several positions; no_cleavage); a one-line summary; and sources, the names of the sources the profile was checked against, separated by commas.\n" ++
        "--explain writes the compiled rule and one record per source: what the source says and how the rule agrees with it. A catalog profile also has a summary. With --definition, every digestion setting follows, defaults included, except that the mass window appears only when set, the fixed and variable modifications only when declared, max_variable only with a variable modification, and strict_sites only with any modification.\n" ++
        "--compare reports the bonds of INPUT where exactly one of the two rules cuts. Each rule is a profile name, or a zpx.rule.v1 file path when it ends in .json; the two need different names.\n" ++
        "INPUT is a FASTA path or - for standard input. --format defaults to tsv.\n" ++
        "TSV rows give the record, the identifier, the bond (zero-based: between residues bond - 1 and bond), the rule that cuts it, and up to four residues on each side of it.\n" ++
        "--format count writes one line: records, residues, first_sites and second_sites (each rule's sites), and first_only and second_only (the bonds only that rule cuts).\n" ++
        "Profile names are case-sensitive: trypsin, not Trypsin.\n" ++
        "Output from a failed command may be partial and must be discarded.\n";

    fn explain(allocator: std.mem.Allocator, io: std.Io, args: *cli.Args, writer: *std.Io.Writer, failure: *Failure) !void {
        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();

        const next = args.peek() orelse return error.MissingOptionValue;
        if (std.mem.startsWith(u8, next, "--")) {
            var set: command.SetOptions = .{};
            defer set.deinit(allocator);
            try cli.parse(.{ .options = &command.SetOptions.OPTIONS }, allocator, args, &set, failure);
            if (set.settingsGiven()) return error.SettingsWithExplain;
            const made = try set.finish(allocator, io, &owned_definition, failure);
            return rules.writeExplanation(writer, made.definition.rule, if (made.from_file) made.definition else null);
        }
        const name = try args.requireValue();
        try args.requireEnd();
        try rules.writeExplanation(writer, try resolve(name, failure), null);
    }

    fn compareRules(allocator: std.mem.Allocator, io: std.Io, args: *cli.Args, writer: *std.Io.Writer, failure: *Failure) !void {
        var owned: [2]?rules.OwnedRule = .{ null, null };
        defer for (&owned) |*slot| {
            if (slot.*) |*rule| rule.deinit();
        };
        var profiles: [2]rules.Profile = undefined;
        for (&profiles, &owned) |*profile, *slot| {
            const text = args.next() orelse return error.MissingComparedRules;
            profile.* = if (std.mem.endsWith(u8, text, ".json"))
                try command.loadRuleFile(allocator, io, text, slot, failure)
            else
                try resolve(text, failure);
        }

        var compared: Compared = .{};
        try cli.parse(COMPARE_GRAMMAR, allocator, args, &compared, failure);
        _ = try rules.compare(allocator, io, .{ .input = compared.input.?, .first = profiles[0], .second = profiles[1], .format = compared.format orelse .tsv }, writer, failure);
    }

    const Compared = struct { input: ?[]const u8 = null, format: ?rules.Format = null };

    const COMPARE_GRAMMAR = cli.Grammar{
        .options = &.{.{ .name = "--format", .value = .{ .choice = rules.Format }, .field = "format" }},
        .positional = .{ .name = "INPUT", .value = .text, .field = "input" },
        .required = true,
    };

    fn resolve(name: []const u8, failure: *Failure) !rules.Profile {
        return rules.resolve(name) catch |err| {
            failure.value = name;
            return err;
        };
    }
};

// --- zpx decoy ---

pub const decoy_command = struct {
    const decoy = zpx.decoy;
    const definition = zpx.definition;
    const fasta = zpx.fasta;
    const spill = zpx.spill;
    const rules = zpx.rules;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        scratch_parent: []const u8,
        writer: *std.Io.Writer,
        given: ?*Failure,
    ) !void {
        var unused: Failure = .{};
        const failure = given orelse &unused;
        failure.* = .{};
        if (try args.help(writer, HELP_TEXT)) return;

        var owned_rule: ?rules.OwnedRule = null;
        defer if (owned_rule) |*rule| rule.deinit();
        const request = try parse(allocator, io, args, &owned_rule, failure);

        var scratch = spill.Scratch.init(allocator, io, command.scratchPlace(scratch_parent, request.in_memory));
        defer scratch.deinit();
        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();
        const set = if (request.overlap) |path| try command.loadDefinition(allocator, io, path, &owned_definition, failure) else null;

        var report: std.Io.Writer.Allocating = .init(allocator);
        defer report.deinit();
        const job = decoy.Request{
            .inputs = &request.inputs,
            .settings = request.options,
            .order = request.order,
            .overlap = set,
            .overlap_path = request.overlap,
            .scratch = &scratch,
        };
        _ = try decoy.run(allocator, io, job, .{ .data = writer, .report = if (request.report != null) &report.writer else null }, failure);
        if (request.report) |path| try writeReportFile(io, path, report.written(), failure);
    }

    const HELP_TEXT =
        "Usage: zpx decoy INPUT... [--method reverse|reverse-switch|pseudo-reverse|shuffle] [RULE] [--keep-initiator] [--seed N] [--tag TEXT] [--tagged fail|pass] [--order interleaved|targets-first|decoys-only] [--report PATH]\n" ++
        "                 [--contaminants PATH]... [--contaminant-decoys yes|no] [--entrapment PATH]... [--decoy-input PATH]...\n" ++
        "                 [--entrapment-copies N [--entrapment-tag TEXT]] [--overlap DEFINITION] [--in-memory]\n" ++
        "\n" ++
        "Writes a target-decoy protein FASTA: each target record, and a decoy of it whose identifier starts with the tag.\n" ++
        "INPUT is a FASTA path or - for standard input.\n" ++
        "RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES, as in zpx digest.\n" ++
        "Defaults: --method reverse --tag rev_ --tagged fail --order interleaved --seed 0 --contaminant-decoys yes --entrapment-tag entrap_\n" ++
        "\n" ++
        "reverse reads each protein backwards.\n" ++
        "reverse-switch reverses each protein, then moves each cleavage residue past the residue next to it, back to its rule's side of the bond.\n" ++
        "pseudo-reverse reverses each segment between the rule's cleavage sites, keeping the residue at each site in place.\n" ++
        "shuffle permutes each protein with xoshiro256** seeded from --seed, the identifier, and the residues; it is meant for entrapment and comparisons, not searches.\n" ++
        "reverse-switch and pseudo-reverse need a RULE whose cleavage residues sit on one side of the bond; restrictions do not change which residues move. The other methods take a RULE only with --entrapment-copies, which uses the same RULE.\n" ++
        "--keep-initiator keeps a leading M first; it applies to reverse and shuffle. --seed applies to shuffle and entrapment generation.\n" ++
        "\n" ++
        "Each INPUT is a target input, read in the order given. --contaminants and --entrapment add target-side inputs (an entrapment input is a proteome absent from the sample); --decoy-input adds a database of decoys. Each may repeat.\n" ++
        "Contaminants get decoys unless --contaminant-decoys no. Decoy-input records are written as decoys, with the tag in front when they lack it, and never transformed.\n" ++
        "--tagged fail stops at a target-side record whose identifier already carries a decoy tag: the tag given, or a common one (prefixes rev_, REV_, DECOY_, decoy_, XXX_, ##, shuffled_, random_; suffixes _REVERSED, -REVERSED, _reversed, _DECOY, _decoy, _shuffled, _random); pass writes such a record where the target-side records go, never decoys it again. The report counts it under tagged_records, not among the decoys of its role; with --overlap, its peptides count as decoys.\n" ++
        "--order interleaved writes each target-side record, then its decoy; targets-first writes every target-side record, then every decoy; decoys-only writes the decoys alone. Decoy-input records come last in every order.\n" ++
        "Records are written as >IDENTIFIER, a space and the description when there is one, then the uppercase sequence on one line.\n" ++
        "\n" ++
        "--entrapment-copies N (1 to 16) writes N shuffled-peptide entrapment proteins after each target, named TAG, the copy number, _, and the target's identifier (--entrapment-tag), each with its decoy. It needs a RULE: each piece between sites is shuffled among letters the rule treats alike, so sites, lengths, and composition stay; a piece of 5 or more residues equal to a target-side piece under I = L is shuffled again, up to 20 draws in all, else left as the target's.\n" ++
        "--order targets-first and --entrapment-copies read the target-side inputs more than once: standard input is first copied to scratch disk, as many bytes as it holds (in memory with --in-memory), and each pass reads the copy.\n" ++
        "Entrapment generation sorts the target side's pieces, and the shuffles that may equal one, on scratch disk in about 55 MiB of memory on a typical proteome, less for a small target side (its filter of the target side's pieces takes two bits per input byte, up to 16 MiB), and more with one very long protein: about 1 byte per target-side residue, and 1 to 1.6 bytes per target residue for each copy, in a directory under $TMPDIR, else /var/tmp, removed at exit (a killed job leaves it behind); --in-memory keeps them in memory instead.\n" ++
        "\n" ++
        "--report PATH writes a zpx.decoy-report.v4 JSON document: the set definition of --overlap, written out whole, or null; the settings; per role, the records and residues read and the decoys written; the tagged records passed; the entrapment pieces shuffled; and with --overlap, the peptide and duplicates sections.\n" ++
        "--overlap DEFINITION adds the peptide section to the report (it needs --report). DEFINITION is a zpx.definition.v3 file (v2 is also read), as --definition elsewhere; every record read and every decoy written is digested under it.\n" ++
        "The section gives per role the occurrences, distinct peptides, peptides shared by two or more records, and unique ones; distinct peptides per side; target-side peptides also among the decoys, exactly and under I = L; distinct decoy peptides over distinct target-side peptides; the total variation distance between their length distributions; and with entrapment, its peptides also among the targets and contaminants and the entrapment ratio. The duplicates section counts duplicate identifiers and sequences.\n" ++
        "Equal peptides are grouped exactly in a 16 MiB table; past it, every peptide occurrence goes to scratch disk in partitions by hash, about 25 bytes each: about 15 bytes per input residue full tryptic and 470 semi-specific, since decoys double what is written. Duplicates are counted the same way, every identifier and sequence in tables of 2 MiB, past which they go there too, about 2.4 bytes per input residue. The job holds about 40 MiB of memory on a typical proteome, and one very long protein raises it; it writes into a directory under $TMPDIR, else /var/tmp, removed at exit; a killed job leaves it behind. It reads and writes at disk speed: use a fast SSD.\n" ++
        "--in-memory keeps that scratch data in memory instead, as much memory as the disk it saves; use it only where the scratch disk is slow or small.\n" ++
        "Output from a failed command may be partial and must be discarded.\n";

    const Request = struct {
        inputs: fasta.Inputs = .{},
        options: decoy.Options,
        order: decoy.Order,
        report: ?[]const u8,
        overlap: ?[]const u8 = null,
        in_memory: bool = false,
    };

    fn writeReportFile(io: std.Io, path: []const u8, report: []const u8, failure: *Failure) !void {
        std.Io.Dir.cwd().writeFile(io, .{ .sub_path = path, .data = report }) catch |err| {
            failure.* = .{ .path = path, .cause = err };
            return error.ReportWriteFailed;
        };
    }

    const Answer = enum { yes, no };

    const Arguments = struct {
        inputs: fasta.Inputs = .{},
        rule: command.RuleOptions = .{},
        method: ?std.meta.Tag(decoy.Method) = null,
        order: ?decoy.Order = null,
        tagged: ?decoy.Tagged = null,
        tag: ?[]const u8 = null,
        seed: ?u64 = null,
        keep_initiator: bool = false,
        report: ?[]const u8 = null,
        contaminant_decoys: ?Answer = null,
        entrapment_copies: ?u8 = null,
        entrapment_tag: ?[]const u8 = null,
        overlap: ?[]const u8 = null,
        in_memory: bool = false,
    };

    const GRAMMAR = cli.Grammar{
        .options = &(cli.within("rule", &command.RuleOptions.OPTIONS) ++ command.ROLE_OPTIONS ++ [_]cli.Option{
            .{ .name = "--method", .value = .{ .choice = std.meta.Tag(decoy.Method) }, .field = "method" },
            .{ .name = "--order", .value = .{ .choice = decoy.Order }, .field = "order" },
            .{ .name = "--tagged", .value = .{ .choice = decoy.Tagged }, .field = "tagged" },
            .{ .name = "--tag", .value = .text, .field = "tag" },
            .{ .name = "--seed", .value = .number, .field = "seed" },
            .{ .name = "--keep-initiator", .value = .flag, .field = "keep_initiator" },
            .{ .name = "--report", .value = .text, .field = "report" },
            .{ .name = "--contaminant-decoys", .value = .{ .choice = Answer }, .field = "contaminant_decoys" },
            .{ .name = "--entrapment-copies", .value = .number, .field = "entrapment_copies" },
            .{ .name = "--entrapment-tag", .value = .text, .field = "entrapment_tag" },
            .{ .name = "--overlap", .value = .text, .field = "overlap" },
            .{ .name = "--in-memory", .value = .flag, .field = "in_memory" },
        }),
        .positional = .{ .name = "INPUT", .value = .{ .input = .target }, .field = "inputs" },
        .required = true,
    };

    fn parse(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        owned_rule: *?rules.OwnedRule,
        failure: *Failure,
    ) !Request {
        var arguments: Arguments = .{};
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);

        const chosen = arguments.method orelse std.meta.activeTag((decoy.Options{}).method);
        const uses_rule = chosen == .@"reverse-switch" or chosen == .@"pseudo-reverse";
        const has_rule = arguments.rule.given();
        const generates_entrapment = arguments.entrapment_copies != null;
        if (arguments.entrapment_tag != null and !generates_entrapment) return error.EntrapmentTagWithoutCopies;
        if (has_rule and !uses_rule and !generates_entrapment) return error.UnexpectedDecoyRule;
        if (!has_rule and (uses_rule or generates_entrapment)) return error.MissingDecoyRule;
        if (arguments.seed != null and chosen != .shuffle and !generates_entrapment) return error.SeedWithoutShuffle;
        if (arguments.keep_initiator and uses_rule) return error.InitiatorNotKept;
        if (arguments.overlap != null and arguments.report == null) return error.OverlapWithoutReport;

        const profile = try arguments.rule.resolve(allocator, io, owned_rule, failure);
        const seed = arguments.seed orelse 0;
        const keep_initiator = arguments.keep_initiator;
        var options: decoy.Options = .{ .method = switch (chosen) {
            .reverse => .{ .reverse = .{ .keep_initiator = keep_initiator } },
            .shuffle => .{ .shuffle = .{ .seed = seed, .keep_initiator = keep_initiator } },
            .@"reverse-switch" => .{ .@"reverse-switch" = profile.? },
            .@"pseudo-reverse" => .{ .@"pseudo-reverse" = profile.? },
        } };
        if (arguments.tag) |value| options.tag = value;
        if (arguments.tagged) |value| options.tagged = value;
        if (arguments.contaminant_decoys) |value| options.contaminant_decoys = value == .yes;
        if (arguments.entrapment_copies) |copies| {
            options.entrapment = .{ .copies = copies, .rule = profile.?, .seed = seed };
            if (arguments.entrapment_tag) |value| options.entrapment.?.tag = value;
        }
        return .{
            .inputs = arguments.inputs,
            .options = options,
            .order = arguments.order orelse .interleaved,
            .report = arguments.report,
            .overlap = arguments.overlap,
            .in_memory = arguments.in_memory,
        };
    }
};

// --- zpx check ---

pub const check_command = struct {
    const check = zpx.check;
    const definition = zpx.definition;
    const fasta = zpx.fasta;
    const spill = zpx.spill;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        scratch_parent: []const u8,
        writer: *std.Io.Writer,
        given: ?*Failure,
    ) !bool {
        var unused: Failure = .{};
        const failure = given orelse &unused;
        failure.* = .{};
        if (try args.help(writer, HELP_TEXT)) return true;

        var arguments: Arguments = .{};
        defer arguments.tags.deinit(allocator);
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);
        if (arguments.decoy_tag != null and arguments.definition_path == null) return error.DecoyTagWithoutDefinition;

        var scratch = spill.Scratch.init(allocator, io, command.scratchPlace(scratch_parent, arguments.in_memory));
        defer scratch.deinit();
        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();
        const set = if (arguments.definition_path) |path| try command.loadDefinition(allocator, io, path, &owned_definition, failure) else null;

        const request = check.Request{ .inputs = &arguments.inputs, .extra_tags = arguments.tags.items, .decoy_tag = arguments.decoy_tag, .definition = set, .scratch = &scratch };
        const summary = try check.run(allocator, io, request, writer, failure);
        return summary.valid();
    }

    const Arguments = struct {
        inputs: fasta.Inputs = .{},
        tags: std.ArrayList([]const u8) = .empty,
        decoy_tag: ?[]const u8 = null,
        definition_path: ?[]const u8 = null,
        in_memory: bool = false,
    };

    const GRAMMAR = cli.Grammar{
        .options = &(command.ROLE_OPTIONS ++ [_]cli.Option{
            .{ .name = "--tag", .value = .texts, .field = "tags" },
            .{ .name = "--decoy-tag", .value = .text, .field = "decoy_tag" },
            .{ .name = "--in-memory", .value = .flag, .field = "in_memory" },
            .{ .name = "--definition", .value = .text, .field = "definition_path" },
        }),
        .positional = .{ .name = "INPUT", .value = .{ .input = .target }, .field = "inputs" },
        .required = true,
    };

    const HELP_TEXT =
        "Usage: zpx check INPUT... [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]... [--tag TEXT]... [--definition PATH [--decoy-tag TEXT]] [--in-memory]\n" ++
        "\n" ++
        "Reads every input to the end and writes a zpx.check-report.v4 JSON report: the set definition of --definition, written out whole, or null; the declared decoy tag; per input, whether it starts with a byte-order mark, its records, residues, empty records, and shortest and longest sequence; records and residues per role; the residue census and the records holding B, J, O, U, X, or Z; malformed records with their locations; duplicate identifiers and sequences; records carrying decoy tags; and valid, whether no problem is logged.\n" ++
        "Each INPUT is a target input, read in the order given; --contaminants, --entrapment, and --decoy-input add inputs with those roles. Each may repeat. One input may be - for standard input.\n" ++
        "Malformed records are logged, not fatal: a non-blank line before the first header is skipped, a blank or control-byte identifier and a description with a control byte other than tab are kept as read, and a byte that is not a letter in a sequence is dropped. All are counted; the first 100 are listed with input, line, column, and byte. A UTF-8 byte-order mark at the start of an input is skipped.\n" ++
        "Common decoy tags are the prefixes rev_, REV_, DECOY_, decoy_, XXX_, ##, shuffled_, and random_ and the suffixes _REVERSED, -REVERSED, _reversed, _DECOY, _decoy, _shuffled, and _random; --tag adds a prefix to look for, up to 16 of them. A tag found is counted; it moves no record unless --decoy-tag declares it.\n" ++
        "--definition PATH digests every record under a zpx.definition.v3 file (v2 is also read) and adds the peptide section of zpx decoy --overlap: counts per role (occurrences, distinct, shared by two or more records, unique), distinct peptides per side, collisions between them exactly and under I = L, the distinct ratio, the length distance, and with entrapment, its known peptides and ratio. The decoy side there is the decoy inputs and, with --decoy-tag TEXT, the records whose identifier starts with TEXT; tags found otherwise are reported, never acted on. Equal peptides are grouped exactly in a 16 MiB table; past it, every peptide occurrence goes to scratch disk in partitions by hash, about 25 bytes each: about 6.4 bytes per residue full tryptic, 118 semi-specific.\n" ++
        "Duplicates are counted in two reads. The first sorts a 16-byte pair for each identifier and each sequence, its hash and its record's place, on scratch disk; the second reads again only the records whose hash another record shares, and counts their bytes, so the counts are exact and a hash collision costs time, never a count. An input that changes between the reads fails the check. Standard input is first copied to the scratch, as many bytes as it holds, and then read twice like a path. Without --definition the check holds under 6 MiB of memory on a proteome of typical protein lengths; with it, about 24 MiB. Memory also grows with the longest record, so one very long protein raises the peak. It writes into a directory under $TMPDIR, else /var/tmp, removed at exit; a killed check leaves it behind. It reads and writes at disk speed: use a fast SSD.\n" ++
        "--in-memory keeps that scratch data in memory instead, as much memory as the disk it saves; use it only where the scratch disk is slow or small.\n" ++
        "Exit status: 0 when no problem is logged, 3 when the report is complete but a problem is logged, 1 when the check fails, 2 for usage errors, 141 when the reader closes the output early.\n" ++
        "Output from a failed command may be partial and must be discarded.\n";
};

// --- zpx mods ---

pub const mods_command = struct {
    const mods = zpx.mods;
    const mass = zpx.mass;

    pub fn run(
        allocator: std.mem.Allocator,
        _: std.Io,
        args: *cli.Args,
        writer: *std.Io.Writer,
        given: ?*Failure,
    ) !void {
        var unused: Failure = .{};
        const failure = given orelse &unused;
        failure.* = .{};
        if (try args.help(writer, HELP_TEXT)) return;
        var arguments: Arguments = .{};
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);
        const modes = @as(u8, @intFromBool(arguments.list)) + @intFromBool(arguments.explain != null) + @intFromBool(arguments.mass != null);
        if (modes == 0) return error.MissingMode;
        if (modes > 1) return error.ConflictingModes;
        if (arguments.mass == null and (arguments.tolerance != null or arguments.combinations != null)) return error.MassOptionsWithoutMass;
        const chosen: Mode = if (arguments.list) .list else if (arguments.explain != null) .explain else .mass;
        const explained = arguments.explain orelse "";
        switch (chosen) {
            .list => try mods.writeTable(writer),
            .explain => mods.writeExplanation(writer, explained) catch |err| {
                if (err != error.WriteFailed) failure.value = explained;
                return err;
            },
            .mass => try mods.writeMatches(allocator, writer, arguments.mass.?, arguments.tolerance orelse mods.DEFAULT_TOLERANCE, arguments.combinations == .@"2"),
        }
    }

    const Mode = enum { list, explain, mass };

    const Arguments = struct {
        list: bool = false,
        explain: ?[]const u8 = null,
        mass: ?mass.Delta = null,
        tolerance: ?mass.Mass = null,
        combinations: ?enum { @"1", @"2" } = null,
    };

    const GRAMMAR = cli.Grammar{ .options = &.{
        .{ .name = "--list", .value = .flag, .field = "list" },
        .{ .name = "--explain", .value = .text, .field = "explain" },
        .{ .name = "--mass", .value = .signed_daltons, .field = "mass" },
        .{ .name = "--tolerance", .value = .daltons, .field = "tolerance" },
        .{ .name = "--combinations", .value = .{ .choice = @typeInfo(@FieldType(Arguments, "combinations")).optional.child }, .field = "combinations" },
    } };

    const HELP_TEXT =
        "Usage: zpx mods --list\n" ++
        "       zpx mods --explain MOD\n" ++
        "       zpx mods --mass DELTA [--tolerance DA] [--combinations 1|2]\n" ++
        "\n" ++
        "The Unimod snapshot of " ++ mods.SNAPSHOT ++ ", every record compiled in; deltas sum AME2020 element masses over each composition.\n" ++
        "--list writes TSV: accession, name, delta, unimod_delta (as Unimod tabulates it), formula (usable as Formula:), and unimod_sites (Unimod's specificities as ProForma positions, joined by commas so they read as a declaration's POSITIONS).\n" ++
        "--explain MOD explains a declaration ([Oxidation]@M^2) or a bare term (Oxidation, UNIMOD:35, Formula:C2H3NO, +15.994915), one key per line, in --list's formats: term, accession, name, delta, unimod_delta, formula, and unimod_sites, then for a declaration positions, cap, and within_unimod_sites (whether Unimod's sites cover every position).\n" ++
        "--mass DELTA writes TSV of every record whose delta is within --tolerance daltons of DELTA (default 0.01); --combinations 2 (default 1) adds every unordered pair of records whose summed delta is.\n" ++
        "Its columns are error (delta minus DELTA), delta, accessions, and names, a pair's joined by +; the closest come first.\n" ++
        "Masses are read and written as exact decimals with at most nine places.\n";
};

// --- zpx space ---

pub const space_command = struct {
    const definition = zpx.definition;
    const overlap = zpx.overlap;
    const fasta = zpx.fasta;
    const space = zpx.space;
    const spill = zpx.spill;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        scratch_parent: []const u8,
        writer: *std.Io.Writer,
        given: ?*Failure,
    ) !void {
        var unused: Failure = .{};
        const failure = given orelse &unused;
        failure.* = .{};
        if (try args.help(writer, HELP_TEXT)) return;

        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();
        var arguments: Arguments = .{};
        defer arguments.set.deinit(allocator);
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);
        const made = try arguments.set.finish(allocator, io, &owned_definition, failure);

        var scratch = spill.Scratch.init(allocator, io, command.scratchPlace(scratch_parent, arguments.in_memory));
        defer scratch.deinit();
        const job = space.Request{
            .inputs = &arguments.inputs,
            .definition = made.definition,
            .decoys = arguments.decoys,
            .identity = arguments.identity,
            .format = arguments.format orelse .tsv,
            .scratch = &scratch,
        };
        _ = space.run(allocator, io, job, writer, failure) catch |err| {
            if (err == error.StatedInDefinition) failure.value = if (arguments.decoys != null and job.definition.decoys != null) "--decoys" else "--identity";
            return err;
        };
    }

    const Arguments = struct {
        inputs: fasta.Inputs = .{},
        set: command.SetOptions = .{},
        decoys: ?definition.Decoys.Method = null,
        identity: ?overlap.Policy = null,
        format: ?space.Format = null,
        in_memory: bool = false,
    };

    const GRAMMAR = cli.Grammar{
        .options = &(cli.within("set", &command.SetOptions.OPTIONS) ++ command.ROLE_OPTIONS ++ [_]cli.Option{
            .{ .name = "--decoys", .value = .{ .choice = definition.Decoys.Method }, .field = "decoys" },
            .{ .name = "--identity", .value = .{ .choice = overlap.Policy }, .field = "identity" },
            .{ .name = "--format", .value = .{ .choice = space.Format }, .field = "format" },
            .{ .name = "--in-memory", .value = .flag, .field = "in_memory" },
        }),
        .positional = .{ .name = "INPUT", .value = .{ .input = .target }, .field = "inputs" },
        .required = true,
    };

    const HELP_TEXT =
        "Usage: zpx space INPUT... RULE [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]\n" ++
        "                 [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites] [--ambiguity skip|reject]\n" ++
        "                 [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
        "                 [--decoys enzyme-reverse|none] [--identity il|exact] [--format tsv|count|plan] [--in-memory]\n" ++
        "       zpx space INPUT --definition PATH [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
        "                 [--decoys enzyme-reverse|none] [--identity il|exact] [--format tsv|count|plan] [--in-memory]\n" ++
        "\n" ++
        "Writes the search space of one set definition: every distinct target peptidoform with its exact mass, how many proteins hold it and the first of them, and its decoy.\n" ++
        "RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES; RULE and the digestion and modification options are those of zpx digest (see zpx digest --help).\n" ++
        "--mass bounds each peptidoform's mass, its modifications included.\n" ++
        "Each INPUT is a target input, read in the order given; --contaminants and --entrapment add target-side inputs, and --decoy-input a database that already holds decoys (it needs --decoys none). Each may repeat. One input may be - for standard input.\n" ++
        "Defaults: --decoys enzyme-reverse --identity il --format tsv\n" ++
        "With --definition, --decoys and --identity set what the file leaves unstated; for a setting its decoys or identity field states, the option is refused.\n" ++
        "\n" ++
        "--decoys enzyme-reverse gives each distinct target peptidoform one decoy: its residues reversed with the cleavage-side residue kept in place (the C-terminal one for rules that cut after a residue, the N-terminal one for rules that cut before), modifications moving with their residues and terminal group modifications staying. It needs a rule with one cleavage side. --decoys none makes no decoys.\n" ++
        "A decoy whose residues equal a target's is kept and flagged as a collision; modifications are not compared. --identity il reads I as L in that comparison, exact compares the residues as written; entries stay distinct by their residues as written either way.\n" ++
        "Peptides containing B, J, X, or Z have no mass and are left out and counted as skipped; under --ambiguity reject, the records holding them are left out whole and counted as rejected. A peptide longer than 65,534 residues fails the build; bound --length to avoid one.\n" ++
        "The proteins and their identifiers are spooled to scratch disk, about 1 byte per residue, and the space is built in slices of peptide mass in about 40 MB of memory on a typical proteome, more for a peptide mass that occurs more often than a slice's 16 MiB hold, which takes a slice of its own: Swiss-Prot's single residue K at default lengths, 1.5 million times, about 90 MB. One very long protein also raises the peak. A peptide mass occurring more than 1,572,864 times is sorted on scratch in a pass of its own, and one with more than 131,072 modified forms is built again on scratch one peptide at a time; either takes about 25 MB more while its entries are written. One pass over the proteins serves up to 128 slices: it keeps the first in memory and writes each span occurrence of the others to scratch, 20 bytes and its residues, and each slice is read back in turn; with trypsin, 2 missed cleavages, and lengths 7 to 50, about 9 bytes per residue in all full tryptic and 160 semi-specific, at most 2 GiB per pass. Scratch goes into a directory under $TMPDIR, else /var/tmp, removed at exit; a killed job leaves it behind. The output is the same whatever the slices and passes.\n" ++
        "--in-memory holds the proteins in memory instead (one byte per residue, their identifiers, and 16 bytes per record) and reads them again for each slice, writing nothing to disk; use it only where the scratch disk is slow or small.\n" ++
        "\n" ++
        "Entries are ordered by peptide mass without variable modifications and terminal ones (residues, fixed modifications on residues anywhere, and water), then targets before decoys, then residues, then modifications by position.\n" ++
        "--format tsv writes one line, # and the whole set definition as a zpx.definition.v3 document with the decoys and the identity policy used, then the column header and one row per entry: entry, role, peptidoform (ProForma 2.1), mass, pair (a target's decoy or a decoy's target), collision (decoys), records and occurrences holding it, sources (the input roles), and the first occurrence: input, record, identifier, start, end. A decoy carries its target's occurrences.\n" ++
        "--format count writes the exact counts after the build: records, residues, occurrences (spans with a form in the mass bounds), skipped, peptidoforms (their forms in the bounds, before deduplication), rejected under --ambiguity reject, targets, decoys, collisions.\n" ++
        "--format plan writes the counts known before the build, from one counting pass that builds nothing: records, residues, occurrences, skipped, peptidoforms, and rejected under --ambiguity reject.\n" ++
        "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
        "Output from a failed command may be partial and must be discarded.\n";
};

// --- Tests ---

test "[unit] - [failures]: every error a command can return has a row of the catalog" {
    var missing: usize = 0;
    inline for (COMMANDS) |entry| {
        const Return = @typeInfo(@TypeOf(entry[1])).@"fn".return_type.?;
        const errors = @typeInfo(@typeInfo(Return).error_union.error_set).error_set orelse @compileError("an open error set: " ++ entry[0]);
        inline for (errors) |each| {
            if (zpx.failure.describe(@field(anyerror, each.name)) == null) {
                std.debug.print("zpx {s} can return {s}, which has no row\n", .{ entry[0], each.name });
                missing += 1;
            }
        }
    }
    try std.testing.expectEqual(@as(usize, 0), missing);
}

const TestRun = struct {
    exit_code: cli.Status,
    stdout: []const u8,
    stderr: []const u8,
};

fn runForTest(args: []const []const u8, stdout_buffer: []u8, stderr_buffer: []u8) !TestRun {
    var test_args = cli.Args.init(args);
    var stdout = std.Io.Writer.fixed(stdout_buffer);
    var stderr = std.Io.Writer.fixed(stderr_buffer);

    const exit_code = try dispatch(
        std.testing.allocator,
        std.testing.io,
        &test_args,
        "/nonexistent/zpx-scratch-parent",
        &stdout,
        &stderr,
    );
    try stdout.flush();
    try stderr.flush();

    return .{
        .exit_code = exit_code,
        .stdout = stdout.buffered(),
        .stderr = stderr.buffered(),
    };
}

test "[cli] - [syntax]: each syntax error exits 2 with its own text" {
    const fa = "tests/data/digest.fa";
    const cases = [_]struct { args: []const []const u8, stderr: []const u8 }{
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--bogus" }, .stderr = "error: unknown option: \"--bogus\"\n" },
        .{ .args = &.{ "digest", fa, "--digest" }, .stderr = "error: missing option value: \"--digest\"\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--digest", "lys-c" }, .stderr = "error: repeated option: \"--digest\"\n" },
        .{ .args = &.{ "space", fa, "--digest", "trypsin", "--in-memory", "--in-memory" }, .stderr = "error: repeated option: \"--in-memory\"\n" },
        .{ .args = &.{ "digest", fa, "extra.fa", "--digest", "trypsin" }, .stderr = "error: unexpected argument: \"extra.fa\"\n" },
        .{ .args = &.{ "mods", "--list", "extra" }, .stderr = "error: unexpected argument: \"extra\"\n" },
        .{ .args = &.{"check"}, .stderr = "error: missing FASTA input\n" },
        .{ .args = &.{ "decoy", fa, "--order", "sideways" }, .stderr = "error: invalid value: \"sideways\"\n  option: --order\n  detail: expected interleaved, targets-first, or decoys-only\n" },
        .{ .args = &.{ "decoy", fa, "--method", "shuffle", "--seed", "1x" }, .stderr = "error: invalid numeric value: \"1x\"\n  option: --seed\n" },
        .{ .args = &.{ "mods", "--mass", "1", "--tolerance", "x" }, .stderr = "error: invalid mass: expected daltons, at most nine decimals: \"x\"\n  option: --tolerance\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--length", "1:2:3" }, .stderr = "error: invalid length range: \"1:2:3\"\n  option: --length\n" },
        .{ .args = &.{ "space", fa, "--digest", "trypsin", "--mass", "1:x" }, .stderr = "error: invalid mass range: \"1:x\"\n  option: --mass\n" },
        .{ .args = &.{"mods"}, .stderr = "error: missing --list, --explain, or --mass\n" },
        .{ .args = &.{ "mods", "--list", "--mass", "1" }, .stderr = "error: choose one of --list, --explain, and --mass\n" },
        .{ .args = &.{ "mods", "--list", "--tolerance", "1" }, .stderr = "error: --tolerance and --combinations need --mass\n" },
        .{ .args = &.{"rules"}, .stderr = "error: missing --list, --explain, or --compare\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin" }, .stderr = "error: --compare takes two rules, then INPUT\n" },
        .{ .args = &.{ "rules", "--explain", "--digest", "trypsin", "--missed", "1" }, .stderr = "error: --explain takes a rule alone, or a definition file\n" },
        .{ .args = &.{ "digest", fa }, .stderr = "error: missing rule: --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES\n" },
        .{ .args = &.{ "digest", fa, "--digest", "trypsin", "--cut-after", "K" }, .stderr = "error: profile and custom rule are both specified\n" },
        .{ .args = &.{ "digest", fa, "--definition", "tests/data/digest-definition.json", "--missed", "1" }, .stderr = "error: definition file and digestion options are both specified\n" },
        .{ .args = &.{ "decoy", fa, "--digest", "trypsin" }, .stderr = "error: decoy method takes no rule\n" },
        .{ .args = &.{ "decoy", fa, "--method", "reverse-switch" }, .stderr = "error: decoy method needs a rule\n" },
        .{ .args = &.{ "decoy", fa, "--seed", "1" }, .stderr = "error: --seed applies only to shuffle and entrapment generation\n" },
        .{ .args = &.{ "decoy", fa, "--method", "pseudo-reverse", "--digest", "trypsin", "--keep-initiator" }, .stderr = "error: --keep-initiator applies only to reverse and shuffle\n" },
        .{ .args = &.{ "decoy", fa, "--entrapment-tag", "e_" }, .stderr = "error: --entrapment-tag needs --entrapment-copies\n" },
        .{ .args = &.{ "decoy", fa, "--overlap", "tests/data/decoy-overlap.json" }, .stderr = "error: --overlap needs --report\n" },
        .{ .args = &.{ "check", fa, "--decoy-tag", "rev_" }, .stderr = "error: --decoy-tag needs --definition\n" },
    };
    for (cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        errdefer std.debug.print("args: {f}\n", .{std.json.fmt(case.args, .{})});
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.stderr, result.stderr);
    }
}

test "[unit] - [zpx]: the scratch parent is TMPDIR when set and nonempty, else /var/tmp" {
    try std.testing.expectEqualStrings("/scratch/fast", scratchParent("/scratch/fast"));
    try std.testing.expectEqualStrings("/tmp", scratchParent("/tmp"));
    try std.testing.expectEqualStrings("/var/tmp", scratchParent(""));
    try std.testing.expectEqualStrings("/var/tmp", scratchParent(null));
}

test "[unit] - [zpx]: writes help to stdout for empty and explicit help arguments" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;

    const empty_args = [_][]const u8{};
    const empty_result = try runForTest(empty_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, empty_result.exit_code);
    try std.testing.expectEqualStrings(USAGE_TEXT, empty_result.stdout);
    try std.testing.expectEqualStrings("", empty_result.stderr);

    const help_args = [_][]const u8{"--help"};
    const help_result = try runForTest(help_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, help_result.exit_code);
    try std.testing.expectEqualStrings(USAGE_TEXT, help_result.stdout);
    try std.testing.expectEqualStrings("", help_result.stderr);
}

test "[unit] - [zpx]: writes its version to stdout" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const version_args = [_][]const u8{"--version"};

    const result = try runForTest(version_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expect(result.stdout.len > 0);
    try std.testing.expectEqual(@as(u8, '\n'), result.stdout[result.stdout.len - 1]);
    var expected: [64]u8 = undefined;
    try std.testing.expectEqualStrings(
        try std.fmt.bufPrint(&expected, "{f}", .{zpx.version}),
        result.stdout[0 .. result.stdout.len - 1],
    );
    try std.testing.expectEqualStrings("", result.stderr);
}

test "[unit] - [zpx]: rejects unknown arguments on stderr with usage status" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const unknown_args = [_][]const u8{"--unknown"};

    const result = try runForTest(unknown_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(
        "error: unknown option: --unknown\n" ++ USAGE_TEXT,
        result.stderr,
    );

    const command_args = [_][]const u8{"search"};
    const unknown_command = try runForTest(command_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, unknown_command.exit_code);
    try std.testing.expectEqualStrings("error: unknown command: search\n" ++ USAGE_TEXT, unknown_command.stderr);
}

test "[unit] - [zpx]: rejects extra arguments without partial output" {
    var stdout_buffer: [2048]u8 = undefined;
    var stderr_buffer: [2048]u8 = undefined;
    const extra_args = [_][]const u8{ "--help", "extra" };

    const result = try runForTest(extra_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(
        "error: unexpected argument: extra\n" ++ USAGE_TEXT,
        result.stderr,
    );
}

test "[integration] - [digest]: rejects malformed command options with usage status" {
    const cases = [_]struct {
        args: []const []const u8,
        message: []const u8,
    }{
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa" },
            .message = "error: missing rule: --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "unknown" },
            .message = "error: unknown digest profile: \"unknown\"\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "--digest",
                "trypsin",
                "--length",
                "0:4",
            },
            .message = "error: invalid length range\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "--digest",
                "trypsin",
                "--missed",
                "1",
                "--missed",
                "2",
            },
            .message = "error: repeated option: \"--missed\"\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--definition", "tests/data/digest-definition.json", "--missed", "1" },
            .message = "error: definition file and digestion options are both specified\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "partial" },
            .message = "error: invalid value: \"partial\"\n  option: --specificity\n  detail: expected full, semi, or none\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--specificity", "none", "--missed", "1" },
            .message = "error: missed cleavages do not apply to non-specific digestion\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "tests/data/digest.fa",
                "--digest",
                "trypsin",
            },
            .message = "error: unexpected argument: \"tests/data/digest.fa\"\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--variable", "[Oxidation]@M^1", "--variable", "[Oxidation]@W^1", "--max-variable", "2", "--format", "count" },
            .message = "error: invalid modification: \"[Oxidation]@W^1\"\n  detail: declared twice\n",
        },
    };

    for (cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }
}

test "[cli] - [decoy]: the command's defaults are the library's" {
    const zpx_decoy = zpx.decoy;
    var owned: ?zpx.rules.OwnedRule = null;
    var failure: Failure = .{};
    var plain_args = cli.Args.init(&.{"tests/data/decoy.fa"});
    const plain = (try decoy_command.parse(std.testing.allocator, std.testing.io, &plain_args, &owned, &failure)).options;
    const defaults = zpx_decoy.Options{};
    try std.testing.expectEqual(std.meta.activeTag(defaults.method), std.meta.activeTag(plain.method));
    try std.testing.expectEqual(defaults.method.keepsInitiator(), plain.method.keepsInitiator());
    try std.testing.expectEqualStrings(defaults.tag, plain.tag);
    try std.testing.expectEqual(defaults.tagged, plain.tagged);
    try std.testing.expectEqual(defaults.contaminant_decoys, plain.contaminant_decoys);
    try std.testing.expectEqual(null, plain.entrapment);
    var entrapment_args = cli.Args.init(&.{ "tests/data/decoy.fa", "--entrapment-copies", "1", "--digest", "trypsin" });
    const entrapment = (try decoy_command.parse(std.testing.allocator, std.testing.io, &entrapment_args, &owned, &failure)).options.entrapment.?;
    const library = zpx_decoy.Entrapment{ .copies = 1, .rule = entrapment.rule };
    try std.testing.expectEqualStrings(library.tag, entrapment.tag);
    try std.testing.expectEqual(library.seed, entrapment.seed);
    try std.testing.expectEqualStrings("trypsin", entrapment.rule.canonical_id);
}

test "[cli] - [decoy]: reports usage errors and tagged input with its record" {
    const usage_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--method", "pseudo-reverse" }, .message = "error: decoy method needs a rule\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--digest", "trypsin" }, .message = "error: decoy method takes no rule\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--method", "reverse-switch", "--digest", "formic-acid" }, .message = "error: rule has no single cleavage side\n" },
        .{ .args = &.{ "decoy", "tests/data/decoy.fa", "--tag", "rev " }, .message = "error: invalid decoy tag: \"rev \"\n" },
    };
    for (usage_cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }

    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = ">P1\nAK\n>rev_P1\nKA\n" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const result = try runForTest(&.{ "decoy", input_path }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.failure, result.exit_code);
    var expected_buffer: [512]u8 = undefined;
    const expected = try std.fmt.bufPrint(&expected_buffer, "error: input record already carries a decoy tag: \"rev_\"\n  source: \"{f}\"\n  record: 1\n", .{std.zig.fmtString(input_path)});
    try std.testing.expectEqualStrings(expected, result.stderr);
}

test "[cli] - [limits]: too many inputs, tags, and modifications exit 1, as limits" {
    var inputs: [2 + zpx.fasta.MAX_INPUTS][]const u8 = undefined;
    inputs[0] = "check";
    for (inputs[1..]) |*input| input.* = "tests/data/decoy.fa";
    var tag_names: [17][4]u8 = undefined;
    var tags: [2 + 2 * tag_names.len][]const u8 = undefined;
    tags[0..2].* = .{ "check", "tests/data/decoy.fa" };
    for (&tag_names, 0..) |*name, index| tags[2 + 2 * index ..][0..2].* = .{ "--tag", std.fmt.bufPrint(name, "t{d}_", .{index}) catch unreachable };
    var masses: [33][8]u8 = undefined;
    var declarations: [6 + 2 * masses.len][]const u8 = undefined;
    declarations[0..5].* = .{ "digest", "tests/data/digest.fa", "--digest", "trypsin", "--max-variable" };
    declarations[5] = "1";
    for (&masses, 0..) |*text, index| declarations[6 + 2 * index ..][0..2].* = .{ "--variable", std.fmt.bufPrint(text, "[+{d}]@M", .{index + 1}) catch unreachable };
    const cases = [_]struct { args: []const []const u8, first_line: []const u8 }{
        .{ .args = &inputs, .first_line = "error: too many inputs\n" },
        .{ .args = &tags, .first_line = "error: too many tags\n" },
        .{ .args = &declarations, .first_line = "error: invalid modification: \"[+33]@M\"\n" },
    };
    for (cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [512]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expect(std.mem.startsWith(u8, result.stderr, case.first_line));
    }
}

test "[cli] - [check]: exits 0 for a clean database, 3 for malformed records, 2 for usage errors" {
    var stdout_buffer: [16384]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const clean = try runForTest(&.{ "check", "tests/data/decoy.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, clean.exit_code);
    try std.testing.expect(std.mem.endsWith(u8, clean.stdout, "\"valid\": true\n}\n"));
    try std.testing.expectEqualStrings("", clean.stderr);

    const malformed = try runForTest(&.{ "check", "tests/data/check-malformed.fa", "--tag", "good" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.findings, malformed.exit_code);
    try std.testing.expect(std.mem.endsWith(u8, malformed.stdout, "\"valid\": false\n}\n"));
    try std.testing.expectEqualStrings("", malformed.stderr);

    const usage_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{"check"}, .message = "error: missing FASTA input\n" },
        .{ .args = &.{ "check", "-", "--decoy-input", "-" }, .message = "error: standard input given for more than one input\n" },
        .{ .args = &.{ "check", "tests/data/decoy.fa", "--tag", "rev " }, .message = "error: invalid decoy tag: \"rev \"\n" },
    };
    for (usage_cases) |case| {
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }

    const missing = try runForTest(&.{ "check", "tests/data/missing.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.failure, missing.exit_code);
    try std.testing.expectEqualStrings("", missing.stdout);
    try std.testing.expectEqualStrings("error: cannot open FASTA input\n  source: \"tests/data/missing.fa\"\n  cause: FileNotFound\n", missing.stderr);
}

test "[cli] - [mods]: explains a modification, and reports usage errors with status 2" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const explained = try runForTest(&.{ "mods", "--explain", "UNIMOD:21" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, explained.exit_code);
    try std.testing.expect(std.mem.startsWith(u8, explained.stdout, "term: UNIMOD:21\naccession: 21\nname: Phospho\ndelta: 79.966330887\n"));
    try std.testing.expectEqualStrings("", explained.stderr);
    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{"mods"}, .message = "error: missing --list, --explain, or --mass\n" },
        .{ .args = &.{ "mods", "--mass", "1", "--combinations", "3" }, .message = "error: invalid value: \"3\"\n  option: --combinations\n  detail: expected 1 or 2\n" },
        .{ .args = &.{ "mods", "--explain", "Oxidised" }, .message = "error: unknown modification: \"Oxidised\"\n" },
    };
    for (cases) |case| {
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }
}

test "[cli] - [space]: writes counts, and reports usage errors with status 2" {
    var stdout_buffer: [512]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const counts = try runForTest(&.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, counts.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=50\toccurrences=9\tskipped=0\tpeptidoforms=9\ttargets=7\tdecoys=7\tcollisions=3\n", counts.stdout);
    try std.testing.expectEqualStrings("", counts.stderr);

    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--identity", "loose" }, .message = "error: invalid value: \"loose\"\n  option: --identity\n  detail: expected exact or il\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--decoy-input", "tests/data/decoy-decoys.fa" }, .message = "error: --decoy-input needs --decoys none\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "trypsin", "--fixed", "[+1]@L" }, .message = "error: identity il needs I and L to weigh the same after fixed modifications\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--digest", "formic-acid" }, .message = "error: rule has no single cleavage side\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--definition", "tests/data/space-definition-decoys.json", "--decoys", "none" }, .message = "error: the definition file gives this setting: \"--decoys\"\n" },
        .{ .args = &.{ "space", "tests/data/space.fa", "--definition", "tests/data/digest-definition.json", "--digest", "trypsin" }, .message = "error: definition file and digestion options are both specified\n" },
    };
    for (cases) |case| {
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings(case.message, result.stderr);
        try std.testing.expectEqualStrings("", result.stdout);
    }
}

test "[cli] - [profile listing]: writes canonical semantic and source metadata" {
    var stdout_buffer: [32768]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--list" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expect(std.mem.startsWith(
        u8,
        result.stdout,
        "name\tkind\tsummary\tsources\n" ++
            "trypsin\tcontext\tafter KR; block P; allow WKP and MRP\tPyteomics expasy_rules,Sage adapter\n",
    ));
}

test "[cli] - [profile inspection]: writes the resolved rule and its evidence" {
    var stdout_buffer: [4096]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--explain", "trypsin-no-proline" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expect(std.mem.startsWith(
        u8,
        result.stdout,
        "profile: trypsin-no-proline\n" ++
            "summary: after KR; no next-residue restriction\n" ++
            "rule:\n" ++
            "  kind: pockets\n" ++
            "  direction: after\n" ++
            "  cut: [KR]\n" ++
            "  restrict: []\n" ++
            "evidence:\n" ++
            "  [0]\n",
    ));
    try std.testing.expect(std.mem.endsWith(
        u8,
        result.stdout,
        "  [2]\n" ++
            "    class: peer_comparator\n" ++
            "    relation: equivalent\n" ++
            "    source: Sage adapter\n" ++
            "    selector: sage:trypsin_p\n" ++
            "    revision: v0.15.0-beta.2@df921995\n" ++
            "    expression: cut after KR; no suffix restriction\n" ++
            "    note: Sage additionally deduplicates peptide strings per protein\n",
    ));
}

test "[cli] - [profile inspection]: explains a definition file with every setting explicit" {
    var stdout_buffer: [8192]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--explain", "--definition", "tests/data/digest-definition.json" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expect(std.mem.startsWith(u8, result.stdout, "profile: trypsin\n"));
    try std.testing.expect(std.mem.endsWith(
        u8,
        result.stdout,
        "settings:\n  specificity: semi\n  missed: 2\n  length: 7:50\n  initiator_met: true\n  ambiguity: skip\n",
    ));
}

test "[cli] - [profile inspection]: rejects unknown names without output" {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const args = [_][]const u8{ "rules", "--explain", "unknown" };

    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings("error: unknown digest profile: \"unknown\"\n", result.stderr);
}

test "[failure] - [digest diagnostics]: reports FASTA positions and file errors" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = "" });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);

    const cases = [_]struct { input: []const u8, message: []const u8, location: []const u8 }{
        .{ .input = "\n \tAC\n", .message = "sequence before FASTA header", .location = ":2:3\n" },
        .{ .input = ">id\r\n \tAc* \r\n", .message = "invalid FASTA sequence byte", .location = ":2:5\n  byte: 0x2a\n" },
        .{ .input = ">bad\x7f\nA\n", .message = "invalid FASTA identifier byte", .location = ":1:5\n  byte: 0x7f\n" },
        .{ .input = "\n> \t\n", .message = "empty FASTA identifier", .location = ":2:4\n" },
        .{ .input = ">first\r\nAK\r\n>next\r\nAT\x00\r\n", .message = "invalid FASTA sequence byte", .location = ":4:3\n  byte: 0x00\n" },
        .{ .input = ">id\nA\xc3", .message = "invalid FASTA sequence byte", .location = ":2:2\n  byte: 0xc3\n" },
    };
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [1024]u8 = undefined;
    var expected_buffer: [1024]u8 = undefined;
    for (cases) |case| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "input.fa", .data = case.input });
        const result = try runForTest(&.{ "digest", input_path, "--digest", "trypsin", "--format", "count" }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        const expected = try std.fmt.bufPrint(&expected_buffer, "error: {s}\n  source: \"{f}\"{s}", .{ case.message, std.zig.fmtString(input_path), case.location });
        try std.testing.expectEqualStrings(expected, result.stderr);
    }

    try directory.dir.deleteFile(std.testing.io, "input.fa");
    const file_cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{ "digest", input_path, "--digest", "trypsin" }, .message = "cannot open FASTA input" },
        .{ .args = &.{ "rules", "--explain", "--rule-file", input_path }, .message = "cannot open rule file" },
    };
    for (file_cases) |case| {
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.failure, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        const expected = try std.fmt.bufPrint(&expected_buffer, "error: {s}\n  source: \"{f}\"\n  cause: FileNotFound\n", .{ case.message, std.zig.fmtString(input_path) });
        try std.testing.expectEqualStrings(expected, result.stderr);
    }
}

test "[failure] - [digest diagnostics]: names an invalid rule field with the position of its key, and a JSON error with its own" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = "" });
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"diagnostic","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const cases = [_]struct { document: []const u8, at: ?[]const u8 = null, detail: []const u8 }{
        .{ .document = "{\n]", .detail = ":2:1\n  cause: SyntaxError\n" },
        .{ .document = "[]", .at = "[]", .detail = "\n  field: \"$\"\n  detail: expected an object\n" },
        .{ .document = "{}", .detail = "\n  field: \"schema\"\n  detail: required field\n" },
        .{ .document = prefix ++ "\"kind\":\"regex\"}", .at = "\"kind\"", .detail = "\n  field: \"kind\"\n  detail: expected pockets, context, or no_cleavage\n" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":true}]}", .at = "\"before\"", .detail = "\n  field: \"accept[0].before\"\n  detail: expected an array\n" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"before\":[\"k\"]}]}", .at = "\"k\"", .detail = "\n  field: \"accept[0].before[0]\"\n  detail: expected at most 26 uppercase A-Z bytes\n" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{\"anchor\":\"start\"}]}", .at = "\"anchor\"", .detail = "\n  field: \"accept[0].anchor\"\n  detail: start requires a nonempty before array\n" },
        .{ .document = prefix ++ "\"kind\":\"context\",\"accept\":[{}],\"reject\":[{\"reject\":[]}]}", .at = "\"reject\":[]", .detail = "\n  field: \"reject[0].reject\"\n  detail: unknown field\n" },
        .{ .document = prefix ++ "\"kind\":\"no_cleavage\",\"bad\\nfield\":true}", .at = "\"bad\\nfield\"", .detail = "\n  field: \"[\\\"bad\\\\nfield\\\"]\"\n  detail: unknown field\n" },
        .{ .document = prefix ++ "\"kind\":\"no_cleavage\",\"" ++ "x" ** 129 ++ "\":true}", .detail = "\n  field: \"" ++ "x" ** 128 ++ "\" (truncated)\n  detail: unknown field\n" },
    };
    for (cases) |case| {
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = case.document });
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [1024]u8 = undefined;
        const result = try runForTest(&.{ "rules", "--explain", "--rule-file", rule_path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        var position_buffer: [32]u8 = undefined;
        const position = if (case.at) |at| try std.fmt.bufPrint(&position_buffer, ":1:{d}", .{std.mem.indexOf(u8, case.document, at).? + 1}) else "";
        var expected_buffer: [1024]u8 = undefined;
        const expected = try std.fmt.bufPrint(&expected_buffer, "error: invalid rule file\n  source: \"{f}\"{s}{s}", .{ std.zig.fmtString(rule_path), position, case.detail });
        try std.testing.expectEqualStrings(expected, result.stderr);
    }
}

test "[cli] - [profile inspection]: explains each custom rule kind without FASTA input" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = "" });
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);
    const prefix =
        \\{"schema":"zpx.rule.v1","name":"inspection","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal",
    ;
    const cases = [_]struct { fields: []const u8, kind: []const u8, rule: []const u8 }{
        .{ .fields = "\"kind\":\"pockets\",\"direction\":\"before\",\"cut\":\"DP\",\"restrict\":\"P\"}", .kind = "pockets", .rule = "  direction: before\n  cut: [DP]\n  restrict: [P]\n" },
        .{ .fields = "\"kind\":\"context\",\"accept\":[{\"before\":[\"K\"],\"reject\":[{\"after\":[\"P\"]}]}],\"reject\":[{\"before\":[\"K\",\"D\"]}]}", .kind = "context", .rule = "  accept[0]: before=[[K]] after=[] anchor=none\n  accept[0].reject[0]: before=[] after=[[P]] anchor=none\n  reject[0]: before=[[K],[D]] after=[] anchor=none\n" },
        .{ .fields = "\"kind\":\"no_cleavage\"}", .kind = "no_cleavage", .rule = "" },
    };
    const evidence =
        "evidence:\n" ++
        "  [0]\n" ++
        "    class: project_owned\n" ++
        "    relation: exact\n" ++
        "    source: project\n" ++
        "    selector: custom\n" ++
        "    revision: zpx\n" ++
        "    expression: bounded pockets, contexts, or no cleavage\n" ++
        "    note: executable custom input; no comparator is implied\n";
    for (cases) |case| {
        const document = try std.mem.concat(std.testing.allocator, u8, &.{ prefix, case.fields });
        defer std.testing.allocator.free(document);
        try directory.dir.writeFile(std.testing.io, .{ .sub_path = "rule.json", .data = document });
        var stdout_buffer: [4096]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(&.{ "rules", "--explain", "--rule-file", rule_path }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.success, result.exit_code);
        try std.testing.expectEqualStrings("", result.stderr);
        var expected_buffer: [4096]u8 = undefined;
        const expected = try std.fmt.bufPrint(
            &expected_buffer,
            "profile: inspection\nrule:\n  kind: {s}\n{s}{s}{s}",
            .{
                case.kind,
                case.rule,
                if (std.mem.eql(u8, case.kind, "context"))
                    "  context order: nearest to the bond first on each side\n" ++
                        "  example: MQD|A uses before=[[D],[Q],[M]] after=[[A]]\n" ++
                        "  anchor=start requires before to reach the protein start\n" ++
                        "  rejection: local reject blocks its accept alternative; global reject blocks every alternative\n" ++
                        "  example: a second accept for WK|P permits that cut despite a local reject for K|P, but a global reject for K|P blocks it\n"
                else
                    "",
                evidence,
            },
        );
        try std.testing.expectEqualStrings(expected, result.stdout);
    }
}

test "[cli] - [profile inspection]: renders context and no-cleavage rules" {
    var stdout_buffer: [8192]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;

    const context_args = [_][]const u8{ "rules", "--explain", "trypsin" };
    const context_result = try runForTest(context_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, context_result.exit_code);
    try std.testing.expectEqualStrings("", context_result.stderr);
    try std.testing.expect(std.mem.indexOf(
        u8,
        context_result.stdout,
        "summary: after KR; block P; allow WKP and MRP\nrule:\n" ++
            "  kind: context\n" ++
            "  accept[0]: before=[[KR]] after=[] anchor=none\n" ++
            "  accept[0].reject[0]: before=[[KR]] after=[[P]] anchor=none\n",
    ) != null);

    const no_cleavage_args = [_][]const u8{ "rules", "--explain", "no-cleavage" };
    const no_cleavage_result = try runForTest(no_cleavage_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, no_cleavage_result.exit_code);
    try std.testing.expectEqualStrings("", no_cleavage_result.stderr);
    try std.testing.expect(std.mem.indexOf(
        u8,
        no_cleavage_result.stdout,
        "summary: no internal cleavage sites\nrule:\n  kind: no_cleavage\n",
    ) != null);
}

test "[cli] - [profile inspection]: accepts residue flags and rejects digestion options" {
    var stdout_buffer: [4096]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const valid = try runForTest(
        &.{ "rules", "--explain", "--cut-after", "KR", "--restrict", "P" },
        &stdout_buffer,
        &stderr_buffer,
    );
    try std.testing.expectEqual(cli.Status.success, valid.exit_code);
    try std.testing.expectEqualStrings("", valid.stderr);
    try std.testing.expect(std.mem.startsWith(
        u8,
        valid.stdout,
        "profile: custom\nrule:\n" ++
            "  kind: pockets\n  direction: after\n  cut: [KR]\n  restrict: [P]\n",
    ));
    for ([_][2][]const u8{
        .{ "input.fa", "error: unexpected argument: \"input.fa\"\n" },
        .{ "--format", "error: unknown option: \"--format\"\n" },
    }) |case| {
        const refused = try runForTest(&.{ "rules", "--explain", "--cut-before", "D", case[0] }, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, refused.exit_code);
        try std.testing.expectEqualStrings(case[1], refused.stderr);
    }
    for ([_][]const []const u8{
        &.{ "rules", "--explain", "--cut-before", "D", "--missed", "1" },
        &.{ "rules", "--explain", "--cut-before", "D", "--length", "1:10" },
        &.{ "rules", "--explain", "--cut-before", "D", "--specificity", "semi" },
        &.{ "rules", "--explain", "--cut-before", "D", "--initiator-met" },
    }) |args| {
        const invalid = try runForTest(args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, invalid.exit_code);
        try std.testing.expectEqualStrings("", invalid.stdout);
        try std.testing.expectEqualStrings("error: --explain takes a rule alone, or a definition file\n", invalid.stderr);
    }
}

test "[cli] - [digest]: executes and rejects bounded custom rules" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const custom_args = [_][]const u8{
        "digest",
        "tests/data/digest.fa",
        "--cut-after",
        "K",
        "--format",
        "count",
    };
    const custom_result = try runForTest(custom_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, custom_result.exit_code);
    try std.testing.expectEqualStrings("records=4\tresidues=19\tsites=4\toccurrences=7\n", custom_result.stdout);
    try std.testing.expectEqualStrings("", custom_result.stderr);

    const conflict_args = [_][]const u8{
        "digest",
        "tests/data/digest.fa",
        "--digest",
        "trypsin",
        "--cut-after",
        "K",
    };
    const conflict_result = try runForTest(conflict_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, conflict_result.exit_code);
    try std.testing.expectEqualStrings(
        "error: profile and custom rule are both specified\n",
        conflict_result.stderr,
    );

    const invalid_args = [_][]const u8{
        "digest",
        "tests/data/digest.fa",
        "--cut-after",
        "k",
    };
    const invalid_result = try runForTest(invalid_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.usage, invalid_result.exit_code);
    try std.testing.expectEqualStrings("error: custom rule has invalid residue set\n", invalid_result.stderr);
}

test "[cli] - [digest]: loads a bounded versioned rule file" {
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "input.fa",
        .data = ">protein\nAAKRR\n",
    });
    try directory.dir.writeFile(std.testing.io, .{
        .sub_path = "rule.json",
        .data =
        \\{"schema":"zpx.rule.v1","name":"fixture","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"KR"}
        ,
    });
    const input_path = try directory.dir.realPathFileAlloc(std.testing.io, "input.fa", std.testing.allocator);
    defer std.testing.allocator.free(input_path);
    const rule_path = try directory.dir.realPathFileAlloc(std.testing.io, "rule.json", std.testing.allocator);
    defer std.testing.allocator.free(rule_path);

    const args = [_][]const u8{
        "digest",
        input_path,
        "--rule-file",
        rule_path,
        "--format",
        "count",
    };
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const result = try runForTest(args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expectEqualStrings(
        "records=1\tresidues=5\tsites=2\toccurrences=3\n",
        result.stdout,
    );
    try std.testing.expectEqualStrings("", result.stderr);
}

test "[cli] - [rule comparison]: reports the bonds only one rule cuts, with context, and counts them" {
    var stdout_buffer: [1024]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const rows = try runForTest(&.{ "rules", "--compare", "trypsin", "trypsin-no-proline", "tests/data/digest-profiles.fa" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, rows.exit_code);
    try std.testing.expectEqualStrings(
        "record\tidentifier\tbond\tcut_by\tcontext\n" ++
            "1\tprofile-differences\t3\ttrypsin-no-proline\tAAK|PAKR\n",
        rows.stdout,
    );
    try std.testing.expectEqualStrings("", rows.stderr);

    const counts = try runForTest(&.{ "rules", "--compare", "trypsin", "trypsin-no-proline", "tests/data/digest-profiles.fa", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, counts.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=23\tfirst_sites=4\tsecond_sites=5\tfirst_only=0\tsecond_only=1\n", counts.stdout);

    const file = try runForTest(&.{ "rules", "--compare", "tests/data/digest-rule-pockets.json", "trypsin-no-proline", "tests/data/digest-profiles.fa", "--format", "count" }, &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, file.exit_code);
    try std.testing.expectEqualStrings("records=3\tresidues=23\tfirst_sites=2\tsecond_sites=5\tfirst_only=0\tsecond_only=3\n", file.stdout);
}

test "[cli] - [rule comparison]: rejects incomplete and unknown requests with usage status" {
    const cases = [_]struct { args: []const []const u8, message: []const u8 }{
        .{ .args = &.{"rules"}, .message = "error: missing --list, --explain, or --compare\n" },
        .{ .args = &.{ "rules", "trypsin" }, .message = "error: unexpected argument: \"trypsin\"\n" },
        .{ .args = &.{ "rules", "--list", "extra" }, .message = "error: unexpected argument: \"extra\"\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin" }, .message = "error: --compare takes two rules, then INPUT\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low" }, .message = "error: missing FASTA input\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "Trypsin", "tests/data/digest.fa" }, .message = "error: unknown digest profile: \"Trypsin\"\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "tests/data/digest.fa" }, .message = "error: unknown digest profile: \"tests/data/digest.fa\"\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "--format", "fasta" }, .message = "error: invalid value: \"fasta\"\n  option: --format\n  detail: expected tsv or count\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "--format", "tsv", "--format", "count" }, .message = "error: repeated option: \"--format\"\n" },
        .{ .args = &.{ "rules", "--compare", "trypsin", "trypsin-low", "tests/data/digest.fa", "tests/data/digest.fa" }, .message = "error: unexpected argument: \"tests/data/digest.fa\"\n" },
        .{ .args = &.{ "digest", "--list-profiles" }, .message = "error: unknown option: \"--list-profiles\"\n" },
    };
    for (cases) |case| {
        var stdout_buffer: [256]u8 = undefined;
        var stderr_buffer: [256]u8 = undefined;
        const result = try runForTest(case.args, &stdout_buffer, &stderr_buffer);
        try std.testing.expectEqual(cli.Status.usage, result.exit_code);
        try std.testing.expectEqualStrings("", result.stdout);
        try std.testing.expectEqualStrings(case.message, result.stderr);
    }
}
