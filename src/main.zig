//! The `zpx` command: one invocation runs one job, and `main` turns its outcome into output and
//! an exit status.
//!
//! - Main: the executable's root. It makes buffered writers for standard output (64 KiB, written
//!   at the file's current offset) and standard error, calls `cli.run` with the arguments,
//!   `TMPDIR`, and where the output's writer keeps the system's cause of a failed write, flushes,
//!   and returns the status `run` gives: 0 success, 1 failure, 2 usage error, 3 when `check` logs
//!   a problem, 141 when the reader closes standard output early. Returning, never exiting, lets
//!   the Debug build's allocator report a leak on every path, a failed job's included.
//! - Interrupts (`interrupts`): a job stopped by SIGINT, SIGTERM, or SIGHUP removes its scratch and
//!   its unfinished output, then ends by that signal, as it would without the handler; a signal the
//!   caller ignores stays ignored. The library never touches signals: `Scratch.unlinkAll` and
//!   `Output.unlinkUnfinished` only make system calls, so a caller's own handler may use them.
//! - Command line (`cli`): `run` takes the scratch parent from `TMPDIR` (`/var/tmp` when it is
//!   unset or empty), runs the command the first argument names, and prints the failure a job
//!   stopped on as its line; the library's catalog (`zpx.failure`) gives each error its text and
//!   its status. One parser: a command states its grammar as a table, each option's name, how
//!   its value parses (a flag, text, a number, one of an enum's names, daltons, a range), and the
//!   field it fills, and its positional; `parse` walks the arguments once against it and names
//!   the argument of any syntax error. The rule, role, and set option tables every command shares,
//!   the scratch place on disk or in memory, and reading rule and definition files, whose place
//!   and position a failure names. A help states each number a library constant holds from that
//!   constant (`number`, `daltons`).
//! - One part per command, `zpx digest`, `rules`, `decoy`, `check`, `mods`, and `space`: each
//!   parses its arguments into its job's library call and writes what the job returns. `check`
//!   reads its inputs leniently; `space` writes the table, its counts, or its plan, or creates
//!   its space file (`streams.Output.createWhole`) and publishes it when the job succeeds; `decoy`
//!   creates its report (`streams.Output`) before the job, so an unwritable path fails before
//!   any output, and a regular file's report replaces it only when the job succeeds.

const std = @import("std");
const linux = std.os.linux;

const zpx = @import("zpx");
const Failure = zpx.failure.Failure;

// --- Interrupts ---

const interrupts = struct {
    const SIGNALS = [_]std.posix.SIG{ .INT, .TERM, .HUP };
    var scratch: ?*const zpx.spill.Scratch = null;
    var output: ?*const ?zpx.streams.Output = null;

    fn clean(job_scratch: *const zpx.spill.Scratch, job_output: ?*const ?zpx.streams.Output) void {
        scratch = job_scratch;
        output = job_output;
        for (SIGNALS) |signal| {
            var before: std.posix.Sigaction = undefined;
            std.posix.sigaction(signal, null, &before);
            if (before.handler.handler == std.posix.SIG.IGN) continue;
            std.posix.sigaction(signal, &.{ .handler = .{ .handler = stop }, .mask = blocked(), .flags = linux.SA.RESETHAND }, null);
        }
    }

    fn done() void {
        _ = hold();
        scratch = null;
        output = null;
    }

    fn hold() std.posix.sigset_t {
        return change(&blocked());
    }

    fn held() std.posix.sigset_t {
        return change(&std.posix.sigemptyset());
    }

    fn change(more: *const std.posix.sigset_t) std.posix.sigset_t {
        var before: std.posix.sigset_t = undefined;
        std.posix.sigprocmask(std.posix.SIG.BLOCK, more, &before);
        return before;
    }

    fn release(before: std.posix.sigset_t) void {
        std.posix.sigprocmask(std.posix.SIG.SETMASK, &before, null);
    }

    fn blocked() std.posix.sigset_t {
        var set = std.posix.sigemptyset();
        for (SIGNALS) |signal| std.posix.sigaddset(&set, signal);
        return set;
    }

    fn stop(signal: std.posix.SIG) callconv(.c) void {
        if (output) |file| if (file.*) |*unfinished| unfinished.unlinkUnfinished();
        if (scratch) |files| files.unlinkAll();
        _ = linux.kill(linux.getpid(), signal);
    }
};

// --- Main ---

pub fn main(init: std.process.Init) !u8 {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len == 0) return error.MissingExecutableArgument;

    var stdout_buffer: [64 * 1024]u8 = undefined;
    var stdout_writer = std.Io.File.stdout().writerStreaming(init.io, &stdout_buffer);

    var stderr_buffer: [4096]u8 = undefined;
    var stderr_writer = std.Io.File.stderr().writerStreaming(init.io, &stderr_buffer);

    var exit_code = cli.run(init.gpa, init.io, args[1..], init.environ_map.get("TMPDIR"), &stdout_writer.interface, &stdout_writer.err, &stderr_writer.interface);
    const flushed = if (stdout_writer.interface.flush()) true else |_| false;
    const closed = if (stdout_writer.err) |err| err == error.BrokenPipe else false;
    if (exit_code == .closed or (closed and (exit_code == .success or exit_code == .findings))) return @intFromEnum(cli.Status.closed);
    if (!flushed and !closed) {
        if (exit_code == .success) {
            (Failure{ .cause = stdout_writer.err }).write(error.WriteFailed, &stderr_writer.interface) catch {};
        }
        exit_code = .failure;
    }
    stderr_writer.interface.flush() catch {
        exit_code = .failure;
    };

    return @intFromEnum(exit_code);
}

// --- Command line ---

pub const cli = struct {
    const definition = zpx.definition;
    const digest = zpx.digest;
    const fasta = zpx.fasta;
    const mass = zpx.mass;
    const mods = zpx.mods;
    const rules = zpx.rules;
    const spill = zpx.spill;
    const streams = zpx.streams;

    pub const Status = enum(u8) {
        success = 0,
        failure = 1,
        usage = 2,
        findings = 3,
        closed = 141,
    };

    pub const USAGE_TEXT =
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
        std.fmt.comptimePrint("Exit status: {d} success, {d} failure, {d} usage error, {d} when check finds malformed records, {d} when the reader closes the output early.\n", .{ @intFromEnum(Status.success), @intFromEnum(Status.failure), @intFromEnum(Status.usage), @intFromEnum(Status.findings), @intFromEnum(Status.closed) });

    pub fn scratchParent(tmpdir: ?[]const u8) []const u8 {
        const directory = tmpdir orelse return "/var/tmp";
        return if (directory.len > 0) directory else "/var/tmp";
    }

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: []const []const u8,
        tmpdir: ?[]const u8,
        stdout: *std.Io.Writer,
        stdout_error: ?*const ?std.Io.File.Writer.Error,
        stderr: *std.Io.Writer,
    ) Status {
        var cursor = Args.init(args);
        const signals = interrupts.held();
        defer interrupts.release(signals);
        return dispatch(allocator, io, &cursor, scratchParent(tmpdir), stdout, stdout_error, stderr) catch .failure;
    }

    fn dispatch(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *Args,
        scratch_parent: []const u8,
        stdout: *std.Io.Writer,
        stdout_error: ?*const ?std.Io.File.Writer.Error,
        stderr: *std.Io.Writer,
    ) !Status {
        const first = args.next() orelse {
            try stdout.writeAll(USAGE_TEXT);
            return .success;
        };

        const help = std.mem.eql(u8, first, "--help");
        if (help or std.mem.eql(u8, first, "--version")) {
            if (args.next()) |extra| {
                try (Failure{ .value = extra }).write(error.UnexpectedArgument, stderr);
                try stderr.writeAll(USAGE_TEXT);
                return .usage;
            }
            if (help) try stdout.writeAll(USAGE_TEXT) else try stdout.print("{f}\n", .{zpx.version});
            return .success;
        }

        inline for (COMMANDS) |entry| {
            if (std.mem.eql(u8, first, entry[0])) {
                var failure: Failure = .{};
                const takes_scratch = @typeInfo(@TypeOf(entry[1])).@"fn".params.len == 6;
                const outcome = (if (takes_scratch) entry[1](allocator, io, args, scratch_parent, stdout, &failure) else entry[1](allocator, io, args, stdout, &failure)) catch |err| {
                    if (failure.value == null and namesArgument(err)) failure.value = args.last;
                    if (err == error.WriteFailed and failure.cause == null) if (stdout_error) |cause| if (cause.*) |found| {
                        if (found == error.BrokenPipe) return .closed;
                        failure.cause = found;
                    };
                    try failure.write(err, stderr);
                    return exitStatus(err);
                };
                return if (@TypeOf(outcome) == bool and !outcome) .findings else .success;
            }
        }

        try (Failure{ .value = first }).write(if (first.len > 0 and first[0] == '-') error.UnknownOption else error.UnknownCommand, stderr);
        try stderr.writeAll(USAGE_TEXT);
        return .usage;
    }

    pub const COMMANDS = .{
        .{ "digest", digest_command.run },
        .{ "rules", rules_command.run },
        .{ "decoy", decoy_command.run },
        .{ "check", check_command.run },
        .{ "mods", mods_command.run },
        .{ "space", space_command.run },
    };

    fn exitStatus(err: anyerror) Status {
        const described = zpx.failure.describe(err) orelse return .failure;
        return if (zpx.failure.exitStatus(described.code.fault()) == 2) .usage else .failure;
    }

    fn namesArgument(err: anyerror) bool {
        return err == error.UnknownOption or err == error.UnexpectedArgument or err == error.RepeatedOption or err == error.MissingOptionValue;
    }

    pub const Args = struct {
        values: []const []const u8,
        index: usize = 0,
        last: ?[]const u8 = null,

        pub fn init(values: []const []const u8) Args {
            return .{ .values = values };
        }

        fn next(self: *Args) ?[]const u8 {
            if (self.index == self.values.len) return null;
            const value = self.values[self.index];
            self.index += 1;
            self.last = value;
            return value;
        }

        fn peek(self: *const Args) ?[]const u8 {
            if (self.index == self.values.len) return null;
            return self.values[self.index];
        }

        fn help(self: *Args, writer: *std.Io.Writer, text: []const u8) !bool {
            const first = self.peek() orelse return false;
            if (!std.mem.eql(u8, first, "--help")) return false;
            _ = self.next();
            try self.requireEnd();
            try writer.writeAll(text);
            return true;
        }

        fn requireEnd(self: *Args) error{UnexpectedArgument}!void {
            if (self.next() != null) return error.UnexpectedArgument;
        }
    };

    pub const ValueKind = union(enum) {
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

    pub const Option = struct { name: []const u8, value: ValueKind, field: []const u8 };

    pub const Grammar = struct { options: []const Option, positional: ?Option = null, required: bool = false };

    fn within(comptime prefix: []const u8, comptime options: []const Option) [options.len]Option {
        var result: [options.len]Option = undefined;
        for (options, &result) |option, *out| {
            out.* = option;
            out.field = prefix ++ "." ++ option.field;
        }
        return result;
    }

    fn unknownOption(given: []const u8, names: []const []const u8, failure: *Failure) error{UnknownOption} {
        var suggestion: zpx.failure.Suggestion = .{ .given = given };
        for (names) |name| suggestion.consider(name);
        failure.* = .{ .value = given, .suggestion = suggestion.best };
        return error.UnknownOption;
    }

    pub fn parse(comptime grammar: Grammar, allocator: std.mem.Allocator, args: *Args, request: anytype, failure: *Failure) !void {
        var positionals: usize = 0;
        while (args.next()) |arg| {
            if (arg.len > 0 and arg[0] == '-' and !std.mem.eql(u8, arg, "-")) {
                if (!try takeOption(grammar.options, allocator, arg, args, request, failure)) {
                    return unknownOption(arg, &comptime optionNames(grammar.options), failure);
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
                        failure.* = .{ .value = arg, .message = "only one " ++ positional.name ++ " is read" };
                        return error.UnexpectedArgument;
                    }
                    slot.* = arg;
                },
                .input => |role| try slot.append(allocator, .{ .path = arg, .role = role }),
                else => comptime unreachable,
            }
            positionals += 1;
        }
        if (grammar.required and positionals == 0) return error.MissingInput;
    }

    fn optionNames(comptime options: []const Option) [options.len][]const u8 {
        var result: [options.len][]const u8 = undefined;
        for (options, &result) |option, *name| name.* = option.name;
        return result;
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
            .input => |role| return slot.append(allocator, .{ .path = try valueOf(option, args, failure), .role = role }),
            else => {},
        }
        if (slot.* != null) return repeated(option, failure);
        const text = try valueOf(option, args, failure);
        errdefer failure.* = .{ .option = option.name, .value = text, .message = comptime expected(option.value) };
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

    fn expected(comptime value: ValueKind) ?[]const u8 {
        const Choice = switch (value) {
            .choice => |Choice| Choice,
            .length => return "expected MIN:MAX, such as 7:50 or 7:",
            else => return null,
        };
        const names = std.meta.fieldNames(Choice);
        var text: []const u8 = "expected " ++ names[0];
        for (names[1..], 1..) |name, index| text = text ++ (if (names.len == 2) " or " else if (index + 1 == names.len) ", or " else ", ") ++ name;
        return text;
    }

    fn number(comptime value: u64) []const u8 {
        const digits = std.fmt.comptimePrint("{d}", .{value});
        var text: []const u8 = "";
        for (digits, 0..) |digit, index| text = text ++ (if (index > 0 and (digits.len - index) % 3 == 0) "," else "") ++ .{digit};
        return text;
    }

    fn daltons(comptime nanodaltons: u64) []const u8 {
        const fraction = std.mem.trimEnd(u8, std.fmt.comptimePrint("{d:0>9}", .{nanodaltons % mass.PER_DALTON}), "0");
        return std.fmt.comptimePrint("{d}", .{nanodaltons / mass.PER_DALTON}) ++ (if (fraction.len > 0) "." ++ fraction else "");
    }

    fn saturate(comptime T: type, parsed: u64) T {
        return std.math.cast(T, parsed) orelse std.math.maxInt(T);
    }

    fn FieldOf(comptime T: type, comptime path: []const u8) type {
        const dot = std.mem.indexOfScalar(u8, path, '.') orelse return @FieldType(T, path);
        return FieldOf(@FieldType(T, path[0..dot]), path[dot + 1 ..]);
    }

    pub const Given = struct { name: []const u8, value: ?[]const u8 };

    pub fn nextGiven(comptime options: []const Option, args: []const []const u8, index: *usize) ?Given {
        while (index.* < args.len) {
            const name = args[index.*];
            index.* += 1;
            const takes = inline for (options) |option| {
                if (std.mem.eql(u8, name, option.name)) break option.value != .flag;
            } else continue;
            if (!takes) return .{ .name = name, .value = null };
            const value = if (index.* < args.len) args[index.*] else null;
            index.* += 1;
            return .{ .name = name, .value = value };
        }
        return null;
    }

    pub fn valueGiven(comptime options: []const Option, args: []const []const u8, name: []const u8) ?[]const u8 {
        var found: ?[]const u8 = null;
        var index: usize = 0;
        while (nextGiven(options, args, &index)) |given| {
            if (std.mem.eql(u8, given.name, name)) found = given.value;
        }
        return found;
    }

    fn fieldPtr(base: anytype, comptime path: []const u8) *FieldOf(@TypeOf(base.*), path) {
        const dot = comptime std.mem.indexOfScalar(u8, path, '.');
        if (dot) |at| return fieldPtr(&@field(base, path[0..at]), path[at + 1 ..]);
        return &@field(base, path);
    }

    fn parseDecimal(comptime T: type, text: []const u8) error{InvalidValue}!T {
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

    fn scratchPlace(parent: []const u8, in_memory: bool) spill.Place {
        return if (in_memory) .memory else .{ .disk = parent };
    }

    const Written = struct { option: []const u8, path: []const u8 };

    fn keepReadFiles(inputs: []const streams.Input, documents: []const ?[]const u8, written: ?Written, failure: *Failure) error{OutputIsInput}!void {
        const targets = [_]struct { []const u8, ?streams.FileKey }{
            .{ "standard output", .of(std.Io.File.stdout()) },
            if (written) |file| .{ file.option, .at(file.path) } else .{ "", null },
        };
        for (targets) |target| {
            const option, const key = target;
            const output = key orelse continue;
            for (inputs) |input| {
                const piped = std.mem.eql(u8, input.path, "-");
                const read = (if (piped) streams.FileKey.of(std.Io.File.stdin()) else streams.FileKey.at(input.path)) orelse continue;
                if (!std.meta.eql(output, read)) continue;
                failure.* = .{ .option = option, .value = input.path };
                return error.OutputIsInput;
            }
            for (documents) |document| {
                const path = document orelse continue;
                if (!std.meta.eql(output, streams.FileKey.at(path) orelse continue)) continue;
                failure.* = .{ .option = option, .value = path };
                return error.OutputIsInput;
            }
        }
    }

    const ROLE_OPTIONS = [_]cli.Option{
        .{ .name = "--contaminants", .value = .{ .input = .contaminant }, .field = "inputs" },
        .{ .name = "--entrapment", .value = .{ .input = .entrapment }, .field = "inputs" },
        .{ .name = "--decoy-input", .value = .{ .input = .decoy }, .field = "inputs" },
    };

    fn nameRule(comptime options: []const cli.Option, args: *const cli.Args, failure: *Failure) void {
        inline for (RuleOptions.OPTIONS) |option| {
            if (cli.valueGiven(options, args.values, option.name)) |value| {
                failure.* = .{ .option = option.name, .value = value };
                return;
            }
        }
    }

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

        fn given(self: RuleOptions) bool {
            return self.profile_name != null or self.rule_file != null or self.custom();
        }

        fn custom(self: RuleOptions) bool {
            return self.cut_after != null or self.cut_before != null or self.restrict != null;
        }

        fn load(self: RuleOptions, allocator: std.mem.Allocator, io: std.Io, owned: *?rules.OwnedRule, failure: *Failure) !?rules.Profile {
            var bytes: ?[]u8 = null;
            defer if (bytes) |held| allocator.free(held);
            const chosen = try self.source(allocator, io, &bytes, failure) orelse return null;
            var document: definition.Diagnostic = .{};
            return rules.load(allocator, chosen, owned, &document) catch |err| {
                switch (chosen) {
                    .document => {
                        noteDocument(&document, failure);
                        failure.path = self.rule_file;
                    },
                    .residues => self.describeResidues(err, failure),
                    .profile => |name| failure.* = .{ .option = "--digest", .value = name, .suggestion = rules.suggest(name) },
                    .value => {},
                }
                return err;
            };
        }

        fn source(self: RuleOptions, allocator: std.mem.Allocator, io: std.Io, bytes: *?[]u8, failure: *Failure) !?rules.Source {
            var sources: [3][]const u8 = undefined;
            var count: usize = 0;
            for ([_]struct { []const u8, bool }{ .{ "--digest", self.profile_name != null }, .{ "--rule-file", self.rule_file != null }, .{ self.customName(), self.custom() } }) |candidate| {
                if (!candidate[1]) continue;
                sources[count] = candidate[0];
                count += 1;
            }
            if (count > 1) {
                failure.* = .{ .option = sources[0], .value = sources[1] };
                return error.ConflictingProfileRule;
            }
            if (self.rule_file) |path| {
                errdefer failure.path = path;
                bytes.* = try readDocument(allocator, io, path, .rule_file, failure);
                return .{ .document = bytes.*.? };
            }
            if (self.cut_after != null and self.cut_before != null) return error.ConflictingRuleDirections;
            if (self.custom()) return .{ .residues = .{ .after = self.cut_after orelse "", .before = self.cut_before orelse "", .restrict = self.restrict orelse "" } };
            return .{ .profile = self.profile_name orelse return null };
        }

        fn givenName(self: RuleOptions) ?[]const u8 {
            if (self.profile_name != null) return "--digest";
            if (self.rule_file != null) return "--rule-file";
            return if (self.custom()) self.customName() else null;
        }

        fn customName(self: RuleOptions) []const u8 {
            return if (self.cut_after != null) "--cut-after" else if (self.cut_before != null) "--cut-before" else "--restrict";
        }

        fn describeResidues(self: RuleOptions, err: anyerror, failure: *Failure) void {
            for ([_]struct { []const u8, ?[]const u8 }{ .{ "--cut-after", self.cut_after }, .{ "--cut-before", self.cut_before }, .{ "--restrict", self.restrict } }) |set| {
                const text = set[1] orelse continue;
                if (err == error.RuleTooLong and text.len > zpx.rules.MAX_LISTED_RESIDUES) failure.* = .{ .option = set[0], .value = text };
                if (err != error.InvalidRuleResidue) continue;
                for (text) |byte| {
                    if (byte >= 'A' and byte <= 'Z') continue;
                    failure.* = .{ .option = set[0], .value = text, .byte = byte };
                    return;
                }
            }
        }
    };

    fn loadDefinition(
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

        fn settingsGiven(self: *const SetOptions) bool {
            return self.missed != null or self.length != null or self.specificity != null or self.initiator_met or self.ambiguity != null or
                self.mass_window != null or self.declarations.items.len > 0 or self.max_variable != null or self.strict_sites;
        }

        pub fn finish(
            self: *const SetOptions,
            allocator: std.mem.Allocator,
            io: std.Io,
            comptime options: []const cli.Option,
            args: *const cli.Args,
            owned: *?definition.Definition,
            failure: *Failure,
        ) !Made {
            if (self.definition_path) |path| {
                if (self.rule.given() or self.settingsGiven()) {
                    failure.* = .{ .option = firstGiven(options, args) };
                    return error.ConflictingDefinition;
                }
                return .{ .definition = try loadDefinition(allocator, io, path, owned, failure), .from_file = true };
            }
            var owned_rule: ?rules.OwnedRule = null;
            errdefer if (owned_rule) |*rule| rule.deinit();
            const without_enzyme = self.specificity == .none;
            const profile = try self.rule.load(allocator, io, &owned_rule, failure) orelse if (without_enzyme) try rules.resolve(rules.NO_CLEAVAGE) else return error.MissingDigest;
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
                failure.* = .{ .value = fault.declaration, .message = if (fault.message.len > 0) fault.message else null };
                if (fault.declaration) |text| {
                    for (self.declarations.items) |declaration| {
                        if (declaration.text.ptr == text.ptr) failure.option = if (declaration.kind == .fixed) "--fixed" else "--variable";
                    }
                } else if (optionFor(fault.parent orelse fault.key)) |option| {
                    failure.option = option.name;
                    if (option.takes_value) failure.value = cli.valueGiven(options, args.values, option.name);
                }
                if (fault.parent != null and std.mem.eql(u8, fault.key, "max")) failure.message = "the minimum is above the maximum";
                if (err == error.UnknownModification) failure.suggestion = mods.suggest(fault.declaration orelse "");
                return err;
            };
            owned_rule = null;
            if (without_enzyme and owned.*.?.length.max == null) {
                failure.* = .{ .option = "--specificity", .value = "none" };
                return error.NonSpecificWithoutMaximum;
            }
            return .{ .definition = &owned.*.?, .from_file = false };
        }

        fn optionFor(key: []const u8) ?struct { name: []const u8, takes_value: bool } {
            inline for (OPTIONS) |option| {
                const name = option.name[2..];
                if (name.len == key.len) {
                    for (name, key) |dashed, underscored| {
                        if (dashed != underscored and !(dashed == '-' and underscored == '_')) break;
                    } else return .{ .name = option.name, .takes_value = option.value != .flag };
                }
            }
            return null;
        }

        fn firstGiven(comptime options: []const cli.Option, args: *const cli.Args) ?[]const u8 {
            var index: usize = 0;
            while (cli.nextGiven(options, args.values, &index)) |given| {
                inline for (OPTIONS) |option| {
                    if (comptime std.mem.eql(u8, option.name, "--definition")) continue;
                    if (std.mem.eql(u8, given.name, option.name)) return option.name;
                }
            }
            return null;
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
        DefinitionFileOpenFailed,
        DefinitionFileReadFailed,
    } || std.mem.Allocator.Error)![]u8 {
        const file = std.Io.Dir.cwd().openFile(io, path, .{}) catch |err| {
            failure.cause = err;
            return if (kind == .rule_file) error.RuleFileOpenFailed else error.DefinitionFileOpenFailed;
        };
        defer file.close(io);

        var read_buffer: [8192]u8 = undefined;
        var file_reader = std.Io.File.readerStreaming(file, io, &read_buffer);
        return file_reader.interface.allocRemaining(allocator, .unlimited) catch |err| switch (err) {
            error.OutOfMemory, error.StreamTooLong => error.OutOfMemory,
            error.ReadFailed => blk: {
                failure.cause = file_reader.err;
                break :blk if (kind == .rule_file) error.RuleFileReadFailed else error.DefinitionFileReadFailed;
            },
        };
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
    const definition = zpx.definition;
    const digest = zpx.digest;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        writer: *std.Io.Writer,
        failure: *Failure,
    ) !digest.Summary {
        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();

        if (try args.help(writer, HELP_TEXT)) return .{};

        var arguments: Arguments = .{};
        defer arguments.set.deinit(allocator);
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);
        const made = try arguments.set.finish(allocator, io, GRAMMAR.options, args, &owned_definition, failure);
        try cli.keepReadFiles(&.{.{ .path = arguments.input.?, .role = .target }}, &.{ arguments.set.definition_path, arguments.set.rule.rule_file }, null, failure);
        return digest.run(allocator, io, .{ .input = arguments.input.?, .definition = made.definition, .format = arguments.format orelse .tsv }, writer, failure);
    }

    pub const Arguments = struct {
        input: ?[]const u8 = null,
        set: cli.SetOptions = .{},
        format: ?digest.Format = null,
    };

    pub const GRAMMAR = cli.Grammar{
        .options = &(cli.within("set", &cli.SetOptions.OPTIONS) ++ [_]cli.Option{.{ .name = "--format", .value = .{ .choice = digest.Format }, .field = "format" }}),
        .positional = .{ .name = "INPUT", .value = .text, .field = "input" },
        .required = true,
    };

    pub const HELP_TEXT =
        "Usage: zpx digest INPUT RULE [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]\n" ++
        "                  [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites] [--ambiguity skip|reject]\n" ++
        "                  [--format tsv|fasta|count|forms]\n" ++
        "       zpx digest INPUT --specificity none --length MIN:MAX, and any option above but --missed\n" ++
        "       zpx digest INPUT --definition PATH [--format tsv|fasta|count|forms]\n" ++
        "\n" ++
        "Cuts every protein of INPUT at the rule's sites and writes the peptides the options admit.\n" ++
        "INPUT is a FASTA path or - for standard input.\n" ++
        "RULE is --digest NAME (a catalog profile; zpx rules --list shows them, zpx rules --explain NAME one of them), --cut-after RESIDUES or --cut-before RESIDUES with optional --restrict RESIDUES, or --rule-file PATH.\n" ++
        "Defaults: --specificity full --missed 0 --length 1: --ambiguity skip --format tsv\n" ++
        "\n" ++
        "--specificity full keeps peptides whose both ends are cleavage sites or protein ends; semi needs one such end; none keeps every substring, as in HLA searches. It needs no RULE and records the profile no-cleavage when none is given.\n" ++
        "--missed N includes peptides with 0 through N internal cleavage sites; it is refused with --specificity none.\n" ++
        "--length MIN:MAX is inclusive; MIN is at least 1, and an empty MAX is unbounded. --specificity none needs a MAX, such as 8:12 for HLA class I or 12:25 for class II.\n" ++
        "--initiator-met also starts peptides after a protein-initial M; that bond is not a cleavage site and never counts as missed.\n" ++
        "--mass MIN:MAX keeps peptides whose neutral monoisotopic mass, residues plus water, is MIN to MAX daltons inclusive; an empty MAX is unbounded. Peptides holding B, J, X, or Z have no mass and are left out.\n" ++
        "--ambiguity skip leaves out only the peptides that need a mass and hold B, J, X, or Z; reject leaves out every record holding one, with or without --mass.\n" ++
        "Masses are exact decimals with at most nine places; residue masses sum AME2020 monoisotopic element masses.\n" ++
        "\n" ++
        "MOD is a ProForma 2.1 global modification without its angle brackets: [TERM]@POSITIONS, and for a variable one optionally ^N.\n" ++
        "TERM is a Unimod name (Oxidation, optionally U:Oxidation), a Unimod accession (UNIMOD:35), a formula (Formula:C2H3NO, isotopes as [13C2]), or a signed mass in daltons (+15.994915); its delta is within 288,230,376 Da of zero.\n" ++
        "POSITIONS lists residues and termini: M, S,T,Y, N-term, C-term, N-term:Q (a Q at the peptide's start), Protein-N-term, Protein-C-term, Protein-N-term:M.\n" ++
        "--fixed MOD places the modification on every position it matches; --variable MOD makes it optional there. Each repeats.\n" ++
        "A position takes at most one modification; a variable one placed on a fixed one's position replaces it.\n" ++
        "--max-variable N (0 to " ++ cli.number(zpx.mods.MAX_VARIABLE_LIMIT) ++ ") is the most variable modifications one peptidoform carries; it is required with --variable.\n" ++
        "A variable MOD ending in ^N (1 to " ++ cli.number(zpx.mods.MAX_VARIABLE_LIMIT) ++ "), as [Phospho]@S,T,Y^2, carries at most N of that modification in one peptidoform.\n" ++
        "--strict-sites refuses a Unimod modification on a position none of its Unimod specificities covers.\n" ++
        "Unimod is the snapshot of " ++ zpx.mods.SNAPSHOT ++ "; modification masses sum AME2020 element masses over each composition.\n" ++
        "\n" ++
        "--format tsv writes one row per peptide occurrence: record, identifier, start, end, missed, peptide.\n" ++
        "The tsv and forms tables start with one line above the column header: # and the whole set definition as a zpx.definition.v3 document, every default written out. Saved as a file, without the #, it is a definition that gives the same peptides. A reader of the table skips lines that start with #. An output without rows has neither line.\n" ++
        "--format fasta writes one record per peptide occurrence, headed by the protein's identifier.\n" ++
        "--format forms writes one row per peptidoform: record, identifier, start, end, missed, the ProForma 2.1 peptidoform with every modification inline, and its mass with nine decimals; --mass applies to that mass. Peptidoforms are at most " ++ cli.number(zpx.mods.MAX_PEPTIDE_LEN) ++ " residues long: an open --length maximum ends there, and a larger one is refused.\n" ++
        "--format count writes one line: records, residues, sites (internal cleavage sites), and occurrences (spans written); with --mass, skipped (occurrences left out for B, J, X, or Z); with --ambiguity reject, rejected (records). Modifications other than fixed ones on residues anywhere add skipped, peptidoforms, modifiable (occurrences a variable modification may take), and most_forms (the most forms of one occurrence).\n" ++
        "tsv and fasta write peptides, not peptidoforms: they take fixed modifications on residues anywhere, and only with --mass, whose masses those modifications shift. Other modifications need forms or count.\n" ++
        "Rows come in input order, then by start, then by end; a peptide that occurs twice is written twice.\n" ++
        "Lowercase letters are read as uppercase; A-Z are literal residues, not wildcards. A * at the end of a protein, the stop codon of a translated sequence, is left out; one inside it is read as X.\n" ++
        "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
        "One protein is held at a time, so memory grows only with the longest: about 2 bytes per residue, 10 to 20 with --mass or variable modifications, about 18 with --format forms.\n" ++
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
        failure: *Failure,
    ) !void {
        if (try args.help(writer, HELP_TEXT)) return;
        const request = args.next() orelse return error.MissingRulesMode;
        if (std.mem.eql(u8, request, "--list")) {
            try args.requireEnd();
            return rules.writeCatalog(writer);
        }
        if (std.mem.eql(u8, request, "--explain")) return explain(allocator, io, args, writer, failure);
        if (std.mem.eql(u8, request, "--compare")) return compareRules(allocator, io, args, writer, failure);
        if (request.len > 0 and request[0] == '-') return cli.unknownOption(request, &.{ "--list", "--explain", "--compare" }, failure);
        return error.UnexpectedArgument;
    }

    pub const HELP_TEXT =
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
            var set: cli.SetOptions = .{};
            defer set.deinit(allocator);
            try cli.parse(.{ .options = &cli.SetOptions.OPTIONS }, allocator, args, &set, failure);
            if (set.settingsGiven()) return error.SettingsWithExplain;
            const made = try set.finish(allocator, io, &cli.SetOptions.OPTIONS, args, &owned_definition, failure);
            return rules.writeExplanation(writer, made.definition.rule, if (made.from_file) made.definition else null);
        }
        const name = args.next() orelse return error.MissingOptionValue;
        try args.requireEnd();
        try rules.writeExplanation(writer, try resolve("--explain", name, failure), null);
    }

    fn compareRules(allocator: std.mem.Allocator, io: std.Io, args: *cli.Args, writer: *std.Io.Writer, failure: *Failure) !void {
        var owned: [2]?rules.OwnedRule = .{ null, null };
        defer for (&owned) |*slot| {
            if (slot.*) |*rule| rule.deinit();
        };
        var profiles: [2]rules.Profile = undefined;
        for (&profiles, &owned) |*profile, *slot| {
            const text = args.next() orelse return error.MissingComparedRules;
            if (text.len > 0 and text[0] == '-') return error.MissingComparedRules;
            profile.* = if (std.mem.endsWith(u8, text, ".json"))
                (try (cli.RuleOptions{ .rule_file = text }).load(allocator, io, slot, failure)).?
            else
                try resolve("--compare", text, failure);
        }

        var compared: Compared = .{};
        try cli.parse(COMPARE_GRAMMAR, allocator, args, &compared, failure);
        _ = try rules.compare(allocator, io, .{ .input = compared.input.?, .first = profiles[0], .second = profiles[1], .format = compared.format orelse .tsv }, writer, failure);
    }

    pub const Compared = struct { input: ?[]const u8 = null, format: ?rules.Format = null };

    pub const COMPARE_GRAMMAR = cli.Grammar{
        .options = &.{.{ .name = "--format", .value = .{ .choice = rules.Format }, .field = "format" }},
        .positional = .{ .name = "INPUT", .value = .text, .field = "input" },
        .required = true,
    };

    fn resolve(option: []const u8, name: []const u8, failure: *Failure) !rules.Profile {
        return rules.resolve(name) catch |err| {
            failure.* = .{ .option = option, .value = name, .suggestion = rules.suggest(name) };
            return err;
        };
    }
};

// --- zpx decoy ---

pub const decoy_command = struct {
    const decoy = zpx.decoy;
    const definition = zpx.definition;
    const streams = zpx.streams;
    const spill = zpx.spill;
    const rules = zpx.rules;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        scratch_parent: []const u8,
        writer: *std.Io.Writer,
        failure: *Failure,
    ) !void {
        if (try args.help(writer, HELP_TEXT)) return;

        var owned_rule: ?rules.OwnedRule = null;
        defer if (owned_rule) |*rule| rule.deinit();
        var arguments: Arguments = .{};
        defer arguments.inputs.deinit(allocator);
        const request = try parse(allocator, io, args, &arguments, &owned_rule, failure);

        decoy.validate(request.options, &request.inputs, failure) catch |err| {
            if (err == error.InvalidTag) failure.option = if (failure.value != null and failure.value.?.ptr == request.options.tag.ptr) "--tag" else "--entrapment-tag";
            if (err == error.InvalidEntrapmentCopies) failure.* = .{ .option = "--entrapment-copies", .value = cli.valueGiven(GRAMMAR.options, args.values, "--entrapment-copies") };
            if (err == error.RuleWithoutCleavageSide) cli.nameRule(GRAMMAR.options, args, failure);
            return err;
        };
        var scratch = spill.Scratch.init(allocator, io, cli.scratchPlace(scratch_parent, request.in_memory));
        defer scratch.deinit();
        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();
        const set = if (request.overlap) |path| try cli.loadDefinition(allocator, io, path, &owned_definition, failure) else null;

        try cli.keepReadFiles(request.inputs.items(), &.{request.overlap}, if (request.report) |path| .{ .option = "--report", .path = path } else null, failure);

        var report_buffer: [16 << 10]u8 = undefined;
        var report_file: ?streams.Output = null;
        defer if (report_file) |*output| output.deinit(io);
        var report: ?std.Io.File.Writer = null;
        interrupts.clean(&scratch, &report_file);
        defer interrupts.done();
        if (request.report) |path| {
            const held = interrupts.hold();
            defer interrupts.release(held);
            report_file = streams.Output.create(io, path) catch |err| {
                failure.* = .{ .path = path, .cause = err };
                return error.ReportWriteFailed;
            };
            report = report_file.?.file.writerStreaming(io, &report_buffer);
        }
        const job = decoy.Request{
            .inputs = &request.inputs,
            .settings = request.options,
            .order = request.order,
            .overlap = set,
            .overlap_path = request.overlap,
            .scratch = &scratch,
        };
        _ = decoy.run(allocator, io, job, .{ .data = writer, .report = if (report) |*opened| &opened.interface else null }, failure) catch |err| {
            if (report) |*opened| if (opened.err) |cause| {
                failure.* = .{ .path = request.report, .cause = cause };
                return error.ReportWriteFailed;
            };
            return err;
        };
        if (report) |*opened| {
            opened.interface.flush() catch {
                failure.* = .{ .path = request.report, .cause = opened.err };
                return error.ReportWriteFailed;
            };
            report_file.?.publish(io) catch |err| {
                failure.* = .{ .path = request.report, .cause = err };
                return error.ReportWriteFailed;
            };
        }
    }

    pub const HELP_TEXT =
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
        "reverse-switch and pseudo-reverse need a RULE whose cleavage residues sit on one side of the bond; a restriction does not change which residues reverse-switch moves, but it changes the sites pseudo-reverse keeps. The other methods take a RULE only with --entrapment-copies, which uses the same RULE.\n" ++
        "--keep-initiator keeps a leading M first; it applies to reverse and shuffle. --seed applies to shuffle and entrapment generation.\n" ++
        "\n" ++
        "Each INPUT is a target input, read in the order given. --contaminants and --entrapment add target-side inputs (an entrapment input is a proteome absent from the sample); --decoy-input adds a database of decoys. Each may repeat.\n" ++
        "Contaminants get decoys unless --contaminant-decoys no. Decoy-input records are written as decoys, with the tag in front when they lack it, and never transformed.\n" ++
        "--tagged fail stops at a target-side record whose identifier already carries a decoy tag: the tag given, or a common one (prefixes rev_, REV_, DECOY_, decoy_, XXX_, ##, shuffled_, random_; suffixes _REVERSED, -REVERSED, _reversed, _DECOY, _decoy, _shuffled, _random); pass writes such a record where the target-side records go, never decoys it again. The report counts it under tagged_records, not among the decoys of its role; with --overlap, its peptides count as decoys.\n" ++
        "--order interleaved writes each target-side record, then its decoy; targets-first writes every target-side record, then every decoy; decoys-only writes the decoys alone. Decoy-input records come last in every order.\n" ++
        "Records are written as >IDENTIFIER, a space and the description when there is one, then the uppercase sequence on one line. A * at the end of a protein, the stop codon of a translated sequence, is left out; one inside it is read as X.\n" ++
        "\n" ++
        "--entrapment-copies N (1 to " ++ cli.number(zpx.decoy.MAX_ENTRAPMENT_COPIES) ++ ") writes N shuffled-peptide entrapment proteins after each target, named TAG, the copy number, _, and the target's identifier (--entrapment-tag), each with its decoy. It needs the RULE of the search, and --digest no-cleavage for a search without an enzyme: each piece between sites is shuffled among letters the rule treats alike, so sites, lengths, and composition stay; a piece of 5 or more residues equal to a target-side piece under I = L is shuffled again, up to 20 draws in all, else left as the target's.\n" ++
        "--order targets-first and --entrapment-copies read the target-side inputs more than once: standard input and any named pipe, such as <(zcat db.fa.gz), are first copied to scratch disk, as many bytes as each holds (in memory with --in-memory), and each pass reads the copy.\n" ++
        "Entrapment generation sorts the target side's pieces, and the shuffles that may equal one, on scratch disk in under 55 MiB of memory on a typical proteome, less for a small target side (its filter of the target side's pieces takes two bits per input byte, up to " ++ cli.number(zpx.decoy.ENTRAPMENT_FILTER_BYTES >> 20) ++ " MiB), and more with one very long protein: about 1 byte per target-side residue, and 1 to 1.6 bytes per target residue for each copy, in a directory under $TMPDIR, else /var/tmp, removed at exit, also when the job is interrupted; --in-memory keeps them in memory instead.\n" ++
        "\n" ++
        "--report PATH writes a zpx.decoy-report.v4 JSON document: the set definition of --overlap, written out whole, or null; the settings; per role, the records and residues read and the decoys written; the tagged records passed; the entrapment pieces shuffled; and with --overlap, the peptide and duplicates sections.\n" ++
        "--overlap DEFINITION adds the peptide section to the report (it needs --report). DEFINITION is a zpx.definition.v3 file (v2 is also read), as --definition elsewhere; every record read and every decoy written is digested under it.\n" ++
        "The section gives per role the occurrences, distinct peptides, peptides shared by two or more records, and unique ones; distinct peptides per side; target-side peptides also among the decoys, exactly and under I = L; distinct decoy peptides over distinct target-side peptides; the total variation distance between their length distributions; and with entrapment, its peptides also among the targets and contaminants and the entrapment ratio. The duplicates section counts duplicate identifiers and sequences.\n" ++
        "Equal peptides are grouped exactly in a " ++ cli.number(zpx.overlap.Analysis.PEPTIDE_TABLE_BYTES >> 20) ++ " MiB table; past it, every peptide occurrence goes to scratch disk in partitions by hash, about 25 bytes each: about 15 bytes per input residue full tryptic and 470 semi-specific, since decoys double what is written. Duplicates are counted the same way, every identifier and sequence in tables of " ++ cli.number(zpx.overlap.DuplicateTally.TABLE_BYTES >> 20) ++ " MiB, past which they go there too, about 2.4 bytes per input residue. The job holds under 40 MiB of memory on a typical proteome, and one very long protein raises it; it writes into a directory under $TMPDIR, else /var/tmp, removed at exit, also when the job is interrupted. It reads and writes at disk speed: use a fast SSD.\n" ++
        "--in-memory keeps that scratch data in memory instead, as much memory as the disk it saves; use it only where the scratch disk is slow or small.\n" ++
        "Output from a failed command may be partial and must be discarded.\n";

    const Request = struct {
        inputs: streams.Inputs,
        options: decoy.Options,
        order: decoy.Order,
        report: ?[]const u8,
        overlap: ?[]const u8 = null,
        in_memory: bool = false,
    };

    const Answer = enum { yes, no };

    pub const Arguments = struct {
        inputs: std.ArrayList(streams.Input) = .empty,
        rule: cli.RuleOptions = .{},
        method: ?std.meta.Tag(decoy.Method) = null,
        order: ?decoy.Order = null,
        tagged: ?decoy.Tagged = null,
        tag: ?[]const u8 = null,
        seed: ?u64 = null,
        keep_initiator: bool = false,
        report: ?[]const u8 = null,
        contaminant_decoys: ?Answer = null,
        entrapment_copies: ?u16 = null,
        entrapment_tag: ?[]const u8 = null,
        overlap: ?[]const u8 = null,
        in_memory: bool = false,
    };

    pub const GRAMMAR = cli.Grammar{
        .options = &(cli.within("rule", &cli.RuleOptions.OPTIONS) ++ cli.ROLE_OPTIONS ++ [_]cli.Option{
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

    pub fn parse(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        arguments: *Arguments,
        owned_rule: *?rules.OwnedRule,
        failure: *Failure,
    ) !Request {
        try cli.parse(GRAMMAR, allocator, args, arguments, failure);

        const chosen = arguments.method orelse std.meta.activeTag((decoy.Options{}).method);
        const uses_rule = chosen == .@"reverse-switch" or chosen == .@"pseudo-reverse";
        const has_rule = arguments.rule.given();
        const generates_entrapment = arguments.entrapment_copies != null;
        if (arguments.entrapment_tag != null and !generates_entrapment) return error.EntrapmentTagWithoutCopies;
        if (has_rule and !uses_rule and !generates_entrapment) {
            failure.* = .{ .value = @tagName(chosen), .option = arguments.rule.givenName() };
            return error.UnexpectedDecoyRule;
        }
        if (!has_rule and (uses_rule or generates_entrapment)) {
            if (!uses_rule) return error.EntrapmentWithoutRule;
            failure.* = .{ .option = "--method", .value = @tagName(chosen) };
            return error.MissingDecoyRule;
        }
        if (arguments.seed != null and chosen != .shuffle and !generates_entrapment) return error.SeedWithoutShuffle;
        if (arguments.keep_initiator and uses_rule) {
            failure.* = .{ .value = @tagName(chosen) };
            return error.InitiatorNotKept;
        }
        if (arguments.overlap != null and arguments.report == null) return error.OverlapWithoutReport;

        const profile = try arguments.rule.load(allocator, io, owned_rule, failure);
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
        if (arguments.entrapment_copies) |given| {
            const copies = std.math.cast(u8, given) orelse {
                failure.* = .{ .option = "--entrapment-copies", .value = cli.valueGiven(GRAMMAR.options, args.values, "--entrapment-copies") };
                return error.InvalidEntrapmentCopies;
            };
            options.entrapment = .{ .copies = copies, .rule = profile.?, .seed = seed };
            if (arguments.entrapment_tag) |value| options.entrapment.?.tag = value;
        }
        return .{
            .inputs = try streams.Inputs.order(arguments.inputs.items),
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
    const streams = zpx.streams;
    const spill = zpx.spill;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        scratch_parent: []const u8,
        writer: *std.Io.Writer,
        failure: *Failure,
    ) !bool {
        if (try args.help(writer, HELP_TEXT)) return true;

        var arguments: Arguments = .{};
        defer arguments.tags.deinit(allocator);
        defer arguments.inputs.deinit(allocator);
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);
        const job_inputs = try streams.Inputs.order(arguments.inputs.items);
        if (arguments.decoy_tag != null and arguments.definition_path == null) return error.DecoyTagWithoutDefinition;
        check.validate(&job_inputs, arguments.tags.items, arguments.decoy_tag, failure) catch |err| {
            if (err == error.InvalidTag) failure.option = if (failure.value != null and arguments.decoy_tag != null and failure.value.?.ptr == arguments.decoy_tag.?.ptr) "--decoy-tag" else "--tag";
            return err;
        };

        var scratch = spill.Scratch.init(allocator, io, cli.scratchPlace(scratch_parent, arguments.in_memory));
        defer scratch.deinit();
        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();
        const set = if (arguments.definition_path) |path| try cli.loadDefinition(allocator, io, path, &owned_definition, failure) else null;

        try cli.keepReadFiles(job_inputs.items(), &.{arguments.definition_path}, null, failure);
        interrupts.clean(&scratch, null);
        defer interrupts.done();
        const request = check.Request{ .inputs = &job_inputs, .extra_tags = arguments.tags.items, .decoy_tag = arguments.decoy_tag, .definition = set, .scratch = &scratch };
        const summary = check.run(allocator, io, request, writer, failure) catch |err| {
            switch (err) {
                error.TooManyTags => failure.option = "--tag",
                else => {},
            }
            return err;
        };
        return summary.valid();
    }

    pub const Arguments = struct {
        inputs: std.ArrayList(streams.Input) = .empty,
        tags: std.ArrayList([]const u8) = .empty,
        decoy_tag: ?[]const u8 = null,
        definition_path: ?[]const u8 = null,
        in_memory: bool = false,
    };

    pub const GRAMMAR = cli.Grammar{
        .options = &(cli.ROLE_OPTIONS ++ [_]cli.Option{
            .{ .name = "--tag", .value = .texts, .field = "tags" },
            .{ .name = "--decoy-tag", .value = .text, .field = "decoy_tag" },
            .{ .name = "--in-memory", .value = .flag, .field = "in_memory" },
            .{ .name = "--definition", .value = .text, .field = "definition_path" },
        }),
        .positional = .{ .name = "INPUT", .value = .{ .input = .target }, .field = "inputs" },
        .required = true,
    };

    pub const HELP_TEXT =
        "Usage: zpx check INPUT... [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]... [--tag TEXT]... [--definition PATH [--decoy-tag TEXT]] [--in-memory]\n" ++
        "\n" ++
        "Reads every input to the end and writes a zpx.check-report.v4 JSON report: the set definition of --definition, written out whole, or null; the declared decoy tag; per input, whether it starts with a byte-order mark, its records, residues, empty records, and shortest and longest sequence; records and residues per role; the residue census and the records holding B, J, O, U, X, or Z; malformed records with their locations; duplicate identifiers and sequences; records carrying decoy tags; and valid, whether no problem is logged.\n" ++
        "Each INPUT is a target input, read in the order given; --contaminants, --entrapment, and --decoy-input add inputs with those roles. Each may repeat. One input may be - for standard input.\n" ++
        "Malformed records are logged, not fatal: a non-blank line before the first header is skipped, a blank or control-byte identifier and a description with a control byte other than tab are kept as read, and a byte that is not a letter in a sequence is dropped. All are counted; the first " ++ cli.number(zpx.fasta.IssueLog.CAPACITY) ++ " are listed with input, line, column, and byte. A UTF-8 byte-order mark at the start of an input is skipped, and so is a * that ends a protein, the stop codon of a translated sequence; a * inside one is read as X. Neither is malformed: ending_stops and inside_stops count them for each input.\n" ++
        "Common decoy tags are the prefixes rev_, REV_, DECOY_, decoy_, XXX_, ##, shuffled_, and random_ and the suffixes _REVERSED, -REVERSED, _reversed, _DECOY, _decoy, _shuffled, and _random; --tag adds a prefix to look for, up to " ++ cli.number(zpx.check.MAX_EXTRA_TAGS) ++ " of them. A tag found is counted; it moves no record unless --decoy-tag declares it.\n" ++
        "--definition PATH digests every record under a zpx.definition.v3 file (v2 is also read) and adds the peptide section of zpx decoy --overlap: counts per role (occurrences, distinct, shared by two or more records, unique), distinct peptides per side, collisions between them exactly and under I = L, the distinct ratio, the length distance, and with entrapment, its known peptides and ratio. The decoy side there is the decoy inputs and, with --decoy-tag TEXT, the records whose identifier starts with TEXT; tags found otherwise are reported, never acted on. Equal peptides are grouped exactly in a " ++ cli.number(zpx.overlap.Analysis.PEPTIDE_TABLE_BYTES >> 20) ++ " MiB table; past it, every peptide occurrence goes to scratch disk in partitions by hash, about 25 bytes each: about 6.4 bytes per residue full tryptic, 118 semi-specific.\n" ++
        "Duplicates are counted in two reads. The first sorts a 16-byte pair for each identifier and each sequence, its hash and its record's place, on scratch disk; the second reads again only the records whose hash another record shares, and counts their bytes, so the counts are exact and a hash collision costs time, never a count. An input that changes between the reads fails the check. Standard input and any named pipe, such as <(zcat db.fa.gz), are first copied to the scratch, as many bytes as each holds, and then read twice like a path. Without --definition the check holds under 6 MiB of memory on a proteome of typical protein lengths; with it, under 24 MiB. Memory also grows with the longest record, so one very long protein raises the peak. It writes into a directory under $TMPDIR, else /var/tmp, removed at exit, also when the check is interrupted. It reads and writes at disk speed: use a fast SSD.\n" ++
        "--in-memory keeps that scratch data in memory instead, as much memory as the disk it saves; use it only where the scratch disk is slow or small.\n" ++
        std.fmt.comptimePrint("Exit status: {d} when no problem is logged, {d} when the report is complete but a problem is logged, {d} when the check fails, {d} for usage errors, {d} when the reader closes the output early.\n", .{ @intFromEnum(cli.Status.success), @intFromEnum(cli.Status.findings), @intFromEnum(cli.Status.failure), @intFromEnum(cli.Status.usage), @intFromEnum(cli.Status.closed) }) ++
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
        failure: *Failure,
    ) !void {
        if (try args.help(writer, HELP_TEXT)) return;
        var arguments: Arguments = .{};
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);
        const modes = @as(u8, @intFromBool(arguments.list)) + @intFromBool(arguments.explain != null) + @intFromBool(arguments.mass != null);
        if (modes == 0) return error.MissingMode;
        if (modes > 1) {
            var modes_given: [2][]const u8 = undefined;
            var count: usize = 0;
            var index: usize = 0;
            while (cli.nextGiven(GRAMMAR.options, args.values, &index)) |option| {
                const mode = std.mem.eql(u8, option.name, "--list") or std.mem.eql(u8, option.name, "--explain") or std.mem.eql(u8, option.name, "--mass");
                if (!mode or count == 2) continue;
                modes_given[count] = option.name;
                count += 1;
            }
            if (count == 2) failure.* = .{ .option = modes_given[0], .value = modes_given[1] };
            return error.ConflictingModes;
        }
        if (arguments.mass == null and (arguments.tolerance != null or arguments.combinations != null)) {
            failure.* = .{ .option = if (arguments.tolerance != null) "--tolerance" else "--combinations" };
            return error.MassOptionsWithoutMass;
        }
        const chosen: Mode = if (arguments.list) .list else if (arguments.explain != null) .explain else .mass;
        const explained = arguments.explain orelse "";
        switch (chosen) {
            .list => try mods.writeTable(writer),
            .explain => mods.writeExplanation(writer, explained) catch |err| {
                if (err != error.WriteFailed) failure.* = .{ .option = "--explain", .value = explained, .suggestion = if (err == error.UnknownModification) mods.suggest(explained) else null };
                return err;
            },
            .mass => try mods.writeMatches(allocator, writer, arguments.mass.?, arguments.tolerance orelse mods.DEFAULT_TOLERANCE, arguments.combinations == .@"2"),
        }
    }

    const Mode = enum { list, explain, mass };

    pub const Arguments = struct {
        list: bool = false,
        explain: ?[]const u8 = null,
        mass: ?mass.Delta = null,
        tolerance: ?mass.Mass = null,
        combinations: ?enum { @"1", @"2" } = null,
    };

    pub const GRAMMAR = cli.Grammar{ .options = &.{
        .{ .name = "--list", .value = .flag, .field = "list" },
        .{ .name = "--explain", .value = .text, .field = "explain" },
        .{ .name = "--mass", .value = .signed_daltons, .field = "mass" },
        .{ .name = "--tolerance", .value = .daltons, .field = "tolerance" },
        .{ .name = "--combinations", .value = .{ .choice = @typeInfo(@FieldType(Arguments, "combinations")).optional.child }, .field = "combinations" },
    } };

    pub const HELP_TEXT =
        "Usage: zpx mods --list\n" ++
        "       zpx mods --explain MOD\n" ++
        "       zpx mods --mass DELTA [--tolerance DA] [--combinations 1|2]\n" ++
        "\n" ++
        "The Unimod snapshot of " ++ mods.SNAPSHOT ++ ", every record compiled in; deltas sum AME2020 element masses over each composition.\n" ++
        "--list writes TSV: accession, name, delta, unimod_delta (as Unimod tabulates it), formula (usable as Formula:), and unimod_sites (Unimod's specificities as ProForma positions, joined by commas so they read as a declaration's POSITIONS).\n" ++
        "--explain MOD explains a declaration ([Oxidation]@M^2) or a bare term (Oxidation, UNIMOD:35, Formula:C2H3NO, +15.994915), one key per line, in --list's formats: term, accession, name, delta, unimod_delta, formula, and unimod_sites, then for a declaration positions, cap, and within_unimod_sites (whether Unimod's sites cover every position).\n" ++
        "--mass DELTA writes TSV of every record whose delta is within --tolerance daltons of DELTA (default " ++ cli.daltons(zpx.mods.DEFAULT_TOLERANCE) ++ "); --combinations 2 (default 1) adds every unordered pair of records, a record with itself included, whose summed delta is.\n" ++
        "Its columns are error (delta minus DELTA), delta, accessions, and names, a pair's joined by +; the closest come first.\n" ++
        "Masses are read and written as exact decimals with at most nine places.\n";
};

// --- zpx space ---

pub const space_command = struct {
    const definition = zpx.definition;
    const overlap = zpx.overlap;
    const streams = zpx.streams;
    const space = zpx.space;
    const spill = zpx.spill;

    pub fn run(
        allocator: std.mem.Allocator,
        io: std.Io,
        args: *cli.Args,
        scratch_parent: []const u8,
        writer: *std.Io.Writer,
        failure: *Failure,
    ) !void {
        if (try args.help(writer, HELP_TEXT)) return;

        var owned_definition: ?definition.Definition = null;
        defer if (owned_definition) |*parsed| parsed.deinit();
        var arguments: Arguments = .{};
        defer arguments.set.deinit(allocator);
        defer arguments.inputs.deinit(allocator);
        try cli.parse(GRAMMAR, allocator, args, &arguments, failure);
        const job_inputs = try streams.Inputs.order(arguments.inputs.items);
        const made = try arguments.set.finish(allocator, io, GRAMMAR.options, args, &owned_definition, failure);
        const format = arguments.format orelse .tsv;
        if (arguments.output != null and format != .mzpithos) return error.OutputWithoutMzpithos;
        try cli.keepReadFiles(job_inputs.items(), &.{ arguments.set.definition_path, arguments.set.rule.rule_file }, if (arguments.output) |path| .{ .option = "--output", .path = path } else null, failure);

        var scratch = spill.Scratch.init(allocator, io, cli.scratchPlace(scratch_parent, arguments.in_memory));
        defer scratch.deinit();
        var output: ?streams.Output = null;
        defer if (output) |*file| file.deinit(io);
        interrupts.clean(&scratch, &output);
        defer interrupts.done();
        var holdings: ?space.Holdings = null;
        defer if (holdings) |*held| held.deinit(allocator);
        const job = space.Request{
            .inputs = &job_inputs,
            .definition = made.definition,
            .decoys = arguments.decoys,
            .identity = arguments.identity,
            .format = switch (format) {
                .mzpithos => .{ .mzpithos = try createFile(io, arguments.output orelse return error.MzpithosWithoutOutput, &output, failure) },
                inline else => |plain| plain,
            },
            .scratch = &scratch,
            .holdings = &holdings,
        };
        const summary = space.run(allocator, io, job, writer, failure) catch |err| {
            if (err == error.WriteFailed and output != null) failure.path = arguments.output;
            if (err == error.StatedInDefinition) failure.option = if (arguments.decoys != null and job.definition.decoys != null) "--decoys" else "--identity";
            if (err == error.RuleWithoutCleavageSide) cli.nameRule(GRAMMAR.options, args, failure);
            return err;
        };
        if (output) |*file| file.publish(io) catch |err| {
            failure.* = .{ .path = arguments.output, .cause = err };
            return error.WriteFailed;
        };
        if (summary == .file) {
            try space.writeFileLine(writer, summary.file, job.definition);
            if (holdings) |*held| try space.writeHoldings(writer, held, job.inputs);
        }
    }

    fn createFile(io: std.Io, path: []const u8, output: *?streams.Output, failure: *Failure) !zpx.mzpithos.Sink {
        if (std.mem.eql(u8, path, "-")) {
            failure.value = path;
            return error.OutputNotRegularFile;
        }
        const held = interrupts.hold();
        defer interrupts.release(held);
        const created = streams.Output.createWhole(io, path) catch |err| {
            if (err == error.NotRegularFile) {
                failure.value = path;
                return error.OutputNotRegularFile;
            }
            failure.* = .{ .path = path, .cause = err };
            return error.WriteFailed;
        };
        output.* = created;
        return .{ .file = .{ .file = created.file, .io = io } };
    }

    pub const Arguments = struct {
        inputs: std.ArrayList(streams.Input) = .empty,
        set: cli.SetOptions = .{},
        decoys: ?definition.Decoys.Method = null,
        identity: ?overlap.Policy = null,
        format: ?space.Format.Name = null,
        output: ?[]const u8 = null,
        in_memory: bool = false,
    };

    pub const GRAMMAR = cli.Grammar{
        .options = &(cli.within("set", &cli.SetOptions.OPTIONS) ++ cli.ROLE_OPTIONS ++ [_]cli.Option{
            .{ .name = "--decoys", .value = .{ .choice = definition.Decoys.Method }, .field = "decoys" },
            .{ .name = "--identity", .value = .{ .choice = overlap.Policy }, .field = "identity" },
            .{ .name = "--format", .value = .{ .choice = space.Format.Name }, .field = "format" },
            .{ .name = "--output", .value = .text, .field = "output" },
            .{ .name = "--in-memory", .value = .flag, .field = "in_memory" },
        }),
        .positional = .{ .name = "INPUT", .value = .{ .input = .target }, .field = "inputs" },
        .required = true,
    };

    pub const HELP_TEXT =
        "Usage: zpx space INPUT... RULE [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]\n" ++
        "                 [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites] [--ambiguity skip|reject]\n" ++
        "                 [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
        "                 [--decoys enzyme-reverse|both-ends-reverse|none] [--identity il|exact] [--format tsv|count|plan|mzpithos] [--output PATH] [--in-memory]\n" ++
        "       zpx space INPUT... --specificity none --length MIN:MAX, and any option above but --missed\n" ++
        "       zpx space INPUT --definition PATH [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]...\n" ++
        "                 [--decoys enzyme-reverse|both-ends-reverse|none] [--identity il|exact] [--format tsv|count|plan|mzpithos] [--output PATH] [--in-memory]\n" ++
        "\n" ++
        "Writes the search space of one set definition: every distinct target peptidoform with its exact mass, how many proteins hold it and the first of them, and its decoy.\n" ++
        "RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES; RULE and the digestion and modification options are those of zpx digest (see zpx digest --help).\n" ++
        "--mass bounds each peptidoform's mass, its modifications included.\n" ++
        "Each INPUT is a target input, read in the order given; --contaminants and --entrapment add target-side inputs, and --decoy-input a database that already holds decoys (it needs --decoys none). Each may repeat. One input may be - for standard input.\n" ++
        "Defaults: --decoys enzyme-reverse --identity il --format tsv\n" ++
        "With --definition, --decoys and --identity set what the file leaves unstated; for a setting its decoys or identity field states, the option is refused.\n" ++
        "\n" ++
        "--decoys enzyme-reverse gives each distinct target peptidoform one decoy: its residues reversed with the cleavage-side residue kept in place (the C-terminal one for rules that cut after a residue, the N-terminal one for rules that cut before), modifications moving with their residues and terminal group modifications staying. It needs a rule with one cleavage side. --decoys both-ends-reverse keeps both the first and the last residue in place and reverses the rest, with any rule; a peptide of three residues or fewer is its own decoy, flagged as a collision. --decoys none makes no decoys.\n" ++
        "A decoy whose residues equal a target's is kept and flagged as a collision; modifications are not compared. --identity il reads I as L in that comparison, exact compares the residues as written; entries stay distinct by their residues as written either way.\n" ++
        "Peptides containing B, J, X, or Z have no mass and are left out and counted as skipped; under --ambiguity reject, the records holding them are left out whole and counted as rejected. The space holds peptides of at most " ++ cli.number(zpx.mods.MAX_PEPTIDE_LEN) ++ " residues: an open --length maximum ends there, and a larger one is refused.\n" ++
        "The proteins and their identifiers are spooled to scratch disk, about 1 byte per residue, and the space is built in slices of peptide mass in under 40 MiB of memory. One very long protein raises the peak, and so do very long identifiers when the table is written, which names the proteins of a slice. A peptide mass that a slice's " ++ cli.number(zpx.space.SLICE_BYTES >> 20) ++ " MiB cannot hold, or whose peptides and forms take more than " ++ cli.number(zpx.space.GROUP_BYTES >> 20) ++ " MiB more, is sorted on scratch and built one peptide at a time. One pass over the proteins serves up to " ++ cli.number(zpx.space.PASS_SLICES) ++ " slices: it keeps the first in memory and writes each span occurrence of the others to scratch, " ++ cli.number(zpx.space.HEADER_BYTES) ++ " bytes and its residues, and each slice is read back in turn; with trypsin, 2 missed cleavages, and lengths 7 to 50, about 9 bytes per residue in all full tryptic and 160 semi-specific, at most " ++ cli.number(zpx.space.PASS_BYTES >> 30) ++ " GiB per pass, or " ++ cli.number(zpx.space.PASS_SPOOL_FACTOR) ++ " times the spooled proteins on a larger input. --format count and --format mzpithos build most spaces of peptides of at most " ++ cli.number(zpx.space.PACKED_LETTERS) ++ " residues without slices, and write 8 bytes a span occurrence instead, all in one pass: about 1.3 GB for the human proteome at lengths 12 to 25 without an enzyme. Scratch goes into a directory under $TMPDIR, else /var/tmp, removed at exit, also when the job is interrupted. The output is the same whatever the slices and passes.\n" ++
        "--in-memory holds the proteins in memory instead (one byte per residue, their identifiers, and 16 bytes per record) and reads them again for each slice, writing nothing to disk; past 4 GiB of residues or of identifiers it keeps them in memory as it would spool them to scratch. Use it only where the scratch disk is slow or small.\n" ++
        "\n" ++
        "Entries are ordered by peptide mass without variable modifications and terminal ones (residues, fixed modifications on residues anywhere, and water), then targets before decoys, then residues, then modifications by position.\n" ++
        "--format tsv writes one line, # and the whole set definition as a zpx.definition.v3 document with the decoys and the identity policy used, then the column header and one row per entry: entry, role, peptidoform (ProForma 2.1), mass, pair (a target's decoy or a decoy's target), collision (decoys), records and occurrences holding it, sources (the input roles), and the first occurrence: input, record, identifier, start, end. A decoy carries its target's occurrences.\n" ++
        "--format count writes the exact counts after the build: records, residues, occurrences (spans with a form in the mass bounds), skipped, peptidoforms (their forms in the bounds, before deduplication), rejected under --ambiguity reject, targets, decoys, collisions.\n" ++
        "With two inputs or more, a line for each input follows, then one for each role: peptides, the distinct peptides it holds, and only, those that no other input, or no other role, holds. Under --identity il, spellings that differ in I and L are one peptide. An input's own peptides are compared with those of its side: targets, contaminants, and entrapment, or decoy inputs.\n" ++
        "--format plan writes the counts known before the build, from one counting pass that builds nothing: records, residues, occurrences, skipped, peptidoforms, and rejected under --ambiguity reject.\n" ++
        "--format mzpithos writes the space to --output PATH, which it needs, as one mzPithos file of kind zpx.space: each distinct peptide of the target side and of supplied decoys with a form in the mass bounds, with its peptide mass, the protein ends its occurrences take, whether its decoy (a supplied decoy itself) collides, the input roles holding it, its missed cleavages, how many of its residues each variable modification may take, and every occurrence; each protein read, its identifier, and its description; each input's role, size, and XXH3-64 hash; the counts of --format count; and the whole set definition with the decoys and the identity policy used. The file is kind version 3; a space past 4,294,967,295 residues or span occurrences is written as version 4, whose peptide and repeat references are 64 bits. Decoys and modified forms are not stored: the zpx library derives them from the definition when it reads the file, so of its size only the count of target-side forms by mass, at most about 256 KiB, grows with the modifications. PATH is a regular file or a path that names nothing yet: the file is written under a temporary name in its directory and replaces PATH only when the build succeeds. Once it does, standard output gets the --format count line with the file's identity added, identity= and 16 hexadecimal digits, and the lines for each input and role. The file adds about 2.5 MiB of memory to the build's, and up to 8 bytes a protein, and spools its columns to scratch: 17 bytes a peptide and one more for each variable modification that takes residues, 8 a repeated occurrence, and 22 and the identifier and description a protein.\n" ++
        "Record numbers and coordinates are zero-based; a peptide spans [start, end) of its protein.\n" ++
        "Output from a failed command may be partial and must be discarded.\n";
};
