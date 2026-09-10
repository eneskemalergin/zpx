//! Runs the private `zpx` command.

const std = @import("std");

const cli = @import("cli");
const digest = @import("digest");
const zpeptide = @import("zpeptide");

const HELP_TEXT = "Usage: zpx [--help|--version|digest]\n";

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    var cursor = cli.Args.init(args);
    _ = cursor.next() orelse return error.MissingExecutableArgument;

    var stdout_buffer: [4096]u8 = undefined;
    var stdout_writer = std.Io.File.stdout().writer(init.io, &stdout_buffer);

    var stderr_buffer: [4096]u8 = undefined;
    var stderr_writer = std.Io.File.stderr().writer(init.io, &stderr_buffer);

    var exit_code = try run(
        init.gpa,
        init.io,
        &cursor,
        &stdout_writer.interface,
        &stderr_writer.interface,
    );
    stdout_writer.interface.flush() catch {
        if (exit_code == .success) {
            stderr_writer.interface.print("error: {s}\n", .{errorText(error.WriteFailed)}) catch {};
        }
        exit_code = .failure;
    };
    stderr_writer.interface.flush() catch {
        exit_code = .failure;
    };

    if (exit_code != .success) std.process.exit(@intFromEnum(exit_code));
}

// --- Command dispatch ---

fn run(
    allocator: std.mem.Allocator,
    io: std.Io,
    args: *cli.Args,
    stdout: *std.Io.Writer,
    stderr: *std.Io.Writer,
) !cli.Status {
    const first = args.next() orelse {
        try stdout.writeAll(HELP_TEXT);
        return .success;
    };

    if (std.mem.eql(u8, first, "--help")) {
        if (args.next()) |extra| {
            try stderr.print("error: unexpected argument: {s}\n{s}", .{ extra, HELP_TEXT });
            return .usage;
        }

        try stdout.writeAll(HELP_TEXT);
        return .success;
    }

    if (std.mem.eql(u8, first, "--version")) {
        if (args.next()) |extra| {
            try stderr.print("error: unexpected argument: {s}\n{s}", .{ extra, HELP_TEXT });
            return .usage;
        }

        try stdout.print("{s}\n", .{zpeptide.PRIVATE_VERSION});
        return .success;
    }

    if (std.mem.eql(u8, first, "digest")) {
        _ = digest.run(allocator, io, args, stdout) catch |err| {
            try stderr.print("error: {s}\n", .{errorText(err)});
            return if (isUsageError(err)) .usage else .failure;
        };
        return .success;
    }

    try stderr.print("error: unknown option: {s}\n{s}", .{ first, HELP_TEXT });
    return .usage;
}

// --- Diagnostics ---

fn isUsageError(err: anyerror) bool {
    return switch (err) {
        error.MissingInput,
        error.MissingDigest,
        error.MissingOptionValue,
        error.RepeatedOption,
        error.UnexpectedArgument,
        error.UnknownOption,
        error.UnknownProfile,
        error.InvalidFormat,
        error.InvalidLength,
        error.InvalidValue,
        => true,
        else => false,
    };
}

fn errorText(err: anyerror) []const u8 {
    return switch (err) {
        error.MissingInput => "missing FASTA input",
        error.MissingDigest => "missing --digest profile",
        error.MissingOptionValue => "missing option value",
        error.RepeatedOption => "repeated option",
        error.UnexpectedArgument => "unexpected argument",
        error.UnknownOption => "unknown option",
        error.UnknownProfile => "unknown digest profile",
        error.InvalidFormat => "invalid output format",
        error.InvalidLength => "invalid length range",
        error.InvalidValue => "invalid numeric value",
        error.InputOpenFailed => "cannot open FASTA input",
        error.ReadFailed => "FASTA read failed",
        error.SequenceBeforeHeader => "sequence before FASTA header",
        error.EmptyIdentifier => "empty FASTA identifier",
        error.InvalidIdentifierByte => "invalid FASTA identifier byte",
        error.InvalidSequenceByte => "invalid FASTA sequence byte",
        error.InputTooLarge => "input too large",
        error.CountOverflow => "digest count overflow",
        error.CounterOverflow => "digest counter overflow",
        error.InvalidField => "invalid tabular output field",
        error.WriteFailed => "output write failed",
        else => @errorName(err),
    };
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

    const exit_code = try run(
        std.testing.allocator,
        std.testing.io,
        &test_args,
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

// --- Tests ---

test "[unit] - [zpx]: writes help to stdout for empty and explicit help arguments" {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;

    const empty_args = [_][]const u8{};
    const empty_result = try runForTest(empty_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, empty_result.exit_code);
    try std.testing.expectEqualStrings(HELP_TEXT, empty_result.stdout);
    try std.testing.expectEqualStrings("", empty_result.stderr);

    const help_args = [_][]const u8{"--help"};
    const help_result = try runForTest(help_args[0..], &stdout_buffer, &stderr_buffer);
    try std.testing.expectEqual(cli.Status.success, help_result.exit_code);
    try std.testing.expectEqualStrings(HELP_TEXT, help_result.stdout);
    try std.testing.expectEqualStrings("", help_result.stderr);
}

test "[unit] - [zpx]: writes private version to stdout" {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const version_args = [_][]const u8{"--version"};

    const result = try runForTest(version_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.success, result.exit_code);
    try std.testing.expect(result.stdout.len > 0);
    try std.testing.expectEqual(@as(u8, '\n'), result.stdout[result.stdout.len - 1]);
    try std.testing.expectEqualStrings(
        zpeptide.PRIVATE_VERSION,
        result.stdout[0 .. result.stdout.len - 1],
    );
    try std.testing.expectEqualStrings("", result.stderr);
}

test "[unit] - [zpx]: rejects unknown arguments on stderr with usage status" {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const unknown_args = [_][]const u8{"--unknown"};

    const result = try runForTest(unknown_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(
        "error: unknown option: --unknown\n" ++ HELP_TEXT,
        result.stderr,
    );
}

test "[unit] - [zpx]: rejects extra arguments without partial output" {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [256]u8 = undefined;
    const extra_args = [_][]const u8{ "--help", "extra" };

    const result = try runForTest(extra_args[0..], &stdout_buffer, &stderr_buffer);

    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(
        "error: unexpected argument: extra\n" ++ HELP_TEXT,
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
            .message = "error: missing --digest profile\n",
        },
        .{
            .args = &[_][]const u8{ "digest", "tests/data/digest.fa", "--digest", "unknown" },
            .message = "error: unknown digest profile\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "--digest",
                "expasy:trypsin",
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
                "expasy:trypsin",
                "--missed",
                "1",
                "--missed",
                "2",
            },
            .message = "error: repeated option\n",
        },
        .{
            .args = &[_][]const u8{
                "digest",
                "tests/data/digest.fa",
                "tests/data/digest.fa",
                "--digest",
                "expasy:trypsin",
            },
            .message = "error: unexpected argument\n",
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
