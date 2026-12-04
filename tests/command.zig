//! Runs the zpx command line in process for the suites. `run` passes the arguments to `cli.run`
//! with fixed buffers for standard output and standard error and a scratch parent that does not
//! exist, and returns the status and both outputs. `expectUsageRefusal` expects status 2, no
//! output, and the given message; `expectNames` expects a directory to hold exactly the named
//! files.

const std = @import("std");

const cli = @import("main").cli;

pub const Run = struct {
    exit_code: cli.Status,
    stdout: []const u8,
    stderr: []const u8,
};

pub fn run(args: []const []const u8, stdout_buffer: []u8, stderr_buffer: []u8) !Run {
    var stdout = std.Io.Writer.fixed(stdout_buffer);
    var stderr = std.Io.Writer.fixed(stderr_buffer);

    const exit_code = cli.run(std.testing.allocator, std.testing.io, args, "/nonexistent/zpx-scratch-parent", &stdout, null, &stderr);
    try stdout.flush();
    try stderr.flush();

    return .{
        .exit_code = exit_code,
        .stdout = stdout.buffered(),
        .stderr = stderr.buffered(),
    };
}

pub fn expectUsageRefusal(args: []const []const u8, message: []const u8) !void {
    var stdout_buffer: [256]u8 = undefined;
    var stderr_buffer: [512]u8 = undefined;
    const result = try run(args, &stdout_buffer, &stderr_buffer);
    errdefer std.debug.print("args: {f}\n", .{std.json.fmt(args, .{})});
    try std.testing.expectEqual(cli.Status.usage, result.exit_code);
    try std.testing.expectEqualStrings("", result.stdout);
    try std.testing.expectEqualStrings(message, result.stderr);
}

pub fn expectNames(dir: *const std.Io.Dir, expected: []const []const u8) !void {
    var entries = dir.iterate();
    var names: usize = 0;
    while (try entries.next(std.testing.io)) |entry| {
        var found = false;
        for (expected) |name| found = found or std.mem.eql(u8, entry.name, name);
        if (!found) std.debug.print("unexpected file {s}\n", .{entry.name});
        try std.testing.expect(found);
        names += 1;
    }
    try std.testing.expectEqual(expected.len, names);
}
