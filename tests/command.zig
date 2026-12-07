//! Runs the zpx command line in process for the suites. `run` passes the arguments to `cli.run`
//! with fixed buffers for standard output and standard error and a scratch parent that does not
//! exist, and returns the status and both outputs. `expectUsageRefusal` expects status 2, no
//! output, and the given message; `expectNames` expects a directory to hold exactly the named
//! files. `pipe` gives a path that names a pipe holding the given bytes, as a shell's `<(...)`
//! does: a second open of the path finds the pipe already read. The bytes fit the pipe's buffer
//! (64 KiB on Linux), so no second process writes them.
//! `rowsOf` gives a table without the definition line above its header, and `writeSplitTargets`
//! writes four proteins as two files and as one, and returns the three paths.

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

pub const Pipe = struct {
    read_end: std.Io.File,
    path_bytes: [32]u8,
    path_len: usize,

    pub fn path(self: *const Pipe) []const u8 {
        return self.path_bytes[0..self.path_len];
    }

    pub fn close(self: *const Pipe) void {
        self.read_end.close(std.testing.io);
    }
};

pub fn pipe(bytes: []const u8) !Pipe {
    if (bytes.len > 64 << 10) return error.PipeTooSmall;
    const ends = try std.Io.Threaded.pipe2(.{ .CLOEXEC = true });
    const write_end: std.Io.File = .{ .handle = ends[1], .flags = .{ .nonblocking = false } };
    defer write_end.close(std.testing.io);
    try write_end.writeStreamingAll(std.testing.io, bytes);
    var result: Pipe = .{ .read_end = .{ .handle = ends[0], .flags = .{ .nonblocking = false } }, .path_bytes = undefined, .path_len = 0 };
    result.path_len = (try std.fmt.bufPrint(&result.path_bytes, "/proc/self/fd/{d}", .{ends[0]})).len;
    return result;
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

pub fn rowsOf(output: []const u8) []const u8 {
    if (output.len == 0 or output[0] != '#') return output;
    return output[std.mem.indexOfScalar(u8, output, '\n').? + 1 ..];
}

pub fn writeSplitTargets(allocator: std.mem.Allocator, directory: std.Io.Dir) ![3][:0]u8 {
    const first = ">p1 first\nMKWKRPAAKDEFK\n>p2\nAAKRPGGKLMR\n";
    const second = ">p3\nGGKLMRSTVWK\n>p4 last\nMKWKRPAAKDEFK\n";
    try directory.writeFile(std.testing.io, .{ .sub_path = "first.fa", .data = first });
    try directory.writeFile(std.testing.io, .{ .sub_path = "second.fa", .data = second });
    try directory.writeFile(std.testing.io, .{ .sub_path = "both.fa", .data = first ++ second });
    var paths: [3][:0]u8 = undefined;
    for (&paths, [_][]const u8{ "first.fa", "second.fa", "both.fa" }) |*path, name| path.* = try directory.realPathFileAlloc(std.testing.io, name, allocator);
    return paths;
}
