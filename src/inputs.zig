//! A job's inputs: FASTA paths, or `-` for standard input, each with the role it is declared
//! with, kept in reading order; and opening one as a FASTA reader. Commands open their inputs
//! here, except `check`, which opens its own for its two reads, and `decoy`, which sizes them.

const std = @import("std");

const fasta = @import("fasta.zig");

pub const Role = enum {
    target,
    contaminant,
    entrapment,
    decoy,
};

pub const Provenance = enum { read, generated };

pub const Side = enum { target, decoy };

pub fn sideOf(role: Role) Side {
    return if (role == .decoy) .decoy else .target;
}

pub fn movedByTag(tag: ?[]const u8, identifier: []const u8) bool {
    const declared = tag orelse return false;
    return std.mem.startsWith(u8, identifier, declared);
}

pub const Input = struct {
    path: []const u8,
    role: Role,
};

pub const MAX_INPUTS = 64;

pub const Inputs = struct {
    list: [MAX_INPUTS]Input = undefined,
    len: usize = 0,

    pub fn init(list: []const Input) error{TooManyInputs}!Inputs {
        var result: Inputs = .{};
        for (list) |input| try result.add(input);
        return result;
    }

    pub fn add(self: *Inputs, input: Input) error{TooManyInputs}!void {
        if (self.len == MAX_INPUTS) return error.TooManyInputs;
        var at = self.len;
        while (at > 0 and @intFromEnum(self.list[at - 1].role) > @intFromEnum(input.role)) : (at -= 1) {
            self.list[at] = self.list[at - 1];
        }
        self.list[at] = input;
        self.len += 1;
    }

    pub fn items(self: *const Inputs) []const Input {
        return self.list[0..self.len];
    }

    pub fn standardInputs(self: *const Inputs) usize {
        var count: usize = 0;
        for (self.items()) |input| count += @intFromBool(std.mem.eql(u8, input.path, "-"));
        return count;
    }
};

pub const Failure = struct {
    input: ?usize = null,
    line: usize = 0,
    column: usize = 0,
    byte: ?u8 = null,
    cause: ?anyerror = null,
    record: ?usize = null,
    tag: ?[]const u8 = null,
};

pub const Opened = struct {
    allocator: std.mem.Allocator,
    io: std.Io,
    file: ?std.Io.File,
    buffer: []u8,
    file_reader: *std.Io.File.Reader,
    reader: fasta.Reader,

    pub fn deinit(self: *Opened) void {
        self.reader.deinit();
        self.allocator.destroy(self.file_reader);
        self.allocator.free(self.buffer);
        if (self.file) |file| file.close(self.io);
    }

    pub fn failure(self: *const Opened, index: usize) ?Failure {
        const location = self.reader.failure() orelse return null;
        return .{
            .input = index,
            .line = location.line,
            .column = location.column,
            .byte = location.byte,
            .cause = self.file_reader.err,
        };
    }
};

pub fn openPath(allocator: std.mem.Allocator, io: std.Io, path: []const u8, input: u16, mode: fasta.Mode) (std.Io.File.OpenError || std.mem.Allocator.Error)!Opened {
    const is_stdin = std.mem.eql(u8, path, "-");
    const file = if (is_stdin) std.Io.File.stdin() else try std.Io.Dir.cwd().openFile(io, path, .{});
    errdefer if (!is_stdin) file.close(io);
    const buffer = try allocator.alloc(u8, READ_BYTES);
    errdefer allocator.free(buffer);
    const file_reader = try allocator.create(std.Io.File.Reader);
    file_reader.* = std.Io.File.readerStreaming(file, io, buffer);
    return .{
        .allocator = allocator,
        .io = io,
        .file = if (is_stdin) null else file,
        .buffer = buffer,
        .file_reader = file_reader,
        .reader = fasta.Reader.init(allocator, &file_reader.interface, input, mode),
    };
}

pub fn open(allocator: std.mem.Allocator, io: std.Io, list: *const Inputs, index: usize, mode: fasta.Mode, failure: *Failure) error{ OutOfMemory, InputOpenFailed }!Opened {
    return openPath(allocator, io, list.items()[index].path, @intCast(index), mode) catch |err| {
        if (err == error.OutOfMemory) return error.OutOfMemory;
        failure.* = .{ .input = index, .cause = err };
        return error.InputOpenFailed;
    };
}

const READ_BYTES = 64 << 10;

test "[unit] - [inputs]: inputs keep reading order by role, each role in the order added" {
    var list: Inputs = .{};
    try list.add(.{ .path = "decoys.fa", .role = .decoy });
    try list.add(.{ .path = "crap.fa", .role = .contaminant });
    try list.add(.{ .path = "human.fa", .role = .target });
    try list.add(.{ .path = "more.fa", .role = .contaminant });
    try list.add(.{ .path = "-", .role = .entrapment });
    const expected = [_][]const u8{ "human.fa", "crap.fa", "more.fa", "-", "decoys.fa" };
    for (expected, list.items()) |path, input| try std.testing.expectEqualStrings(path, input.path);
    try std.testing.expectEqual(@as(usize, 1), list.standardInputs());
    for (list.len..MAX_INPUTS) |_| try list.add(.{ .path = "x.fa", .role = .target });
    try std.testing.expectError(error.TooManyInputs, list.add(.{ .path = "x.fa", .role = .target }));
    const many = [_]Input{.{ .path = "x.fa", .role = .target }} ** (MAX_INPUTS + 1);
    try std.testing.expectError(error.TooManyInputs, Inputs.init(&many));
}
