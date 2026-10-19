//! A job's inputs: FASTA paths, or `-` for standard input, each with the role it is declared
//! with, kept in reading order; and opening one as a FASTA reader. The library and the command
//! line order inputs here alike, and only here does zpx open an input file.

const std = @import("std");

const fasta = @import("fasta");

/// The role an input is declared with. A role is the caller's declaration, never inferred.
pub const Role = enum {
    target,
    contaminant,
    /// A foreign proteome known to be absent from the sample.
    entrapment,
    /// A database that already holds decoys: written as decoys, never transformed.
    decoy,
};

/// One input: a path, or `-` for standard input, and its role.
pub const Input = struct {
    path: []const u8,
    role: Role,
};

/// The most inputs one job takes.
pub const MAX_INPUTS = 64;

/// A job's inputs in reading order: by role (target, contaminant, entrapment, decoy), each role's
/// in the order added. An input's index in `items` names it in reports and failures.
pub const Inputs = struct {
    list: [MAX_INPUTS]Input = undefined,
    len: usize = 0,

    /// The inputs of `list`, put in reading order.
    pub fn init(list: []const Input) error{TooManyInputs}!Inputs {
        var result: Inputs = .{};
        for (list) |input| try result.add(input);
        return result;
    }

    /// Adds `input` after every input of its role and of the roles before it.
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

    /// How many of the inputs read standard input (`-`).
    pub fn standardInputs(self: *const Inputs) usize {
        var count: usize = 0;
        for (self.items()) |input| count += @intFromBool(std.mem.eql(u8, input.path, "-"));
        return count;
    }
};

/// Where a job stopped in one of its inputs, kept after the input is closed.
pub const Failure = struct {
    /// The input's index in the job's list; null while nothing has failed in an input.
    input: ?usize = null,
    /// One-based line and byte column, zero when the input could not be opened.
    line: usize = 0,
    column: usize = 0,
    byte: ?u8 = null,
    /// The error from opening or reading the file, when there was one.
    cause: ?anyerror = null,
    /// The zero-based record the job refused, when it refused one.
    record: ?usize = null,
};

/// An opened input: the file, or standard input, its read buffer, and a FASTA reader over them.
pub const Opened = struct {
    allocator: std.mem.Allocator,
    io: std.Io,
    /// Null for standard input, which is not closed.
    file: ?std.Io.File,
    buffer: []u8,
    /// On the heap, so the reader's pointer to it survives moving `Opened`.
    file_reader: *std.Io.File.Reader,
    reader: fasta.Reader,

    pub fn deinit(self: *Opened) void {
        self.reader.deinit();
        self.allocator.destroy(self.file_reader);
        self.allocator.free(self.buffer);
        if (self.file) |file| file.close(self.io);
    }

    /// Records in `failure` where the reader, input `index` of a job, failed, when it did.
    pub fn recordFailure(self: *const Opened, index: usize, failure: *Failure) void {
        const reader = &self.reader;
        if (reader.failure == null) return;
        failure.* = .{
            .input = index,
            .line = reader.line_number,
            .column = reader.failure_column,
            .byte = reader.failure_byte,
            .cause = self.file_reader.err,
        };
    }
};

/// Opens `path`, or standard input for `-`, as a FASTA reader whose records name `path`, which
/// it borrows.
pub fn openPath(allocator: std.mem.Allocator, io: std.Io, path: []const u8) (std.Io.File.OpenError || std.mem.Allocator.Error)!Opened {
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
        .reader = fasta.Reader.init(allocator, &file_reader.interface, path),
    };
}

/// Opens input `index` of `list`. When it cannot, `failure` names the input and the cause.
pub fn open(allocator: std.mem.Allocator, io: std.Io, list: *const Inputs, index: usize, failure: *Failure) error{ OutOfMemory, InputOpenFailed }!Opened {
    return openPath(allocator, io, list.items()[index].path) catch |err| {
        if (err == error.OutOfMemory) return error.OutOfMemory;
        failure.* = .{ .input = index, .cause = err };
        return error.InputOpenFailed;
    };
}

/// The read buffer of an opened input.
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
