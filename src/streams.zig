//! Streams: the inputs a job reads and how each is opened.
//!
//! - Inputs: FASTA paths, or `-` for standard input, each with the role it is declared with
//!   (`fasta.Role`). `Inputs` points at a list its caller holds, in reading order by role, at
//!   most `MAX_INPUTS` long, since a record names its input in 16 bits; `Inputs.order` sorts a
//!   list first. `open` opens one as a FASTA reader with a 64 KiB buffer. Commands open their inputs here, except `check`, which
//!   opens its own for its two reads, and `decoy`, which sizes them. A job that reads its inputs
//!   more than once first copies each input that cannot be read twice, standard input and any
//!   named pipe (a shell's `<(...)` among them), to scratch once (`spoolStreams`), and `open`,
//!   given those copies, reads the copy for such an input. An input that fails to open, read,
//!   or parse fills the job's `Failure` with its path, its position when known, and the record
//!   it stopped on with its identifier. `openHashed` opens an input the same way and hashes
//!   every byte the reader takes from it (`ContentHash`: XXH3-64, seed 0, and the byte count), so
//!   a job that records its inputs by content reads each once.
//! - Mapped files: `Mapped` maps a regular file read-only, every page shared with the page cache
//!   and none read until touched, so processes that map one file hold one copy of it; the bytes
//!   stay valid and unchanged until `deinit`, since zpx replaces a file it writes by rename.
//!   `releasePages` lets the kernel drop the pages of mapped bytes; a later touch reads them back.
//! - Outputs: a file a job writes besides standard output (`Output`). A path that names a regular
//!   file, or nothing yet, is written under a temporary name in its directory and replaces the
//!   path only when `publish` is called, so a failed job leaves the path as it was; a device, a
//!   pipe, or a symbolic link is written in place, as `/dev/stdout` must be. `publish` syncs the
//!   file's bytes, renames it over the path, then syncs the directory's entry, so after a crash the
//!   path names the old file or the whole new one. `createWhole` refuses any path but a regular
//!   file or nothing yet, for a file written out of order. `FileKey` names a regular file by its
//!   device and inode, the same through every path and link to it, so a command can tell that a
//!   file it would write is one it reads.

const std = @import("std");
const linux = std.os.linux;

const Failure = @import("failure.zig").Failure;
const fasta = @import("fasta.zig");
const spill = @import("spill.zig");

// --- Inputs ---

pub const Input = struct {
    path: []const u8,
    role: fasta.Role,
};

pub const MAX_INPUTS = std.math.maxInt(u16);

pub const Inputs = struct {
    list: []const Input = &.{},

    pub fn init(list: []const Input) error{ TooManyInputs, InputsOutOfOrder }!Inputs {
        if (list.len > MAX_INPUTS) return error.TooManyInputs;
        for (list[@min(1, list.len)..], 0..) |input, before| {
            if (@intFromEnum(list[before].role) > @intFromEnum(input.role)) return error.InputsOutOfOrder;
        }
        return .{ .list = list };
    }

    pub fn order(list: []Input) error{TooManyInputs}!Inputs {
        std.mem.sort(Input, list, {}, struct {
            fn lessThan(_: void, a: Input, b: Input) bool {
                return @intFromEnum(a.role) < @intFromEnum(b.role);
            }
        }.lessThan);
        return init(list) catch |err| switch (err) {
            error.InputsOutOfOrder => unreachable,
            error.TooManyInputs => error.TooManyInputs,
        };
    }

    pub fn items(self: *const Inputs) []const Input {
        return self.list;
    }

    pub fn standardInputCount(self: *const Inputs) usize {
        var count: usize = 0;
        for (self.items()) |input| count += @intFromBool(std.mem.eql(u8, input.path, "-"));
        return count;
    }
};

pub const Opened = struct {
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    file: ?std.Io.File,
    buffer: []u8,
    source: Source,
    reader: fasta.Reader,
    hashed: ?*std.Io.Reader.Hashed(ContentHash) = null,

    const Source = union(enum) {
        file: *std.Io.File.Reader,
        spooled: *spill.LogReader,
    };

    pub fn deinit(self: *Opened) void {
        self.reader.deinit();
        if (self.hashed) |hashed| {
            self.allocator.free(hashed.reader.buffer);
            self.allocator.destroy(hashed);
        }
        switch (self.source) {
            .file => |file_reader| self.allocator.destroy(file_reader),
            .spooled => |log_reader| {
                log_reader.deinit();
                self.allocator.destroy(log_reader);
            },
        }
        self.allocator.free(self.buffer);
        if (self.file) |file| file.close(self.io);
    }

    pub fn contentHash(self: *const Opened) ?ContentHash {
        return if (self.hashed) |hashed| hashed.hasher else null;
    }

    fn sourceReader(self: *const Opened) *std.Io.Reader {
        return switch (self.source) {
            .file => |file_reader| &file_reader.interface,
            .spooled => |log_reader| log_reader.interface(),
        };
    }

    pub fn stopped(self: *const Opened, at_record: bool) Failure {
        if (self.failure()) |found| return found;
        const count = self.reader.count();
        if (!at_record or count == 0) return .{};
        return .{ .path = self.path, .record = count - 1, .identifier = .init(self.reader.identifier()) };
    }

    pub fn failure(self: *const Opened) ?Failure {
        return self.reader.failureIn(self.path, switch (self.source) {
            .file => |file_reader| file_reader.err,
            .spooled => null,
        });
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
        .path = path,
        .file = if (is_stdin) null else file,
        .buffer = buffer,
        .source = .{ .file = file_reader },
        .reader = fasta.Reader.init(allocator, &file_reader.interface, input, mode),
    };
}

pub fn open(allocator: std.mem.Allocator, io: std.Io, list: *const Inputs, index: usize, mode: fasta.Mode, spooled: ?*const Spools, failure: *Failure) (spill.Error || error{InputOpenFailed})!Opened {
    const path = list.items()[index].path;
    if (spooled) |copies| {
        if (copies.of(index)) |log| return openSpooled(allocator, io, path, log, @intCast(index), mode);
    }
    return openInput(allocator, io, path, @intCast(index), mode, failure);
}

fn openSpooled(allocator: std.mem.Allocator, io: std.Io, path: []const u8, log: *const spill.Log, input: u16, mode: fasta.Mode) spill.Error!Opened {
    const buffer = try allocator.alloc(u8, READ_BYTES);
    errdefer allocator.free(buffer);
    const log_reader = try allocator.create(spill.LogReader);
    errdefer allocator.destroy(log_reader);
    log_reader.* = try log.reader(buffer);
    return .{
        .allocator = allocator,
        .io = io,
        .path = path,
        .file = null,
        .buffer = buffer,
        .source = .{ .spooled = log_reader },
        .reader = fasta.Reader.init(allocator, log_reader.interface(), input, mode),
    };
}

pub const Spools = struct {
    allocator: std.mem.Allocator,
    logs: []?spill.Log,

    pub fn init(allocator: std.mem.Allocator, inputs: usize) error{OutOfMemory}!Spools {
        const logs = try allocator.alloc(?spill.Log, inputs);
        @memset(logs, null);
        return .{ .allocator = allocator, .logs = logs };
    }

    pub fn of(self: *const Spools, index: usize) ?*const spill.Log {
        return if (self.logs[index]) |*log| log else null;
    }

    pub fn deinit(self: *Spools) void {
        for (self.logs) |*slot| {
            if (slot.*) |*log| log.deinit();
        }
        self.allocator.free(self.logs);
    }
};

pub fn spoolStreams(allocator: std.mem.Allocator, io: std.Io, list: *const Inputs, scratch: *spill.Scratch, failure: *Failure) (spill.Error || error{ ReadFailed, InputOpenFailed })!Spools {
    var spools = try Spools.init(allocator, list.items().len);
    errdefer spools.deinit();
    const buffer = try allocator.alloc(u8, READ_BYTES);
    defer allocator.free(buffer);
    for (list.items(), spools.logs) |input, *slot| {
        const is_stdin = std.mem.eql(u8, input.path, "-");
        if (!is_stdin and !isPipe(io, input.path)) continue;
        const file = if (is_stdin) std.Io.File.stdin() else std.Io.Dir.cwd().openFile(io, input.path, .{}) catch |err| {
            failure.* = .{ .path = input.path, .cause = err };
            return error.InputOpenFailed;
        };
        defer if (!is_stdin) file.close(io);
        slot.* = try spill.Log.init(allocator, scratch, READ_BYTES);
        var source = file.readerStreaming(io, buffer);
        spool(&source.interface, &slot.*.?) catch |err| {
            if (err == error.ReadFailed) failure.* = .{ .path = input.path, .cause = source.err };
            return err;
        };
    }
    return spools;
}

fn isPipe(io: std.Io, path: []const u8) bool {
    const found = std.Io.Dir.cwd().statFile(io, path, .{}) catch return false;
    return found.kind == .named_pipe;
}

fn spool(source: *std.Io.Reader, log: *spill.Log) (spill.Error || error{ReadFailed})!void {
    while (true) {
        const bytes = source.peekGreedy(1) catch |err| switch (err) {
            error.EndOfStream => break,
            error.ReadFailed => return error.ReadFailed,
        };
        try log.append(bytes);
        source.toss(bytes.len);
    }
    try log.finish();
}

pub const ContentHash = struct {
    hasher: std.hash.XxHash3 = .init(0),
    size: u64 = 0,

    pub fn update(self: *ContentHash, bytes: []const u8) void {
        self.hasher.update(bytes);
        self.size += bytes.len;
    }

    pub fn hash(self: ContentHash) u64 {
        var hasher = self.hasher;
        return hasher.final();
    }
};

pub fn openHashed(allocator: std.mem.Allocator, io: std.Io, list: *const Inputs, index: usize, failure: *Failure) (spill.Error || error{InputOpenFailed})!Opened {
    var opened = try open(allocator, io, list, index, .strict, null, failure);
    errdefer opened.deinit();
    const buffer = try allocator.alloc(u8, READ_BYTES);
    errdefer allocator.free(buffer);
    const hashed = try allocator.create(std.Io.Reader.Hashed(ContentHash));
    hashed.* = .init(opened.sourceReader(), .{}, buffer);
    opened.reader.deinit();
    opened.reader = fasta.Reader.init(allocator, &hashed.reader, @intCast(index), .strict);
    opened.hashed = hashed;
    return opened;
}

pub const Mapped = struct {
    file: std.Io.File,
    map: ?std.Io.File.MemoryMap,

    pub const OpenError = std.Io.File.OpenError || std.Io.File.StatError || std.Io.File.MemoryMap.CreateError || error{ NotRegularFile, FileTooBig };

    pub fn open(io: std.Io, path: []const u8) OpenError!Mapped {
        const file = try std.Io.Dir.cwd().openFile(io, path, .{});
        errdefer file.close(io);
        const found = try file.stat(io);
        if (found.kind != .file) return error.NotRegularFile;
        const len = std.math.cast(usize, found.size) orelse return error.FileTooBig;
        if (len == 0) return .{ .file = file, .map = null };
        const map = try file.createMemoryMap(io, .{ .len = len, .protection = .{ .read = true }, .populate = false });
        return .{ .file = file, .map = map };
    }

    pub fn bytes(self: *const Mapped) []align(std.heap.page_size_min) const u8 {
        return if (self.map) |map| map.memory else &.{};
    }

    pub fn deinit(self: *Mapped, io: std.Io) void {
        if (self.map) |*map| map.destroy(io);
        self.file.close(io);
    }
};

pub fn releasePages(bytes: []const u8) void {
    if (bytes.len == 0) return;
    const start: [*]align(std.heap.page_size_min) u8 = @ptrCast(@alignCast(@constCast(bytes.ptr)));
    std.posix.madvise(start, bytes.len, std.posix.MADV.DONTNEED) catch {};
}

pub fn openInput(allocator: std.mem.Allocator, io: std.Io, path: []const u8, index: u16, mode: fasta.Mode, failure: *Failure) error{ OutOfMemory, InputOpenFailed }!Opened {
    return openPath(allocator, io, path, index, mode) catch |err| {
        if (err == error.OutOfMemory) return error.OutOfMemory;
        failure.* = .{ .path = path, .cause = err };
        return error.InputOpenFailed;
    };
}

pub const READ_BYTES = 64 << 10;

// --- Outputs ---

pub const Output = struct {
    file: std.Io.File,
    atomic: ?std.Io.File.Atomic,

    pub fn create(io: std.Io, path: []const u8) (std.Io.Dir.CreateFileAtomicError || std.Io.File.OpenError)!Output {
        if (regularOrAbsent(io, path)) {
            const atomic = try std.Io.Dir.cwd().createFileAtomic(io, path, .{ .replace = true });
            return .{ .file = atomic.file, .atomic = atomic };
        }
        return .{ .file = try std.Io.Dir.cwd().createFile(io, path, .{}), .atomic = null };
    }

    pub fn createWhole(io: std.Io, path: []const u8) (std.Io.Dir.CreateFileAtomicError || std.Io.Dir.StatFileError || error{NotRegularFile})!Output {
        if (std.Io.Dir.cwd().statFile(io, path, .{ .follow_symlinks = false })) |found| {
            if (found.kind != .file) return error.NotRegularFile;
        } else |err| if (err != error.FileNotFound) return err;
        const atomic = try std.Io.Dir.cwd().createFileAtomic(io, path, .{ .replace = true });
        return .{ .file = atomic.file, .atomic = atomic };
    }

    pub const PublishError = std.Io.File.SyncError || std.Io.File.Atomic.ReplaceError || std.Io.Dir.OpenError;

    pub fn publish(self: *Output, io: std.Io) PublishError!void {
        const atomic = if (self.atomic) |*atomic| atomic else return;
        try atomic.file.sync(io);
        try atomic.replace(io);
        var dir = try atomic.dir.openDir(io, ".", .{ .iterate = true });
        defer dir.close(io);
        try (std.Io.File{ .handle = dir.handle, .flags = .{ .nonblocking = false } }).sync(io);
    }

    pub fn unlinkUnfinished(self: *const Output) void {
        const atomic = if (self.atomic) |*atomic| atomic else return;
        if (!atomic.file_exists) return;
        const name = std.fmt.hex(atomic.file_basename_hex) ++ [1]u8{0};
        _ = linux.unlinkat(atomic.dir.handle, name[0 .. name.len - 1 :0], 0);
    }

    pub fn deinit(self: *Output, io: std.Io) void {
        if (self.atomic) |*atomic| atomic.deinit(io) else self.file.close(io);
    }
};

pub const FileKey = struct {
    device: [2]u32,
    inode: u64,

    pub fn at(path: []const u8) ?FileKey {
        const name = std.posix.toPosixPath(path) catch return null;
        return find(linux.AT.FDCWD, &name, 0);
    }

    pub fn of(file: std.Io.File) ?FileKey {
        return find(file.handle, "", linux.AT.EMPTY_PATH);
    }

    fn find(handle: std.posix.fd_t, name: [*:0]const u8, flags: u32) ?FileKey {
        var found: linux.Statx = undefined;
        if (linux.errno(linux.statx(handle, name, flags, .{ .TYPE = true, .INO = true }, &found)) != .SUCCESS) return null;
        if (found.mode & linux.S.IFMT != linux.S.IFREG) return null;
        return .{ .device = .{ found.dev_major, found.dev_minor }, .inode = found.ino };
    }
};

fn regularOrAbsent(io: std.Io, path: []const u8) bool {
    const found = std.Io.Dir.cwd().statFile(io, path, .{ .follow_symlinks = false }) catch |err| return err == error.FileNotFound;
    return found.kind == .file;
}

// --- Tests ---

test "[unit] - [outputs]: a file has one key by every path, link, and handle, and only a regular file has one" {
    const io = std.testing.io;
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    try directory.dir.writeFile(io, .{ .sub_path = "a.fa", .data = ">a\nMK\n" });
    try directory.dir.writeFile(io, .{ .sub_path = "b.fa", .data = ">a\nMK\n" });
    try directory.dir.symLink(io, "a.fa", "link.fa", .{});
    try directory.dir.hardLink("a.fa", directory.dir, "hard.fa", io, .{});
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    var keys: [4]?FileKey = undefined;
    for (&keys, [_][]const u8{ "a.fa", "link.fa", "hard.fa", "b.fa" }) |*key, name| {
        const path = try std.fs.path.join(allocator, &.{ parent, name });
        defer allocator.free(path);
        key.* = FileKey.at(path);
        const file = try std.Io.Dir.cwd().openFile(io, path, .{});
        defer file.close(io);
        try std.testing.expectEqual(key.*.?, FileKey.of(file).?);
    }
    try std.testing.expectEqual(keys[0], keys[1]);
    try std.testing.expectEqual(keys[0], keys[2]);
    try std.testing.expect(!std.meta.eql(keys[0], keys[3]));
    try std.testing.expectEqual(null, FileKey.at(parent));
    try std.testing.expectEqual(null, FileKey.at("/dev/null"));
    try std.testing.expectEqual(null, FileKey.at("no/such/file"));
}

test "[unit] - [inputs]: any number of inputs is ordered by role, each role in the order given, up to the input number a space file holds" {
    var given = [_]Input{
        .{ .path = "decoys.fa", .role = .decoy },
        .{ .path = "crap.fa", .role = .contaminant },
        .{ .path = "human.fa", .role = .target },
        .{ .path = "more.fa", .role = .contaminant },
        .{ .path = "-", .role = .entrapment },
    };
    try std.testing.expectError(error.InputsOutOfOrder, Inputs.init(&given));
    const ordered = try Inputs.order(&given);
    const expected = [_][]const u8{ "human.fa", "crap.fa", "more.fa", "-", "decoys.fa" };
    for (expected, ordered.items()) |path, input| try std.testing.expectEqualStrings(path, input.path);
    try std.testing.expectEqual(@as(usize, 1), ordered.standardInputCount());
    try std.testing.expectEqual(5, (try Inputs.init(ordered.items())).items().len);

    const many = try std.testing.allocator.alloc(Input, MAX_INPUTS + 1);
    defer std.testing.allocator.free(many);
    @memset(many, .{ .path = "x.fa", .role = .target });
    try std.testing.expectEqual(MAX_INPUTS, (try Inputs.init(many[1..])).items().len);
    try std.testing.expectError(error.TooManyInputs, Inputs.init(many));
    try std.testing.expectError(error.TooManyInputs, Inputs.order(many));
}

fn proteinText(allocator: std.mem.Allocator, random: std.Random, records: usize) !std.ArrayList(u8) {
    var text: std.ArrayList(u8) = .empty;
    errdefer text.deinit(allocator);
    for (0..records) |index| {
        try text.print(allocator, ">p{d} protein {d}\n", .{ index, random.int(u16) });
        for (0..random.uintLessThan(usize, 90)) |_| try text.append(allocator, "ACDEFGHIKLMNPQRSTVWY"[random.uintLessThan(usize, 20)]);
        try text.append(allocator, '\n');
    }
    return text;
}

test "[property] - [inputs]: a hashed input reads the records a plain one does and hashes every byte it holds" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    const path = try std.fs.path.join(allocator, &.{ parent, "input.fa" });
    defer allocator.free(path);
    var prng = std.Random.DefaultPrng.init(0xd16e);
    var text = try proteinText(allocator, prng.random(), 1_200);
    defer text.deinit(allocator);
    const list = try Inputs.init(&.{.{ .path = path, .role = .target }});
    for ([_]usize{ 0, 1_000, READ_BYTES, text.items.len }) |wanted| {
        const len = std.mem.indexOfScalarPos(u8, text.items, wanted, '>') orelse text.items.len;
        try directory.dir.writeFile(io, .{ .sub_path = "input.fa", .data = text.items[0..len] });
        var direct_source = std.Io.Reader.fixed(text.items[0..len]);
        var direct = fasta.Reader.init(allocator, &direct_source, 0, .strict);
        defer direct.deinit();
        var failure: Failure = .{};
        var opened = try openHashed(allocator, io, &list, 0, &failure);
        defer opened.deinit();
        while (try direct.next()) |expected| {
            const record = (try opened.reader.next()).?;
            try std.testing.expectEqualStrings(expected.identifier, record.identifier);
            try std.testing.expectEqualStrings(expected.sequence, record.sequence);
        }
        try std.testing.expect((try opened.reader.next()) == null);
        const content = opened.contentHash().?;
        try std.testing.expectEqual(@as(u64, len), content.size);
        try std.testing.expectEqual(std.hash.XxHash3.hash(0, text.items[0..len]), content.hash());
    }
}

test "[property] - [inputs]: spooled standard input reads back as its records in memory and on disk, written to scratch only past its buffer" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    var prng = std.Random.DefaultPrng.init(0x5b001);
    var text = try proteinText(allocator, prng.random(), 1_200);
    defer text.deinit(allocator);
    const list = try Inputs.init(&.{.{ .path = "-", .role = .target }});
    for ([_]usize{ 0, 1_000, READ_BYTES, text.items.len }) |wanted| {
        const len = std.mem.indexOfScalarPos(u8, text.items, wanted, '>') orelse text.items.len;
        for ([_]spill.Place{ .memory, .{ .disk = parent } }) |place| {
            var scratch = spill.Scratch.init(allocator, io, place);
            defer scratch.deinit();
            var spools = try Spools.init(allocator, 1);
            defer spools.deinit();
            spools.logs[0] = try spill.Log.init(allocator, &scratch, READ_BYTES);
            var source = std.Io.Reader.fixed(text.items[0..len]);
            try spool(&source, &spools.logs[0].?);
            try std.testing.expectEqual(@as(u64, if (len > READ_BYTES) len else 0), scratch.written);

            var direct_source = std.Io.Reader.fixed(text.items[0..len]);
            var direct = fasta.Reader.init(allocator, &direct_source, 0, .strict);
            defer direct.deinit();
            var failure: Failure = .{};
            var opened = try open(allocator, io, &list, 0, .strict, &spools, &failure);
            defer opened.deinit();
            while (try direct.next()) |expected| {
                const record = (try opened.reader.next()).?;
                try std.testing.expectEqualStrings(expected.identifier, record.identifier);
                try std.testing.expectEqualStrings(expected.description, record.description);
                try std.testing.expectEqualStrings(expected.sequence, record.sequence);
            }
            try std.testing.expect((try opened.reader.next()) == null);
        }
    }
}

test "[failure] - [inputs]: a stream whose reading fails halfway is refused, not taken for its end" {
    var bytes = ">a\nMK".*;
    var source: std.Io.Reader = .{ .vtable = std.Io.Reader.failing.vtable, .buffer = &bytes, .seek = 0, .end = bytes.len };
    var scratch = spill.Scratch.init(std.testing.allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var log = try spill.Log.init(std.testing.allocator, &scratch, READ_BYTES);
    defer log.deinit();
    try std.testing.expectError(error.ReadFailed, spool(&source, &log));
}

test "[unit] - [outputs]: an unfinished file is unlinked by its handle alone, and the path it would replace stays" {
    const io = std.testing.io;
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    try directory.dir.writeFile(io, .{ .sub_path = "r.json", .data = "kept" });
    const path = try directory.dir.realPathFileAlloc(io, "r.json", allocator);
    defer allocator.free(path);
    var output = try Output.create(io, path);
    defer output.deinit(io);
    output.unlinkUnfinished();
    var entries = directory.dir.iterate();
    try std.testing.expectEqualStrings("r.json", (try entries.next(io)).?.name);
    try std.testing.expectEqual(null, try entries.next(io));
    var held: [8]u8 = undefined;
    try std.testing.expectEqualStrings("kept", try directory.dir.readFile(io, "r.json", &held));
}
