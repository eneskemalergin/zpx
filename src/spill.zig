//! Sorting in fixed memory: records fill a buffer of `buffer_bytes`; a full buffer is sorted and
//! written out as one run; reading merges the runs, at most `fan_in` at a time. Runs go to a
//! scratch directory on disk, or, in memory mode, to memory: the same algorithm, holding in memory
//! what disk mode writes. Records that fit one buffer never leave it, and then no scratch
//! directory is made.
//!
//! A record is a key, compared byte by byte, and a value of fixed length, not compared. Records
//! with equal keys come out in the order they were added.

const std = @import("std");

const sort = @import("sort");

/// The sort buffer: 16 MiB sorted faster than 64 or 256 MiB in every measured case, its pieces
/// staying in the CPU caches.
pub const buffer_bytes = 16 << 20;
/// Runs merged at once. Each holds one read buffer of `read_bytes` while merging.
pub const fan_in = 256;
const read_bytes = 64 << 10;
const write_bytes = 128 << 10;

/// Where runs go: a new directory under `disk`, a parent directory, or memory.
pub const Place = union(enum) {
    disk: []const u8,
    memory,
};

/// `ScratchFailed`: the scratch directory or a run in it could not be made, written, or read;
/// `Scratch.path` and `Scratch.cause` say which and why.
pub const Error = std.mem.Allocator.Error || error{ ScratchFailed, InputTooLarge };

/// The runs of one job. On disk, a directory `zpx-` and 16 random hex digits under the parent,
/// made with the first run and removed with every run in it by `deinit`.
pub const Scratch = struct {
    allocator: std.mem.Allocator,
    io: std.Io,
    place: Place,
    /// The directory, once a run on disk has been made.
    dir: ?std.Io.Dir = null,
    parent: ?std.Io.Dir = null,
    name: [20]u8 = undefined,
    /// The directory's path, or the parent's while there is none.
    path: []const u8 = &.{},
    owned_path: ?[]u8 = null,
    /// In memory mode, the bytes of each run, by id; freed runs are empty.
    memory_runs: std.ArrayList(std.ArrayList(u8)) = .empty,
    /// On disk, whether each run's file exists, by id.
    files: std.ArrayList(bool) = .empty,
    /// Bytes written to runs, in total, merge rounds included.
    written: u64 = 0,
    /// Why the scratch directory failed, when it did: `NoSpaceLeft`, `AccessDenied`, and the like.
    cause: ?anyerror = null,

    pub fn init(allocator: std.mem.Allocator, io: std.Io, place: Place) Scratch {
        return .{ .allocator = allocator, .io = io, .place = place, .path = switch (place) {
            .disk => |parent| parent,
            .memory => "",
        } };
    }

    pub fn deinit(self: *Scratch) void {
        for (self.memory_runs.items) |*run| run.deinit(self.allocator);
        self.memory_runs.deinit(self.allocator);
        if (self.dir) |dir| {
            for (self.files.items, 0..) |exists, id| {
                if (!exists) continue;
                var name: [16]u8 = undefined;
                dir.deleteFile(self.io, runName(&name, @intCast(id))) catch {};
            }
            dir.close(self.io);
            self.parent.?.deleteDir(self.io, &self.name) catch {};
        }
        if (self.parent) |parent| parent.close(self.io);
        self.files.deinit(self.allocator);
        if (self.owned_path) |path| self.allocator.free(path);
        self.* = undefined;
    }

    /// Records `err` as the cause and returns `ScratchFailed`.
    fn fail(self: *Scratch, err: anyerror) error{ScratchFailed} {
        if (self.cause == null) self.cause = err;
        return error.ScratchFailed;
    }

    fn runName(buffer: *[16]u8, id: u32) []const u8 {
        return std.fmt.bufPrint(buffer, "run-{d}", .{id}) catch unreachable;
    }

    fn directory(self: *Scratch) Error!std.Io.Dir {
        if (self.dir) |dir| return dir;
        const io = self.io;
        var random: [8]u8 = undefined;
        io.random(&random);
        _ = std.fmt.bufPrint(&self.name, "zpx-{x}", .{&random}) catch unreachable;
        const parent = std.Io.Dir.cwd().openDir(io, self.place.disk, .{}) catch |err| return self.fail(err);
        self.parent = parent;
        parent.createDir(io, &self.name, .default_dir) catch |err| return self.fail(err);
        self.owned_path = try std.fs.path.join(self.allocator, &.{ self.place.disk, &self.name });
        self.path = self.owned_path.?;
        self.dir = parent.openDir(io, &self.name, .{}) catch |err| {
            parent.deleteDir(io, &self.name) catch {};
            return self.fail(err);
        };
        return self.dir.?;
    }

    fn newRun(self: *Scratch) Error!u32 {
        if (self.place == .memory) {
            const id: u32 = @intCast(self.memory_runs.items.len);
            try self.memory_runs.append(self.allocator, .empty);
            return id;
        }
        const dir = try self.directory();
        const id: u32 = @intCast(self.files.items.len);
        try self.files.append(self.allocator, false);
        var name: [16]u8 = undefined;
        const file = dir.createFile(self.io, runName(&name, id), .{}) catch |err| return self.fail(err);
        file.close(self.io);
        self.files.items[id] = true;
        return id;
    }

    fn freeRun(self: *Scratch, id: u32) void {
        if (self.place == .memory) {
            self.memory_runs.items[id].clearAndFree(self.allocator);
            return;
        }
        var name: [16]u8 = undefined;
        self.dir.?.deleteFile(self.io, runName(&name, id)) catch {};
        self.files.items[id] = false;
    }
};

/// Writes one run's records, to its file or its memory.
const RunWriter = struct {
    scratch: *Scratch,
    file: ?std.Io.File = null,
    file_writer: std.Io.File.Writer = undefined,
    allocating: std.Io.Writer.Allocating = undefined,
    id: u32,

    fn open(scratch: *Scratch, buffer: []u8) Error!RunWriter {
        var run = RunWriter{ .scratch = scratch, .id = try scratch.newRun() };
        if (scratch.place == .memory) {
            run.allocating = .fromArrayList(scratch.allocator, &scratch.memory_runs.items[run.id]);
        } else {
            var name: [16]u8 = undefined;
            run.file = scratch.dir.?.openFile(scratch.io, Scratch.runName(&name, run.id), .{ .mode = .write_only }) catch |err| return scratch.fail(err);
            run.file_writer = run.file.?.writerStreaming(scratch.io, buffer);
        }
        return run;
    }

    fn writer(self: *RunWriter) *std.Io.Writer {
        return if (self.file != null) &self.file_writer.interface else &self.allocating.writer;
    }

    /// The error of a failed write: the file's cause, or memory.
    fn failed(self: *RunWriter) Error {
        if (self.file == null) return error.OutOfMemory;
        return self.scratch.fail(self.file_writer.err orelse error.WriteFailed);
    }

    fn close(self: *RunWriter) Error!void {
        const scratch = self.scratch;
        if (self.file) |file| {
            defer file.close(scratch.io);
            self.file_writer.interface.flush() catch return self.failed();
        } else {
            scratch.memory_runs.items[self.id] = self.allocating.toArrayList();
        }
    }

    fn record(self: *RunWriter, key: []const u8, value: []const u8) Error!void {
        const out = self.writer();
        var len: [4]u8 = undefined;
        std.mem.writeInt(u32, &len, @intCast(key.len), .little);
        out.writeAll(&len) catch return self.failed();
        out.writeAll(key) catch return self.failed();
        out.writeAll(value) catch return self.failed();
        self.scratch.written += 4 + key.len + value.len;
    }
};

/// Reads one run back, a record at a time. A record that fits the read buffer is borrowed from
/// it until the next `advance`; a longer one is copied into `long`.
const Cursor = struct {
    file: ?std.Io.File = null,
    file_reader: std.Io.File.Reader = undefined,
    fixed: std.Io.Reader = undefined,
    buffer: []u8 = &.{},
    key: []const u8 = &.{},
    value: []const u8 = &.{},
    long: std.ArrayList(u8) = .empty,
    done: bool = false,
    id: u32,

    fn reader(self: *Cursor) *std.Io.Reader {
        return if (self.file != null) &self.file_reader.interface else &self.fixed;
    }

    fn failed(self: *Cursor, scratch: *Scratch) error{ScratchFailed} {
        return scratch.fail(if (self.file != null) self.file_reader.err orelse error.ReadFailed else error.ReadFailed);
    }

    fn advance(self: *Cursor, scratch: *Scratch, value_len: usize) Error!void {
        const in = self.reader();
        var len: [4]u8 = undefined;
        in.readSliceAll(&len) catch |err| switch (err) {
            error.EndOfStream => {
                self.done = true;
                return;
            },
            else => return self.failed(scratch),
        };
        const key_len = std.mem.readInt(u32, &len, .little);
        const record_len = key_len + value_len;
        if (in.buffer.len >= record_len) {
            const record = in.take(record_len) catch return self.failed(scratch);
            self.key = record[0..key_len];
            self.value = record[key_len..];
            return;
        }
        try self.long.resize(scratch.allocator, record_len);
        in.readSliceAll(self.long.items) catch return self.failed(scratch);
        self.key = self.long.items[0..key_len];
        self.value = self.long.items[key_len..];
    }
};

pub const Record = struct {
    key: []const u8,
    value: []const u8,
};

/// Sorts records in fixed memory. `capacity` and `merge_width` are `buffer_bytes` and `fan_in`
/// except in tests, which lower them so that every path spills and merges in rounds.
pub const Sorter = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    value_len: usize,
    capacity: usize = buffer_bytes,
    merge_width: usize = fan_in,
    /// Keys and values, packed in the order added.
    bytes: std.ArrayList(u8) = .empty,
    entries: std.ArrayList(Entry) = .empty,
    /// Runs written, in the order of the records they hold.
    runs: std.ArrayList(u32) = .empty,
    write_buffer: []u8 = &.{},
    /// The radix sort's second array and digit counts, kept between sorts.
    radix_scratch: std.ArrayList(Entry) = .empty,
    radix_counts: []u32 = &.{},
    count: u64 = 0,

    /// `prefix` is the key's first 8 bytes, big-endian, padded with zero bytes: integer order is
    /// byte order on those bytes.
    const Entry = struct { prefix: u64, start: u32, key_len: u32 };
    /// Buffer bytes one record costs besides its key and value: its entry and the radix sort's copy.
    const entry_cost = 2 * @sizeOf(Entry);

    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch, value_len: usize) Sorter {
        return .{ .allocator = allocator, .scratch = scratch, .value_len = value_len };
    }

    pub fn deinit(self: *Sorter) void {
        self.bytes.deinit(self.allocator);
        self.entries.deinit(self.allocator);
        for (self.runs.items) |id| self.scratch.freeRun(id);
        self.runs.deinit(self.allocator);
        self.allocator.free(self.write_buffer);
        self.radix_scratch.deinit(self.allocator);
        self.allocator.free(self.radix_counts);
    }

    pub fn add(self: *Sorter, key: []const u8, value: []const u8) Error!void {
        return self.addParts(&.{key}, value);
    }

    /// Adds a record whose key is `parts` joined, without joining them first.
    pub fn addParts(self: *Sorter, parts: []const []const u8, value: []const u8) Error!void {
        std.debug.assert(value.len == self.value_len);
        var key_len: usize = 0;
        for (parts) |part| key_len += part.len;
        const record_len = key_len + value.len;
        const used = self.bytes.items.len + self.entries.items.len * entry_cost;
        if (self.entries.items.len > 0 and used + record_len + entry_cost > self.capacity) try self.spill();
        if (self.bytes.items.len + record_len > std.math.maxInt(u32)) return error.InputTooLarge;
        const start = self.bytes.items.len;
        try self.bytes.ensureUnusedCapacity(self.allocator, record_len);
        for (parts) |part| self.bytes.appendSliceAssumeCapacity(part);
        self.bytes.appendSliceAssumeCapacity(value);
        const key = self.bytes.items[start..][0..key_len];
        var prefix: [8]u8 = @splat(0);
        @memcpy(prefix[0..@min(8, key_len)], key[0..@min(8, key_len)]);
        try self.entries.append(self.allocator, .{
            .prefix = std.mem.readInt(u64, &prefix, .big),
            .start = @intCast(start),
            .key_len = @intCast(key_len),
        });
        self.count += 1;
    }

    fn keyOf(self: *const Sorter, entry: Entry) []const u8 {
        return self.bytes.items[entry.start..][0..entry.key_len];
    }

    fn valueOf(self: *const Sorter, entry: Entry) []const u8 {
        return self.bytes.items[entry.start + entry.key_len ..][0..self.value_len];
    }

    /// Orders by key, then by the order added (`start` grows with it).
    fn lessThan(self: *const Sorter, a: Entry, b: Entry) bool {
        return switch (std.mem.order(u8, self.keyOf(a), self.keyOf(b))) {
            .lt => true,
            .gt => false,
            .eq => a.start < b.start,
        };
    }

    fn prefixOf(entry: Entry) u64 {
        return entry.prefix;
    }

    /// A stable radix sort by the 8-byte prefix, then, within each run of equal prefixes, a sort
    /// by the whole key and the order added.
    fn sortBuffer(self: *Sorter) Error!void {
        const entries = self.entries.items;
        if (self.radix_counts.len == 0) self.radix_counts = try self.allocator.alloc(u32, 1 << 16);
        try self.radix_scratch.resize(self.allocator, entries.len);
        sort.radix(Entry, 16, entries, self.radix_scratch.items, self.radix_counts, prefixOf);
        var at: usize = 0;
        while (at < entries.len) {
            var end = at + 1;
            while (end < entries.len and entries[end].prefix == entries[at].prefix) end += 1;
            if (end - at > 1) std.sort.pdq(Entry, entries[at..end], self, lessThan);
            at = end;
        }
    }

    fn spill(self: *Sorter) Error!void {
        try self.sortBuffer();
        if (self.write_buffer.len == 0) self.write_buffer = try self.allocator.alloc(u8, write_bytes);
        var run = try RunWriter.open(self.scratch, self.write_buffer);
        try self.runs.append(self.allocator, run.id);
        for (self.entries.items) |entry| try run.record(self.keyOf(entry), self.valueOf(entry));
        try run.close();
        self.bytes.clearRetainingCapacity();
        self.entries.clearRetainingCapacity();
    }

    /// Ends adding and returns the records in order. Merges runs in rounds of `merge_width` until
    /// at most that many remain.
    pub fn finish(self: *Sorter) Error!Merger {
        if (self.runs.items.len == 0) {
            try self.sortBuffer();
            return .{ .sorter = self };
        }
        if (self.entries.items.len > 0) try self.spill();
        self.bytes.clearAndFree(self.allocator);
        self.entries.clearAndFree(self.allocator);
        self.radix_scratch.clearAndFree(self.allocator);
        while (self.runs.items.len > self.merge_width) {
            var next: std.ArrayList(u32) = .empty;
            errdefer next.deinit(self.allocator);
            var at: usize = 0;
            while (at < self.runs.items.len) : (at += self.merge_width) {
                const group = self.runs.items[at..@min(at + self.merge_width, self.runs.items.len)];
                var merger = try Merger.open(self, group);
                defer merger.deinit();
                var run = try RunWriter.open(self.scratch, self.write_buffer);
                try next.append(self.allocator, run.id);
                while (try merger.next()) |record| try run.record(record.key, record.value);
                try run.close();
                for (group) |id| self.scratch.freeRun(id);
            }
            self.runs.deinit(self.allocator);
            self.runs = next;
        }
        return Merger.open(self, self.runs.items);
    }
};

/// The records of a finished sorter, in order: the sorted buffer, or a merge of runs.
pub const Merger = struct {
    sorter: *Sorter,
    /// Without runs: the next entry of the sorted buffer.
    index: usize = 0,
    cursors: []Cursor = &.{},
    heap: []u32 = &.{},
    size: usize = 0,
    /// The cursor whose record `next` returned last, to advance on the next call.
    pending: ?u32 = null,

    fn open(sorter: *Sorter, runs: []const u32) Error!Merger {
        const allocator = sorter.allocator;
        const scratch = sorter.scratch;
        var merger = Merger{ .sorter = sorter };
        errdefer merger.deinit();
        merger.cursors = try allocator.alloc(Cursor, runs.len);
        for (merger.cursors, runs) |*cursor, id| cursor.* = .{ .id = id };
        merger.heap = try allocator.alloc(u32, runs.len);
        for (merger.cursors) |*cursor| {
            if (scratch.place == .memory) {
                cursor.fixed = .fixed(scratch.memory_runs.items[cursor.id].items);
            } else {
                var name: [16]u8 = undefined;
                cursor.buffer = try allocator.alloc(u8, read_bytes);
                cursor.file = scratch.dir.?.openFile(scratch.io, Scratch.runName(&name, cursor.id), .{}) catch |err| return scratch.fail(err);
                cursor.file_reader = cursor.file.?.readerStreaming(scratch.io, cursor.buffer);
            }
            try cursor.advance(scratch, sorter.value_len);
        }
        for (merger.cursors, 0..) |*cursor, index| {
            if (cursor.done) continue;
            merger.heap[merger.size] = @intCast(index);
            merger.size += 1;
            merger.siftUp(merger.size - 1);
        }
        return merger;
    }

    pub fn deinit(self: *Merger) void {
        const allocator = self.sorter.allocator;
        for (self.cursors) |*cursor| {
            if (cursor.file) |file| file.close(self.sorter.scratch.io);
            allocator.free(cursor.buffer);
            cursor.long.deinit(allocator);
        }
        allocator.free(self.cursors);
        allocator.free(self.heap);
    }

    /// The next record, valid until the next call.
    pub fn next(self: *Merger) Error!?Record {
        const sorter = self.sorter;
        if (self.cursors.len == 0) {
            if (self.index == sorter.entries.items.len) return null;
            const entry = sorter.entries.items[self.index];
            self.index += 1;
            return .{ .key = sorter.keyOf(entry), .value = sorter.valueOf(entry) };
        }
        if (self.pending) |top| {
            self.pending = null;
            const cursor = &self.cursors[top];
            try cursor.advance(sorter.scratch, sorter.value_len);
            if (cursor.done) {
                self.size -= 1;
                self.heap[0] = self.heap[self.size];
            }
            if (self.size > 0) self.siftDown(0);
        }
        if (self.size == 0) return null;
        const top = self.heap[0];
        self.pending = top;
        const cursor = &self.cursors[top];
        return .{ .key = cursor.key, .value = cursor.value };
    }

    /// Orders by key, then by run, so equal keys keep the order they were added in.
    fn less(self: *const Merger, a: u32, b: u32) bool {
        return switch (std.mem.order(u8, self.cursors[a].key, self.cursors[b].key)) {
            .lt => true,
            .gt => false,
            .eq => a < b,
        };
    }

    fn siftUp(self: *Merger, start: usize) void {
        var at = start;
        while (at > 0) {
            const parent = (at - 1) / 2;
            if (!self.less(self.heap[at], self.heap[parent])) break;
            std.mem.swap(u32, &self.heap[at], &self.heap[parent]);
            at = parent;
        }
    }

    fn siftDown(self: *Merger, start: usize) void {
        var at = start;
        while (true) {
            var smallest = at;
            for ([_]usize{ 2 * at + 1, 2 * at + 2 }) |child| {
                if (child < self.size and self.less(self.heap[child], self.heap[smallest])) smallest = child;
            }
            if (smallest == at) return;
            std.mem.swap(u32, &self.heap[at], &self.heap[smallest]);
            at = smallest;
        }
    }
};

// --- Tests ---

test "[property] - [spill]: records come out as a stable sort gives them, at every buffer size, on disk and in memory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    const Item = struct { key: []const u8, index: u32 };
    var prng = std.Random.DefaultPrng.init(0x5917);
    const random = prng.random();
    var keys: [300][12]u8 = undefined;
    var items: [300]Item = undefined;
    for (0..30) |round| {
        const count = random.uintAtMost(usize, items.len);
        for (items[0..count], keys[0..count], 0..) |*item, *key, index| {
            const len = random.uintAtMost(usize, key.len);
            // Few letters, so equal keys and shared prefixes occur.
            for (key[0..len]) |*byte| byte.* = "ABC"[random.uintLessThan(usize, 3)];
            item.* = .{ .key = key[0..len], .index = @intCast(index) };
        }
        var expected: [300]Item = undefined;
        @memcpy(expected[0..count], items[0..count]);
        std.sort.insertion(Item, expected[0..count], {}, struct {
            fn less(_: void, a: Item, b: Item) bool {
                return std.mem.order(u8, a.key, b.key) == .lt;
            }
        }.less);
        for ([_]Place{ .memory, .{ .disk = parent } }) |place| {
            for ([_]usize{ 1, 40, 400, buffer_bytes }) |capacity| {
                var scratch = Scratch.init(allocator, io, place);
                defer scratch.deinit();
                var sorter = Sorter.init(allocator, &scratch, 4);
                defer sorter.deinit();
                sorter.capacity = capacity;
                sorter.merge_width = 2 + round % 3;
                for (items[0..count]) |item| {
                    var value: [4]u8 = undefined;
                    std.mem.writeInt(u32, &value, item.index, .little);
                    try sorter.add(item.key, &value);
                }
                var merger = try sorter.finish();
                defer merger.deinit();
                var seen: usize = 0;
                while (try merger.next()) |record| : (seen += 1) {
                    try std.testing.expectEqualStrings(expected[seen].key, record.key);
                    try std.testing.expectEqual(expected[seen].index, std.mem.readInt(u32, record.value[0..4], .little));
                }
                try std.testing.expectEqual(count, seen);
            }
        }
    }
}

test "[unit] - [spill]: records that fit one buffer make no directory, and a spilled sort removes its directory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var scratch = Scratch.init(allocator, io, .{ .disk = parent });
    var sorter = Sorter.init(allocator, &scratch, 0);
    for (0..100) |index| {
        var key: [8]u8 = undefined;
        std.mem.writeInt(u64, &key, 99 - index, .big);
        try sorter.add(&key, "");
    }
    var merger = try sorter.finish();
    var previous: u64 = 0;
    while (try merger.next()) |record| {
        const key = std.mem.readInt(u64, record.key[0..8], .big);
        try std.testing.expect(key >= previous);
        previous = key;
    }
    merger.deinit();
    try std.testing.expectEqual(null, scratch.dir);
    try std.testing.expectEqual(0, scratch.written);

    sorter.capacity = 1;
    for (0..10) |_| try sorter.add("key", "");
    var spilled = try sorter.finish();
    spilled.deinit();
    try std.testing.expect(scratch.written > 0);
    const name = scratch.name;
    sorter.deinit();
    scratch.deinit();
    try std.testing.expectError(error.FileNotFound, directory.dir.openDir(io, &name, .{}));
}

test "[failure] - [spill]: an unusable scratch parent fails with its path and cause" {
    var scratch = Scratch.init(std.testing.allocator, std.testing.io, .{ .disk = "/nonexistent/zpx-scratch-parent" });
    defer scratch.deinit();
    var sorter = Sorter.init(std.testing.allocator, &scratch, 0);
    defer sorter.deinit();
    sorter.capacity = 1;
    try sorter.add("a", "");
    try std.testing.expectError(error.ScratchFailed, sorter.add("b", ""));
    try std.testing.expectEqualStrings("/nonexistent/zpx-scratch-parent", scratch.path);
    try std.testing.expectEqual(error.FileNotFound, scratch.cause.?);
}
