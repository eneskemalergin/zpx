//! Sorting and grouping in memory of fixed size, whatever the input's size.
//!
//! - Sorting: radix sorts by unsigned integer keys, through a spare buffer as long as the items; an
//!   in-place distribution of values into numbered parts; and an introsort for wide values.
//! - Scratch, runs, and merges: sorting, spooling, and grouping in buffers of fixed size. What
//!   outgrows a buffer goes to a scratch directory, or in memory mode to a run held in memory, and
//!   records that fit one buffer never leave it. Sorted records come out by key bytes, then value
//!   bytes: one total order, so output never depends on the buffer size, the fan-in, or the place.
//!   A merge takes the read buffers of its runs in one block: the standard library's allocator
//!   keeps a freed block of 32 KiB or less for each processor and returns only larger ones.
//!   Regions cut one run into parts of sizes known in advance, each filled through its own buffer
//!   and read back whole with one positional read; a part that fits its buffer never leaves it.
//!   The scratch directory is removed when its owner is deinitialized. The first scratch failure
//!   keeps its cause, and `describe` gives it with the parent and the name of the directory made;
//!   a reader that finds other bytes than were written reports them as such a failure (`damaged`).

const std = @import("std");
const linux = std.os.linux;

const Failure = @import("failure.zig").Failure;
const tsv = @import("tsv.zig");

// --- Sorting ---

fn radix(comptime T: type, comptime digit_bits: comptime_int, items: []T, scratch: []T, counts: []u32, comptime keyOf: anytype) void {
    if (items.len == 0) return;
    const Key = @typeInfo(@TypeOf(keyOf)).@"fn".return_type.?;
    const Digit = std.meta.Int(.unsigned, digit_bits);
    std.debug.assert(counts.len == 1 << digit_bits and scratch.len >= items.len and items.len <= std.math.maxInt(u32));
    var from = items;
    var to = scratch[0..items.len];
    comptime var shift = 0;
    inline while (shift < @bitSizeOf(Key)) : (shift += digit_bits) {
        @memset(counts, 0);
        for (from) |item| counts[@as(Digit, @truncate(keyOf(item) >> shift))] += 1;
        if (counts[@as(Digit, @truncate(keyOf(from[0]) >> shift))] != from.len) {
            var total: u32 = 0;
            for (counts) |*count| {
                const here = count.*;
                count.* = total;
                total += here;
            }
            for (from) |item| {
                const digit = @as(Digit, @truncate(keyOf(item) >> shift));
                to[counts[digit]] = item;
                counts[digit] += 1;
            }
            std.mem.swap([]T, &from, &to);
        }
    }
    if (from.ptr != items.ptr) @memcpy(items, from);
}

fn radixSpread(comptime T: type, items: []T, scratch: []T, comptime keyOf: anytype) void {
    std.debug.assert(scratch.len >= items.len and items.len <= std.math.maxInt(u32));
    const Key = @typeInfo(@TypeOf(keyOf)).@"fn".return_type.?;
    if (items.len < 2) return;
    if (items.len <= SMALL_RADIX) {
        for (1..items.len) |at| {
            const item = items[at];
            var to = at;
            while (to > 0 and keyOf(items[to - 1]) > keyOf(item)) : (to -= 1) items[to] = items[to - 1];
            items[to] = item;
        }
        return;
    }
    const digit_bits = 11;
    const mask: Key = (1 << digit_bits) - 1;
    var varying: Key = 0;
    const first = keyOf(items[0]);
    for (items) |item| varying |= keyOf(item) ^ first;
    var from = items;
    var to = scratch[0..items.len];
    var shift: std.math.Log2IntCeil(Key) = 0;
    while (shift < @bitSizeOf(Key)) : (shift += digit_bits) {
        const s: std.math.Log2Int(Key) = @intCast(shift);
        if ((varying >> s) & mask == 0) continue;
        var counts: [1 << digit_bits]u32 = @splat(0);
        for (from) |item| counts[@intCast((keyOf(item) >> s) & mask)] += 1;
        var total: u32 = 0;
        for (&counts) |*count| {
            const here = count.*;
            count.* = total;
            total += here;
        }
        for (from) |item| {
            const at = &counts[@intCast((keyOf(item) >> s) & mask)];
            to[at.*] = item;
            at.* += 1;
        }
        std.mem.swap([]T, &from, &to);
    }
    if (from.ptr != items.ptr) @memcpy(items, from);
}

const SMALL_RADIX = 32;

pub fn introsort(comptime T: type, items: []T, ordering: anytype) void {
    if (items.len < 2) return;
    introsortDepth(T, items, ordering, 2 * std.math.log2_int(usize, items.len));
}

pub const MAX_PARTS = 2048;

pub fn distribute(comptime T: type, items: []T, ends: []u32, digit: anytype) void {
    std.debug.assert(ends.len <= MAX_PARTS);
    @memset(ends, 0);
    for (items) |item| ends[digit.of(item)] += 1;
    var heads_buffer: [MAX_PARTS]u32 = undefined;
    const heads = heads_buffer[0..ends.len];
    var total: u32 = 0;
    for (heads, ends) |*head, *end| {
        head.* = total;
        total += end.*;
        end.* = total;
    }
    for (0..ends.len) |part| {
        while (heads[part] < ends[part]) {
            var value = items[heads[part]];
            var key = digit.of(value);
            while (key != part) {
                const displaced = items[heads[key]];
                items[heads[key]] = value;
                heads[key] += 1;
                value = displaced;
                key = digit.of(value);
            }
            items[heads[part]] = value;
            heads[part] += 1;
        }
    }
}

fn introsortDepth(comptime T: type, all: []T, ordering: anytype, depth_limit: usize) void {
    var items = all;
    var depth = depth_limit;
    while (items.len > 16) {
        if (depth == 0) {
            const Context = struct {
                items: []T,
                order: @TypeOf(ordering),

                pub fn lessThan(self: @This(), a: usize, b: usize) bool {
                    return self.order.lessThan(&self.items[a], &self.items[b]);
                }

                pub fn swap(self: @This(), a: usize, b: usize) void {
                    std.mem.swap(T, &self.items[a], &self.items[b]);
                }
            };
            std.sort.heapContext(0, items.len, Context{ .items = items, .order = ordering });
            return;
        }
        depth -= 1;
        const middle = items.len / 2;
        const last = items.len - 1;
        if (ordering.lessThan(&items[middle], &items[0])) swapValues(T, items, middle, 0);
        if (ordering.lessThan(&items[last], &items[middle])) {
            swapValues(T, items, last, middle);
            if (ordering.lessThan(&items[middle], &items[0])) swapValues(T, items, middle, 0);
        }
        swapValues(T, items, 0, middle);
        var low: usize = 1;
        var high: usize = last;
        while (true) {
            while (ordering.lessThan(&items[low], &items[0])) low += 1;
            while (ordering.lessThan(&items[0], &items[high])) high -= 1;
            if (low >= high) break;
            swapValues(T, items, low, high);
            low += 1;
            high -= 1;
        }
        swapValues(T, items, 0, high);
        if (high < items.len - high) {
            introsortDepth(T, items[0..high], ordering, depth);
            items = items[high + 1 ..];
        } else {
            introsortDepth(T, items[high + 1 ..], ordering, depth);
            items = items[0..high];
        }
    }
    if (items.len < 2) return;
    for (1..items.len) |i| {
        if (!ordering.lessThan(&items[i], &items[i - 1])) continue;
        const value = items[i];
        var j = i;
        while (j > 0 and ordering.lessThan(&value, &items[j - 1])) : (j -= 1) items[j] = items[j - 1];
        items[j] = value;
    }
}

fn swapValues(comptime T: type, items: []T, a: usize, b: usize) void {
    const value = items[a];
    items[a] = items[b];
    items[b] = value;
}

// --- Scratch, runs, and merges ---

pub const BUFFER_BYTES = 16 << 20;
const FAN_IN = 512;

pub const Place = union(enum) {
    disk: []const u8,
    memory,
};

pub const Error = std.mem.Allocator.Error || error{ScratchFailed};
pub const RecordError = Error || error{SortRecordTooLarge};

pub const Scratch = struct {
    allocator: std.mem.Allocator,
    io: std.Io,
    place: Place,
    dir: ?std.Io.Dir = null,
    parent: ?std.Io.Dir = null,
    name: [20]u8 = undefined,
    created: bool = false,
    memory_runs: std.ArrayList(std.ArrayList(u8)) = .empty,
    files: std.ArrayList(bool) = .empty,
    written: u64 = 0,
    cause: ?anyerror = null,

    pub fn init(allocator: std.mem.Allocator, io: std.Io, place: Place) Scratch {
        return .{ .allocator = allocator, .io = io, .place = place };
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
        self.* = undefined;
    }

    pub fn unlinkAll(self: *const Scratch) void {
        const parent = self.parent orelse return;
        if (self.dir) |dir| for (0..self.files.items.len) |id| {
            var name: [17]u8 = @splat(0);
            _ = runName(name[0..16], @intCast(id));
            _ = linux.unlinkat(dir.handle, name[0..16 :0], 0);
        };
        var name: [self.name.len + 1]u8 = @splat(0);
        name[0..self.name.len].* = self.name;
        _ = linux.unlinkat(parent.handle, name[0..self.name.len :0], linux.AT.REMOVEDIR);
    }

    pub fn describe(self: *const Scratch, failure: *Failure) void {
        failure.* = .{
            .path = switch (self.place) {
                .disk => |parent| parent,
                .memory => null,
            },
            .made = if (self.created) self.name else null,
            .message = if (self.created) "scratch failed" else "cannot make a scratch directory",
            .cause = self.cause,
        };
    }

    fn fail(self: *Scratch, err: anyerror) error{ScratchFailed} {
        if (self.cause == null) self.cause = err;
        return error.ScratchFailed;
    }

    pub fn damaged(self: *Scratch) error{ScratchFailed} {
        return self.fail(error.ChecksumMismatch);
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
        self.created = true;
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

    fn openRunFile(self: *Scratch, id: u32, mode: std.Io.File.OpenMode) error{ScratchFailed}!std.Io.File {
        var name: [16]u8 = undefined;
        return self.dir.?.openFile(self.io, runName(&name, id), .{ .mode = mode }) catch |err| return self.fail(err);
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

pub const Record = struct {
    key: []const u8,
    value: []const u8,
};

inline fn prefetch(bytes: []const u8, at: usize) void {
    if (at < bytes.len) @prefetch(&bytes[at], .{});
}

pub const Sorter = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    capacity: usize = BUFFER_BYTES,
    merge_width: usize = FAN_IN,
    bytes: std.ArrayList(u8) = .empty,
    entries: std.ArrayList(Entry) = .empty,
    runs: std.ArrayList(u32) = .empty,
    write_buffer: []u8 = &.{},
    radix_scratch: std.ArrayList(Entry) = .empty,
    radix_counts: []u32 = &.{},

    const Entry = struct { prefix: u64, start: u32, key_len: u32, value_len: u32 };
    const ENTRY_COST = 2 * @sizeOf(Entry);

    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch) Sorter {
        return .{ .allocator = allocator, .scratch = scratch };
    }

    pub fn within(allocator: std.mem.Allocator, scratch: *Scratch, bytes: usize) Sorter {
        return .{ .allocator = allocator, .scratch = scratch, .capacity = bytes, .merge_width = std.math.clamp(bytes / READ_BYTES, 2, FAN_IN) };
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

    pub fn add(self: *Sorter, key: []const []const u8, value: []const []const u8) RecordError!void {
        const key_len = joinedLen(key);
        const value_len = joinedLen(value);
        const room = try self.reserve(key_len + value_len);
        var at: usize = 0;
        for (key) |part| {
            @memcpy(room[at..][0..part.len], part);
            at += part.len;
        }
        for (value) |part| {
            @memcpy(room[at..][0..part.len], part);
            at += part.len;
        }
        try self.commit(key_len, value_len);
    }

    pub fn reserve(self: *Sorter, len: usize) RecordError![]u8 {
        const used = self.bytes.items.len + self.entries.items.len * ENTRY_COST;
        if (self.entries.items.len > 0 and used + len + ENTRY_COST > self.capacity) try self.spill();
        if (self.bytes.items.len + len > std.math.maxInt(u32)) return error.SortRecordTooLarge;
        try self.bytes.ensureUnusedCapacity(self.allocator, len);
        return self.bytes.unusedCapacitySlice()[0..len];
    }

    pub fn commit(self: *Sorter, key_len: usize, value_len: usize) std.mem.Allocator.Error!void {
        const start = self.bytes.items.len;
        self.bytes.items.len += key_len + value_len;
        try self.entries.append(self.allocator, .{
            .prefix = prefixOf(self.bytes.items[start..][0..key_len]),
            .start = @intCast(start),
            .key_len = @intCast(key_len),
            .value_len = @intCast(value_len),
        });
    }

    fn recordOf(bytes: []const u8, entry: Entry) Record {
        const record = bytes[entry.start..][0 .. entry.key_len + entry.value_len];
        return .{ .key = record[0..entry.key_len], .value = record[entry.key_len..] };
    }

    fn lessThan(self: *const Sorter, a: Entry, b: Entry) bool {
        return order(recordOf(self.bytes.items, a), recordOf(self.bytes.items, b)) == .lt;
    }

    fn entryPrefix(entry: Entry) u64 {
        return entry.prefix;
    }

    fn sortBuffer(self: *Sorter) Error!void {
        const entries = self.entries.items;
        if (entries.len < SMALL_SORT) return std.sort.pdq(Entry, entries, self, lessThan);
        if (self.radix_counts.len == 0) self.radix_counts = try self.allocator.alloc(u32, 1 << 16);
        try self.radix_scratch.resize(self.allocator, entries.len);
        radix(Entry, 16, entries, self.radix_scratch.items, self.radix_counts, entryPrefix);
        self.sortTies(entries, 1);
    }

    const TIE_WORDS = 4;
    const SMALL_SORT = 1024;

    fn sortTies(self: *const Sorter, entries: []Entry, depth: usize) void {
        var at: usize = 0;
        while (at < entries.len) {
            var end = at + 1;
            while (end < entries.len and entries[end].prefix == entries[at].prefix) end += 1;
            const run = entries[at..end];
            at = end;
            if (run.len < 2) continue;
            const start = 8 * depth;
            var longer = false;
            for (run) |entry| longer = longer or entry.key_len > start;
            if (run.len <= 8) {
                std.sort.insertion(Entry, run, self, lessThan);
                continue;
            }
            if (!longer or depth > TIE_WORDS) {
                std.sort.pdq(Entry, run, self, lessThan);
                continue;
            }
            for (run, 0..) |*entry, index| {
                if (index + PREFETCH_AHEAD < run.len) prefetch(self.bytes.items, run[index + PREFETCH_AHEAD].start + start);
                entry.prefix = prefixOf(keyFrom(self.bytes.items, entry.*, start));
            }
            std.sort.pdq(Entry, run, {}, prefixLess);
            self.sortTies(run, depth + 1);
        }
    }

    fn keyFrom(bytes: []const u8, entry: Entry, start: usize) []const u8 {
        if (entry.key_len <= start) return &.{};
        return bytes[entry.start + start ..][0 .. entry.key_len - start];
    }

    fn prefixLess(_: void, a: Entry, b: Entry) bool {
        return a.prefix < b.prefix;
    }

    fn spill(self: *Sorter) Error!void {
        try self.sortBuffer();
        if (self.write_buffer.len == 0) self.write_buffer = try self.allocator.alloc(u8, WRITE_BYTES);
        var run = try RunWriter.open(self.scratch, self.write_buffer);
        {
            errdefer run.abandon();
            try self.runs.append(self.allocator, run.id);
            const entries = self.entries.items;
            for (entries, 0..) |entry, index| {
                if (index + PREFETCH_AHEAD < entries.len) prefetch(self.bytes.items, entries[index + PREFETCH_AHEAD].start);
                try run.record(recordOf(self.bytes.items, entry));
            }
        }
        try run.close();
        self.bytes.clearRetainingCapacity();
        self.entries.clearRetainingCapacity();
    }

    pub fn finish(self: *Sorter) Error!Sorted {
        var sorted = Sorted{ .allocator = self.allocator, .scratch = self.scratch };
        if (self.runs.items.len == 0) {
            try self.sortBuffer();
            sorted.bytes = self.bytes;
            sorted.entries = self.entries;
            self.bytes = .empty;
            self.entries = .empty;
            self.radix_scratch.clearAndFree(self.allocator);
            return sorted;
        }
        if (self.entries.items.len > 0) try self.spill();
        self.bytes.clearAndFree(self.allocator);
        self.entries.clearAndFree(self.allocator);
        self.radix_scratch.clearAndFree(self.allocator);
        while (self.runs.items.len > self.merge_width) {
            var next: std.ArrayList(u32) = .empty;
            errdefer {
                for (next.items) |id| self.scratch.freeRun(id);
                next.deinit(self.allocator);
            }
            var at: usize = 0;
            while (at < self.runs.items.len) : (at += self.merge_width) {
                const group = self.runs.items[at..@min(at + self.merge_width, self.runs.items.len)];
                var reader = try Reader.open(self.allocator, self.scratch, group);
                defer reader.deinit();
                var run = try RunWriter.open(self.scratch, self.write_buffer);
                {
                    errdefer run.abandon();
                    try next.append(self.allocator, run.id);
                    while (try reader.next()) |record| try run.record(record);
                }
                try run.close();
            }
            for (self.runs.items) |id| self.scratch.freeRun(id);
            self.runs.deinit(self.allocator);
            self.runs = next;
        }
        sorted.runs = self.runs;
        self.runs = .empty;
        return sorted;
    }
};

pub const Sorted = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    bytes: std.ArrayList(u8) = .empty,
    entries: std.ArrayList(Sorter.Entry) = .empty,
    runs: std.ArrayList(u32) = .empty,

    pub fn deinit(self: *Sorted) void {
        self.bytes.deinit(self.allocator);
        self.entries.deinit(self.allocator);
        for (self.runs.items) |id| self.scratch.freeRun(id);
        self.runs.deinit(self.allocator);
    }

    pub fn reader(self: *const Sorted) Error!Reader {
        if (self.runs.items.len > 0) return Reader.open(self.allocator, self.scratch, self.runs.items);
        return .{ .allocator = self.allocator, .scratch = self.scratch, .bytes = self.bytes.items, .entries = self.entries.items };
    }
};

pub const Reader = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    bytes: []const u8 = &.{},
    entries: []const Sorter.Entry = &.{},
    index: usize = 0,
    cursors: []Cursor = &.{},
    buffers: []u8 = &.{},
    prefixes: []u64 = &.{},
    heap: []u32 = &.{},
    size: usize = 0,
    pending: ?u32 = null,

    fn open(allocator: std.mem.Allocator, scratch: *Scratch, runs: []const u32) Error!Reader {
        var self = Reader{ .allocator = allocator, .scratch = scratch };
        errdefer self.deinit();
        self.cursors = try allocator.alloc(Cursor, runs.len);
        for (self.cursors, runs) |*cursor, id| cursor.* = .{ .id = id };
        self.heap = try allocator.alloc(u32, runs.len);
        self.prefixes = try allocator.alloc(u64, runs.len);
        if (scratch.place != .memory) self.buffers = try allocator.alloc(u8, runs.len * READ_BYTES);
        for (self.cursors, self.prefixes, 0..) |*cursor, *prefix, index| {
            if (scratch.place == .memory) {
                cursor.fixed = .fixed(scratch.memory_runs.items[cursor.id].items);
            } else {
                cursor.file = try scratch.openRunFile(cursor.id, .read_only);
                cursor.file_reader = cursor.file.?.readerStreaming(scratch.io, self.buffers[index * READ_BYTES ..][0..READ_BYTES]);
            }
            try cursor.advance(allocator, scratch);
            prefix.* = prefixOf(cursor.record.key);
        }
        for (self.cursors, 0..) |*cursor, index| {
            if (cursor.done) continue;
            self.heap[self.size] = @intCast(index);
            self.size += 1;
            siftUp(self, self.size - 1);
        }
        return self;
    }

    pub fn deinit(self: *Reader) void {
        for (self.cursors) |*cursor| {
            if (cursor.file) |file| file.close(self.scratch.io);
            cursor.long.deinit(self.allocator);
        }
        self.allocator.free(self.buffers);
        self.allocator.free(self.cursors);
        self.allocator.free(self.prefixes);
        self.allocator.free(self.heap);
    }

    pub fn next(self: *Reader) Error!?Record {
        if (self.cursors.len == 0) {
            if (self.index == self.entries.len) return null;
            const entry = self.entries[self.index];
            if (self.index + PREFETCH_AHEAD < self.entries.len) prefetch(self.bytes, self.entries[self.index + PREFETCH_AHEAD].start);
            self.index += 1;
            return Sorter.recordOf(self.bytes, entry);
        }
        if (self.pending) |top| {
            self.pending = null;
            const cursor = &self.cursors[top];
            try cursor.advance(self.allocator, self.scratch);
            self.prefixes[top] = prefixOf(cursor.record.key);
            if (cursor.done) {
                self.size -= 1;
                self.heap[0] = self.heap[self.size];
            }
            if (self.size > 0) siftDown(self, 0);
        }
        if (self.size == 0) return null;
        const top = self.heap[0];
        self.pending = top;
        return self.cursors[top].record;
    }

    fn less(self: *const Reader, a: u32, b: u32) bool {
        const first = self.prefixes[a];
        const second = self.prefixes[b];
        if (first != second) return first < second;
        return order(self.cursors[a].record, self.cursors[b].record) == .lt;
    }
};

pub const Pair = struct {
    key: u64,
    value: u64,
};

pub const PairSorter = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    capacity: usize = PAIR_CHUNK,
    merge_width: usize = PAIR_FAN_IN,
    pairs: std.ArrayList(Pair) = .empty,
    spare: std.ArrayList(Pair) = .empty,
    runs: std.ArrayList(u32) = .empty,
    write_buffer: []u8 = &.{},

    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch) PairSorter {
        return .{ .allocator = allocator, .scratch = scratch };
    }

    pub fn deinit(self: *PairSorter) void {
        self.pairs.deinit(self.allocator);
        self.spare.deinit(self.allocator);
        for (self.runs.items) |id| self.scratch.freeRun(id);
        self.runs.deinit(self.allocator);
        self.allocator.free(self.write_buffer);
    }

    pub fn add(self: *PairSorter, pair: Pair) Error!void {
        const pairs = &self.pairs;
        if (pairs.items.len == self.capacity) try self.spill();
        if (pairs.items.len == pairs.capacity) try pairs.ensureTotalCapacityPrecise(self.allocator, @min(self.capacity, @max(64, 2 * pairs.capacity)));
        pairs.appendAssumeCapacity(pair);
    }

    fn keyOf(pair: Pair) u64 {
        return pair.key;
    }

    fn sortChunk(self: *PairSorter) Error!void {
        try self.spare.resize(self.allocator, self.pairs.items.len);
        radixSpread(Pair, self.pairs.items, self.spare.items, keyOf);
    }

    fn spill(self: *PairSorter) Error!void {
        try self.sortChunk();
        if (self.write_buffer.len == 0) self.write_buffer = try self.allocator.alloc(u8, WRITE_BYTES);
        var run = try RunWriter.open(self.scratch, self.write_buffer);
        {
            errdefer run.abandon();
            try self.runs.append(self.allocator, run.id);
            run.writer().writeAll(std.mem.sliceAsBytes(self.pairs.items)) catch return run.scratchFailed();
            self.scratch.written += self.pairs.items.len * @sizeOf(Pair);
        }
        try run.close();
        self.pairs.clearRetainingCapacity();
    }

    pub fn finish(self: *PairSorter) Error!PairReader {
        if (self.runs.items.len == 0) {
            try self.sortChunk();
            self.spare.clearAndFree(self.allocator);
            return .{ .allocator = self.allocator, .scratch = self.scratch, .pairs = self.pairs.items };
        }
        if (self.pairs.items.len > 0) try self.spill();
        self.pairs.clearAndFree(self.allocator);
        self.spare.clearAndFree(self.allocator);
        while (self.runs.items.len > self.merge_width) {
            var next: std.ArrayList(u32) = .empty;
            errdefer {
                for (next.items) |id| self.scratch.freeRun(id);
                next.deinit(self.allocator);
            }
            var at: usize = 0;
            while (at < self.runs.items.len) : (at += self.merge_width) {
                const group = self.runs.items[at..@min(at + self.merge_width, self.runs.items.len)];
                var reader = try PairReader.open(self.allocator, self.scratch, group);
                defer reader.deinit();
                var run = try RunWriter.open(self.scratch, self.write_buffer);
                {
                    errdefer run.abandon();
                    try next.append(self.allocator, run.id);
                    while (try reader.next()) |pair| {
                        run.writer().writeAll(std.mem.asBytes(&pair)) catch return run.scratchFailed();
                        self.scratch.written += @sizeOf(Pair);
                    }
                }
                try run.close();
            }
            for (self.runs.items) |id| self.scratch.freeRun(id);
            self.runs.deinit(self.allocator);
            self.runs = next;
        }
        const reader = try PairReader.open(self.allocator, self.scratch, self.runs.items);
        return reader;
    }
};

pub const PairReader = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    pairs: []const Pair = &.{},
    index: usize = 0,
    cursors: []PairCursor = &.{},
    buffers: []u8 = &.{},
    heap: []u32 = &.{},
    size: usize = 0,

    const PairCursor = struct {
        file: ?std.Io.File = null,
        file_reader: std.Io.File.Reader = undefined,
        fixed: std.Io.Reader = undefined,
        pair: Pair = undefined,
        done: bool = false,

        fn reader(self: *PairCursor) *std.Io.Reader {
            return if (self.file != null) &self.file_reader.interface else &self.fixed;
        }

        fn advance(self: *PairCursor, scratch: *Scratch) error{ScratchFailed}!void {
            const bytes = self.reader().takeArray(@sizeOf(Pair)) catch |err| switch (err) {
                error.EndOfStream => {
                    self.done = true;
                    return;
                },
                error.ReadFailed => return scratch.fail(self.file_reader.err orelse error.ReadFailed),
            };
            self.pair = std.mem.bytesToValue(Pair, bytes);
        }
    };

    fn open(allocator: std.mem.Allocator, scratch: *Scratch, runs: []const u32) Error!PairReader {
        var self = PairReader{ .allocator = allocator, .scratch = scratch };
        errdefer self.deinit();
        self.cursors = try allocator.alloc(PairCursor, runs.len);
        for (self.cursors) |*cursor| cursor.* = .{};
        self.heap = try allocator.alloc(u32, runs.len);
        if (scratch.place != .memory) self.buffers = try allocator.alloc(u8, runs.len * PAIR_READ_BYTES);
        for (self.cursors, runs, 0..) |*cursor, id, index| {
            if (scratch.place == .memory) {
                cursor.fixed = .fixed(scratch.memory_runs.items[id].items);
            } else {
                cursor.file = try scratch.openRunFile(id, .read_only);
                cursor.file_reader = cursor.file.?.readerStreaming(scratch.io, self.buffers[index * PAIR_READ_BYTES ..][0..PAIR_READ_BYTES]);
            }
            try cursor.advance(scratch);
        }
        for (self.cursors, 0..) |*cursor, index| {
            if (cursor.done) continue;
            self.heap[self.size] = @intCast(index);
            self.size += 1;
            siftUp(self, self.size - 1);
        }
        return self;
    }

    pub fn deinit(self: *PairReader) void {
        for (self.cursors) |*cursor| {
            if (cursor.file) |file| file.close(self.scratch.io);
        }
        self.allocator.free(self.buffers);
        self.allocator.free(self.cursors);
        self.allocator.free(self.heap);
    }

    pub fn next(self: *PairReader) error{ScratchFailed}!?Pair {
        if (self.cursors.len == 0) {
            if (self.index == self.pairs.len) return null;
            self.index += 1;
            return self.pairs[self.index - 1];
        }
        if (self.size == 0) return null;
        const top = self.heap[0];
        const cursor = &self.cursors[top];
        const pair = cursor.pair;
        try cursor.advance(self.scratch);
        if (cursor.done) {
            self.size -= 1;
            self.heap[0] = self.heap[self.size];
        }
        if (self.size > 0) siftDown(self, 0);
        return pair;
    }

    fn less(self: *const PairReader, a: u32, b: u32) bool {
        const first = self.cursors[a].pair.key;
        const second = self.cursors[b].pair.key;
        return first < second or (first == second and a < b);
    }
};

const PAIR_CHUNK = 1 << 16;
const PAIR_FAN_IN = 64;
const PAIR_READ_BYTES = 16 << 10;

pub const Spool = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    buffer: []u8,
    run: ?RunWriter = null,
    len: u64 = 0,
    writing: bool = true,

    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch, buffer_bytes: usize) std.mem.Allocator.Error!Spool {
        return .{ .allocator = allocator, .scratch = scratch, .buffer = try allocator.alloc(u8, buffer_bytes) };
    }

    pub fn deinit(self: *Spool) void {
        if (self.run) |*run| {
            if (self.writing) run.close() catch {};
            self.scratch.freeRun(run.id);
        }
        self.allocator.free(self.buffer);
    }

    pub fn add(self: *Spool, key: []const []const u8, value: []const []const u8) RecordError!u64 {
        std.debug.assert(self.writing);
        const offset = self.len;
        if (self.run == null) {
            const key_len = joinedLen(key);
            const value_len = joinedLen(value);
            if (key_len > std.math.maxInt(u32) or value_len > std.math.maxInt(u32)) return error.SortRecordTooLarge;
            var lengths: [10]u8 = undefined;
            const key_end = putVarint(&lengths, @intCast(key_len));
            const end = key_end + putVarint(lengths[key_end..], @intCast(value_len));
            const len = end + key_len + value_len;
            const used: usize = @intCast(self.len);
            if (used + len <= self.buffer.len) {
                var at = used;
                @memcpy(self.buffer[at..][0..end], lengths[0..end]);
                at += end;
                for (key) |part| {
                    @memcpy(self.buffer[at..][0..part.len], part);
                    at += part.len;
                }
                for (value) |part| {
                    @memcpy(self.buffer[at..][0..part.len], part);
                    at += part.len;
                }
                self.len += len;
                return offset;
            }
            try openRun(self);
        }
        self.len += try self.run.?.parts(key, value);
        return offset;
    }

    pub fn finish(self: *Spool) error{ScratchFailed}!void {
        std.debug.assert(self.writing);
        self.writing = false;
        if (self.run) |*run| try run.close();
    }

    pub fn reader(self: *const Spool, offset: u64, buffer: []u8) error{ScratchFailed}!SpoolReader {
        std.debug.assert(!self.writing and offset <= self.len);
        const scratch = self.scratch;
        const id = if (self.run) |*run| run.id else {
            var cursor = Cursor{ .id = 0 };
            cursor.fixed = .fixed(self.buffer[@intCast(offset)..@intCast(self.len)]);
            return .{ .allocator = self.allocator, .scratch = scratch, .cursor = cursor };
        };
        var cursor = Cursor{ .id = id };
        if (scratch.place == .memory) {
            cursor.fixed = .fixed(scratch.memory_runs.items[id].items[@intCast(offset)..]);
        } else {
            cursor.file = try scratch.openRunFile(id, .read_only);
            cursor.file_reader = cursor.file.?.reader(scratch.io, buffer);
            cursor.file_reader.seekTo(offset) catch |err| {
                cursor.file.?.close(scratch.io);
                return scratch.fail(err);
            };
        }
        return .{ .allocator = self.allocator, .scratch = scratch, .cursor = cursor };
    }
};

pub const Log = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    buffer: []u8,
    run: ?RunWriter = null,
    len: u64 = 0,
    writing: bool = true,

    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch, buffer_bytes: usize) std.mem.Allocator.Error!Log {
        return .{ .allocator = allocator, .scratch = scratch, .buffer = try allocator.alloc(u8, buffer_bytes) };
    }

    pub fn deinit(self: *Log) void {
        if (self.run) |*run| {
            if (self.writing) run.close() catch {};
            self.scratch.freeRun(run.id);
        }
        self.allocator.free(self.buffer);
    }

    fn writable(self: *Log, len: usize) Error![]u8 {
        std.debug.assert(self.writing and len <= self.buffer.len);
        if (self.run == null) {
            const used: usize = @intCast(self.len);
            if (used + len <= self.buffer.len) {
                self.len += len;
                return self.buffer[used..][0..len];
            }
            try openRun(self);
        }
        const run = &self.run.?;
        const room = run.writer().writableSlice(len) catch return run.scratchFailed();
        self.len += len;
        self.scratch.written += len;
        return room;
    }

    pub fn append(self: *Log, bytes: []const u8) Error!void {
        if (bytes.len <= self.buffer.len) return @memcpy(try self.writable(bytes.len), bytes);
        if (self.run == null) try openRun(self);
        const run = &self.run.?;
        run.writer().writeAll(bytes) catch return run.scratchFailed();
        self.len += bytes.len;
        self.scratch.written += bytes.len;
    }

    pub fn finish(self: *Log) error{ScratchFailed}!void {
        std.debug.assert(self.writing);
        self.writing = false;
        if (self.run) |*run| try run.close();
    }

    pub fn reader(self: *const Log, buffer: []u8) error{ScratchFailed}!LogReader {
        std.debug.assert(!self.writing);
        const scratch = self.scratch;
        const id = if (self.run) |*run| run.id else return .{ .scratch = scratch, .fixed = .fixed(self.buffer[0..@intCast(self.len)]) };
        if (scratch.place == .memory) return .{ .scratch = scratch, .fixed = .fixed(scratch.memory_runs.items[id].items) };
        const file = try scratch.openRunFile(id, .read_only);
        return .{ .scratch = scratch, .file = file, .file_reader = std.Io.File.reader(file, scratch.io, buffer) };
    }
};

pub const LogReader = struct {
    scratch: *Scratch,
    file: ?std.Io.File = null,
    file_reader: std.Io.File.Reader = undefined,
    fixed: std.Io.Reader = undefined,

    pub fn interface(self: *LogReader) *std.Io.Reader {
        return if (self.file != null) &self.file_reader.interface else &self.fixed;
    }

    pub fn seekTo(self: *LogReader, offset: u64) error{ScratchFailed}!void {
        if (self.file != null) {
            self.file_reader.seekTo(offset) catch |err| return self.scratch.fail(err);
            return;
        }
        if (offset > self.fixed.end) return self.scratch.fail(error.EndOfStream);
        self.fixed.seek = @intCast(offset);
    }

    pub fn scratchFailed(self: *const LogReader) error{ScratchFailed} {
        return self.scratch.fail(if (self.file != null) self.file_reader.err orelse error.ReadFailed else error.ReadFailed);
    }

    fn logicalPos(self: *const LogReader) u64 {
        return if (self.file != null) self.file_reader.logicalPos() else self.fixed.seek;
    }

    pub fn deinit(self: *LogReader) void {
        if (self.file) |file| file.close(self.scratch.io);
    }
};

pub const Regions = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    rooms: [][]u8,
    regions: []Region,
    buffers: []u8,
    buffer_bytes: usize,
    total: u64,
    run_id: ?u32 = null,
    file: ?std.Io.File = null,
    overflowed: bool = false,
    finished: bool = false,

    const Region = struct {
        start: u64,
        next: u64,
        size: u64,
    };

    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch, sizes: []const u64, buffer_bytes: usize) std.mem.Allocator.Error!Regions {
        const regions = try allocator.alloc(Region, sizes.len);
        errdefer allocator.free(regions);
        const rooms = try allocator.alloc([]u8, sizes.len);
        errdefer allocator.free(rooms);
        const buffers = try allocator.alloc(u8, sizes.len * buffer_bytes);
        var total: u64 = 0;
        for (regions, rooms, sizes, 0..) |*region, *room, size, index| {
            region.* = .{ .start = total, .next = total, .size = size };
            room.* = buffers[index * buffer_bytes ..][0..buffer_bytes];
            if (size > buffer_bytes) total += size;
        }
        return .{ .allocator = allocator, .scratch = scratch, .rooms = rooms, .regions = regions, .buffers = buffers, .buffer_bytes = buffer_bytes, .total = total };
    }

    pub fn deinit(self: *Regions) void {
        if (self.file) |file| file.close(self.scratch.io);
        if (self.run_id) |id| self.scratch.freeRun(id);
        self.allocator.free(self.buffers);
        self.allocator.free(self.rooms);
        self.allocator.free(self.regions);
    }

    pub fn len(self: *const Regions, index: usize) u64 {
        const region = self.regions[index];
        return region.next - region.start + self.used(index);
    }

    pub fn writable(self: *Regions, index: usize, bytes: usize) Error![]u8 {
        std.debug.assert(!self.finished and bytes <= self.buffer_bytes);
        const room = &self.rooms[index];
        if (room.len < bytes) try self.flush(index);
        const out = room.*[0..bytes];
        room.* = room.*[bytes..];
        return out;
    }

    pub fn append(self: *Regions, index: usize, bytes: []const u8) Error!void {
        if (bytes.len <= self.buffer_bytes) return @memcpy(try self.writable(index, bytes.len), bytes);
        try self.flush(index);
        const region = &self.regions[index];
        if (!self.fits(region, bytes.len)) {
            self.overflowed = true;
            return;
        }
        try self.put(bytes, region.next);
        region.next += bytes.len;
    }

    pub fn finish(self: *Regions) Error!bool {
        std.debug.assert(!self.finished);
        var kept: usize = 0;
        for (self.regions, 0..) |region, index| {
            if (region.size > self.buffer_bytes) {
                try self.flush(index);
                continue;
            }
            const count = self.used(index);
            if (count > region.size) self.overflowed = true;
            kept += count;
        }
        const held = try self.allocator.alloc(u8, kept);
        var at: usize = 0;
        for (self.regions, 0..) |*region, index| {
            if (region.size > self.buffer_bytes) continue;
            const count = self.used(index);
            @memcpy(held[at..][0..count], self.buffers[index * self.buffer_bytes ..][0..count]);
            region.start = at;
            region.next = at + count;
            at += count;
        }
        self.allocator.free(self.buffers);
        self.buffers = held;
        self.finished = true;
        return !self.overflowed;
    }

    pub fn read(self: *const Regions, index: usize, out: []u8) error{ScratchFailed}!void {
        std.debug.assert(out.len == self.len(index));
        return self.readPart(index, 0, out);
    }

    pub fn readPart(self: *const Regions, index: usize, offset: u64, out: []u8) error{ScratchFailed}!void {
        const region = self.regions[index];
        std.debug.assert(self.finished and offset + out.len <= self.len(index));
        const start = region.start + offset;
        if (region.size <= self.buffer_bytes) return @memcpy(out, self.buffers[@intCast(start)..][0..out.len]);
        if (out.len == 0) return;
        const scratch = self.scratch;
        if (scratch.place == .memory) return @memcpy(out, scratch.memory_runs.items[self.run_id.?].items[@intCast(start)..][0..out.len]);
        const got = self.file.?.readPositionalAll(scratch.io, out, start) catch |err| return scratch.fail(err);
        if (got != out.len) return scratch.fail(error.EndOfStream);
    }

    fn used(self: *const Regions, index: usize) usize {
        return if (self.finished) 0 else self.buffer_bytes - self.rooms[index].len;
    }

    fn fits(self: *const Regions, region: *const Region, bytes: usize) bool {
        return region.size > self.buffer_bytes and region.next - region.start + bytes <= region.size;
    }

    fn flush(self: *Regions, index: usize) Error!void {
        const count = self.used(index);
        if (count == 0) return;
        const buffer = self.buffers[index * self.buffer_bytes ..][0..self.buffer_bytes];
        self.rooms[index] = buffer;
        const region = &self.regions[index];
        if (!self.fits(region, count)) {
            self.overflowed = true;
            return;
        }
        try self.put(buffer[0..count], region.next);
        region.next += count;
    }

    fn put(self: *Regions, bytes: []const u8, offset: u64) Error!void {
        const scratch = self.scratch;
        if (self.run_id == null) try self.open();
        if (scratch.place == .memory) {
            @memcpy(scratch.memory_runs.items[self.run_id.?].items[@intCast(offset)..][0..bytes.len], bytes);
        } else {
            self.file.?.writePositionalAll(scratch.io, bytes, offset) catch |err| return scratch.fail(err);
        }
        scratch.written += bytes.len;
    }

    fn open(self: *Regions) Error!void {
        const scratch = self.scratch;
        const id = try scratch.newRun();
        self.run_id = id;
        if (scratch.place == .memory) return scratch.memory_runs.items[id].resize(scratch.allocator, @intCast(self.total));
        self.file = try scratch.openRunFile(id, .read_write);
    }
};

pub fn Tally(comptime State: type, comptime hashOf: fn (key: []const u8) u64) type {
    return struct {
        const Self = @This();

        allocator: std.mem.Allocator,
        scratch: *Scratch,
        budget: usize,
        slots: []u64 = &.{},
        entries: std.ArrayList(Entry) = .empty,
        keys: std.ArrayList(u8) = .empty,
        top: ?Partitions = null,
        splits: usize = 0,
        long: std.ArrayList(u8) = .empty,
        handed: std.ArrayList(u64) = .empty,
        group: std.ArrayList(Entry) = .empty,

        pub const Entry = struct {
            hash: u64,
            key_start: u32,
            key_len: u32,
            state: State,
            siblings: bool = false,

            pub fn key(self: Entry, keys: []const u8) []const u8 {
                return keys[self.key_start..][0..self.key_len];
            }
        };

        pub fn init(allocator: std.mem.Allocator, scratch: *Scratch, budget: usize) Self {
            return .{ .allocator = allocator, .scratch = scratch, .budget = budget };
        }

        pub fn deinit(self: *Self) void {
            self.allocator.free(self.slots);
            self.entries.deinit(self.allocator);
            self.keys.deinit(self.allocator);
            self.long.deinit(self.allocator);
            self.handed.deinit(self.allocator);
            self.group.deinit(self.allocator);
            if (self.top) |*partitions| partitions.deinit();
        }

        pub fn add(self: *Self, key: []const u8, state: State) RecordError!void {
            const hash = hashOf(key);
            if (self.top) |*partitions| return append(partitions, hash, key, state);
            if (try self.put(hash, key, state)) return;
            const pool = std.math.clamp(self.budget / 4, TALLY_SUB_POOL_BYTES, TALLY_POOL_BYTES);
            const bits: u4 = @intCast(@min(TALLY_BITS, std.math.log2_int(usize, pool / TALLY_CHUNK) - 1));
            self.top = try Partitions.init(self.allocator, self.scratch, @intCast(64 - @as(u7, bits)), bits, pool);
            try self.spill(&self.top.?);
            self.release();
            try append(&self.top.?, hash, key, state);
        }

        pub fn finish(self: *Self, context: anytype, comptime visit: fn (@TypeOf(context), entries: []const Entry, keys: []const u8, whole: bool) Error!void) RecordError!void {
            if (self.top) |*partitions| {
                try self.spill(partitions);
                return self.drain(partitions, context, visit);
            }
            try self.visitTable(context, visit, true);
        }

        fn put(self: *Self, hash: u64, key: []const u8, state: State) RecordError!bool {
            const tag = hash >> 32;
            var siblings = false;
            if (self.slots.len > 0) {
                const mask = self.slots.len - 1;
                var at: usize = @intCast(hash & mask);
                while (true) : (at = (at + 1) & mask) {
                    const slot = self.slots[at];
                    if (slot == 0) break;
                    if (slot >> 32 != tag) continue;
                    const entry = &self.entries.items[@as(u32, @truncate(slot)) - 1];
                    if (entry.hash != hash) continue;
                    if (std.mem.eql(u8, entry.key(self.keys.items), key)) {
                        entry.state.merge(state);
                        return true;
                    }
                    entry.siblings = true;
                    siblings = true;
                }
            }
            if (!try self.reserve(key.len)) return false;
            const index: u32 = @intCast(self.entries.items.len);
            const key_start: u32 = @intCast(self.keys.items.len);
            tsv.copyShort(self.keys.addManyAsSliceAssumeCapacity(key.len), key);
            self.entries.appendAssumeCapacity(.{ .hash = hash, .key_start = key_start, .key_len = @intCast(key.len), .state = state, .siblings = siblings });
            const mask = self.slots.len - 1;
            var at: usize = @intCast(hash & mask);
            while (self.slots[at] != 0) at = (at + 1) & mask;
            self.slots[at] = tag << 32 | (index + 1);
            return true;
        }

        fn reserve(self: *Self, key_len: usize) RecordError!bool {
            const entries_need = self.entries.items.len + 1;
            const keys_need = self.keys.items.len + key_len;
            if (keys_need > std.math.maxInt(u32)) return error.SortRecordTooLarge;
            const slots_need = if (entries_need * 2 > self.slots.len) @max(TALLY_MIN_SLOTS, self.slots.len * 2) else self.slots.len;
            const entries_cap = if (entries_need > self.entries.capacity) @max(entries_need, self.entries.capacity * 2) else self.entries.capacity;
            const keys_cap = if (keys_need > self.keys.capacity) @max(keys_need, self.keys.capacity * 2, 4096) else self.keys.capacity;
            const total = slots_need * @sizeOf(u64) + entries_cap * @sizeOf(Entry) + keys_cap;
            if (total > self.budget and self.entries.items.len > 0) return false;
            try self.entries.ensureTotalCapacityPrecise(self.allocator, entries_cap);
            try self.keys.ensureTotalCapacityPrecise(self.allocator, keys_cap);
            if (slots_need != self.slots.len) {
                const slots = try self.allocator.alloc(u64, slots_need);
                @memset(slots, 0);
                self.allocator.free(self.slots);
                self.slots = slots;
                const mask = slots.len - 1;
                for (self.entries.items, 1..) |entry, index| {
                    var at: usize = @intCast(entry.hash & mask);
                    while (slots[at] != 0) at = (at + 1) & mask;
                    slots[at] = (entry.hash >> 32) << 32 | index;
                }
            }
            return true;
        }

        fn release(self: *Self) void {
            self.allocator.free(self.slots);
            self.slots = &.{};
            self.entries.clearAndFree(self.allocator);
            self.keys.clearAndFree(self.allocator);
        }

        fn clear(self: *Self) void {
            if (self.slots.len > TALLY_MIN_SLOTS and self.entries.items.len * 8 < self.slots.len) {
                self.allocator.free(self.slots);
                self.slots = &.{};
            } else {
                self.emptySlots();
            }
            self.entries.clearRetainingCapacity();
            if (self.slots.len * @sizeOf(u64) + self.entries.capacity * @sizeOf(Entry) + self.keys.capacity > self.budget) {
                self.keys.clearAndFree(self.allocator);
            } else {
                self.keys.clearRetainingCapacity();
            }
        }

        fn emptySlots(self: *Self) void {
            if (self.slots.len == 0) return;
            const mask = self.slots.len - 1;
            var index = self.entries.items.len;
            while (index > 0) {
                index -= 1;
                var at: usize = @intCast(self.entries.items[index].hash & mask);
                while (@as(u32, @truncate(self.slots[at])) != index + 1) at = (at + 1) & mask;
                self.slots[at] = 0;
            }
        }

        fn spill(self: *Self, partitions: *Partitions) Error!void {
            for (self.entries.items) |entry| try append(partitions, entry.hash, entry.key(self.keys.items), entry.state);
            self.clear();
        }

        fn append(partitions: *Partitions, hash: u64, key: []const u8, state: State) Error!void {
            const part = partitions.of(if (partitions.exact) exactHash(key) else hash);
            const state_len = state.encodedLen();
            std.debug.assert(state_len <= TALLY_STATE_MAX);
            var head: [TALLY_SHORT_RECORD]u8 = undefined;
            var at = putVarint(&head, @intCast(key.len));
            head[at] = @intCast(state_len);
            at += 1;
            if (key.len + at + state_len <= TALLY_SHORT_RECORD) {
                tsv.copyShort(head[at..][0..key.len], key);
                state.encode(head[at + key.len ..][0..state_len]);
                return partitions.append(part, head[0 .. at + key.len + state_len]);
            }
            try partitions.append(part, head[0..at]);
            try partitions.append(part, key);
            state.encode(head[0..state_len]);
            try partitions.append(part, head[0..state_len]);
        }

        fn drain(self: *Self, partitions: *Partitions, context: anytype, comptime visit: anytype) RecordError!void {
            try partitions.finish();
            const buffer = try self.allocator.alloc(u8, TALLY_READ_BYTES);
            defer self.allocator.free(buffer);
            for (0..partitions.parts) |part| {
                const bytes = partitions.bytes[part];
                if (bytes == 0) continue;
                var sub: ?Partitions = null;
                defer if (sub) |*split| split.deinit();
                {
                    var reader = try partitions.reader(part, buffer);
                    defer reader.deinit();
                    const source = &reader;
                    var left = bytes;
                    while (left > 0) {
                        const key_len = try readTallyVarint(source);
                        const state_len: usize = (try source.take(1))[0];
                        const body_len = @as(usize, key_len) + state_len;
                        left -= varintLen(key_len) + 1 + body_len;
                        const body = if (body_len <= buffer.len)
                            try source.take(body_len)
                        else blk: {
                            try self.long.resize(self.allocator, body_len);
                            try source.readAll(self.long.items);
                            break :blk self.long.items;
                        };
                        const key = body[0..key_len];
                        const state = State.decode(body[key_len..]);
                        const hash = hashOf(key);
                        try self.feed(&sub, partitions, bytes, hash, key, state);
                    }
                }
                if (sub) |*split| {
                    try self.spill(split);
                    try self.drain(split, context, visit);
                } else {
                    try self.visitTable(context, visit, !partitions.exact);
                }
            }
        }

        fn feed(self: *Self, sub: *?Partitions, partitions: *const Partitions, bytes: u64, hash: u64, key: []const u8, state: State) RecordError!void {
            if (sub.*) |*split| return append(split, hash, key, state);
            if (try self.put(hash, key, state)) return;
            const exact = partitions.exact or self.oneHash(hash);
            const shift: u7 = if (exact and !partitions.exact) 64 else partitions.shift;
            if (shift == 0) return error.SortRecordTooLarge;
            const parts = std.math.ceilPowerOfTwoAssert(u64, @max(2, std.math.divCeil(u64, 3 * bytes, self.budget) catch unreachable));
            const bits: u4 = @intCast(@min(@min(std.math.log2_int(u64, parts), TALLY_BITS), shift));
            sub.* = try Partitions.init(self.allocator, self.scratch, @intCast(shift - bits), bits, TALLY_SUB_POOL_BYTES);
            sub.*.?.exact = exact;
            self.splits += 1;
            try self.spill(&sub.*.?);
            try append(&sub.*.?, hash, key, state);
        }

        fn oneHash(self: *const Self, hash: u64) bool {
            for (self.entries.items) |entry| if (entry.hash != hash) return false;
            return true;
        }

        fn visitTable(self: *Self, context: anytype, comptime visit: anytype, whole: bool) Error!void {
            const entries = self.entries.items;
            if (entries.len == 0) return;
            const words = (entries.len + 63) / 64;
            try self.handed.resize(self.allocator, words);
            @memset(self.handed.items, 0);
            const handed = self.handed.items;
            const mask = self.slots.len - 1;
            for (entries, 0..) |*entry, index| {
                if (!entry.siblings) {
                    try visit(context, entry[0..1], self.keys.items, whole);
                    continue;
                }
                if (handed[index / 64] & (@as(u64, 1) << @intCast(index % 64)) != 0) continue;
                self.group.clearRetainingCapacity();
                try self.group.append(self.allocator, entry.*);
                var at: usize = @intCast(entry.hash & mask);
                while (self.slots[at] != 0) : (at = (at + 1) & mask) {
                    const other: usize = @as(u32, @truncate(self.slots[at])) - 1;
                    if (other == index or entries[other].hash != entry.hash) continue;
                    try self.group.append(self.allocator, entries[other]);
                    handed[other / 64] |= @as(u64, 1) << @intCast(other % 64);
                }
                try visit(context, self.group.items, self.keys.items, whole);
            }
            self.clear();
        }
    };
}

const TALLY_BITS = 9;
const TALLY_POOL_BYTES = 4 << 20;
const TALLY_SUB_POOL_BYTES = 1 << 20;
const TALLY_CHUNK = 4 << 10;
const TALLY_READ_BYTES = 64 << 10;
const TALLY_MIN_SLOTS = 1024;
const TALLY_SHORT_RECORD = 256;

fn exactHash(key: []const u8) u64 {
    return std.hash.Wyhash.hash(0x6578616374, key);
}

fn varintLen(value: u32) usize {
    var len: usize = 1;
    var rest = value >> 7;
    while (rest != 0) : (rest >>= 7) len += 1;
    return len;
}

fn readTallyVarint(source: *PartitionReader) Error!u32 {
    var value: u32 = 0;
    var shift: u5 = 0;
    while (true) {
        const byte = (try source.take(1))[0];
        value |= @as(u32, byte & 0x7f) << shift;
        if (byte & 0x80 == 0) return value;
        if (shift == 28) return source.shelf.scratch.fail(error.InvalidRecord);
        shift += 7;
    }
}

const Partitions = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    shift: u6,
    parts: usize,
    exact: bool = false,
    pool: []u8,
    next: []u32,
    heads: []u32,
    tails: []u32,
    fills: []u32,
    used: u32 = 0,
    bytes: []u64,
    header: []u8,
    flushes: std.ArrayList(u64) = .empty,
    gathered: [][]const u8,
    run: ?RunWriter = null,
    run_id: ?u32 = null,
    written: u64 = 0,
    writing: bool = true,

    const NONE = std.math.maxInt(u32);

    fn init(allocator: std.mem.Allocator, scratch: *Scratch, shift: u6, bits: u4, pool_bytes: usize) Error!Partitions {
        const parts = @as(usize, 1) << bits;
        const chunks = pool_bytes / TALLY_CHUNK;
        var self = Partitions{
            .allocator = allocator,
            .scratch = scratch,
            .shift = shift,
            .parts = parts,
            .pool = &.{},
            .next = &.{},
            .heads = &.{},
            .tails = &.{},
            .fills = &.{},
            .bytes = &.{},
            .header = &.{},
            .gathered = &.{},
        };
        errdefer self.deinit();
        self.pool = try allocator.alloc(u8, chunks * TALLY_CHUNK);
        self.next = try allocator.alloc(u32, chunks);
        self.gathered = try allocator.alloc([]const u8, chunks + 1);
        self.heads = try allocator.alloc(u32, parts);
        self.tails = try allocator.alloc(u32, parts);
        self.fills = try allocator.alloc(u32, parts);
        self.bytes = try allocator.alloc(u64, parts);
        self.header = try allocator.alloc(u8, headerLen(parts));
        @memset(self.heads, NONE);
        @memset(self.tails, NONE);
        @memset(self.bytes, 0);
        return self;
    }

    fn deinit(self: *Partitions) void {
        if (self.run) |*run| run.abandon();
        if (self.run_id) |id| self.scratch.freeRun(id);
        self.flushes.deinit(self.allocator);
        self.allocator.free(self.header);
        self.allocator.free(self.bytes);
        self.allocator.free(self.fills);
        self.allocator.free(self.tails);
        self.allocator.free(self.heads);
        self.allocator.free(self.gathered);
        self.allocator.free(self.next);
        self.allocator.free(self.pool);
    }

    fn headerLen(parts: usize) usize {
        return (parts + 1) * @sizeOf(u32);
    }

    fn of(self: *const Partitions, hash: u64) usize {
        return @intCast((hash >> self.shift) & (self.parts - 1));
    }

    fn append(self: *Partitions, part: usize, data: []const u8) Error!void {
        var rest = data;
        self.bytes[part] += data.len;
        while (rest.len > 0) {
            var tail = self.tails[part];
            if (tail == NONE or self.fills[part] == TALLY_CHUNK) {
                if (self.used == self.next.len) {
                    try self.flush();
                }
                const chunk = self.used;
                self.used += 1;
                self.next[chunk] = NONE;
                if (self.tails[part] == NONE) self.heads[part] = chunk else self.next[self.tails[part]] = chunk;
                self.tails[part] = chunk;
                self.fills[part] = 0;
                tail = chunk;
            }
            const fill = self.fills[part];
            const n = @min(rest.len, TALLY_CHUNK - fill);
            tsv.copyShort(self.pool[@as(usize, tail) * TALLY_CHUNK + fill ..][0..n], rest[0..n]);
            self.fills[part] = fill + @as(u32, @intCast(n));
            rest = rest[n..];
        }
    }

    fn flush(self: *Partitions) Error!void {
        if (self.used == 0) return;
        if (self.run == null) {
            self.run = try RunWriter.open(self.scratch, &.{});
            self.run_id = self.run.?.id;
        }
        try self.flushes.append(self.allocator, self.written);
        var count: usize = 1;
        var len: u32 = 0;
        for (0..self.parts) |part| {
            std.mem.writeInt(u32, self.header[part * @sizeOf(u32) ..][0..@sizeOf(u32)], len, .little);
            var chunk = self.heads[part];
            while (chunk != NONE) : (chunk = self.next[chunk]) {
                const fill: u32 = if (chunk == self.tails[part]) self.fills[part] else TALLY_CHUNK;
                self.gathered[count] = self.pool[@as(usize, chunk) * TALLY_CHUNK ..][0..fill];
                count += 1;
                len += fill;
            }
            self.heads[part] = NONE;
            self.tails[part] = NONE;
        }
        std.mem.writeInt(u32, self.header[self.parts * @sizeOf(u32) ..][0..@sizeOf(u32)], len, .little);
        self.gathered[0] = self.header;
        self.written += self.header.len + len;
        const run = &self.run.?;
        run.writer().writeVecAll(self.gathered[0..count]) catch return run.scratchFailed();
        self.scratch.written += self.header.len + len;
        self.used = 0;
    }

    fn finish(self: *Partitions) Error!void {
        if (!self.writing) return;
        self.writing = false;
        try self.flush();
        if (self.run) |*run| {
            const result = run.close();
            self.run = null;
            try result;
        }
        self.allocator.free(self.pool);
        self.pool = &.{};
        self.allocator.free(self.header);
        self.header = &.{};
    }

    fn reader(self: *const Partitions, part: usize, buffer: []u8) Error!PartitionReader {
        var result = PartitionReader{ .shelf = self, .part = part, .buffer = buffer };
        const id = self.run_id orelse return result;
        if (self.scratch.place == .memory) {
            result.memory = self.scratch.memory_runs.items[id].items;
        } else {
            result.file = try self.scratch.openRunFile(id, .read_only);
        }
        return result;
    }
};

const PartitionReader = struct {
    shelf: *const Partitions,
    part: usize,
    buffer: []u8,
    file: ?std.Io.File = null,
    memory: []const u8 = &.{},
    flush: usize = 0,
    segment_offset: u64 = 0,
    segment_len: u64 = 0,
    within: u64 = 0,
    start: usize = 0,
    end: usize = 0,

    fn deinit(self: *PartitionReader) void {
        if (self.file) |file| file.close(self.shelf.scratch.io);
    }

    fn take(self: *PartitionReader, len: usize) Error![]const u8 {
        if (self.end - self.start < len) try self.fill(len);
        const bytes = self.buffer[self.start..][0..len];
        self.start += len;
        return bytes;
    }

    fn readAll(self: *PartitionReader, out: []u8) Error!void {
        var at: usize = 0;
        while (at < out.len) {
            if (self.start == self.end) {
                self.start = 0;
                self.end = 0;
                try self.load();
            }
            const n = @min(out.len - at, self.end - self.start);
            @memcpy(out[at..][0..n], self.buffer[self.start..][0..n]);
            self.start += n;
            at += n;
        }
    }

    fn fill(self: *PartitionReader, len: usize) Error!void {
        const left = self.end - self.start;
        std.mem.copyForwards(u8, self.buffer[0..left], self.buffer[self.start..self.end]);
        self.start = 0;
        self.end = left;
        while (self.end < len) try self.load();
    }

    fn load(self: *PartitionReader) Error!void {
        const shelf = self.shelf;
        while (self.within == self.segment_len) {
            if (self.flush == shelf.flushes.items.len) return shelf.scratch.fail(error.EndOfStream);
            const base = shelf.flushes.items[self.flush];
            self.flush += 1;
            var bounds: [2 * @sizeOf(u32)]u8 = undefined;
            try self.readAt(&bounds, base + self.part * @sizeOf(u32));
            const start = std.mem.readInt(u32, bounds[0..4], .little);
            const end = std.mem.readInt(u32, bounds[4..8], .little);
            if (end < start) return shelf.scratch.fail(error.InvalidRecord);
            self.segment_offset = base + Partitions.headerLen(shelf.parts) + start;
            self.segment_len = end - start;
            self.within = 0;
        }
        const n: usize = @intCast(@min(self.segment_len - self.within, self.buffer.len - self.end));
        try self.readAt(self.buffer[self.end..][0..n], self.segment_offset + self.within);
        self.end += n;
        self.within += n;
    }

    fn readAt(self: *PartitionReader, into: []u8, offset: u64) Error!void {
        const scratch = self.shelf.scratch;
        if (self.file) |file| {
            const got = file.readPositionalAll(scratch.io, into, offset) catch |err| return scratch.fail(err);
            if (got != into.len) return scratch.fail(error.EndOfStream);
        } else {
            if (offset > self.memory.len or into.len > self.memory.len - offset) return scratch.fail(error.InvalidRecord);
            @memcpy(into, self.memory[@intCast(offset)..][0..into.len]);
        }
    }
};
const TALLY_STATE_MAX = 64;

pub const SpoolReader = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    cursor: Cursor,

    pub fn deinit(self: *SpoolReader) void {
        if (self.cursor.file) |file| file.close(self.scratch.io);
        self.cursor.long.deinit(self.allocator);
    }

    pub fn next(self: *SpoolReader) Error!?Record {
        try self.cursor.advance(self.allocator, self.scratch);
        if (self.cursor.done) return null;
        return self.cursor.record;
    }

    pub fn skip(self: *SpoolReader, count: usize) Error!bool {
        var left = count;
        while (left > 0) : (left -= 1) {
            const in = self.cursor.reader();
            const bytes = in.buffered();
            var at: usize = 0;
            while (left > 0 and bytes.len - at >= 2 and (bytes[at] | bytes[at + 1]) < 0x80) : (left -= 1) {
                const end = at + 2 + bytes[at] + bytes[at + 1];
                if (end > bytes.len) break;
                at = end;
            }
            in.toss(at);
            if (left == 0) return true;
            if (try self.next() == null) return false;
        }
        return true;
    }
};

pub fn Groups(comptime compared: fn (key: []const u8) usize) type {
    return struct {
        allocator: std.mem.Allocator,
        reader: *Reader,
        key: std.ArrayList(u8) = .empty,
        first: ?Record = null,
        ahead: ?Record = null,
        started: bool = false,
        done: bool = false,

        const Self = @This();

        pub fn init(allocator: std.mem.Allocator, reader: *Reader) Self {
            return .{ .allocator = allocator, .reader = reader };
        }

        pub fn deinit(self: *Self) void {
            self.key.deinit(self.allocator);
        }

        pub fn nextGroup(self: *Self) Error!bool {
            if (self.started) {
                while (try self.next()) |_| {}
            }
            const first = self.ahead orelse (try self.reader.next()) orelse return false;
            self.ahead = null;
            self.started = true;
            self.key.clearRetainingCapacity();
            try self.key.appendSlice(self.allocator, first.key[0..compared(first.key)]);
            self.first = first;
            return true;
        }

        pub fn next(self: *Self) Error!?Record {
            if (self.first) |record| {
                self.first = null;
                return record;
            }
            if (self.ahead != null or self.done) return null;
            const record = (try self.reader.next()) orelse {
                self.done = true;
                return null;
            };
            if (std.mem.eql(u8, record.key[0..compared(record.key)], self.key.items)) return record;
            self.ahead = record;
            return null;
        }
    };
}

pub fn wholeKey(key: []const u8) usize {
    return key.len;
}

fn joinedLen(parts: []const []const u8) usize {
    var len: usize = 0;
    for (parts) |part| len += part.len;
    return len;
}

const PREFETCH_AHEAD = 8;

const SHORT_RECORD = 64;

fn prefixOf(key: []const u8) u64 {
    if (key.len >= 8) return std.mem.readInt(u64, key[0..8], .big);
    var prefix: [8]u8 = @splat(0);
    @memcpy(prefix[0..key.len], key);
    return std.mem.readInt(u64, &prefix, .big);
}

fn order(a: Record, b: Record) std.math.Order {
    const by_key = orderBytes(a.key, b.key);
    return if (by_key != .eq) by_key else orderBytes(a.value, b.value);
}

fn orderBytes(a: []const u8, b: []const u8) std.math.Order {
    const n = @min(a.len, b.len);
    var at: usize = 0;
    while (at + 8 <= n) : (at += 8) {
        const x = std.mem.readInt(u64, a[at..][0..8], .big);
        const y = std.mem.readInt(u64, b[at..][0..8], .big);
        if (x != y) return std.math.order(x, y);
    }
    while (at < n) : (at += 1) {
        if (a[at] != b[at]) return std.math.order(a[at], b[at]);
    }
    return std.math.order(a.len, b.len);
}

const READ_BYTES = 32 << 10;
const WRITE_BYTES = 128 << 10;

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
            run.file = try scratch.openRunFile(run.id, .write_only);
            run.file_writer = run.file.?.writerStreaming(scratch.io, buffer);
        }
        return run;
    }

    fn writer(self: *RunWriter) *std.Io.Writer {
        return if (self.file != null) &self.file_writer.interface else &self.allocating.writer;
    }

    fn scratchFailed(self: *RunWriter) Error {
        if (self.file == null) return error.OutOfMemory;
        return self.scratch.fail(self.file_writer.err orelse error.WriteFailed);
    }

    fn abandon(self: *RunWriter) void {
        if (self.file) |file| file.close(self.scratch.io) else self.scratch.memory_runs.items[self.id] = self.allocating.toArrayList();
    }

    fn close(self: *RunWriter) error{ScratchFailed}!void {
        const scratch = self.scratch;
        if (self.file) |file| {
            defer file.close(scratch.io);
            self.file_writer.interface.flush() catch return scratch.fail(self.file_writer.err orelse error.WriteFailed);
        } else {
            scratch.memory_runs.items[self.id] = self.allocating.toArrayList();
        }
    }

    fn parts(self: *RunWriter, key: []const []const u8, value: []const []const u8) RecordError!usize {
        const out = self.writer();
        const key_len = joinedLen(key);
        const value_len = joinedLen(value);
        if (key_len > std.math.maxInt(u32) or value_len > std.math.maxInt(u32)) return error.SortRecordTooLarge;
        var lengths: [10]u8 = undefined;
        const key_end = putVarint(&lengths, @intCast(key_len));
        const end = key_end + putVarint(lengths[key_end..], @intCast(value_len));
        out.writeAll(lengths[0..end]) catch return self.scratchFailed();
        for (key) |part| out.writeAll(part) catch return self.scratchFailed();
        for (value) |part| out.writeAll(part) catch return self.scratchFailed();
        const len = end + key_len + value_len;
        self.scratch.written += len;
        return len;
    }

    fn record(self: *RunWriter, found: Record) Error!void {
        const out = self.writer();
        var lengths: [10]u8 = undefined;
        const key_end = putVarint(&lengths, @intCast(found.key.len));
        const end = key_end + putVarint(lengths[key_end..], @intCast(found.value.len));
        const len = end + found.key.len + found.value.len;
        self.scratch.written += len;
        if (len <= SHORT_RECORD) {
            const room = out.writableSlice(len) catch return self.scratchFailed();
            tsv.copyShort(room[0..end], lengths[0..end]);
            tsv.copyShort(room[end..][0..found.key.len], found.key);
            tsv.copyShort(room[end + found.key.len ..], found.value);
            return;
        }
        out.writeAll(lengths[0..end]) catch return self.scratchFailed();
        out.writeAll(found.key) catch return self.scratchFailed();
        out.writeAll(found.value) catch return self.scratchFailed();
    }
};

fn putVarint(out: []u8, value: u32) usize {
    var rest = value;
    var len: usize = 0;
    while (rest >= 0x80) : (rest >>= 7) {
        out[len] = @as(u8, @truncate(rest)) | 0x80;
        len += 1;
    }
    out[len] = @intCast(rest);
    return len + 1;
}

fn takeVarint(in: *std.Io.Reader) std.Io.Reader.TakeLeb128Error!u32 {
    const buffered = in.buffered();
    if (buffered.len >= 5) {
        var value: u32 = 0;
        for (buffered[0..4], 0..) |byte, index| {
            value |= @as(u32, byte & 0x7f) << @intCast(7 * index);
            if (byte < 0x80) {
                in.toss(index + 1);
                return value;
            }
        }
        if (buffered[4] > 0x0f) return error.Overflow;
        in.toss(5);
        return value | @as(u32, buffered[4]) << 28;
    }
    return in.takeLeb128(u32);
}

const Cursor = struct {
    file: ?std.Io.File = null,
    file_reader: std.Io.File.Reader = undefined,
    fixed: std.Io.Reader = undefined,
    record: Record = .{ .key = &.{}, .value = &.{} },
    long: std.ArrayList(u8) = .empty,
    done: bool = false,
    id: u32,

    fn reader(self: *Cursor) *std.Io.Reader {
        return if (self.file != null) &self.file_reader.interface else &self.fixed;
    }

    fn scratchFailed(self: *Cursor, scratch: *Scratch) error{ScratchFailed} {
        return scratch.fail(if (self.file != null) self.file_reader.err orelse error.ReadFailed else error.ReadFailed);
    }

    fn advance(self: *Cursor, allocator: std.mem.Allocator, scratch: *Scratch) Error!void {
        const in = self.reader();
        const key_len = takeVarint(in) catch |err| switch (err) {
            error.EndOfStream => {
                self.done = true;
                return;
            },
            else => return self.scratchFailed(scratch),
        };
        const value_len = takeVarint(in) catch return self.scratchFailed(scratch);
        const len = @as(usize, key_len) + value_len;
        const bytes = if (in.buffer.len >= len) in.take(len) catch return self.scratchFailed(scratch) else blk: {
            try self.long.resize(allocator, len);
            in.readSliceAll(self.long.items) catch return self.scratchFailed(scratch);
            break :blk self.long.items;
        };
        self.record = .{ .key = bytes[0..key_len], .value = bytes[key_len..] };
    }
};

fn siftUp(reader: anytype, start: usize) void {
    var at = start;
    while (at > 0) {
        const parent = (at - 1) / 2;
        if (!reader.less(reader.heap[at], reader.heap[parent])) break;
        std.mem.swap(u32, &reader.heap[at], &reader.heap[parent]);
        at = parent;
    }
}

fn siftDown(reader: anytype, start: usize) void {
    var at = start;
    while (true) {
        var smallest = at;
        for ([_]usize{ 2 * at + 1, 2 * at + 2 }) |child| {
            if (child < reader.size and reader.less(reader.heap[child], reader.heap[smallest])) smallest = child;
        }
        if (smallest == at) return;
        std.mem.swap(u32, &reader.heap[at], &reader.heap[smallest]);
        at = smallest;
    }
}

fn openRun(owner: anytype) Error!void {
    const used: usize = @intCast(owner.len);
    var run = try RunWriter.open(owner.scratch, owner.buffer);
    if (run.file != null) {
        run.writer().advance(used);
    } else {
        run.writer().writeAll(owner.buffer[0..used]) catch {
            run.abandon();
            return error.OutOfMemory;
        };
    }
    owner.scratch.written += used;
    owner.run = run;
}

// --- Tests ---

fn sortInMemory(allocator: std.mem.Allocator) !void {
    var scratch = Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var sorter = Sorter.init(allocator, &scratch);
    defer sorter.deinit();
    sorter.capacity = 64;
    sorter.merge_width = 2;
    var spool = try Spool.init(allocator, &scratch, 16);
    defer spool.deinit();
    for (0..24) |index| {
        const key = [_]u8{ @intCast(23 - index), 'k' };
        try sorter.add(&.{&key}, &.{"value"});
        _ = try spool.add(&.{&key}, &.{"value"});
    }
    try spool.finish();
    var sorted = try sorter.finish();
    defer sorted.deinit();
    var reader = try sorted.reader();
    defer reader.deinit();
    var count: usize = 0;
    while (try reader.next()) |_| count += 1;
    var buffer: [8]u8 = undefined;
    var spooled = try spool.reader(0, &buffer);
    defer spooled.deinit();
    while (try spooled.next()) |_| count += 1;
    try std.testing.expectEqual(@as(usize, 48), count);
}

test "[property] - [radix sort]: sorts as a stable comparison sort does" {
    const Entry = struct { key: u32, index: u32 };
    const Keys = struct {
        fn of(pair: Entry) u32 {
            return pair.key;
        }
        fn less(_: void, a: Entry, b: Entry) bool {
            return a.key < b.key;
        }
    };
    var prng = std.Random.DefaultPrng.init(0x50f7);
    const random = prng.random();
    var items: [600]Entry = undefined;
    var expected: [600]Entry = undefined;
    var scratch: [600]Entry = undefined;
    var counts: [256]u32 = undefined;
    for ([_]u32{ 1, 7, 1 << 12, std.math.maxInt(u32) }) |range| {
        for (0..items.len) |len| {
            if (len % 37 != 0) continue;
            for (items[0..len], 0..) |*item, index| item.* = .{ .key = random.uintAtMost(u32, range), .index = @intCast(index) };
            @memcpy(expected[0..len], items[0..len]);
            std.sort.insertion(Entry, expected[0..len], {}, Keys.less);
            radix(Entry, 8, items[0..len], &scratch, &counts, Keys.of);
            try std.testing.expectEqualSlices(Entry, expected[0..len], items[0..len]);
        }
    }
}

test "[property] - [radix sort]: radixSpread sorts as a stable comparison sort does, for keys of any spread" {
    const Entry = struct { key: u64, index: u64 };
    const Keys = struct {
        fn of(pair: Entry) u64 {
            return pair.key;
        }
        fn less(_: void, a: Entry, b: Entry) bool {
            return a.key < b.key;
        }
    };
    var prng = std.Random.DefaultPrng.init(0x2b11);
    const random = prng.random();
    var items: [3000]Entry = undefined;
    var expected: [3000]Entry = undefined;
    var scratch: [3000]Entry = undefined;
    for ([_]u64{ 0, 7, 0xffff_0000_0000_0000, std.math.maxInt(u64) }) |spread| {
        for ([_]usize{ 0, 1, 2, SMALL_RADIX, SMALL_RADIX + 1, 100, 2047, 3000 }) |len| {
            for (items[0..len], 0..) |*item, index| item.* = .{ .key = random.int(u64) & spread | 0x0101, .index = index };
            @memcpy(expected[0..len], items[0..len]);
            std.sort.insertion(Entry, expected[0..len], {}, Keys.less);
            radixSpread(Entry, items[0..len], &scratch, Keys.of);
            try std.testing.expectEqualSlices(Entry, expected[0..len], items[0..len]);
        }
    }
}

const AscendingU32 = struct {
    fn lessThan(_: @This(), a: *const u32, b: *const u32) bool {
        return a.* < b.*;
    }
};

test "[property] - [introsort]: sorts any input, duplicates and runs included" {
    var prng = std.Random.DefaultPrng.init(0x5017);
    const random = prng.random();
    var values: [3000]u32 = undefined;
    var expected: [3000]u32 = undefined;
    for (0..300) |trial| {
        const len = random.uintLessThan(usize, values.len);
        const spread = 1 + random.uintLessThan(u32, 50) * @as(u32, @intCast(trial % 3));
        for (values[0..len], 0..) |*value, index| value.* = switch (trial % 4) {
            0 => random.uintLessThan(u32, spread + 1),
            1 => @intCast(index),
            2 => @intCast(len - index),
            else => random.int(u32),
        };
        @memcpy(expected[0..len], values[0..len]);
        std.sort.pdq(u32, expected[0..len], {}, std.sort.asc(u32));
        introsort(u32, values[0..len], AscendingU32{});
        try std.testing.expectEqualSlices(u32, expected[0..len], values[0..len]);
    }
}

test "[edge] - [introsort]: with its depth budget spent, still sorts a reversed run" {
    var values: [64]u32 = undefined;
    for (&values, 0..) |*value, index| value.* = @intCast(64 - index);
    introsortDepth(u32, &values, AscendingU32{}, 0);
    for (values, 1..) |value, want| try std.testing.expectEqual(@as(u32, @intCast(want)), value);
}

test "[unit] - [scratch]: a scratch directory is unlinked whole while its runs are open, and its end finds nothing to do" {
    const io = std.testing.io;
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    var scratch = Scratch.init(allocator, io, .{ .disk = parent });
    defer scratch.deinit();
    scratch.unlinkAll();
    for (0..12) |_| _ = try scratch.newRun();
    scratch.freeRun(3);
    scratch.unlinkAll();
    var entries = directory.dir.iterate();
    try std.testing.expectEqual(null, try entries.next(io));
}

test "[failure] - [sorter]: a sort and a spool in memory failing at any allocation free what they made" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, sortInMemory, .{});
}

fn upToZero(key: []const u8) usize {
    return std.mem.indexOfScalar(u8, key, 0) orelse key.len;
}

test "[property] - [sorter]: records come out by key, then value, at every buffer size and fan-in, on disk and in memory, and read twice alike" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var prng = std.Random.DefaultPrng.init(0x5917);
    const random = prng.random();
    var key_bytes: [300][12]u8 = undefined;
    var value_bytes: [300][6]u8 = undefined;
    var records: [300]Record = undefined;
    for (0..5) |round| {
        const count = random.uintAtMost(usize, records.len);
        for (records[0..count], key_bytes[0..count], value_bytes[0..count]) |*record, *key, *value| {
            const key_len = random.uintAtMost(usize, key.len);
            for (key[0..key_len]) |*byte| byte.* = "ABC"[random.uintLessThan(usize, 3)];
            const value_len = random.uintAtMost(usize, value.len);
            for (value[0..value_len]) |*byte| byte.* = "xy"[random.uintLessThan(usize, 2)];
            record.* = .{ .key = key[0..key_len], .value = value[0..value_len] };
        }
        var expected: [300]Record = undefined;
        @memcpy(expected[0..count], records[0..count]);
        std.sort.insertion(Record, expected[0..count], {}, struct {
            fn less(_: void, a: Record, b: Record) bool {
                const by_key = std.mem.order(u8, a.key, b.key);
                return by_key == .lt or (by_key == .eq and std.mem.order(u8, a.value, b.value) == .lt);
            }
        }.less);
        for ([_]Place{ .memory, .{ .disk = parent } }) |place| {
            for ([_]usize{ 1, 400, BUFFER_BYTES }) |capacity| {
                var scratch = Scratch.init(allocator, io, place);
                defer scratch.deinit();
                var sorter = Sorter.init(allocator, &scratch);
                defer sorter.deinit();
                sorter.capacity = capacity;
                sorter.merge_width = 2 + round % 3;
                for (records[0..count]) |record| {
                    const split = record.key.len / 2;
                    try sorter.add(&.{ record.key[0..split], record.key[split..] }, &.{record.value});
                }
                var sorted = try sorter.finish();
                defer sorted.deinit();
                for (0..2) |_| {
                    var reader = try sorted.reader();
                    defer reader.deinit();
                    var seen: usize = 0;
                    while (try reader.next()) |record| : (seen += 1) {
                        try std.testing.expectEqualStrings(expected[seen].key, record.key);
                        try std.testing.expectEqualStrings(expected[seen].value, record.value);
                    }
                    try std.testing.expectEqual(count, seen);
                }
            }
        }
    }
}

test "[edge] - [sorter]: a buffer past the small sort, its last record a key that ends where a tied run's next word starts, sorts by key" {
    const allocator = std.testing.allocator;
    var scratch = Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var sorter = Sorter.init(allocator, &scratch);
    defer sorter.deinit();
    var name: [4]u8 = undefined;
    for (0..Sorter.SMALL_SORT) |index| {
        std.mem.writeInt(u32, &name, @intCast(index), .big);
        try sorter.add(&.{ "B", &name }, &.{});
    }
    for (0..9) |index| try sorter.add(&.{ "AAAAAAAA", &.{@as(u8, @intCast('a' + index))} }, &.{});
    try sorter.add(&.{"AAAAAAAA"}, &.{});
    var sorted = try sorter.finish();
    defer sorted.deinit();
    var reader = try sorted.reader();
    defer reader.deinit();
    try std.testing.expectEqualStrings("AAAAAAAA", (try reader.next()).?.key);
    for (0..9) |index| try std.testing.expectEqual(@as(u8, @intCast('a' + index)), (try reader.next()).?.key[8]);
    var seen: usize = 0;
    while (try reader.next()) |record| : (seen += 1) try std.testing.expectEqual(@as(u8, 'B'), record.key[0]);
    try std.testing.expectEqual(Sorter.SMALL_SORT, seen);
}

test "[property] - [pair sorter]: pairs come out by key, equal keys in the order added, at every chunk size and fan-in, on disk and in memory, and the buffer within its capacity" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    const Keys = struct {
        fn less(_: void, a: Pair, b: Pair) bool {
            return a.key < b.key;
        }
    };
    var prng = std.Random.DefaultPrng.init(0x9a12);
    const random = prng.random();
    var pairs: [700]Pair = undefined;
    var expected: [700]Pair = undefined;
    for (0..4) |round| {
        const count = random.uintAtMost(usize, pairs.len);
        const narrow = round % 2 == 0;
        for (pairs[0..count], 0..) |*pair, index| pair.* = .{ .key = if (narrow) random.uintLessThan(u64, 5) << 40 else random.int(u64), .value = index };
        @memcpy(expected[0..count], pairs[0..count]);
        std.sort.insertion(Pair, expected[0..count], {}, Keys.less);
        for ([_]Place{ .memory, .{ .disk = parent } }) |place| {
            for ([_]usize{ 3, 40, PAIR_CHUNK }) |capacity| {
                for ([_]usize{ 2, 3, PAIR_FAN_IN }) |width| {
                    var scratch = Scratch.init(allocator, io, place);
                    defer scratch.deinit();
                    var sorter = PairSorter.init(allocator, &scratch);
                    defer sorter.deinit();
                    sorter.capacity = capacity;
                    sorter.merge_width = width;
                    for (pairs[0..count]) |pair| try sorter.add(pair);
                    var reader = try sorter.finish();
                    defer reader.deinit();
                    for (expected[0..count]) |want| try std.testing.expectEqual(want, (try reader.next()).?);
                    try std.testing.expectEqual(@as(?Pair, null), try reader.next());
                    try std.testing.expect(sorter.pairs.capacity <= capacity);
                }
            }
        }
    }
}

test "[unit] - [pair sorter]: pairs that fit one chunk make no directory, and spilled pairs remove theirs" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    {
        var scratch = Scratch.init(allocator, io, .{ .disk = parent });
        defer scratch.deinit();
        var sorter = PairSorter.init(allocator, &scratch);
        defer sorter.deinit();
        for (0..1000) |index| try sorter.add(.{ .key = 1000 - index, .value = index });
        var reader = try sorter.finish();
        defer reader.deinit();
        try std.testing.expectEqual(@as(u64, 1), (try reader.next()).?.key);
        try std.testing.expect(scratch.dir == null);
    }
    var name: @FieldType(Scratch, "name") = undefined;
    {
        var scratch = Scratch.init(allocator, io, .{ .disk = parent });
        defer scratch.deinit();
        var sorter = PairSorter.init(allocator, &scratch);
        defer sorter.deinit();
        sorter.capacity = 10;
        for (0..100) |index| try sorter.add(.{ .key = 100 - index, .value = index });
        {
            var reader = try sorter.finish();
            defer reader.deinit();
            var count: usize = 0;
            while (try reader.next()) |_| count += 1;
            try std.testing.expectEqual(@as(usize, 100), count);
        }
        try std.testing.expect(scratch.dir != null and scratch.written == 100 * @sizeOf(Pair));
        name = scratch.name;
    }
    try std.testing.expectError(error.FileNotFound, directory.dir.openDir(io, &name, .{}));
}

fn pairsInMemory(allocator: std.mem.Allocator) !void {
    var scratch = Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var sorter = PairSorter.init(allocator, &scratch);
    defer sorter.deinit();
    sorter.capacity = 7;
    sorter.merge_width = 2;
    for (0..40) |index| try sorter.add(.{ .key = (index * 7919) % 41, .value = index });
    var reader = try sorter.finish();
    defer reader.deinit();
    while (try reader.next()) |_| {}
}

test "[failure] - [pair sorter]: a pair sort in memory failing at any allocation frees what it made" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, pairsInMemory, .{});
}

test "[property] - [spool]: a spool reads back its records in order, twice and from any record's offset, and skips to any later one, on disk and in memory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var prng = std.Random.DefaultPrng.init(0x5900);
    const random = prng.random();
    var key_bytes: [400][20]u8 = undefined;
    var value_bytes: [400][300]u8 = undefined;
    var records: [400]Record = undefined;
    var offsets: [400]u64 = undefined;
    for (records[0..], key_bytes[0..], value_bytes[0..]) |*record, *key, *value| {
        const key_len = random.uintAtMost(usize, key.len);
        random.bytes(key[0..key_len]);
        const value_len = random.uintAtMost(usize, value.len);
        random.bytes(value[0..value_len]);
        record.* = .{ .key = key[0..key_len], .value = value[0..value_len] };
    }
    for ([_]Place{ .memory, .{ .disk = parent } }) |place| for ([_]usize{ 64, 1 << 20 }) |buffer_bytes| {
        var scratch = Scratch.init(allocator, io, place);
        defer scratch.deinit();
        var spool = try Spool.init(allocator, &scratch, buffer_bytes);
        defer spool.deinit();
        for (records, &offsets) |record, *offset| {
            const split = record.value.len / 3;
            offset.* = try spool.add(&.{record.key}, &.{ record.value[0..split], record.value[split..] });
        }
        try spool.finish();
        var buffer: [128]u8 = undefined;
        for (0..2) |_| {
            var reader = try spool.reader(0, &buffer);
            defer reader.deinit();
            for (records) |record| {
                const found = (try reader.next()).?;
                try std.testing.expectEqualSlices(u8, record.key, found.key);
                try std.testing.expectEqualSlices(u8, record.value, found.value);
            }
            try std.testing.expectEqual(null, try reader.next());
        }
        for (0..40) |_| {
            var reader = try spool.reader(0, &buffer);
            defer reader.deinit();
            var at: usize = 0;
            while (true) {
                const step = random.uintAtMost(usize, 60);
                try std.testing.expectEqual(at + step <= records.len, try reader.skip(step));
                at += step;
                if (at >= records.len) break;
                const found = (try reader.next()).?;
                try std.testing.expectEqualSlices(u8, records[at].key, found.key);
                try std.testing.expectEqualSlices(u8, records[at].value, found.value);
                at += 1;
            }
        }
        for (offsets, 0..) |offset, first| {
            var reader = try spool.reader(offset, &buffer);
            defer reader.deinit();
            for (records[first..@min(first + 3, records.len)]) |record| {
                const found = (try reader.next()).?;
                try std.testing.expectEqualSlices(u8, record.key, found.key);
                try std.testing.expectEqualSlices(u8, record.value, found.value);
            }
        }
        var past_end = try spool.reader(spool.len, &buffer);
        defer past_end.deinit();
        try std.testing.expectEqual(null, try past_end.next());
        try std.testing.expectEqual(buffer_bytes == 64, scratch.written > 0);
    };
}

test "[property] - [log]: a log reads back its bytes whole, written in pieces or past its buffer, on disk and in memory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var prng = std.Random.DefaultPrng.init(0x1069);
    const random = prng.random();
    var bytes: [20000]u8 = undefined;
    random.bytes(&bytes);
    for ([_]Place{ .memory, .{ .disk = parent } }) |place| for ([_]usize{ 64, 1 << 20 }) |buffer_bytes| {
        var scratch = Scratch.init(allocator, io, place);
        defer scratch.deinit();
        var log = try Log.init(allocator, &scratch, buffer_bytes);
        defer log.deinit();
        var at: usize = 0;
        while (at < bytes.len) {
            const len = @min(bytes.len - at, random.uintAtMost(usize, 200));
            if (len <= buffer_bytes and random.boolean()) {
                @memcpy(try log.writable(len), bytes[at..][0..len]);
            } else try log.append(bytes[at..][0..len]);
            at += len;
        }
        try log.finish();
        try std.testing.expectEqual(@as(u64, bytes.len), log.len);
        var out: [bytes.len]u8 = undefined;
        for (0..2) |_| {
            @memset(&out, 0);
            var buffer: [64]u8 = undefined;
            var reader = try log.reader(&buffer);
            defer reader.deinit();
            try reader.interface().readSliceAll(&out);
            try std.testing.expectEqualSlices(u8, &bytes, &out);
        }
        try std.testing.expectEqual(@as(u64, if (buffer_bytes == 64) bytes.len else 0), scratch.written);
    };
}

test "[property] - [log reader]: a log's reader reads its bytes from any offset, kept in its buffer or spilled, on disk and in memory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);
    var prng = std.Random.DefaultPrng.init(0x10c5);
    const random = prng.random();
    var bytes: [5000]u8 = undefined;
    random.bytes(&bytes);
    for ([_]Place{ .memory, .{ .disk = parent } }) |place| {
        for ([_]usize{ 64, 8192 }) |buffer_bytes| {
            var scratch = Scratch.init(allocator, io, place);
            defer scratch.deinit();
            var log = try Log.init(allocator, &scratch, buffer_bytes);
            defer log.deinit();
            var at: usize = 0;
            while (at < bytes.len) {
                const len = @min(bytes.len - at, random.uintAtMost(usize, 40));
                try log.append(bytes[at..][0..len]);
                at += len;
            }
            try log.finish();
            var buffer: [128]u8 = undefined;
            var reader = try log.reader(&buffer);
            defer reader.deinit();
            for (0..bytes.len + 1) |offset| {
                try reader.seekTo(offset);
                try std.testing.expectEqual(@as(u64, offset), reader.logicalPos());
                const want = @min(bytes.len - offset, 300);
                var got: [300]u8 = undefined;
                try reader.interface().readSliceAll(got[0..want]);
                try std.testing.expectEqualSlices(u8, bytes[offset..][0..want], got[0..want]);
            }
        }
    }
}

test "[property] - [regions]: regions read back their bytes whole, filled in any order in pieces or past their buffers, on disk and in memory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var prng = std.Random.DefaultPrng.init(0x7e61);
    const random = prng.random();
    const sizes = [_]u64{ 0, 40, 64, 65, 3000, 2999 };
    var bytes: [sizes.len][3000]u8 = undefined;
    for (&bytes) |*region| random.bytes(region);
    for ([_]Place{ .memory, .{ .disk = parent } }) |place| for ([_]usize{ 64, 1 << 12 }) |buffer_bytes| {
        var scratch = Scratch.init(allocator, io, place);
        defer scratch.deinit();
        var regions = try Regions.init(allocator, &scratch, &sizes, buffer_bytes);
        defer regions.deinit();
        var at: [sizes.len]usize = @splat(0);
        var done: usize = 0;
        for (sizes) |size| done += @intFromBool(size == 0);
        while (done < sizes.len) {
            const index = random.uintLessThan(usize, sizes.len);
            const size: usize = @intCast(sizes[index]);
            if (at[index] == size) continue;
            const len = @min(size - at[index], 1 + random.uintLessThan(usize, 200));
            const piece = bytes[index][at[index]..][0..len];
            if (len <= buffer_bytes and random.boolean()) {
                @memcpy(try regions.writable(index, len), piece);
            } else try regions.append(index, piece);
            at[index] += len;
            done += @intFromBool(at[index] == size);
        }
        try std.testing.expect(try regions.finish());
        var spilled: u64 = 0;
        for (sizes, 0..) |size, index| {
            if (size > buffer_bytes) spilled += size;
            try std.testing.expectEqual(size, regions.len(index));
            var out: [3000]u8 = undefined;
            for (0..2) |_| {
                @memset(&out, 0);
                try regions.read(index, out[0..@intCast(size)]);
                try std.testing.expectEqualSlices(u8, bytes[index][0..@intCast(size)], out[0..@intCast(size)]);
            }
        }
        try std.testing.expectEqual(spilled, scratch.written);
        try std.testing.expectEqual(@as(usize, if (buffer_bytes == 64) 1 else 0), scratch.files.items.len + scratch.memory_runs.items.len);
    };
}

test "[failure] - [regions]: regions given more bytes than their size fail at finish, their neighbours intact" {
    const allocator = std.testing.allocator;
    const sizes = [_]u64{ 10, 100, 100 };
    for (0..sizes.len) |over| for ([_]bool{ false, true }) |whole| {
        var scratch = Scratch.init(allocator, std.testing.io, .memory);
        defer scratch.deinit();
        var regions = try Regions.init(allocator, &scratch, &sizes, 16);
        defer regions.deinit();
        var fill: [101]u8 = undefined;
        for (sizes, 0..) |size, index| {
            const count: usize = @intCast(size + @intFromBool(index == over));
            @memset(fill[0..count], @intCast('a' + index));
            if (whole) {
                try regions.append(index, fill[0..count]);
                continue;
            }
            var at: usize = 0;
            while (at < count) : (at += 7) {
                const piece = fill[at..@min(count, at + 7)];
                @memcpy(try regions.writable(index, piece.len), piece);
            }
        }
        try std.testing.expect(!try regions.finish());
        for (sizes, 0..) |size, index| {
            if (index == over) continue;
            var out: [100]u8 = undefined;
            try std.testing.expectEqual(size, regions.len(index));
            try regions.read(index, out[0..@intCast(size)]);
            for (out[0..@intCast(size)]) |byte| try std.testing.expectEqual(@as(u8, @intCast('a' + index)), byte);
        }
    };
}

test "[unit] - [spool]: 256 spools written in turn each read back their own records, and memory stays flat as later records are added" {
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", std.testing.allocator);
    defer std.testing.allocator.free(parent);
    var counting = std.testing.FailingAllocator.init(std.testing.allocator, .{});
    const allocator = counting.allocator();

    var scratch = Scratch.init(allocator, io, .{ .disk = parent });
    defer scratch.deinit();
    var spools: [256]Spool = undefined;
    var made: usize = 0;
    defer for (spools[0..made]) |*spool| spool.deinit();
    for (&spools) |*spool| {
        spool.* = try Spool.init(allocator, &scratch, 512);
        made += 1;
    }
    var held: usize = 0;
    for (0..40) |round| {
        if (round == 20) held = counting.allocated_bytes - counting.freed_bytes;
        for (&spools, 0..) |*spool, index| {
            var key: [4]u8 = undefined;
            std.mem.writeInt(u32, &key, @intCast(index * 1000 + round), .big);
            _ = try spool.add(&.{&key}, &.{"value of some length"});
        }
    }
    try std.testing.expectEqual(held, counting.allocated_bytes - counting.freed_bytes);
    var buffer: [64]u8 = undefined;
    for (&spools, 0..) |*spool, index| {
        try spool.finish();
        var reader = try spool.reader(0, &buffer);
        defer reader.deinit();
        for (0..40) |round| {
            const found = (try reader.next()).?;
            try std.testing.expectEqual(index * 1000 + round, std.mem.readInt(u32, found.key[0..4], .big));
        }
        try std.testing.expectEqual(null, try reader.next());
    }
}

test "[edge] - [groups]: hand out the records of one compared key, passing over a group left partly read" {
    const allocator = std.testing.allocator;
    var scratch = Scratch.init(allocator, std.testing.io, .memory);
    defer scratch.deinit();
    var sorter = Sorter.init(allocator, &scratch);
    defer sorter.deinit();
    sorter.capacity = 1;
    sorter.merge_width = 2;
    for ([_][2][]const u8{
        .{ "AC", "1" }, .{ "AB\x00y", "2" }, .{ "", "3" }, .{ "AB\x00x", "4" }, .{ "AB", "5" }, .{ "AC", "0" },
    }) |record| try sorter.add(&.{record[0]}, &.{record[1]});
    var sorted = try sorter.finish();
    defer sorted.deinit();
    var reader = try sorted.reader();
    defer reader.deinit();
    var groups = Groups(upToZero).init(allocator, &reader);
    defer groups.deinit();

    try std.testing.expect(try groups.nextGroup());
    try std.testing.expectEqualStrings("", groups.key.items);
    try std.testing.expectEqualStrings("3", (try groups.next()).?.value);
    try std.testing.expectEqual(null, try groups.next());
    try std.testing.expect(try groups.nextGroup());
    try std.testing.expectEqualStrings("AB", groups.key.items);
    for ([_][]const u8{ "5", "4", "2" }) |value| try std.testing.expectEqualStrings(value, (try groups.next()).?.value);
    try std.testing.expectEqual(null, try groups.next());
    try std.testing.expect(try groups.nextGroup());
    try std.testing.expectEqualStrings("AC", groups.key.items);
    try std.testing.expectEqualStrings("0", (try groups.next()).?.value);
    try std.testing.expect(!try groups.nextGroup());
}

test "[edge] - [record length]: reads lengths up to 32 bits and refuses longer ones, buffered or not" {
    const cases = [_]struct { bytes: [5]u8, value: ?u32 }{
        .{ .bytes = .{ 0xff, 0xff, 0xff, 0xff, 0x0f }, .value = std.math.maxInt(u32) },
        .{ .bytes = .{ 0xff, 0xff, 0xff, 0xff, 0x10 }, .value = null },
        .{ .bytes = .{ 0x80, 0x80, 0x80, 0x80, 0x7f }, .value = null },
        .{ .bytes = .{ 0x81, 0x80, 0x80, 0x80, 0x01 }, .value = 1 | 1 << 28 },
    };
    for (cases) |case| for ([_]bool{ false, true }) |buffered| {
        var source = std.Io.Reader.fixed(&case.bytes);
        var small: [2]u8 = undefined;
        var through = source.limited(.unlimited, &small);
        const in = if (buffered) &source else &through.interface;
        if (case.value) |value| {
            try std.testing.expectEqual(value, try takeVarint(in));
        } else try std.testing.expectError(error.Overflow, takeVarint(in));
    };
}

test "[unit] - [sorter]: records that fit one buffer make no directory, and a spilled sort removes its directory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var name: @FieldType(Scratch, "name") = undefined;
    {
        var scratch = Scratch.init(allocator, io, .{ .disk = parent });
        defer scratch.deinit();
        var sorter = Sorter.init(allocator, &scratch);
        defer sorter.deinit();
        for (0..100) |index| {
            var key: [8]u8 = undefined;
            std.mem.writeInt(u64, &key, 99 - index, .big);
            try sorter.add(&.{&key}, &.{});
        }
        {
            var sorted = try sorter.finish();
            defer sorted.deinit();
            var reader = try sorted.reader();
            defer reader.deinit();
            var previous: u64 = 0;
            var count: usize = 0;
            while (try reader.next()) |found| : (count += 1) {
                const key = std.mem.readInt(u64, found.key[0..8], .big);
                try std.testing.expect(key >= previous);
                previous = key;
            }
            try std.testing.expectEqual(@as(usize, 100), count);
        }
        try std.testing.expectEqual(null, scratch.dir);
        try std.testing.expectEqual(0, scratch.written);

        sorter.capacity = 1;
        for (0..10) |_| try sorter.add(&.{"key"}, &.{"value"});
        {
            var spilled = try sorter.finish();
            defer spilled.deinit();
            try std.testing.expect(scratch.written > 0);
        }
        name = scratch.name;
    }
    try std.testing.expectError(error.FileNotFound, directory.dir.openDir(io, &name, .{}));
}

test "[failure] - [scratch]: an unusable scratch parent fails with its path and cause" {
    var scratch = Scratch.init(std.testing.allocator, std.testing.io, .{ .disk = "/nonexistent/zpx-scratch-parent" });
    defer scratch.deinit();
    var sorter = Sorter.init(std.testing.allocator, &scratch);
    defer sorter.deinit();
    sorter.capacity = 1;
    try sorter.add(&.{"a"}, &.{});
    try std.testing.expectError(error.ScratchFailed, sorter.add(&.{"b"}, &.{}));
    var failure: Failure = .{};
    scratch.describe(&failure);
    try std.testing.expectEqualStrings("/nonexistent/zpx-scratch-parent", failure.path.?);
    try std.testing.expectEqual(@as(?[20]u8, null), failure.made);
    try std.testing.expectEqual(error.FileNotFound, failure.cause.?);
}

test "[failure] - [scratch]: a failure names the scratch directory it made, after the scratch is gone" {
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{ .iterate = true });
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(parent);
    var failure: Failure = .{};
    var made: [20]u8 = undefined;
    {
        var scratch = Scratch.init(allocator, std.testing.io, .{ .disk = parent });
        defer scratch.deinit();
        var sorter = Sorter.init(allocator, &scratch);
        defer sorter.deinit();
        sorter.capacity = 1;
        try sorter.add(&.{"a"}, &.{});
        try sorter.add(&.{"b"}, &.{});
        var entries = directory.dir.iterate();
        const entry = (try entries.next(std.testing.io)).?;
        try std.testing.expectEqual(made.len, entry.name.len);
        @memcpy(&made, entry.name);
        try std.testing.expectEqualStrings("zpx-", made[0..4]);
        for (made[4..]) |byte| try std.testing.expect(std.ascii.isDigit(byte) or (byte >= 'a' and byte <= 'f'));
        scratch.describe(&failure);
    }
    var buffer: [std.fs.max_path_bytes + 128]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try failure.write(error.ScratchFailed, &writer);
    const expected = try std.fmt.allocPrint(allocator, "zpx: {s}/{s}: system error: scratch failed [system.scratch]\n  hint: set TMPDIR to another disk, or pass --in-memory\n", .{ parent, &made });
    defer allocator.free(expected);
    try std.testing.expectEqualStrings(expected, writer.buffered());
}

const OrderState = struct {
    first: u32,
    last: u32,
    count: u32,
    ordered: bool = true,

    fn merge(self: *OrderState, later: OrderState) void {
        self.ordered = self.ordered and later.ordered and self.last < later.first;
        self.last = later.last;
        self.count += later.count;
    }

    fn encodedLen(_: OrderState) usize {
        return 13;
    }

    fn encode(self: OrderState, out: []u8) void {
        std.mem.writeInt(u32, out[0..4], self.first, .little);
        std.mem.writeInt(u32, out[4..8], self.last, .little);
        std.mem.writeInt(u32, out[8..12], self.count, .little);
        out[12] = @intFromBool(self.ordered);
    }

    fn decode(bytes: []const u8) OrderState {
        return .{
            .first = std.mem.readInt(u32, bytes[0..4], .little),
            .last = std.mem.readInt(u32, bytes[4..8], .little),
            .count = std.mem.readInt(u32, bytes[8..12], .little),
            .ordered = bytes[12] == 1,
        };
    }
};

fn firstTwoHash(key: []const u8) u64 {
    return std.hash.Wyhash.hash(0, if (key.len > 40) key else key[0..@min(2, key.len)]);
}

const TallyCheck = struct {
    const Expected = struct { first: u32, last: u32, count: u32 };
    expected: *std.StringHashMap(Expected),
    seen: *std.StringHashMap(void),
    calls: *std.AutoHashMap(u64, usize),
    call: usize = 0,
    ok: bool = true,

    fn visit(self: *TallyCheck, entries: []const Tally(OrderState, firstTwoHash).Entry, keys: []const u8, whole: bool) Error!void {
        self.ok = self.ok and whole;
        self.call += 1;
        for (entries) |entry| {
            const key = entry.key(keys);
            self.ok = self.ok and entry.hash == entries[0].hash;
            const want = self.expected.get(key) orelse {
                self.ok = false;
                continue;
            };
            self.ok = self.ok and entry.state.ordered and entry.state.first == want.first and entry.state.last == want.last and entry.state.count == want.count;
            self.ok = self.ok and entry.hash == firstTwoHash(key);
            const got = try self.calls.getOrPut(entry.hash);
            if (got.found_existing) {
                self.ok = self.ok and got.value_ptr.* == self.call;
            } else got.value_ptr.* = self.call;
            const fresh = try self.seen.getOrPut(self.expected.getKey(key).?);
            self.ok = self.ok and !fresh.found_existing;
        }
    }
};

test "[property] - [tally]: a tally merges each key's states in the order added, at every budget, on disk and in memory, handing out keys of one hash together" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var prng = std.Random.DefaultPrng.init(0x7a11e);
    const random = prng.random();
    var key_bytes: std.ArrayList(u8) = .empty;
    defer key_bytes.deinit(allocator);
    var key_ends: std.ArrayList(usize) = .empty;
    defer key_ends.deinit(allocator);
    for (0..4) |round| {
        key_bytes.clearRetainingCapacity();
        key_ends.clearRetainingCapacity();
        const count = if (round == 0) 50 else 2_000 + random.uintAtMost(usize, 1_000);
        for (0..count) |index| {
            const len: usize = if (round > 0 and index % 1000 == 999)
                70_000
            else if (random.uintLessThan(u8, 100) < 30)
                random.uintAtMost(usize, 3)
            else
                2 + random.uintAtMost(usize, 30);
            const alphabet: []const u8 = if (random.boolean()) "AB" else "ABCDEFGHIJKLMNOP";
            for (0..len) |at| {
                const letters = if (at < 2) "ABCDEFGHIJKLMNOP" else alphabet;
                try key_bytes.append(allocator, letters[random.uintLessThan(usize, letters.len)]);
            }
            try key_ends.append(allocator, key_bytes.items.len);
        }
        var expected = std.StringHashMap(TallyCheck.Expected).init(allocator);
        defer expected.deinit();
        for (key_ends.items, 0..) |end, number| {
            const start = if (number == 0) 0 else key_ends.items[number - 1];
            const got = try expected.getOrPut(key_bytes.items[start..end]);
            if (got.found_existing) {
                got.value_ptr.last = @intCast(number);
                got.value_ptr.count += 1;
            } else got.value_ptr.* = .{ .first = @intCast(number), .last = @intCast(number), .count = 1 };
        }
        for ([_]usize{ 1 << 14, 1 << 20 }) |budget| {
            for ([_]Place{ .{ .disk = parent }, .memory }) |place| {
                var scratch = Scratch.init(allocator, io, place);
                defer scratch.deinit();
                var tally = Tally(OrderState, firstTwoHash).init(allocator, &scratch, budget);
                defer tally.deinit();
                for (key_ends.items, 0..) |end, number| {
                    const start = if (number == 0) 0 else key_ends.items[number - 1];
                    try tally.add(key_bytes.items[start..end], .{ .first = @intCast(number), .last = @intCast(number), .count = 1 });
                }
                var seen = std.StringHashMap(void).init(allocator);
                defer seen.deinit();
                var calls = std.AutoHashMap(u64, usize).init(allocator);
                defer calls.deinit();
                var check = TallyCheck{ .expected = &expected, .seen = &seen, .calls = &calls };
                try tally.finish(&check, TallyCheck.visit);
                try std.testing.expect(check.ok);
                try std.testing.expectEqual(expected.count(), seen.count());
                const estimate = 2 * key_bytes.items.len + 128 * key_ends.items.len;
                if (estimate < budget) try std.testing.expect(tally.top == null);
                if (budget == 1 << 14 and round > 0) try std.testing.expect(tally.splits > 0);
            }
        }
    }
}

fn constantHash(key: []const u8) u64 {
    _ = key;
    return 0x5eed;
}

const ExactCheck = struct {
    expected: *std.AutoHashMap(u32, TallyCheck.Expected),
    seen: *std.AutoHashMap(u32, void),
    calls: usize = 0,
    ok: bool = true,

    fn visit(self: *ExactCheck, entries: []const Tally(OrderState, constantHash).Entry, keys: []const u8, whole: bool) Error!void {
        self.ok = self.ok and !whole;
        self.calls += 1;
        for (entries) |entry| {
            const key = entry.key(keys);
            self.ok = self.ok and entry.hash == constantHash(key);
            const id = std.mem.readInt(u32, key[0..4], .big);
            const want = self.expected.get(id) orelse {
                self.ok = false;
                continue;
            };
            self.ok = self.ok and entry.state.ordered and entry.state.first == want.first and entry.state.last == want.last and entry.state.count == want.count;
            const fresh = try self.seen.getOrPut(id);
            self.ok = self.ok and !fresh.found_existing;
        }
    }
};

test "[property] - [tally]: a tally whose keys all share one full hash hands out each key once, in parts that are not whole, merged as a naive tally merges" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var prng = std.Random.DefaultPrng.init(0x5a3e);
    const random = prng.random();
    var key_bytes: [2000][4]u8 = undefined;
    var expected = std.AutoHashMap(u32, TallyCheck.Expected).init(allocator);
    defer expected.deinit();
    for (&key_bytes, 0..) |*key, number| {
        const id = random.uintLessThan(u32, 700);
        std.mem.writeInt(u32, key, id, .big);
        const got = try expected.getOrPut(id);
        if (got.found_existing) {
            got.value_ptr.last = @intCast(number);
            got.value_ptr.count += 1;
        } else got.value_ptr.* = .{ .first = @intCast(number), .last = @intCast(number), .count = 1 };
    }
    for ([_]Place{ .{ .disk = parent }, .memory }) |place| {
        var scratch = Scratch.init(allocator, io, place);
        defer scratch.deinit();
        var tally = Tally(OrderState, constantHash).init(allocator, &scratch, 1 << 14);
        defer tally.deinit();
        for (key_bytes, 0..) |key, number| try tally.add(&key, .{ .first = @intCast(number), .last = @intCast(number), .count = 1 });
        var seen = std.AutoHashMap(u32, void).init(allocator);
        defer seen.deinit();
        var check = ExactCheck{ .expected = &expected, .seen = &seen };
        try tally.finish(&check, ExactCheck.visit);
        try std.testing.expect(check.ok);
        try std.testing.expectEqual(expected.count(), seen.count());
        try std.testing.expect(tally.splits > 0);
        try std.testing.expect(check.calls > 1);
    }
}
