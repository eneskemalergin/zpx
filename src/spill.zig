//! Sorting in fixed memory: records fill a buffer of `BUFFER_BYTES`; a full buffer is sorted and
//! written out as one run; reading merges the runs, at most `FAN_IN` at a time. Runs go to a
//! scratch directory on disk, or, in memory mode, to memory: the same algorithm, holding in memory
//! what disk mode writes. Records that fit one buffer never leave it, and then no scratch
//! directory is made.
//!
//! A record is a key and a value, each framed by its length as a LEB128 varint. Records come out
//! by key bytes, then value bytes: one total order, so the output never depends on the buffer
//! size, the fan-in, or the place. A spool keeps records in the order written instead, on the same
//! scratch place, and a log keeps plain bytes, read back whole, for callers that lay out their own.
//! A tally groups equal keys in a hash table instead of sorting them, partitioning by hash on the
//! same scratch place what outgrows the table.

const std = @import("std");

const sort = @import("sort");

/// The sort buffer: 16 MiB sorted faster than 64 or 256 MiB in every measured case, its pieces
/// staying in the CPU caches.
pub const BUFFER_BYTES = 16 << 20;
/// Runs merged at once, 8 GiB of records: each holds one read buffer of `READ_BYTES` while
/// merging, 16 MiB in all, and up to that many runs need no merge round.
pub const FAN_IN = 512;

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

/// A key and its value, borrowed from the sorted data until the next read.
pub const Record = struct {
    key: []const u8,
    value: []const u8,
};

/// Sorts records in fixed memory. `capacity` and `merge_width` are `BUFFER_BYTES` and `FAN_IN`
/// except in tests, which lower them so that every path spills and merges in rounds.
pub const Sorter = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    capacity: usize = BUFFER_BYTES,
    merge_width: usize = FAN_IN,
    /// Each record's key and value, packed in the order added.
    bytes: std.ArrayList(u8) = .empty,
    entries: std.ArrayList(Entry) = .empty,
    /// Runs written, in the order of the records they hold.
    runs: std.ArrayList(u32) = .empty,
    write_buffer: []u8 = &.{},
    /// The radix sort's second array and digit counts, kept between sorts.
    radix_scratch: std.ArrayList(Entry) = .empty,
    radix_counts: []u32 = &.{},

    /// `prefix` is the key's first 8 bytes, big-endian, padded with zero bytes: integer order is
    /// byte order on those bytes. The value follows the key in `bytes`.
    const Entry = struct { prefix: u64, start: u32, key_len: u32, value_len: u32 };
    /// Buffer bytes one record costs besides its key and value: its entry and the radix sort's
    /// copy.
    const entry_cost = 2 * @sizeOf(Entry);

    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch) Sorter {
        return .{ .allocator = allocator, .scratch = scratch };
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

    /// Adds a record whose key is `key` joined and whose value is `value` joined, without joining
    /// them first.
    pub fn add(self: *Sorter, key: []const []const u8, value: []const []const u8) Error!void {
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

    /// Room for one record of at most `len` bytes, for a caller that writes its key and then its
    /// value in place, and then calls `commit` with their lengths before any other call.
    pub fn reserve(self: *Sorter, len: usize) Error![]u8 {
        const used = self.bytes.items.len + self.entries.items.len * entry_cost;
        if (self.entries.items.len > 0 and used + len + entry_cost > self.capacity) try self.spill();
        if (self.bytes.items.len + len > std.math.maxInt(u32)) return error.InputTooLarge;
        try self.bytes.ensureUnusedCapacity(self.allocator, len);
        return self.bytes.unusedCapacitySlice()[0..len];
    }

    /// Adds the record `reserve` gave room for: its first `key_len` bytes are the key, the next
    /// `value_len` the value.
    pub fn commit(self: *Sorter, key_len: usize, value_len: usize) Error!void {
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

    /// A radix sort by the 8-byte prefix, then, within each run of equal prefixes, a sort by the
    /// whole key and value; below `SMALL_SORT` entries, a sort by comparison, in the same order.
    fn sortBuffer(self: *Sorter) Error!void {
        const entries = self.entries.items;
        // Each radix pass sweeps its 65,536 digit counts however few the entries.
        if (entries.len < SMALL_SORT) return std.sort.pdq(Entry, entries, self, lessThan);
        if (self.radix_counts.len == 0) self.radix_counts = try self.allocator.alloc(u32, 1 << 16);
        try self.radix_scratch.resize(self.allocator, entries.len);
        sort.radix(Entry, 16, entries, self.radix_scratch.items, self.radix_counts, entryPrefix);
        self.sortTies(entries, 1);
    }

    /// The most key words a tie is sorted by before the whole record decides it.
    const TIE_WORDS = 4;
    /// Buffers of fewer entries are sorted by comparison, not by radix.
    const SMALL_SORT = 1024;

    /// Sorts each run of entries with equal prefixes, whose first `8 * depth` key bytes are equal:
    /// by the next 8 key bytes, loaded once each into the prefix, then each tie in turn one word
    /// further. Small runs, runs whose keys all end within the word, and runs past `TIE_WORDS`
    /// are sorted by the whole record.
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
                if (index + PREFETCH_AHEAD < run.len) @prefetch(&self.bytes.items[run[index + PREFETCH_AHEAD].start + start], .{});
                entry.prefix = prefixOf(keyFrom(self.bytes.items, entry.*, start));
            }
            std.sort.pdq(Entry, run, {}, prefixLess);
            self.sortTies(run, depth + 1);
        }
    }

    /// The key's bytes from `start` on, none when it is shorter.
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
                // Sorted entries point all over the buffer: fetch a later record while writing this one.
                if (index + PREFETCH_AHEAD < entries.len) @prefetch(&self.bytes.items[entries[index + PREFETCH_AHEAD].start], .{});
                try run.record(recordOf(self.bytes.items, entry));
            }
        }
        try run.close();
        self.bytes.clearRetainingCapacity();
        self.entries.clearRetainingCapacity();
    }

    /// Ends adding and returns the records in order, which the sorted data takes over: the sorter
    /// is empty again. Merges runs in rounds of `merge_width` until at most that many remain.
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

/// Records in order, from `Sorter.finish`: the sorted buffer, or runs to merge. They can be read
/// any number of times, one reader at a time.
pub const Sorted = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    /// Without runs: the sorted buffer.
    bytes: std.ArrayList(u8) = .empty,
    entries: std.ArrayList(Sorter.Entry) = .empty,
    runs: std.ArrayList(u32) = .empty,

    /// Frees the buffer and removes the runs.
    pub fn deinit(self: *Sorted) void {
        self.bytes.deinit(self.allocator);
        self.entries.deinit(self.allocator);
        for (self.runs.items) |id| self.scratch.freeRun(id);
        self.runs.deinit(self.allocator);
    }

    /// A reader from the first record; it borrows the sorted data.
    pub fn reader(self: *const Sorted) Error!Reader {
        if (self.runs.items.len > 0) return Reader.open(self.allocator, self.scratch, self.runs.items);
        return .{ .allocator = self.allocator, .scratch = self.scratch, .bytes = self.bytes.items, .entries = self.entries.items };
    }
};

/// Reads sorted records: the entries of a sorted buffer, or a merge of runs.
pub const Reader = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    /// Without runs: the sorted buffer and its next entry.
    bytes: []const u8 = &.{},
    entries: []const Sorter.Entry = &.{},
    index: usize = 0,
    cursors: []Cursor = &.{},
    /// Each cursor's record's first 8 key bytes, as `Sorter.Entry.prefix`, kept apart from the
    /// cursors so the merge's comparisons read one small array.
    prefixes: []u64 = &.{},
    heap: []u32 = &.{},
    size: usize = 0,
    /// The cursor whose record `next` returned last, to advance on the next call.
    pending: ?u32 = null,

    fn open(allocator: std.mem.Allocator, scratch: *Scratch, runs: []const u32) Error!Reader {
        var self = Reader{ .allocator = allocator, .scratch = scratch };
        errdefer self.deinit();
        self.cursors = try allocator.alloc(Cursor, runs.len);
        for (self.cursors, runs) |*cursor, id| cursor.* = .{ .id = id };
        self.heap = try allocator.alloc(u32, runs.len);
        self.prefixes = try allocator.alloc(u64, runs.len);
        for (self.cursors, self.prefixes) |*cursor, *prefix| {
            if (scratch.place == .memory) {
                cursor.fixed = .fixed(scratch.memory_runs.items[cursor.id].items);
            } else {
                var name: [16]u8 = undefined;
                cursor.buffer = try allocator.alloc(u8, READ_BYTES);
                cursor.file = scratch.dir.?.openFile(scratch.io, Scratch.runName(&name, cursor.id), .{}) catch |err| return scratch.fail(err);
                cursor.file_reader = cursor.file.?.readerStreaming(scratch.io, cursor.buffer);
            }
            try cursor.advance(allocator, scratch);
            prefix.* = prefixOf(cursor.record.key);
        }
        for (self.cursors, 0..) |*cursor, index| {
            if (cursor.done) continue;
            self.heap[self.size] = @intCast(index);
            self.size += 1;
            self.siftUp(self.size - 1);
        }
        return self;
    }

    pub fn deinit(self: *Reader) void {
        for (self.cursors) |*cursor| {
            if (cursor.file) |file| file.close(self.scratch.io);
            self.allocator.free(cursor.buffer);
            cursor.long.deinit(self.allocator);
        }
        self.allocator.free(self.cursors);
        self.allocator.free(self.prefixes);
        self.allocator.free(self.heap);
    }

    /// The next record, valid until the next call.
    pub fn next(self: *Reader) Error!?Record {
        if (self.cursors.len == 0) {
            if (self.index == self.entries.len) return null;
            const entry = self.entries[self.index];
            if (self.index + PREFETCH_AHEAD < self.entries.len) @prefetch(&self.bytes[self.entries[self.index + PREFETCH_AHEAD].start], .{});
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
            if (self.size > 0) self.siftDown(0);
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

    fn siftUp(self: *Reader, start: usize) void {
        var at = start;
        while (at > 0) {
            const parent = (at - 1) / 2;
            if (!self.less(self.heap[at], self.heap[parent])) break;
            std.mem.swap(u32, &self.heap[at], &self.heap[parent]);
            at = parent;
        }
    }

    fn siftDown(self: *Reader, start: usize) void {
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

/// Two 64-bit words: a key and its value.
pub const Pair = struct {
    key: u64,
    value: u64,
};

/// Sorts pairs in fixed memory, for callers whose records are two words: by key, equal keys in
/// the order added. Pairs fill a chunk of at most `capacity`, grown as pairs arrive, so a few
/// pairs hold a few bytes; a full chunk is sorted in cache (`sort.radixSpread`) and written out
/// whole as one run of raw pairs. Reading merges the runs, at most `merge_width` at a time, each
/// through a read buffer of `PAIR_READ_BYTES`; more runs are first merged in rounds. Pairs that
/// fit one chunk never leave it, and then no scratch directory is made.
pub const PairSorter = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    capacity: usize = PAIR_CHUNK,
    merge_width: usize = PAIR_FAN_IN,
    pairs: std.ArrayList(Pair) = .empty,
    /// The radix sort's second array.
    spare: std.ArrayList(Pair) = .empty,
    /// Runs written, in the order of the pairs they hold.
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
        // Doubling up to the chunk, never past it.
        if (pairs.items.len == pairs.capacity) try pairs.ensureTotalCapacityPrecise(self.allocator, @min(self.capacity, @max(64, 2 * pairs.capacity)));
        pairs.appendAssumeCapacity(pair);
    }

    fn keyOf(pair: Pair) u64 {
        return pair.key;
    }

    fn sortChunk(self: *PairSorter) Error!void {
        try self.spare.resize(self.allocator, self.pairs.items.len);
        sort.radixSpread(Pair, self.pairs.items, self.spare.items, keyOf);
    }

    fn spill(self: *PairSorter) Error!void {
        try self.sortChunk();
        if (self.write_buffer.len == 0) self.write_buffer = try self.allocator.alloc(u8, WRITE_BYTES);
        var run = try RunWriter.open(self.scratch, self.write_buffer);
        {
            errdefer run.abandon();
            try self.runs.append(self.allocator, run.id);
            run.writer().writeAll(std.mem.sliceAsBytes(self.pairs.items)) catch return run.failed();
            self.scratch.written += self.pairs.items.len * @sizeOf(Pair);
        }
        try run.close();
        self.pairs.clearRetainingCapacity();
    }

    /// Ends adding and returns a reader of the pairs in order, which borrows the sorter: read it
    /// before `deinit`. Merges runs in rounds of `merge_width` until at most that many remain.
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
                        run.writer().writeAll(std.mem.asBytes(&pair)) catch return run.failed();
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

/// Reads sorted pairs: a sorted chunk, or a merge of runs. A merge keeps, for each run, a read
/// buffer and its next pair, and a heap of runs by that pair's key, ties to the earlier run.
pub const PairReader = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    /// Without runs: the sorted chunk, borrowed from the sorter, and the next index.
    pairs: []const Pair = &.{},
    index: usize = 0,
    cursors: []PairCursor = &.{},
    heap: []u32 = &.{},
    size: usize = 0,

    const PairCursor = struct {
        file: ?std.Io.File = null,
        file_reader: std.Io.File.Reader = undefined,
        fixed: std.Io.Reader = undefined,
        buffer: []u8 = &.{},
        pair: Pair = undefined,
        done: bool = false,

        fn reader(self: *PairCursor) *std.Io.Reader {
            return if (self.file != null) &self.file_reader.interface else &self.fixed;
        }

        fn advance(self: *PairCursor, scratch: *Scratch) Error!void {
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
        for (self.cursors, runs) |*cursor, id| {
            if (scratch.place == .memory) {
                cursor.fixed = .fixed(scratch.memory_runs.items[id].items);
            } else {
                var name: [16]u8 = undefined;
                cursor.buffer = try allocator.alloc(u8, PAIR_READ_BYTES);
                cursor.file = scratch.dir.?.openFile(scratch.io, Scratch.runName(&name, id), .{}) catch |err| return scratch.fail(err);
                cursor.file_reader = cursor.file.?.readerStreaming(scratch.io, cursor.buffer);
            }
            try cursor.advance(scratch);
        }
        for (self.cursors, 0..) |*cursor, index| {
            if (cursor.done) continue;
            self.heap[self.size] = @intCast(index);
            self.size += 1;
            self.siftUp(self.size - 1);
        }
        return self;
    }

    pub fn deinit(self: *PairReader) void {
        for (self.cursors) |*cursor| {
            if (cursor.file) |file| file.close(self.scratch.io);
            self.allocator.free(cursor.buffer);
        }
        self.allocator.free(self.cursors);
        self.allocator.free(self.heap);
        // A sorted chunk is the sorter's own, freed with it.
    }

    /// The next pair, or null after the last.
    pub fn next(self: *PairReader) Error!?Pair {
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
        if (self.size > 0) self.siftDown(0);
        return pair;
    }

    fn less(self: *const PairReader, a: u32, b: u32) bool {
        const first = self.cursors[a].pair.key;
        const second = self.cursors[b].pair.key;
        return first < second or (first == second and a < b);
    }

    fn siftUp(self: *PairReader, start: usize) void {
        var at = start;
        while (at > 0) {
            const parent = (at - 1) / 2;
            if (!self.less(self.heap[at], self.heap[parent])) break;
            std.mem.swap(u32, &self.heap[at], &self.heap[parent]);
            at = parent;
        }
    }

    fn siftDown(self: *PairReader, start: usize) void {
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

/// A pair chunk: 65,536 pairs, 1 MiB, with as much again for the radix sort; both stay in the
/// CPU's L2 and L3 caches while sorted.
pub const PAIR_CHUNK = 1 << 16;
/// Pair runs merged at once: 64 read buffers of `PAIR_READ_BYTES`, 1 MiB in all.
pub const PAIR_FAN_IN = 64;
const PAIR_READ_BYTES = 16 << 10;

/// Records written once and read back in the order written, any number of times, from the first
/// record or from the offset `add` returned for one. Records that fit the write buffer stay in it,
/// and then nothing is written; past that, on disk a spool holds its write buffer alone, and in
/// memory mode, its records.
pub const Spool = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    buffer: []u8,
    /// The run, once the records outgrow the buffer; until then they are its first `len` bytes.
    run: ?RunWriter = null,
    /// Bytes written: the offset of the next record.
    len: u64 = 0,
    writing: bool = true,

    /// A spool with a write buffer of `buffer_bytes`.
    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch, buffer_bytes: usize) Error!Spool {
        return .{ .allocator = allocator, .scratch = scratch, .buffer = try allocator.alloc(u8, buffer_bytes) };
    }

    /// Removes the records.
    pub fn deinit(self: *Spool) void {
        if (self.run) |*run| {
            if (self.writing) run.close() catch {};
            self.scratch.freeRun(run.id);
        }
        self.allocator.free(self.buffer);
    }

    /// Appends a record whose key is `key` joined and whose value is `value` joined, and returns
    /// its offset.
    pub fn add(self: *Spool, key: []const []const u8, value: []const []const u8) Error!u64 {
        std.debug.assert(self.writing);
        const offset = self.len;
        if (self.run == null) {
            const key_len = joinedLen(key);
            const value_len = joinedLen(value);
            if (key_len > std.math.maxInt(u32) or value_len > std.math.maxInt(u32)) return error.InputTooLarge;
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
            try self.openRun();
        }
        self.len += try self.run.?.parts(key, value);
        return offset;
    }

    /// Moves the records out of the buffer into a new run, which writes through the buffer.
    fn openRun(self: *Spool) Error!void {
        const used: usize = @intCast(self.len);
        var run = try RunWriter.open(self.scratch, self.buffer);
        if (run.file != null) {
            // The buffered records are the file writer's first bytes.
            run.writer().advance(used);
        } else {
            run.writer().writeAll(self.buffer[0..used]) catch {
                run.abandon();
                return error.OutOfMemory;
            };
        }
        self.scratch.written += used;
        self.run = run;
    }

    /// Ends writing; reading starts after it.
    pub fn finish(self: *Spool) Error!void {
        std.debug.assert(self.writing);
        self.writing = false;
        if (self.run) |*run| try run.close();
    }

    /// Reads the records from the one at `offset` on, with a read buffer of `buffer`, which must
    /// outlive the reader.
    pub fn reader(self: *const Spool, offset: u64, buffer: []u8) Error!SpoolReader {
        std.debug.assert(!self.writing and offset <= self.len);
        const scratch = self.scratch;
        const run = self.run orelse {
            var cursor = Cursor{ .id = 0 };
            cursor.fixed = .fixed(self.buffer[@intCast(offset)..@intCast(self.len)]);
            return .{ .allocator = self.allocator, .scratch = scratch, .cursor = cursor };
        };
        var cursor = Cursor{ .id = run.id };
        if (scratch.place == .memory) {
            cursor.fixed = .fixed(scratch.memory_runs.items[run.id].items[@intCast(offset)..]);
        } else {
            var name: [16]u8 = undefined;
            cursor.file = scratch.dir.?.openFile(scratch.io, Scratch.runName(&name, run.id), .{}) catch |err| return scratch.fail(err);
            cursor.file_reader = cursor.file.?.reader(scratch.io, buffer);
            cursor.file_reader.seekTo(offset) catch |err| {
                cursor.file.?.close(scratch.io);
                return scratch.fail(err);
            };
        }
        return .{ .allocator = self.allocator, .scratch = scratch, .cursor = cursor };
    }
};

/// Bytes written once and read back whole, in the order written: a spool without record framing,
/// for callers that lay out their own records. Bytes that fit the write buffer stay in it, and
/// then nothing is written; past that, on disk a log holds its write buffer alone, and in memory
/// mode, its bytes.
pub const Log = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    buffer: []u8,
    /// The run, once the bytes outgrow the buffer; until then they are its first `len` bytes.
    run: ?RunWriter = null,
    /// Bytes written.
    len: u64 = 0,
    writing: bool = true,

    /// A log with a write buffer of `buffer_bytes`.
    pub fn init(allocator: std.mem.Allocator, scratch: *Scratch, buffer_bytes: usize) Error!Log {
        return .{ .allocator = allocator, .scratch = scratch, .buffer = try allocator.alloc(u8, buffer_bytes) };
    }

    /// Removes the bytes.
    pub fn deinit(self: *Log) void {
        if (self.run) |*run| {
            if (self.writing) run.close() catch {};
            self.scratch.freeRun(run.id);
        }
        self.allocator.free(self.buffer);
    }

    /// Room for the next `len` bytes, at most the write buffer's size, which the caller fills
    /// before the next call.
    pub fn writable(self: *Log, len: usize) Error![]u8 {
        std.debug.assert(self.writing and len <= self.buffer.len);
        if (self.run == null) {
            const used: usize = @intCast(self.len);
            if (used + len <= self.buffer.len) {
                self.len += len;
                return self.buffer[used..][0..len];
            }
            try self.openRun();
        }
        const run = &self.run.?;
        const room = run.writer().writableSlice(len) catch return run.failed();
        self.len += len;
        self.scratch.written += len;
        return room;
    }

    /// Appends `bytes`, of any length.
    pub fn append(self: *Log, bytes: []const u8) Error!void {
        if (bytes.len <= self.buffer.len) return @memcpy(try self.writable(bytes.len), bytes);
        if (self.run == null) try self.openRun();
        const run = &self.run.?;
        run.writer().writeAll(bytes) catch return run.failed();
        self.len += bytes.len;
        self.scratch.written += bytes.len;
    }

    /// Moves the bytes out of the buffer into a new run, which writes through the buffer.
    fn openRun(self: *Log) Error!void {
        const used: usize = @intCast(self.len);
        var run = try RunWriter.open(self.scratch, self.buffer);
        if (run.file != null) {
            // The buffered bytes are the file writer's first bytes.
            run.writer().advance(used);
        } else {
            run.writer().writeAll(self.buffer[0..used]) catch {
                run.abandon();
                return error.OutOfMemory;
            };
        }
        self.scratch.written += used;
        self.run = run;
    }

    /// Ends writing; reading starts after it.
    pub fn finish(self: *Log) Error!void {
        std.debug.assert(self.writing);
        self.writing = false;
        if (self.run) |*run| try run.close();
    }

    /// A reader of the bytes written from any offset, through `buffer` when they are on disk.
    pub fn reader(self: *const Log, buffer: []u8) Error!LogReader {
        std.debug.assert(!self.writing);
        const scratch = self.scratch;
        const run = self.run orelse return .{ .scratch = scratch, .fixed = .fixed(self.buffer[0..@intCast(self.len)]) };
        if (scratch.place == .memory) return .{ .scratch = scratch, .fixed = .fixed(scratch.memory_runs.items[run.id].items) };
        var name: [16]u8 = undefined;
        const file = scratch.dir.?.openFile(scratch.io, Scratch.runName(&name, run.id), .{}) catch |err| return scratch.fail(err);
        return .{ .scratch = scratch, .file = file, .file_reader = std.Io.File.reader(file, scratch.io, buffer) };
    }

    /// Reads every byte written into `out`, which holds exactly `len` bytes.
    pub fn read(self: *const Log, out: []u8) Error!void {
        std.debug.assert(!self.writing and out.len == self.len);
        const scratch = self.scratch;
        const run = self.run orelse return @memcpy(out, self.buffer[0..out.len]);
        if (scratch.place == .memory) return @memcpy(out, scratch.memory_runs.items[run.id].items);
        var name: [16]u8 = undefined;
        const file = scratch.dir.?.openFile(scratch.io, Scratch.runName(&name, run.id), .{}) catch |err| return scratch.fail(err);
        defer file.close(scratch.io);
        const got = file.readPositionalAll(scratch.io, out, 0) catch |err| return scratch.fail(err);
        if (got != out.len) return scratch.fail(error.EndOfStream);
    }
};

/// Reads a finished log's bytes from any offset: its run file positionally, or its bytes in
/// memory, through `interface`.
pub const LogReader = struct {
    scratch: *Scratch,
    file: ?std.Io.File = null,
    file_reader: std.Io.File.Reader = undefined,
    fixed: std.Io.Reader = undefined,

    pub fn interface(self: *LogReader) *std.Io.Reader {
        return if (self.file != null) &self.file_reader.interface else &self.fixed;
    }

    /// Moves the next read to `offset`, at most the log's length.
    pub fn seekTo(self: *LogReader, offset: u64) Error!void {
        if (self.file != null) {
            self.file_reader.seekTo(offset) catch |err| return self.scratch.fail(err);
            return;
        }
        if (offset > self.fixed.end) return self.scratch.fail(error.EndOfStream);
        self.fixed.seek = @intCast(offset);
    }

    /// The offset of the next byte read.
    pub fn logicalPos(self: *const LogReader) u64 {
        return if (self.file != null) self.file_reader.logicalPos() else self.fixed.seek;
    }

    pub fn deinit(self: *LogReader) void {
        if (self.file) |file| file.close(self.scratch.io);
    }
};

/// Groups byte keys exactly and merges a small state per key, in fixed memory: a hash table that
/// compares key bytes, starting small and doubling up to `budget` bytes, combines each key's
/// states in the order added. When the table first outgrows its budget, its entries, and every
/// state added after them, go to the partitions of a `Shelf`, chosen by the top bits of the key's
/// hash; each partition is later aggregated alone, and one that outgrows the table again is split
/// by the next bits. The hash decides only where a key goes, never whether two keys are equal.
/// States reach each partition in the order added, so a key's states always merge in that order.
///
/// `State` provides `merge(self: *State, later: State)`, `encodedLen(self) usize` (at most
/// `TALLY_STATE_MAX`), `encode(self, out: []u8)`, and `decode(bytes: []const u8) State`. `hashOf`
/// is the key's hash; keys with one hash share a partition, so a caller may hash a coarser key
/// whose groups `finish` then hands out together.
pub fn Tally(comptime State: type, comptime hashOf: fn (key: []const u8) u64) type {
    return struct {
        const Self = @This();

        allocator: std.mem.Allocator,
        scratch: *Scratch,
        /// The table's memory: slots, entries, and key bytes.
        budget: usize,
        /// Each slot is empty (zero) or an entry's index plus one in its low 32 bits, under the
        /// entry hash's top 32 bits.
        slots: []u64 = &.{},
        entries: std.ArrayList(Entry) = .empty,
        keys: std.ArrayList(u8) = .empty,
        /// The partitions of the first split, once the table first outgrows its budget.
        top: ?Shelf = null,
        /// Partitions split again because they outgrew the table.
        splits: usize = 0,
        /// A record longer than the read buffer, copied whole.
        long: std.ArrayList(u8) = .empty,
        /// Which entries `visitTable` has handed out, a bit each, and the entries of one hash.
        handed: std.ArrayList(u64) = .empty,
        group: std.ArrayList(Entry) = .empty,

        pub const Entry = struct {
            hash: u64,
            key_start: u32,
            key_len: u32,
            state: State,
            /// Whether another key in the table has this hash.
            siblings: bool = false,

            pub fn key(self: Entry, keys: []const u8) []const u8 {
                return keys[self.key_start..][0..self.key_len];
            }
        };

        /// 256 logs, one per value of the hash byte at `shift`.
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

        /// Adds `state` to `key`'s, after every state added before it.
        pub fn add(self: *Self, key: []const u8, state: State) Error!void {
            return self.addHashed(hashOf(key), key, state);
        }

        /// `add`, with `hash` equal to `hashOf(key)`, which the caller had at hand.
        pub fn addHashed(self: *Self, hash: u64, key: []const u8, state: State) Error!void {
            // Once the table has overflowed, states go straight to their partitions: a state
            // merges with those of its key in input order wherever they meet.
            if (self.top) |*partitions| return append(partitions, hash, key, state);
            if (try self.put(hash, key, state)) return;
            // The pool is a quarter of the table's budget, within its bounds.
            const pool = std.math.clamp(self.budget / 4, TALLY_SUB_POOL_BYTES, TALLY_POOL_BYTES);
            // Two chunks of the pool per partition, at most `TALLY_BITS` bits of them.
            const bits: u4 = @intCast(@min(TALLY_BITS, std.math.log2_int(usize, pool / TALLY_CHUNK) - 1));
            self.top = try Shelf.init(self.allocator, self.scratch, @intCast(64 - @as(u7, bits)), bits, pool);
            try self.spill(&self.top.?);
            // From here on adding bypasses the table: its memory is given back until `finish`.
            self.release();
            try append(&self.top.?, hash, key, state);
        }

        /// Hands every key and its merged state to `visit`, a hash at a time, in no particular
        /// order: each call holds every key with one hash, and says so with `whole`, unless more
        /// keys share a hash than the table holds; those come in calls of their own, `whole`
        /// false. The entries and `keys` are borrowed until `visit` returns. Adding ends.
        pub fn finish(self: *Self, context: anytype, comptime visit: fn (@TypeOf(context), entries: []const Entry, keys: []const u8, whole: bool) Error!void) Error!void {
            if (self.top) |*partitions| {
                try self.spill(partitions);
                return self.drain(partitions, context, visit);
            }
            try self.visitTable(context, visit, true);
        }

        /// Merges into the table, or returns false when a new key does not fit its budget, which
        /// only an empty table ignores.
        fn put(self: *Self, hash: u64, key: []const u8, state: State) Error!bool {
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
            self.keys.appendSliceAssumeCapacity(key);
            self.entries.appendAssumeCapacity(.{ .hash = hash, .key_start = key_start, .key_len = @intCast(key.len), .state = state, .siblings = siblings });
            const mask = self.slots.len - 1;
            var at: usize = @intCast(hash & mask);
            while (self.slots[at] != 0) at = (at + 1) & mask;
            self.slots[at] = tag << 32 | (index + 1);
            return true;
        }

        /// Room for one more entry and `key_len` key bytes, growing each part to twice its size or
        /// what it needs, within the budget; false when that does not fit and the table holds
        /// entries. Slots are kept at most half full.
        fn reserve(self: *Self, key_len: usize) Error!bool {
            const entries_need = self.entries.items.len + 1;
            const keys_need = self.keys.items.len + key_len;
            if (keys_need > std.math.maxInt(u32)) return error.InputTooLarge;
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

        /// Gives back the table's memory.
        fn release(self: *Self) void {
            self.allocator.free(self.slots);
            self.slots = &.{};
            self.entries.clearAndFree(self.allocator);
            self.keys.clearAndFree(self.allocator);
        }

        /// Empties the table. Room a key longer than the budget took is given back, so that it
        /// does not count against the entries that follow.
        fn clear(self: *Self) void {
            // Slots far larger than the entries just held, as after a full table, are freed, so
            // that a small partition does not clear them all; the next insert sizes them again.
            if (self.slots.len > TALLY_MIN_SLOTS and self.entries.items.len * 8 < self.slots.len) {
                self.allocator.free(self.slots);
                self.slots = &.{};
            } else {
                @memset(self.slots, 0);
            }
            self.entries.clearRetainingCapacity();
            if (self.slots.len * @sizeOf(u64) + self.entries.capacity * @sizeOf(Entry) + self.keys.capacity > self.budget) {
                self.keys.clearAndFree(self.allocator);
            } else {
                self.keys.clearRetainingCapacity();
            }
        }

        /// Writes every entry to its partition and empties the table.
        fn spill(self: *Self, partitions: *Shelf) Error!void {
            for (self.entries.items) |entry| try append(partitions, entry.hash, entry.key(self.keys.items), entry.state);
            self.clear();
        }

        /// Writes one record to its partition: the key's length as a LEB128 varint, the
        /// state's length (1 byte), the key, and the state.
        fn append(partitions: *Shelf, hash: u64, key: []const u8, state: State) Error!void {
            const part = partitions.of(if (partitions.exact) exactHash(key) else hash);
            const state_len = state.encodedLen();
            std.debug.assert(state_len <= TALLY_STATE_MAX);
            var head: [TALLY_SHORT_RECORD]u8 = undefined;
            var at = putVarint(&head, @intCast(key.len));
            head[at] = @intCast(state_len);
            at += 1;
            if (key.len + at + state_len <= TALLY_SHORT_RECORD) {
                @memcpy(head[at..][0..key.len], key);
                state.encode(head[at + key.len ..][0..state_len]);
                return partitions.append(part, head[0 .. at + key.len + state_len]);
            }
            try partitions.append(part, head[0..at]);
            try partitions.append(part, key);
            state.encode(head[0..state_len]);
            try partitions.append(part, head[0..state_len]);
        }

        /// Aggregates each partition alone, splitting one that outgrows the table by the next
        /// hash bits. The shelf's run is removed once every partition is read.
        fn drain(self: *Self, partitions: *Shelf, context: anytype, comptime visit: anytype) Error!void {
            try partitions.finish();
            const buffer = try self.allocator.alloc(u8, TALLY_READ_BYTES);
            defer self.allocator.free(buffer);
            for (0..partitions.parts) |part| {
                const bytes = partitions.bytes[part];
                if (bytes == 0) continue;
                var sub: ?Shelf = null;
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

        /// Puts one record of a partition of `bytes` into the table, or into `sub` once the
        /// partition has been split. The first record that does not fit splits it into as many
        /// parts as its bytes suggest, a few, so that each part fits the table: a table entry
        /// takes about three times a record's bytes. With every hash bit used, more distinct keys
        /// with one hash than the budget holds cannot be split.
        fn feed(self: *Self, sub: *?Shelf, partitions: *const Shelf, bytes: u64, hash: u64, key: []const u8, state: State) Error!void {
            if (sub.*) |*split| return append(split, hash, key, state);
            if (try self.put(hash, key, state)) return;
            // A full table of one hash cannot be split by it: its keys are split by their own
            // exact hash instead, and `visit` then sees each key alone, not with its hash's
            // other keys. With every bit of that hash used too, more distinct keys share both
            // hashes than the budget holds.
            const exact = partitions.exact or self.oneHash(hash);
            const shift: u7 = if (exact and !partitions.exact) 64 else partitions.shift;
            if (shift == 0) return error.InputTooLarge;
            const parts = std.math.ceilPowerOfTwoAssert(u64, @max(2, std.math.divCeil(u64, 3 * bytes, self.budget) catch unreachable));
            const bits: u4 = @intCast(@min(@min(std.math.log2_int(u64, parts), TALLY_BITS), shift));
            sub.* = try Shelf.init(self.allocator, self.scratch, @intCast(shift - bits), bits, TALLY_SUB_POOL_BYTES);
            sub.*.?.exact = exact;
            self.splits += 1;
            try self.spill(&sub.*.?);
            try append(&sub.*.?, hash, key, state);
        }

        /// Whether every entry of the table has `hash`.
        fn oneHash(self: *const Self, hash: u64) bool {
            for (self.entries.items) |entry| if (entry.hash != hash) return false;
            return true;
        }

        /// Hands the table to `visit` a hash at a time: each entry alone with its hash, and each
        /// entry with siblings not yet handed out with every other entry of its hash, which the
        /// probe from the hash's slot finds. `whole` tells `visit` whether those are all the keys
        /// of their hash.
        fn visitTable(self: *Self, context: anytype, comptime visit: anytype, whole: bool) Error!void {
            const entries = self.entries.items;
            if (entries.len == 0) return;
            const words = (entries.len + 63) / 64;
            try self.handed.resize(self.allocator, words);
            @memset(self.handed.items, 0);
            const handed = self.handed.items;
            const mask = self.slots.len - 1;
            for (entries, 0..) |*entry, index| {
                // A key alone with its hash, as nearly every key is, needs no probe.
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

/// The most hash bits of a tally's first split, 512 partitions, and of any later split.
const TALLY_BITS = 9;
/// The most pool of a tally's first split, and the pool of a later one, in chunks of
/// `TALLY_CHUNK`; the first split's pool is a quarter of the table's budget, at least the later
/// one's.
const TALLY_POOL_BYTES = 4 << 20;
const TALLY_SUB_POOL_BYTES = 1 << 20;
const TALLY_CHUNK = 4 << 10;
const TALLY_READ_BYTES = 64 << 10;
const TALLY_MIN_SLOTS = 1024;
/// Records up to this length are written to a partition in one piece.
const TALLY_SHORT_RECORD = 256;

/// A key's hash of its bytes alone, for keys a tally's hash does not tell apart.
fn exactHash(key: []const u8) u64 {
    return std.hash.Wyhash.hash(0x6578616374, key);
}

fn varintLen(value: u32) usize {
    var len: usize = 1;
    var rest = value >> 7;
    while (rest != 0) : (rest >>= 7) len += 1;
    return len;
}

fn readTallyVarint(source: *ShelfReader) Error!u32 {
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

/// The records of many partitions, written through one pool of chunks to one run: each
/// partition fills chunks of the pool as its bytes arrive, and when the pool is used up, every
/// partition's chunks are written in one gathered write, partition after partition, each
/// partition's bytes of that write one segment of the run. A partition reads back as its
/// segments in order. The pool's memory is fixed whatever the number of partitions, and the run
/// is written in large writes.
const Shelf = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    /// The partition of a hash: its `parts` values of the bits below `shift`.
    shift: u6,
    parts: usize,
    /// Whether partitions go by each key's exact hash rather than the tally's hash.
    exact: bool = false,
    pool: []u8,
    /// Per chunk, the next chunk of its partition; per partition, its first and last chunk and
    /// the bytes in the last.
    next: []u32,
    heads: []u32,
    tails: []u32,
    fills: []u32,
    /// Chunks handed out since the last write.
    used: u32 = 0,
    /// Bytes per partition, and where each partition's bytes lie in the run.
    bytes: []u64,
    segments: []std.ArrayList(Segment),
    gathered: [][]const u8,
    run: ?RunWriter = null,
    run_id: ?u32 = null,
    written: u64 = 0,
    /// Bytes counted in `Scratch.written` so far.
    scratch_written: u64 = 0,
    writing: bool = true,

    const Segment = struct { offset: u64, len: u64 };
    const NONE = std.math.maxInt(u32);

    fn init(allocator: std.mem.Allocator, scratch: *Scratch, shift: u6, bits: u4, pool_bytes: usize) Error!Shelf {
        const parts = @as(usize, 1) << bits;
        const chunks = pool_bytes / TALLY_CHUNK;
        var self = Shelf{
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
            .segments = &.{},
            .gathered = &.{},
        };
        errdefer self.deinit();
        self.pool = try allocator.alloc(u8, chunks * TALLY_CHUNK);
        self.next = try allocator.alloc(u32, chunks);
        self.gathered = try allocator.alloc([]const u8, chunks);
        self.heads = try allocator.alloc(u32, parts);
        self.tails = try allocator.alloc(u32, parts);
        self.fills = try allocator.alloc(u32, parts);
        self.bytes = try allocator.alloc(u64, parts);
        self.segments = try allocator.alloc(std.ArrayList(Segment), parts);
        @memset(self.heads, NONE);
        @memset(self.tails, NONE);
        @memset(self.bytes, 0);
        @memset(self.segments, .empty);
        return self;
    }

    fn deinit(self: *Shelf) void {
        if (self.run) |*run| run.abandon();
        if (self.run_id) |id| self.scratch.freeRun(id);
        for (self.segments) |*list| list.deinit(self.allocator);
        self.allocator.free(self.segments);
        self.allocator.free(self.bytes);
        self.allocator.free(self.fills);
        self.allocator.free(self.tails);
        self.allocator.free(self.heads);
        self.allocator.free(self.gathered);
        self.allocator.free(self.next);
        self.allocator.free(self.pool);
    }

    fn of(self: *const Shelf, hash: u64) usize {
        return @intCast((hash >> self.shift) & (self.parts - 1));
    }

    fn append(self: *Shelf, part: usize, data: []const u8) Error!void {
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
            @memcpy(self.pool[@as(usize, tail) * TALLY_CHUNK + fill ..][0..n], rest[0..n]);
            self.fills[part] = fill + @as(u32, @intCast(n));
            rest = rest[n..];
        }
    }

    /// Writes every partition's chunks in one gathered write and empties the pool.
    fn flush(self: *Shelf) Error!void {
        if (self.used == 0) return;
        if (self.run == null) {
            self.run = try RunWriter.open(self.scratch, &.{});
            self.run_id = self.run.?.id;
        }
        var count: usize = 0;
        for (0..self.parts) |part| {
            var chunk = self.heads[part];
            var len: u64 = 0;
            while (chunk != NONE) : (chunk = self.next[chunk]) {
                const fill: usize = if (chunk == self.tails[part]) self.fills[part] else TALLY_CHUNK;
                self.gathered[count] = self.pool[@as(usize, chunk) * TALLY_CHUNK ..][0..fill];
                count += 1;
                len += fill;
            }
            if (len > 0) try self.segments[part].append(self.allocator, .{ .offset = self.written, .len = len });
            self.written += len;
            self.heads[part] = NONE;
            self.tails[part] = NONE;
        }
        const run = &self.run.?;
        run.writer().writeVecAll(self.gathered[0..count]) catch return run.failed();
        self.scratch.written += self.written - self.scratch_written;
        self.scratch_written = self.written;
        self.used = 0;
    }

    /// Ends writing; partitions read back after it.
    fn finish(self: *Shelf) Error!void {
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
    }

    /// A reader of partition `part`'s bytes, through `buffer`.
    fn reader(self: *const Shelf, part: usize, buffer: []u8) Error!ShelfReader {
        var result = ShelfReader{ .shelf = self, .segments = self.segments[part].items, .buffer = buffer };
        const id = self.run_id orelse return result;
        if (self.scratch.place == .memory) {
            result.memory = self.scratch.memory_runs.items[id].items;
        } else {
            var name: [16]u8 = undefined;
            result.file = self.scratch.dir.?.openFile(self.scratch.io, Scratch.runName(&name, id), .{}) catch |err| return self.scratch.fail(err);
        }
        return result;
    }
};

/// Reads one partition of a shelf: its segments in order, through a buffer.
const ShelfReader = struct {
    shelf: *const Shelf,
    segments: []const Shelf.Segment,
    buffer: []u8,
    file: ?std.Io.File = null,
    memory: []const u8 = &.{},
    segment: usize = 0,
    /// Bytes of the current segment read into the buffer so far.
    within: u64 = 0,
    start: usize = 0,
    end: usize = 0,

    fn deinit(self: *ShelfReader) void {
        if (self.file) |file| file.close(self.shelf.scratch.io);
    }

    /// The next `len` bytes, at most the buffer's length, valid until the next call.
    fn take(self: *ShelfReader, len: usize) Error![]const u8 {
        if (self.end - self.start < len) try self.fill(len);
        const bytes = self.buffer[self.start..][0..len];
        self.start += len;
        return bytes;
    }

    /// Reads the next `out.len` bytes into `out`, of any length.
    fn readAll(self: *ShelfReader, out: []u8) Error!void {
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

    /// Moves the unread bytes to the buffer's start and reads until it holds `len` bytes.
    fn fill(self: *ShelfReader, len: usize) Error!void {
        const left = self.end - self.start;
        std.mem.copyForwards(u8, self.buffer[0..left], self.buffer[self.start..self.end]);
        self.start = 0;
        self.end = left;
        while (self.end < len) try self.load();
    }

    /// Reads more of the current segment into the buffer's free room.
    fn load(self: *ShelfReader) Error!void {
        const scratch = self.shelf.scratch;
        if (self.segment == self.segments.len) return scratch.fail(error.EndOfStream);
        const segment = self.segments[self.segment];
        const n: usize = @intCast(@min(segment.len - self.within, self.buffer.len - self.end));
        const offset = segment.offset + self.within;
        const into = self.buffer[self.end..][0..n];
        if (self.file) |file| {
            const got = file.readPositionalAll(scratch.io, into, offset) catch |err| return scratch.fail(err);
            if (got != n) return scratch.fail(error.EndOfStream);
        } else {
            @memcpy(into, self.memory[@intCast(offset)..][0..n]);
        }
        self.end += n;
        self.within += n;
        if (self.within == segment.len) {
            self.segment += 1;
            self.within = 0;
        }
    }
};
/// The longest encoded state.
pub const TALLY_STATE_MAX = 64;

/// Reads a spool's records in order.
pub const SpoolReader = struct {
    allocator: std.mem.Allocator,
    scratch: *Scratch,
    cursor: Cursor,

    pub fn deinit(self: *SpoolReader) void {
        if (self.cursor.file) |file| file.close(self.scratch.io);
        self.cursor.long.deinit(self.allocator);
    }

    /// The next record, valid until the next call, or null after the last.
    pub fn next(self: *SpoolReader) Error!?Record {
        try self.cursor.advance(self.allocator, self.scratch);
        if (self.cursor.done) return null;
        return self.cursor.record;
    }
};

/// Hands out sorted records a group at a time: a group is the records whose keys agree on their
/// first `compared(key)` bytes, which must be one length for every key of a group. The group's
/// compared bytes stay readable in `key` until the next group starts.
pub fn Groups(comptime compared: fn (key: []const u8) usize) type {
    return struct {
        allocator: std.mem.Allocator,
        reader: *Reader,
        key: std.ArrayList(u8) = .empty,
        /// The current group's first record, not yet handed out.
        first: ?Record = null,
        /// The next group's first record, read past the current group's end.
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

        /// Starts the next group, passing over what the current one has left; false when no
        /// records remain.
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

        /// The current group's next record, valid until the next call, or null at the group's
        /// end.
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

/// Groups by the whole key.
pub fn wholeKey(key: []const u8) usize {
    return key.len;
}

fn joinedLen(parts: []const []const u8) usize {
    var len: usize = 0;
    for (parts) |part| len += part.len;
    return len;
}

/// How many entries ahead a pass over sorted entries fetches its record.
const PREFETCH_AHEAD = 8;

/// Records up to this length are written in place, a word at a time.
const SHORT_RECORD = 64;

/// Copies `source` into `dest`, which has its length: eight bytes at a time, the last word
/// overlapping the one before; a short record's parts do not repay a call to `memcpy`.
fn copy(dest: []u8, source: []const u8) void {
    if (source.len < 8) {
        for (dest, source) |*into, byte| into.* = byte;
        return;
    }
    var at: usize = 0;
    while (at + 8 <= source.len) : (at += 8) dest[at..][0..8].* = source[at..][0..8].*;
    if (at < source.len) dest[source.len - 8 ..][0..8].* = source[source.len - 8 ..][0..8].*;
}

/// A key's first 8 bytes, big-endian, padded with zero bytes.
fn prefixOf(key: []const u8) u64 {
    if (key.len >= 8) return std.mem.readInt(u64, key[0..8], .big);
    var prefix: [8]u8 = @splat(0);
    @memcpy(prefix[0..key.len], key);
    return std.mem.readInt(u64, &prefix, .big);
}

/// Record order: by key bytes, then value bytes.
fn order(a: Record, b: Record) std.math.Order {
    const by_key = orderBytes(a.key, b.key);
    return if (by_key != .eq) by_key else orderBytes(a.value, b.value);
}

/// Byte order, eight bytes at a time as big-endian words.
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

    /// Ends a run left unfinished by a failure: closes its file, or hands what memory holds of it
    /// back to `Scratch`, which frees it.
    fn abandon(self: *RunWriter) void {
        if (self.file) |file| file.close(self.scratch.io) else self.scratch.memory_runs.items[self.id] = self.allocating.toArrayList();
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

    /// Writes a record whose key and value are `key` and `value` joined, as `record` frames it,
    /// and returns its length.
    fn parts(self: *RunWriter, key: []const []const u8, value: []const []const u8) Error!usize {
        const out = self.writer();
        const key_len = joinedLen(key);
        const value_len = joinedLen(value);
        if (key_len > std.math.maxInt(u32) or value_len > std.math.maxInt(u32)) return error.InputTooLarge;
        var lengths: [10]u8 = undefined;
        const key_end = putVarint(&lengths, @intCast(key_len));
        const end = key_end + putVarint(lengths[key_end..], @intCast(value_len));
        out.writeAll(lengths[0..end]) catch return self.failed();
        for (key) |part| out.writeAll(part) catch return self.failed();
        for (value) |part| out.writeAll(part) catch return self.failed();
        const len = end + key_len + value_len;
        self.scratch.written += len;
        return len;
    }

    /// Writes the key's length and the value's as LEB128 varints, then the key and the value.
    fn record(self: *RunWriter, found: Record) Error!void {
        const out = self.writer();
        var lengths: [10]u8 = undefined;
        const key_end = putVarint(&lengths, @intCast(found.key.len));
        const end = key_end + putVarint(lengths[key_end..], @intCast(found.value.len));
        const len = end + found.key.len + found.value.len;
        self.scratch.written += len;
        if (len <= SHORT_RECORD) {
            const room = out.writableSlice(len) catch return self.failed();
            copy(room[0..end], lengths[0..end]);
            copy(room[end..][0..found.key.len], found.key);
            copy(room[end + found.key.len ..], found.value);
            return;
        }
        out.writeAll(lengths[0..end]) catch return self.failed();
        out.writeAll(found.key) catch return self.failed();
        out.writeAll(found.value) catch return self.failed();
    }
};

/// Writes `value` as a LEB128 varint at the start of `out`, which holds at least 5 bytes, and
/// returns its length.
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

/// Reads a LEB128 varint of at most 32 bits, from the buffered bytes when they hold it.
fn takeVarint(in: *std.Io.Reader) std.Io.Reader.TakeLeb128Error!u32 {
    const buffered = in.buffered();
    if (buffered.len >= 5) {
        var value: u32 = 0;
        for (buffered[0..5], 0..) |byte, index| {
            value |= @as(u32, byte & 0x7f) << @intCast(7 * index);
            if (byte < 0x80) {
                in.toss(index + 1);
                return value;
            }
        }
        return error.Overflow;
    }
    return in.takeLeb128(u32);
}

/// Reads one run back, a record at a time. A record that fits the read buffer is borrowed from
/// it until the next `advance`; a longer one is copied into `long`.
const Cursor = struct {
    file: ?std.Io.File = null,
    file_reader: std.Io.File.Reader = undefined,
    fixed: std.Io.Reader = undefined,
    buffer: []u8 = &.{},
    record: Record = .{ .key = &.{}, .value = &.{} },
    long: std.ArrayList(u8) = .empty,
    done: bool = false,
    id: u32,

    fn reader(self: *Cursor) *std.Io.Reader {
        return if (self.file != null) &self.file_reader.interface else &self.fixed;
    }

    fn failed(self: *Cursor, scratch: *Scratch) error{ScratchFailed} {
        return scratch.fail(if (self.file != null) self.file_reader.err orelse error.ReadFailed else error.ReadFailed);
    }

    fn advance(self: *Cursor, allocator: std.mem.Allocator, scratch: *Scratch) Error!void {
        const in = self.reader();
        const key_len = takeVarint(in) catch |err| switch (err) {
            error.EndOfStream => {
                self.done = true;
                return;
            },
            else => return self.failed(scratch),
        };
        const value_len = takeVarint(in) catch return self.failed(scratch);
        const len = @as(usize, key_len) + value_len;
        const bytes = if (in.buffer.len >= len) in.take(len) catch return self.failed(scratch) else blk: {
            try self.long.resize(allocator, len);
            in.readSliceAll(self.long.items) catch return self.failed(scratch);
            break :blk self.long.items;
        };
        self.record = .{ .key = bytes[0..key_len], .value = bytes[key_len..] };
    }
};

// --- Tests ---

/// Sorts records in a sorter of 64 bytes, so that it spills runs and merges them in rounds of
/// two, then writes them to a spool past its buffer and reads both back, all in memory.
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

test "[failure] - [spill]: a sort and a spool in memory failing at any allocation free what they made" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, sortInMemory, .{});
}

fn upToZero(key: []const u8) usize {
    return std.mem.indexOfScalar(u8, key, 0) orelse key.len;
}

test "[property] - [spill]: records come out by key, then value, at every buffer size and fan-in, on disk and in memory, and read twice alike" {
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
    for (0..30) |round| {
        const count = random.uintAtMost(usize, records.len);
        for (records[0..count], key_bytes[0..count], value_bytes[0..count]) |*record, *key, *value| {
            // Few letters, so equal keys, equal records, and shared prefixes occur.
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
            for ([_]usize{ 1, 40, 400, BUFFER_BYTES }) |capacity| {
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

test "[property] - [spill]: pairs come out by key, equal keys in the order added, at every chunk size and fan-in, on disk and in memory" {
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
    for (0..24) |round| {
        const count = random.uintAtMost(usize, pairs.len);
        // Keys from a few values, so equal keys run across chunks, or spread over every bit.
        const narrow = round % 2 == 0;
        for (pairs[0..count], 0..) |*pair, index| pair.* = .{ .key = if (narrow) random.uintLessThan(u64, 5) << 40 else random.int(u64), .value = index };
        @memcpy(expected[0..count], pairs[0..count]);
        std.sort.insertion(Pair, expected[0..count], {}, Keys.less);
        for ([_]Place{ .memory, .{ .disk = parent } }) |place| {
            for ([_]usize{ 1, 3, 40, PAIR_CHUNK }) |capacity| {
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

test "[unit] - [spill]: pairs that fit one chunk make no directory, and spilled pairs remove theirs" {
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
    {
        var scratch = Scratch.init(allocator, io, .{ .disk = parent });
        defer scratch.deinit();
        var sorter = PairSorter.init(allocator, &scratch);
        defer sorter.deinit();
        sorter.capacity = 10;
        for (0..100) |index| try sorter.add(.{ .key = 100 - index, .value = index });
        var count: usize = 0;
        {
            var reader = try sorter.finish();
            defer reader.deinit();
            while (try reader.next()) |_| count += 1;
        }
        try std.testing.expectEqual(@as(usize, 100), count);
        try std.testing.expect(scratch.dir != null and scratch.written == 100 * @sizeOf(Pair));
        const name = scratch.name;
        sorter.deinit();
        sorter = .init(allocator, &scratch);
        scratch.deinit();
        scratch = .init(allocator, io, .memory);
        try std.testing.expectError(error.FileNotFound, directory.dir.openDir(io, &name, .{}));
    }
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

test "[failure] - [spill]: a pair sort in memory failing at any allocation frees what it made" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, pairsInMemory, .{});
}

test "[property] - [spill]: a spool reads back its records in order, twice and from any record's offset, on disk and in memory" {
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
        // Some values pass the varint's one-byte lengths and the small read buffer below.
        const value_len = random.uintAtMost(usize, value.len);
        random.bytes(value[0..value_len]);
        record.* = .{ .key = key[0..key_len], .value = value[0..value_len] };
    }
    // A 64-byte buffer opens a run at once; 1 MiB holds every record, and writes nothing.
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
        for (0..50) |_| {
            const first = random.uintLessThan(usize, records.len);
            var reader = try spool.reader(offsets[first], &buffer);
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

test "[property] - [spill]: a log reads back its bytes whole, written in pieces or past its buffer, on disk and in memory" {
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
    // A 64-byte buffer opens a run at once; 1 MiB holds every byte, and writes nothing.
    for ([_]Place{ .memory, .{ .disk = parent } }) |place| for ([_]usize{ 64, 1 << 20 }) |buffer_bytes| {
        var scratch = Scratch.init(allocator, io, place);
        defer scratch.deinit();
        var log = try Log.init(allocator, &scratch, buffer_bytes);
        defer log.deinit();
        // Pieces filled in place, and some appended whole, longer than the small buffer.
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
            try log.read(&out);
            try std.testing.expectEqualSlices(u8, &bytes, &out);
        }
        try std.testing.expectEqual(buffer_bytes == 64, scratch.written == bytes.len);
    };
}

test "[property] - [spill]: a log's reader reads its bytes from any offset, kept in its buffer or spilled, on disk and in memory" {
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
            for (0..50) |_| {
                const offset = random.uintAtMost(usize, bytes.len);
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

test "[unit] - [spill]: 256 spools written in turn each read back their own records, holding only their write buffers on disk" {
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
    // By round 20 every spool has outgrown its buffer and opened its run.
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

test "[unit] - [spill]: groups hand out the records of one compared key, passing over a group left unread" {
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

test "[unit] - [spill]: records that fit one buffer make no directory, and a spilled sort removes its directory" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const parent = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(parent);

    var scratch = Scratch.init(allocator, io, .{ .disk = parent });
    var sorter = Sorter.init(allocator, &scratch);
    for (0..100) |index| {
        var key: [8]u8 = undefined;
        std.mem.writeInt(u64, &key, 99 - index, .big);
        try sorter.add(&.{&key}, &.{});
    }
    var sorted = try sorter.finish();
    var reader = try sorted.reader();
    var previous: u64 = 0;
    while (try reader.next()) |found| {
        const key = std.mem.readInt(u64, found.key[0..8], .big);
        try std.testing.expect(key >= previous);
        previous = key;
    }
    reader.deinit();
    sorted.deinit();
    try std.testing.expectEqual(null, scratch.dir);
    try std.testing.expectEqual(0, scratch.written);

    sorter.capacity = 1;
    for (0..10) |_| try sorter.add(&.{"key"}, &.{"value"});
    var spilled = try sorter.finish();
    try std.testing.expect(scratch.written > 0);
    spilled.deinit();
    const name = scratch.name;
    sorter.deinit();
    scratch.deinit();
    try std.testing.expectError(error.FileNotFound, directory.dir.openDir(io, &name, .{}));
}

test "[failure] - [spill]: an unusable scratch parent fails with its path and cause" {
    var scratch = Scratch.init(std.testing.allocator, std.testing.io, .{ .disk = "/nonexistent/zpx-scratch-parent" });
    defer scratch.deinit();
    var sorter = Sorter.init(std.testing.allocator, &scratch);
    defer sorter.deinit();
    sorter.capacity = 1;
    try sorter.add(&.{"a"}, &.{});
    try std.testing.expectError(error.ScratchFailed, sorter.add(&.{"b"}, &.{}));
    try std.testing.expectEqualStrings("/nonexistent/zpx-scratch-parent", scratch.path);
    try std.testing.expectEqual(error.FileNotFound, scratch.cause.?);
}

/// A tally state that records the order of its merges: the first and last numbers added, how
/// many, and whether every merge came after the one before.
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

/// A coarse hash: short keys sharing their first two bytes share it, so `finish` must hand them
/// out in one call; a group must fit the table, so long keys hash whole.
fn firstTwoHash(key: []const u8) u64 {
    return std.hash.Wyhash.hash(0, if (key.len > 40) key else key[0..@min(2, key.len)]);
}

const TallyCheck = struct {
    const Expected = struct { first: u32, last: u32, count: u32 };
    expected: *std.StringHashMap(Expected),
    seen: *std.StringHashMap(void),
    /// The call in which each hash was handed out: every key of a hash comes in one call, and
    /// each call holds one hash.
    calls: *std.AutoHashMap(u64, usize),
    call: usize = 0,

    fn visit(self: *TallyCheck, entries: []const Tally(OrderState, firstTwoHash).Entry, keys: []const u8, whole: bool) Error!void {
        std.debug.assert(whole);
        self.call += 1;
        for (entries) |entry| {
            const key = entry.key(keys);
            std.debug.assert(entry.hash == entries[0].hash);
            const want = self.expected.get(key) orelse @panic("a key never added");
            std.debug.assert(entry.state.ordered and entry.state.first == want.first and entry.state.last == want.last and entry.state.count == want.count);
            std.debug.assert(entry.hash == firstTwoHash(key));
            const got = try self.calls.getOrPut(entry.hash);
            if (got.found_existing) std.debug.assert(got.value_ptr.* == self.call) else got.value_ptr.* = self.call;
            // The tally's keys are borrowed for this call; the expected map's outlive it.
            const fresh = try self.seen.getOrPut(self.expected.getKey(key).?);
            std.debug.assert(!fresh.found_existing);
        }
    }
};

test "[property] - [spill]: a tally merges each key's states in the order added, at every budget, on disk and in memory, handing out keys of one hash together" {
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
        // Skewed keys: a few repeat often, most rarely; some are long, past the read buffer.
        // The first round is small enough to stay in the table; the others hold two keys longer
        // than the read buffer.
        const count = if (round == 0) 50 else 2_000 + random.uintAtMost(usize, 1_000);
        for (0..count) |index| {
            const len: usize = if (round > 0 and index % 1000 == 999)
                70_000
            else if (random.uintLessThan(u8, 100) < 30)
                random.uintAtMost(usize, 3)
            else
                2 + random.uintAtMost(usize, 30);
            // Two bytes of 16 letters, then a few letters or many, so keys repeat and share prefixes.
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
                try std.testing.expectEqual(expected.count(), seen.count());
                // Keys that fit the table well never leave it; past the smallest table, partitions
                // are split again.
                if (2 * key_bytes.items.len + 128 * key_ends.items.len < budget) try std.testing.expect(tally.top == null);
                if (budget == 1 << 14 and round > 0) try std.testing.expect(tally.splits > 0);
            }
        }
    }
}
