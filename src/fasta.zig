//! Reads normalized protein records from one FASTA input, and writes records back.
//!
//! A reader owns its current header and sequence. Returned records borrow
//! those buffers until the next call to `next`.

const std = @import("std");

const READ_BUFFER_BYTES: usize = 64 * 1024;
const SIMD_CHUNK: usize = 32;
const SimdBytes = @Vector(SIMD_CHUNK, u8);

/// A normalized protein record borrowed from a `Reader`.
pub const ProteinRecord = struct {
    source_id: []const u8,
    ordinal: usize,
    identifier: []const u8,
    description: []const u8,
    sequence: []const u8,
};

/// What lenient reading logs instead of stopping.
pub const IssueKind = enum {
    /// A non-blank line before the first header; the line is skipped.
    sequence_before_header,
    /// A header with nothing but spaces and tabs after `>`; the record keeps an empty identifier.
    empty_identifier,
    /// A control byte in the identifier; the record keeps the identifier as read.
    invalid_identifier_byte,
    /// A byte that is not a letter in a sequence line; the byte is dropped.
    invalid_sequence_byte,
};

pub const Issue = struct {
    kind: IssueKind,
    /// The input, as the reader's `source_id`.
    source: []const u8,
    /// One-based line and byte column.
    line: usize,
    column: usize,
    byte: ?u8,
};

/// Issues found by lenient reading: every one counted by kind, the first `capacity` kept in
/// reading order. One log may serve several readers.
pub const IssueLog = struct {
    counts: std.enums.EnumArray(IssueKind, usize) = .initFill(0),
    first: [capacity]Issue = undefined,
    len: usize = 0,

    pub const capacity = 100;

    pub fn add(self: *IssueLog, issue: Issue) void {
        self.counts.getPtr(issue.kind).* += 1;
        if (self.len == capacity) return;
        self.first[self.len] = issue;
        self.len += 1;
    }

    pub fn total(self: *const IssueLog) usize {
        var sum: usize = 0;
        for (self.counts.values) |count| sum += count;
        return sum;
    }
};

/// Where a job stopped in one of its inputs, kept after the input's reader is gone.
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

/// Opens input `index` of a job, one path or `-` for standard input. When it cannot, `failure`
/// names the input and the cause.
pub fn openInput(allocator: std.mem.Allocator, io: std.Io, path: []const u8, index: usize, failure: *Failure) error{ OutOfMemory, InputOpenFailed }!Reader {
    return Reader.open(allocator, io, path) catch |err| {
        if (err == error.OutOfMemory) return error.OutOfMemory;
        failure.* = .{ .input = index, .cause = err };
        return error.InputOpenFailed;
    };
}

/// Reads one FASTA input and returns borrowed protein records.
pub const Reader = struct {
    allocator: std.mem.Allocator,
    io: ?std.Io = null,
    reader: *std.Io.Reader,
    owned_file_reader: ?*std.Io.File.Reader = null,
    owned_file: ?std.Io.File = null,
    read_buffer: []u8 = &[_]u8{},
    line: std.ArrayList(u8) = .empty,
    header: std.ArrayList(u8) = .empty,
    pending_header: std.ArrayList(u8) = .empty,
    /// Where the identifier and description sit in `header` and `pending_header`, found once
    /// when each header is validated.
    header_split: HeaderSplit = .{},
    pending_split: HeaderSplit = .{},
    sequence: std.ArrayList(u8) = .empty,
    source_id: []const u8,
    ordinal: usize = 0,
    have_record: bool = false,
    returned_record: bool = false,
    has_pending_header: bool = false,
    finished: bool = false,
    failure: ?anyerror = null,
    /// Physical line and byte column, both one-based, when `next` fails.
    line_number: usize = 0,
    failure_column: usize = 1,
    failure_byte: ?u8 = null,
    /// With a log, malformed records are logged and read past instead of failing (`IssueKind`).
    issues: ?*IssueLog = null,

    /// Opens one path or standard input when `path` is `-`. The reader borrows `path`.
    pub fn open(
        allocator: std.mem.Allocator,
        io: std.Io,
        path: []const u8,
    ) (std.Io.File.OpenError || std.mem.Allocator.Error)!Reader {
        const is_stdin = std.mem.eql(u8, path, "-");
        const file = if (is_stdin)
            std.Io.File.stdin()
        else
            try std.Io.Dir.cwd().openFile(io, path, .{});
        errdefer if (!is_stdin) file.close(io);

        const read_buffer = try allocator.alloc(u8, READ_BUFFER_BYTES);
        errdefer allocator.free(read_buffer);

        const file_reader = try allocator.create(std.Io.File.Reader);
        errdefer allocator.destroy(file_reader);

        file_reader.* = std.Io.File.readerStreaming(file, io, read_buffer);
        return .{
            .allocator = allocator,
            .io = io,
            .reader = &file_reader.interface,
            .owned_file_reader = file_reader,
            .owned_file = if (is_stdin) null else file,
            .read_buffer = read_buffer,
            .source_id = path,
        };
    }

    /// Creates a reader over caller-owned input and source identity. Both remain borrowed.
    /// Buffered and unbuffered input are accepted; unbuffered input is read one byte at a time.
    pub fn init(
        allocator: std.mem.Allocator,
        reader: *std.Io.Reader,
        source_id: []const u8,
    ) Reader {
        return .{
            .allocator = allocator,
            .reader = reader,
            .source_id = source_id,
        };
    }

    /// Releases owned buffers and closes a file opened by `open`. It does not close a caller-owned reader.
    pub fn deinit(self: *Reader) void {
        if (self.owned_file_reader) |file_reader| self.allocator.destroy(file_reader);
        if (self.owned_file) |file| file.close(self.io.?);
        if (self.read_buffer.len != 0) self.allocator.free(self.read_buffer);
        self.line.deinit(self.allocator);
        self.header.deinit(self.allocator);
        self.pending_header.deinit(self.allocator);
        self.sequence.deinit(self.allocator);
    }

    /// Records in `failure` where this reader, input `index` of a job, failed, when it did.
    pub fn recordFailure(self: *const Reader, index: usize, failure: *Failure) void {
        if (self.failure == null) return;
        failure.* = .{
            .input = index,
            .line = self.line_number,
            .column = self.failure_column,
            .byte = self.failure_byte,
            .cause = if (self.owned_file_reader) |file_reader| file_reader.err else null,
        };
    }

    /// Returns the next record. The record borrows `self` until the next call.
    /// Validating the next header can fail before the current record is returned.
    /// After any error, later calls return that error without reading or returning records.
    /// Compiled out of line on a cache-line boundary, so the read loop's code and placement
    /// do not change with the loop that calls it.
    pub noinline fn next(self: *Reader) align(64) !?ProteinRecord {
        if (self.failure) |err| return err;
        errdefer |err| self.failure = err;

        if (self.returned_record) {
            self.returned_record = false;
            self.sequence.clearRetainingCapacity();
            if (self.finished) return null;

            if (self.has_pending_header) {
                std.mem.swap(std.ArrayList(u8), &self.header, &self.pending_header);
                std.mem.swap(HeaderSplit, &self.header_split, &self.pending_split);
                self.has_pending_header = false;
                self.have_record = true;
            } else {
                self.have_record = false;
            }
        }

        if (self.finished) return null;

        while (try self.readLine()) |line| {
            if (line.len == 0) continue;

            if (line[0] == '>') {
                if (self.have_record) {
                    try self.storeHeader(&self.pending_header, &self.pending_split, line[1..]);
                    self.has_pending_header = true;
                    self.returned_record = true;
                    return try self.currentRecord();
                }

                try self.storeHeader(&self.header, &self.header_split, line[1..]);
                self.have_record = true;
                continue;
            }

            if (!self.have_record) {
                const content = std.mem.trimStart(u8, line, " \t");
                if (content.len == 0) continue;
                self.failure_column = line.len - content.len + 1;
                if (self.issues) |log| {
                    log.add(.{ .kind = .sequence_before_header, .source = self.source_id, .line = self.line_number, .column = self.failure_column, .byte = null });
                    continue;
                }
                return error.SequenceBeforeHeader;
            }
            try self.appendSequenceLine(line);
        }

        self.finished = true;
        if (!self.have_record) return null;
        self.returned_record = true;
        return try self.currentRecord();
    }

    fn currentRecord(self: *Reader) !ProteinRecord {
        if (self.ordinal == std.math.maxInt(usize)) return error.CounterOverflow;
        const header = self.header.items;
        const split = self.header_split;
        const record = ProteinRecord{
            .source_id = self.source_id,
            .ordinal = self.ordinal,
            .identifier = header[split.identifier_start..split.identifier_end],
            .description = header[split.description_start..split.description_end],
            .sequence = self.sequence.items,
        };
        self.ordinal += 1;
        return record;
    }

    fn readLine(self: *Reader) !?[]const u8 {
        self.line_number = std.math.add(usize, self.line_number, 1) catch return error.CounterOverflow;
        self.failure_column = 1;
        self.failure_byte = null;
        self.line.clearRetainingCapacity();

        while (true) {
            if (self.reader.seek < self.reader.end) {
                const available = self.reader.buffer[self.reader.seek..self.reader.end];
                if (findNewline(available)) |newline| {
                    if (self.line.items.len == 0) {
                        const line = stripTrailingCr(available[0..newline]);
                        self.reader.seek += newline + 1;
                        return line;
                    }
                    try appendChecked(self.allocator, &self.line, available[0..newline]);
                    self.reader.seek += newline + 1;
                    return stripTrailingCr(self.line.items);
                }

                try appendChecked(self.allocator, &self.line, available);
                self.reader.seek = self.reader.end;
                continue;
            }

            if (self.reader.buffer.len == 0) {
                var byte: [1]u8 = undefined;
                const read_count = self.reader.readSliceShort(&byte) catch |err| {
                    self.failure_column = self.line.items.len + 1;
                    return err;
                };
                if (read_count == 0) {
                    if (self.line.items.len == 0) return null;
                    return stripTrailingCr(self.line.items);
                }
                if (byte[0] == '\n') return stripTrailingCr(self.line.items);
                try appendChecked(self.allocator, &self.line, &byte);
                continue;
            }

            self.reader.fillMore() catch |err| switch (err) {
                error.EndOfStream => {
                    if (self.line.items.len == 0) return null;
                    return stripTrailingCr(self.line.items);
                },
                error.ReadFailed => {
                    self.failure_column = self.line.items.len + 1;
                    return error.ReadFailed;
                },
            };
        }
    }

    fn storeHeader(self: *Reader, destination: *std.ArrayList(u8), split: *HeaderSplit, bytes: []const u8) !void {
        destination.clearRetainingCapacity();
        try appendChecked(self.allocator, destination, bytes);
        var invalid_offset: usize = 0;
        split.* = splitHeader(destination.items, &invalid_offset) catch |err| {
            self.failure_column = invalid_offset + 2; // Include the leading `>`.
            if (err == error.InvalidIdentifierByte) self.failure_byte = bytes[invalid_offset];
            const log = self.issues orelse return err;
            log.add(.{
                .kind = if (err == error.EmptyIdentifier) .empty_identifier else .invalid_identifier_byte,
                .source = self.source_id,
                .line = self.line_number,
                .column = self.failure_column,
                .byte = if (err == error.InvalidIdentifierByte) self.failure_byte else null,
            });
            self.failure_byte = null;
            split.* = splitHeaderAsRead(destination.items);
            return;
        };
    }

    fn appendSequenceLine(self: *Reader, line: []const u8) !void {
        var first: usize = 0;
        var last = line.len;
        while (first < last and isBlank(line[first])) : (first += 1) {}
        while (last > first and isBlank(line[last - 1])) : (last -= 1) {}
        const trimmed = line[first..last];
        if (trimmed.len == 0) return;

        const start = self.sequence.items.len;
        const new_len = std.math.add(usize, start, trimmed.len) catch return error.InputTooLarge;
        try self.sequence.ensureTotalCapacity(self.allocator, new_len);
        self.sequence.items.len = new_len;
        const destination = self.sequence.items[start..];

        // Letters are checked, uppercased, and copied 32 at a time, the last chunk overlapping the
        // one before it. A chunk holding any other byte, and a line shorter than a chunk, go to the
        // byte loop, which finds the first such byte.
        var pos: usize = 0;
        if (trimmed.len >= SIMD_CHUNK) {
            while (pos < trimmed.len) {
                const at = @min(pos, trimmed.len - SIMD_CHUNK);
                const upper = normalizeChunk(trimmed[at..][0..SIMD_CHUNK].*) orelse break;
                destination[at..][0..SIMD_CHUNK].* = upper;
                pos = at + SIMD_CHUNK;
            }
        }
        for (trimmed[pos..], pos..) |byte, index| {
            const normalized = if (byte >= 'a' and byte <= 'z') byte - ('a' - 'A') else byte;
            if (normalized < 'A' or normalized > 'Z') {
                if (self.issues) |log| return self.finishLineLeniently(log, trimmed, first, index, start);
                self.sequence.items.len = start;
                self.failure_column = first + index + 1;
                self.failure_byte = byte;
                return error.InvalidSequenceByte;
            }
            destination[index] = normalized;
        }
    }

    /// Finishes a sequence line from its first invalid byte at `index`: logs and drops every
    /// byte that is not a letter, keeps the rest.
    fn finishLineLeniently(self: *Reader, log: *IssueLog, trimmed: []const u8, first: usize, index: usize, start: usize) void {
        const destination = self.sequence.items[start..];
        var kept = index;
        for (trimmed[index..], index..) |byte, at| {
            const normalized = if (byte >= 'a' and byte <= 'z') byte - ('a' - 'A') else byte;
            if (normalized < 'A' or normalized > 'Z') {
                log.add(.{ .kind = .invalid_sequence_byte, .source = self.source_id, .line = self.line_number, .column = first + at + 1, .byte = byte });
                continue;
            }
            destination[kept] = normalized;
            kept += 1;
        }
        self.sequence.items.len = start + kept;
    }
};

/// `chunk` uppercased, or null when it holds a byte that is not an ASCII letter.
inline fn normalizeChunk(chunk: SimdBytes) ?[SIMD_CHUNK]u8 {
    const upper = (chunk >= @as(SimdBytes, @splat('A'))) & (chunk <= @as(SimdBytes, @splat('Z')));
    const lower = (chunk >= @as(SimdBytes, @splat('a'))) & (chunk <= @as(SimdBytes, @splat('z')));
    if (!@reduce(.And, upper | lower)) return null;
    return @select(u8, lower, chunk - @as(SimdBytes, @splat('a' - 'A')), chunk);
}

/// Index of the first newline in `bytes`, a chunk at a time.
inline fn findNewline(bytes: []const u8) ?usize {
    const newline: SimdBytes = @splat('\n');
    var pos: usize = 0;
    while (bytes.len - pos >= SIMD_CHUNK) : (pos += SIMD_CHUNK) {
        const chunk: SimdBytes = bytes[pos..][0..SIMD_CHUNK].*;
        const lanes: @Vector(SIMD_CHUNK, u1) = @bitCast(chunk == newline);
        const mask: u32 = @bitCast(lanes);
        if (mask != 0) return pos + @ctz(mask);
    }
    for (bytes[pos..], pos..) |byte, index| {
        if (byte == '\n') return index;
    }
    return null;
}

fn stripTrailingCr(bytes: []const u8) []const u8 {
    if (bytes.len > 0 and bytes[bytes.len - 1] == '\r') return bytes[0 .. bytes.len - 1];
    return bytes;
}

/// Writes one record as `>`, `tag`, the identifier, a space and the description when there is
/// one, a newline, then `sequence` on one line. A record read back has the tagged identifier, the
/// same description, and the same sequence.
pub fn writeRecord(writer: *std.Io.Writer, tag: []const u8, record: ProteinRecord, sequence: []const u8) std.Io.Writer.Error!void {
    try writer.writeByte('>');
    try writer.writeAll(tag);
    try writer.writeAll(record.identifier);
    if (record.description.len > 0) {
        try writer.writeByte(' ');
        try writer.writeAll(record.description);
    }
    try writer.writeByte('\n');
    try writer.writeAll(sequence);
    try writer.writeByte('\n');
}

/// A header's parts as offsets into its bytes.
const HeaderSplit = struct {
    identifier_start: usize = 0,
    identifier_end: usize = 0,
    description_start: usize = 0,
    description_end: usize = 0,
};

inline fn isBlank(byte: u8) bool {
    return byte == ' ' or byte == '\t';
}

/// The header's parts as read: the first run of non-blank bytes, control bytes included, and the
/// rest without surrounding spaces and tabs; an empty identifier when the header is blank.
fn splitHeaderAsRead(bytes: []const u8) HeaderSplit {
    var begin: usize = 0;
    while (begin < bytes.len and isBlank(bytes[begin])) : (begin += 1) {}
    var end = bytes.len;
    while (end > begin and isBlank(bytes[end - 1])) : (end -= 1) {}
    var token_end = begin;
    while (token_end < end and !isBlank(bytes[token_end])) : (token_end += 1) {}
    var description_start = token_end;
    while (description_start < end and isBlank(bytes[description_start])) : (description_start += 1) {}
    return .{ .identifier_start = begin, .identifier_end = token_end, .description_start = description_start, .description_end = end };
}

/// Splits a header (without `>`) into its identifier, the first run of non-blank bytes, and its
/// description, the rest without surrounding spaces and tabs. On failure, `invalid_offset` is
/// where the identifier starts, or the offending identifier byte.
fn splitHeader(bytes: []const u8, invalid_offset: *usize) error{ EmptyIdentifier, InvalidIdentifierByte }!HeaderSplit {
    var begin: usize = 0;
    while (begin < bytes.len and isBlank(bytes[begin])) : (begin += 1) {}
    invalid_offset.* = begin;
    var end = bytes.len;
    while (end > begin and isBlank(bytes[end - 1])) : (end -= 1) {}
    if (begin == end) return error.EmptyIdentifier;

    var token_end = begin;
    while (token_end < end and !isBlank(bytes[token_end])) : (token_end += 1) {
        const byte = bytes[token_end];
        if (byte < 0x20 or byte == 0x7f) {
            invalid_offset.* = token_end;
            return error.InvalidIdentifierByte;
        }
    }
    var description_start = token_end;
    while (description_start < end and isBlank(bytes[description_start])) : (description_start += 1) {}
    return .{
        .identifier_start = begin,
        .identifier_end = token_end,
        .description_start = description_start,
        .description_end = end,
    };
}

fn appendChecked(
    allocator: std.mem.Allocator,
    destination: *std.ArrayList(u8),
    bytes: []const u8,
) (error{InputTooLarge} || std.mem.Allocator.Error)!void {
    const new_len = std.math.add(usize, destination.items.len, bytes.len) catch
        return error.InputTooLarge;
    try destination.ensureTotalCapacity(allocator, new_len);
    destination.appendSliceAssumeCapacity(bytes);
}

// --- Tests ---

test "[property] - [protein reader]: preserves records across buffered and unbuffered short reads" {
    const input = ">first description\r\n aaK \r\n\n>second\nRRk";
    for ([_]usize{ 0, 1, 2, 64 }) |capacity| {
        for ([_]usize{ 1, 17 }) |chunk_size| {
            var backing: [64]u8 = undefined;
            const calls = [_]std.testing.Reader.Call{.{ .buffer = input }};
            var chunked = std.testing.Reader.init(backing[0..capacity], &calls);
            chunked.artificial_limit = .limited(chunk_size);

            var reader = Reader.init(std.testing.allocator, &chunked.interface, "test");
            defer reader.deinit();

            const first = (try reader.next()).?;
            try std.testing.expectEqual(@as(usize, 0), first.ordinal);
            try std.testing.expectEqualStrings("first", first.identifier);
            try std.testing.expectEqualStrings("description", first.description);
            try std.testing.expectEqualStrings("AAK", first.sequence);

            const second = (try reader.next()).?;
            try std.testing.expectEqual(@as(usize, 1), second.ordinal);
            try std.testing.expectEqualStrings("second", second.identifier);
            try std.testing.expectEqualStrings("RRK", second.sequence);
            try std.testing.expect((try reader.next()) == null);
        }
    }
}

test "[property] - [protein writer]: written records read back with the tag, description, and sequence" {
    const input = ">first  two\twords \naa\nK\n>second\n\n>third\tdesc\nRR\n";
    var source = std.Io.Reader.fixed(input);
    var reader = Reader.init(std.testing.allocator, &source, "test");
    defer reader.deinit();
    var written: [256]u8 = undefined;
    var writer = std.Io.Writer.fixed(&written);
    while (try reader.next()) |record| try writeRecord(&writer, "rev_", record, record.sequence);
    try std.testing.expectEqualStrings(">rev_first two\twords\nAAK\n>rev_second\n\n>rev_third desc\nRR\n", writer.buffered());

    var again = std.Io.Reader.fixed(writer.buffered());
    var second_reader = Reader.init(std.testing.allocator, &again, "test");
    defer second_reader.deinit();
    for ([_][3][]const u8{ .{ "rev_first", "two\twords", "AAK" }, .{ "rev_second", "", "" }, .{ "rev_third", "desc", "RR" } }) |expected| {
        const record = (try second_reader.next()).?;
        try std.testing.expectEqualStrings(expected[0], record.identifier);
        try std.testing.expectEqualStrings(expected[1], record.description);
        try std.testing.expectEqualStrings(expected[2], record.sequence);
    }
    try std.testing.expect((try second_reader.next()) == null);
}

test "[failure] - [protein reader]: rejects sequence before the first header" {
    var reader = std.Io.Reader.fixed("ACD\n>id\nK\n");
    var fasta_reader = Reader.init(std.testing.allocator, &reader, "test");
    defer fasta_reader.deinit();

    try std.testing.expectError(error.SequenceBeforeHeader, fasta_reader.next());
}

test "[failure] - [protein reader]: keeps byte locations across short reads and retries" {
    const input = ">first\r\nAK\r\n>next\r\n  " ++ "A" ** 40 ++ "*\r\n>last\nR\n";
    for ([_]usize{ 0, 1, 2, 64 }) |capacity| {
        var backing: [64]u8 = undefined;
        const calls = [_]std.testing.Reader.Call{.{ .buffer = input }};
        var chunked = std.testing.Reader.init(backing[0..capacity], &calls);
        chunked.artificial_limit = .limited(17);
        var reader = Reader.init(std.testing.allocator, &chunked.interface, "test");
        defer reader.deinit();
        try std.testing.expectEqualStrings("first", (try reader.next()).?.identifier);
        for (0..3) |_| {
            try std.testing.expectError(error.InvalidSequenceByte, reader.next());
            try std.testing.expectEqual(@as(usize, 4), reader.line_number);
            try std.testing.expectEqual(@as(usize, 43), reader.failure_column);
            try std.testing.expectEqual(@as(?u8, '*'), reader.failure_byte);
        }
    }
}

test "[failure] - [protein reader]: rejects invalid sequence bytes and empty headers" {
    var invalid_reader = std.Io.Reader.fixed(">id\nAC*\n");
    var invalid_fasta = Reader.init(std.testing.allocator, &invalid_reader, "test");
    defer invalid_fasta.deinit();
    try std.testing.expectError(error.InvalidSequenceByte, invalid_fasta.next());

    var empty_header_reader = std.Io.Reader.fixed(">   \n");
    var empty_header_fasta = Reader.init(std.testing.allocator, &empty_header_reader, "test");
    defer empty_header_fasta.deinit();
    try std.testing.expectError(error.EmptyIdentifier, empty_header_fasta.next());
}

test "[failure] - [protein reader]: rejects whitespace before a header" {
    var reader = std.Io.Reader.fixed("  >id\nACD\n");
    var fasta_reader = Reader.init(std.testing.allocator, &reader, "test");
    defer fasta_reader.deinit();

    try std.testing.expectError(error.SequenceBeforeHeader, fasta_reader.next());
}

test "[edge] - [protein reader]: returns no records for empty input" {
    var reader = std.Io.Reader.fixed("");
    var fasta_reader = Reader.init(std.testing.allocator, &reader, "test");
    defer fasta_reader.deinit();

    try std.testing.expect((try fasta_reader.next()) == null);
    try std.testing.expect((try fasta_reader.next()) == null);
}

test "[property] - [protein reader]: random line layouts read like a direct parse" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0xfa57a);
    const random = prng.random();
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    var expected: std.ArrayList(u8) = .empty;
    defer expected.deinit(allocator);

    for (0..300) |round| {
        text.clearRetainingCapacity();
        expected.clearRetainingCapacity();
        const crlf = random.boolean();
        const newline: []const u8 = if (crlf) "\r\n" else "\n";
        try text.appendSlice(allocator, ">protein description");
        try text.appendSlice(allocator, newline);
        // One round in three puts a single invalid byte somewhere in one line.
        const bad_line = if (round % 3 == 0) random.uintLessThan(usize, 6) else std.math.maxInt(usize);
        var bad_column: usize = 0;
        for (0..6) |line_index| {
            const len = random.uintLessThan(usize, 100);
            const pad_front = random.uintLessThan(usize, 3);
            const bad_at = if (line_index == bad_line and len > 0) random.uintLessThan(usize, len) else std.math.maxInt(usize);
            // Lowercase sends a line down the normalizing path; most lines stay uppercase to test the fast one.
            const mixed_case = random.uintLessThan(usize, 10) < 3;
            for (0..pad_front) |_| try text.append(allocator, if (random.boolean()) ' ' else '\t');
            for (0..len) |index| {
                const upper = 'A' + random.uintLessThan(u8, 26);
                if (index == bad_at) {
                    bad_column = pad_front + index + 1;
                    try text.append(allocator, "1*-.@[`{"[random.uintLessThan(usize, 8)]);
                } else if (mixed_case and random.uintLessThan(usize, 10) == 0) {
                    try text.append(allocator, upper + ('a' - 'A'));
                } else {
                    try text.append(allocator, upper);
                }
                try expected.append(allocator, upper);
            }
            if (random.boolean()) try text.append(allocator, ' ');
            try text.appendSlice(allocator, newline);
        }

        for ([_]usize{ 64, 65, 100, 4096 }) |capacity| {
            const buffer = try allocator.alloc(u8, capacity);
            defer allocator.free(buffer);
            var limited = std.testing.Reader.init(buffer, &.{.{ .buffer = text.items }});
            var reader = Reader.init(allocator, &limited.interface, "random");
            defer reader.deinit();
            if (bad_line != std.math.maxInt(usize) and bad_column != 0) {
                try std.testing.expectError(error.InvalidSequenceByte, reader.next());
                try std.testing.expectEqual(bad_line + 2, reader.line_number);
                try std.testing.expectEqual(bad_column, reader.failure_column);
                continue;
            }
            const record = (try reader.next()).?;
            try std.testing.expectEqualStrings(expected.items, record.sequence);
            try std.testing.expect((try reader.next()) == null);
        }
    }
}

test "[property] - [protein reader]: lenient reading logs every fault where it is and keeps the rest" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x1e9);
    const random = prng.random();
    const Expected = struct { identifier: []const u8, sequence: []const u8 };
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    var issues: std.ArrayList(Issue) = .empty;
    defer issues.deinit(allocator);
    var records: std.ArrayList(Expected) = .empty;
    defer records.deinit(allocator);
    var names: std.ArrayList(u8) = .empty;
    defer names.deinit(allocator);
    var residues: std.ArrayList(u8) = .empty;
    defer residues.deinit(allocator);
    var bounds: std.ArrayList([4]usize) = .empty;
    defer bounds.deinit(allocator);

    for (0..200) |_| {
        text.clearRetainingCapacity();
        issues.clearRetainingCapacity();
        names.clearRetainingCapacity();
        residues.clearRetainingCapacity();
        bounds.clearRetainingCapacity();
        var line: usize = 0;
        // Lines before the first header: blank ones are fine, others are faults.
        for (0..random.uintLessThan(usize, 3)) |_| {
            line += 1;
            if (random.boolean()) {
                try text.appendSlice(allocator, "  \t\n");
            } else {
                try text.appendSlice(allocator, " AC\n");
                try issues.append(allocator, .{ .kind = .sequence_before_header, .source = "test", .line = line, .column = 2, .byte = null });
            }
        }
        for (0..1 + random.uintLessThan(usize, 5)) |record| {
            line += 1;
            const name_start = names.items.len;
            switch (random.uintLessThan(u8, 4)) {
                0 => {
                    try text.appendSlice(allocator, "> \t\n");
                    try issues.append(allocator, .{ .kind = .empty_identifier, .source = "test", .line = line, .column = 4, .byte = null });
                },
                1 => {
                    try text.appendSlice(allocator, ">id\x01x desc\n");
                    try names.appendSlice(allocator, "id\x01x");
                    try issues.append(allocator, .{ .kind = .invalid_identifier_byte, .source = "test", .line = line, .column = 4, .byte = 0x01 });
                },
                else => {
                    try text.print(allocator, ">p{d} desc\n", .{record});
                    try names.print(allocator, "p{d}", .{record});
                },
            }
            const residue_start = residues.items.len;
            for (0..random.uintLessThan(usize, 4)) |_| {
                line += 1;
                const len = random.uintLessThan(usize, 70);
                const pad = random.uintLessThan(usize, 2);
                for (0..pad) |_| try text.append(allocator, ' ');
                for (0..len) |column| {
                    if (random.uintLessThan(usize, 25) == 0) {
                        const bad = "1*-.@[`{"[random.uintLessThan(usize, 8)];
                        try text.append(allocator, bad);
                        try issues.append(allocator, .{ .kind = .invalid_sequence_byte, .source = "test", .line = line, .column = pad + column + 1, .byte = bad });
                    } else {
                        const upper = 'A' + random.uintLessThan(u8, 26);
                        try text.append(allocator, if (random.uintLessThan(usize, 5) == 0) upper + ('a' - 'A') else upper);
                        try residues.append(allocator, upper);
                    }
                }
                try text.append(allocator, '\n');
            }
            try bounds.append(allocator, .{ name_start, names.items.len, residue_start, residues.items.len });
        }
        records.clearRetainingCapacity();
        for (bounds.items) |b| try records.append(allocator, .{ .identifier = names.items[b[0]..b[1]], .sequence = residues.items[b[2]..b[3]] });

        var source = std.Io.Reader.fixed(text.items);
        var reader = Reader.init(allocator, &source, "test");
        defer reader.deinit();
        var log: IssueLog = .{};
        reader.issues = &log;
        for (records.items) |want| {
            const got = (try reader.next()).?;
            try std.testing.expectEqualStrings(want.identifier, got.identifier);
            try std.testing.expectEqualStrings(want.sequence, got.sequence);
        }
        try std.testing.expect((try reader.next()) == null);
        try std.testing.expectEqual(issues.items.len, log.total());
        try std.testing.expectEqual(@min(issues.items.len, IssueLog.capacity), log.len);
        for (issues.items[0..log.len], log.first[0..log.len]) |want, got| {
            try std.testing.expectEqual(want.kind, got.kind);
            try std.testing.expectEqual(want.line, got.line);
            try std.testing.expectEqual(want.column, got.column);
            try std.testing.expectEqual(want.byte, got.byte);
        }
    }
}
