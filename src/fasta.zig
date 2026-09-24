//! Reads normalized protein records from one FASTA input.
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
    sequence: std.ArrayList(u8) = .empty,
    source_id: []const u8,
    ordinal: usize = 0,
    have_record: bool = false,
    returned_record: bool = false,
    has_pending_header: bool = false,
    finished: bool = false,
    failure: ?anyerror = null,

    /// Opens one path or standard input when `path` is `-`. The reader borrows `path`.
    pub fn open(
        allocator: std.mem.Allocator,
        io: std.Io,
        path: []const u8,
    ) (error{InputOpenFailed} || std.mem.Allocator.Error)!Reader {
        const is_stdin = std.mem.eql(u8, path, "-");
        const file = if (is_stdin)
            std.Io.File.stdin()
        else
            std.Io.Dir.cwd().openFile(io, path, .{}) catch return error.InputOpenFailed;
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

    /// Returns the next record. The record borrows `self` until the next call.
    /// Validating the next header can fail before the current record is returned.
    /// After any error, later calls return that error without reading or returning records.
    pub fn next(self: *Reader) !?ProteinRecord {
        if (self.failure) |err| return err;
        errdefer |err| self.failure = err;

        if (self.returned_record) {
            self.returned_record = false;
            self.sequence.clearRetainingCapacity();
            if (self.finished) return null;

            if (self.has_pending_header) {
                std.mem.swap(std.ArrayList(u8), &self.header, &self.pending_header);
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
                    try self.storeHeader(&self.pending_header, line[1..]);
                    self.has_pending_header = true;
                    self.returned_record = true;
                    return try self.currentRecord();
                }

                try self.storeHeader(&self.header, line[1..]);
                self.have_record = true;
                continue;
            }

            if (!self.have_record) {
                if (std.mem.trim(u8, line, " \t").len == 0) continue;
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
        const parts = try headerParts(self.header.items);
        const record = ProteinRecord{
            .source_id = self.source_id,
            .ordinal = self.ordinal,
            .identifier = parts.identifier,
            .description = parts.description,
            .sequence = self.sequence.items,
        };
        self.ordinal += 1;
        return record;
    }

    fn readLine(self: *Reader) !?[]const u8 {
        self.line.clearRetainingCapacity();

        while (true) {
            if (self.reader.seek < self.reader.end) {
                const available = self.reader.buffer[self.reader.seek..self.reader.end];
                if (std.mem.indexOfScalar(u8, available, '\n')) |newline| {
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
                if (try self.reader.readSliceShort(&byte) == 0) {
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
                error.ReadFailed => return error.ReadFailed,
            };
        }
    }

    fn storeHeader(self: *Reader, destination: *std.ArrayList(u8), bytes: []const u8) !void {
        destination.clearRetainingCapacity();
        try appendChecked(self.allocator, destination, bytes);
        _ = try headerParts(destination.items);
    }

    fn appendSequenceLine(self: *Reader, line: []const u8) !void {
        const trimmed = std.mem.trim(u8, line, " \t");
        if (trimmed.len == 0) return;

        var all_upper = true;
        var pos: usize = 0;
        const upper_lo: SimdBytes = @splat('A');
        const upper_hi: SimdBytes = @splat('Z');
        while (trimmed.len - pos >= SIMD_CHUNK) : (pos += SIMD_CHUNK) {
            const chunk: SimdBytes = trimmed[pos..][0..SIMD_CHUNK].*;
            const is_upper = (chunk >= upper_lo) & (chunk <= upper_hi);
            if (!@reduce(.And, is_upper)) {
                all_upper = false;
                break;
            }
        }
        if (all_upper) {
            for (trimmed[pos..]) |byte| {
                if (byte < 'A' or byte > 'Z') {
                    all_upper = false;
                    break;
                }
            }
        }

        if (all_upper) {
            try appendChecked(self.allocator, &self.sequence, trimmed);
            return;
        }

        const new_len = std.math.add(usize, self.sequence.items.len, trimmed.len) catch
            return error.InputTooLarge;
        try self.sequence.ensureTotalCapacity(self.allocator, new_len);
        for (trimmed) |byte| {
            const normalized = if (byte >= 'a' and byte <= 'z') byte - ('a' - 'A') else byte;
            if (normalized < 'A' or normalized > 'Z') return error.InvalidSequenceByte;
            self.sequence.appendAssumeCapacity(normalized);
        }
    }
};

fn stripTrailingCr(bytes: []const u8) []const u8 {
    if (bytes.len > 0 and bytes[bytes.len - 1] == '\r') return bytes[0 .. bytes.len - 1];
    return bytes;
}

const HeaderParts = struct {
    identifier: []const u8,
    description: []const u8,
};

fn headerParts(bytes: []const u8) error{ EmptyIdentifier, InvalidIdentifierByte }!HeaderParts {
    var begin: usize = 0;
    while (begin < bytes.len and (bytes[begin] == ' ' or bytes[begin] == '\t')) : (begin += 1) {}

    var end = bytes.len;
    while (end > begin and (bytes[end - 1] == ' ' or bytes[end - 1] == '\t')) : (end -= 1) {}
    if (begin == end) return error.EmptyIdentifier;

    const content = bytes[begin..end];
    const token_end = std.mem.indexOfAny(u8, content, " \t") orelse content.len;
    if (token_end == 0) return error.EmptyIdentifier;

    const identifier = content[0..token_end];
    for (identifier) |byte| {
        if (byte < 0x20 or byte == 0x7f) return error.InvalidIdentifierByte;
    }

    return .{
        .identifier = identifier,
        .description = std.mem.trim(u8, content[token_end..], " \t"),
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

test "[failure] - [protein reader]: rejects sequence before the first header" {
    var reader = std.Io.Reader.fixed("ACD\n>id\nK\n");
    var fasta_reader = Reader.init(std.testing.allocator, &reader, "test");
    defer fasta_reader.deinit();

    try std.testing.expectError(error.SequenceBeforeHeader, fasta_reader.next());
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
