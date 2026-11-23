//! Reads normalized protein records from one FASTA input, and writes records back.
//!
//! A reader owns its current header and sequence. Returned records borrow
//! those buffers until the next call to `next`. Strict reading stops at the first malformed
//! record and gives where as a value (`failure`); lenient reading, which `zpx check` uses, logs it
//! and goes on. The reading mode is chosen when the reader is made. A UTF-8 byte-order mark at the
//! very start of an input is skipped in both modes, and the input reads as without it.

const std = @import("std");

pub const Record = struct {
    input: u16,
    number: u32,
    identifier: []const u8,
    description: []const u8,
    sequence: []const u8,
    offset: u64 = 0,
};

pub const Mode = union(enum) {
    strict,
    lenient: *IssueLog,
};

pub const Location = struct {
    line: usize = 0,
    column: usize = 1,
    byte: ?u8 = null,
};

pub const Error = error{
    SequenceBeforeHeader,
    EmptyIdentifier,
    InvalidIdentifierByte,
    InvalidDescriptionByte,
    InvalidSequenceByte,
    InputTooLarge,
    TooManyRecords,
    CounterOverflow,
    ReadFailed,
    OutOfMemory,
};

pub const IssueKind = enum {
    sequence_before_header,
    empty_identifier,
    invalid_identifier_byte,
    invalid_description_byte,
    invalid_sequence_byte,
};

pub const Issue = struct {
    kind: IssueKind,
    input: u16,
    line: usize,
    column: usize,
    byte: ?u8,
};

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

pub const Reader = struct {
    allocator: std.mem.Allocator,
    reader: *std.Io.Reader,
    line: std.ArrayList(u8) = .empty,
    header: std.ArrayList(u8) = .empty,
    pending_header: std.ArrayList(u8) = .empty,
    header_split: HeaderSplit = .{},
    pending_split: HeaderSplit = .{},
    sequence: std.ArrayList(u8) = .empty,
    input: u16,
    mode: Mode,
    number: u32 = 0,
    have_record: bool = false,
    returned_record: bool = false,
    has_pending_header: bool = false,
    finished: bool = false,
    failed: ?Error = null,
    byte_order_mark: bool = false,
    at: Location = .{},
    consumed: u64 = 0,
    line_offset: u64 = 0,
    header_offset: u64 = 0,
    pending_offset: u64 = 0,

    pub fn init(allocator: std.mem.Allocator, reader: *std.Io.Reader, input: u16, mode: Mode) Reader {
        return .{
            .allocator = allocator,
            .reader = reader,
            .input = input,
            .mode = mode,
        };
    }

    pub fn restart(self: *Reader, number: u32, offset: u64) void {
        self.line.clearRetainingCapacity();
        self.header.clearRetainingCapacity();
        self.pending_header.clearRetainingCapacity();
        self.sequence.clearRetainingCapacity();
        self.number = number;
        self.have_record = false;
        self.returned_record = false;
        self.has_pending_header = false;
        self.finished = false;
        self.failed = null;
        self.at = .{};
        self.consumed = offset;
    }

    pub fn nextOffset(self: *const Reader) u64 {
        return if (self.has_pending_header) self.pending_offset else self.consumed;
    }

    pub fn deinit(self: *Reader) void {
        self.line.deinit(self.allocator);
        self.header.deinit(self.allocator);
        self.pending_header.deinit(self.allocator);
        self.sequence.deinit(self.allocator);
    }

    pub noinline fn next(self: *Reader) Error!?Record {
        if (self.failed) |err| return err;
        errdefer |err| self.failed = err;

        if (self.returned_record) {
            self.returned_record = false;
            self.sequence.clearRetainingCapacity();
            if (self.finished) return null;

            if (self.has_pending_header) {
                std.mem.swap(std.ArrayList(u8), &self.header, &self.pending_header);
                std.mem.swap(HeaderSplit, &self.header_split, &self.pending_split);
                self.header_offset = self.pending_offset;
                self.has_pending_header = false;
                self.have_record = true;
            } else {
                self.have_record = false;
            }
        }

        if (self.finished) return null;

        while (true) {
            if (self.have_record) try self.letterLines();
            const read = (try self.readLine()) orelse break;
            const line = if (self.at.line == 1) self.skipByteOrderMark(read) else read;
            if (line.len == 0) continue;

            if (line[0] == '>') {
                if (self.have_record) {
                    self.pending_offset = self.line_offset;
                    try self.storeHeader(&self.pending_header, &self.pending_split, line[1..]);
                    self.has_pending_header = true;
                    self.returned_record = true;
                    return try self.currentRecord();
                }

                self.header_offset = self.line_offset;
                try self.storeHeader(&self.header, &self.header_split, line[1..]);
                self.have_record = true;
                continue;
            }

            if (!self.have_record) {
                const content = std.mem.trimStart(u8, line, " \t");
                if (content.len == 0) continue;
                self.at.column = line.len - content.len + 1;
                if (self.log()) |issues| {
                    issues.add(.{ .kind = .sequence_before_header, .input = self.input, .line = self.at.line, .column = self.at.column, .byte = null });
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

    pub fn failure(self: *const Reader) ?Location {
        if (self.failed == null) return null;
        return self.at;
    }

    pub fn count(self: *const Reader) u32 {
        return self.number;
    }

    pub fn byteOrderMark(self: *const Reader) bool {
        return self.byte_order_mark;
    }

    fn skipByteOrderMark(self: *Reader, line: []const u8) []const u8 {
        if (!std.mem.startsWith(u8, line, "\xEF\xBB\xBF")) return line;
        self.byte_order_mark = true;
        return line[3..];
    }

    fn log(self: *const Reader) ?*IssueLog {
        return switch (self.mode) {
            .strict => null,
            .lenient => |issues| issues,
        };
    }

    fn currentRecord(self: *Reader) Error!Record {
        if (self.number == std.math.maxInt(u32)) return error.TooManyRecords;
        const header = self.header.items;
        const split = self.header_split;
        const record = Record{
            .input = self.input,
            .number = self.number,
            .identifier = header[split.identifier_start..split.identifier_end],
            .description = header[split.description_start..split.description_end],
            .sequence = self.sequence.items,
            .offset = self.header_offset,
        };
        self.number += 1;
        return record;
    }

    fn readLine(self: *Reader) Error!?[]const u8 {
        self.at.line = std.math.add(usize, self.at.line, 1) catch return error.CounterOverflow;
        self.at.column = 1;
        self.at.byte = null;
        self.line.clearRetainingCapacity();
        self.line_offset = self.consumed;

        while (true) {
            if (self.reader.seek < self.reader.end) {
                const available = self.reader.buffer[self.reader.seek..self.reader.end];
                if (findNewline(available)) |newline| {
                    self.consumed += newline + 1;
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
                self.consumed += available.len;
                self.reader.seek = self.reader.end;
                continue;
            }

            if (self.reader.buffer.len == 0) {
                var byte: [1]u8 = undefined;
                const read_count = self.reader.readSliceShort(&byte) catch |err| {
                    self.at.column = self.line.items.len + 1;
                    return err;
                };
                if (read_count == 0) {
                    if (self.line.items.len == 0) return null;
                    return stripTrailingCr(self.line.items);
                }
                self.consumed += 1;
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
                    self.at.column = self.line.items.len + 1;
                    return error.ReadFailed;
                },
            };
        }
    }

    fn storeHeader(self: *Reader, destination: *std.ArrayList(u8), split: *HeaderSplit, bytes: []const u8) Error!void {
        // The copy writes whole chunks, so the header holds a chunk of room past its bytes.
        const room = std.math.add(usize, bytes.len, SIMD_CHUNK) catch return error.InputTooLarge;
        destination.clearRetainingCapacity();
        try destination.ensureTotalCapacity(self.allocator, room);
        destination.items.len = bytes.len;
        var invalid_offset: usize = 0;
        split.* = copySplitHeader(destination.allocatedSlice(), bytes, &invalid_offset) catch |err| {
            self.at.column = invalid_offset + 2;
            if (err != error.EmptyIdentifier) self.at.byte = bytes[invalid_offset];
            const issues = self.log() orelse return err;
            issues.add(.{
                .kind = switch (err) {
                    error.EmptyIdentifier => .empty_identifier,
                    error.InvalidIdentifierByte => .invalid_identifier_byte,
                    error.InvalidDescriptionByte => .invalid_description_byte,
                },
                .input = self.input,
                .line = self.at.line,
                .column = self.at.column,
                .byte = self.at.byte,
            });
            self.at.byte = null;
            split.* = splitHeaderAsRead(destination.items);
            return;
        };
    }

    fn letterLines(self: *Reader) Error!void {
        if (self.reader.buffer.len == 0) return;
        const window = self.reader.buffer[self.reader.seek..self.reader.end];
        if (window.len < 2 * SIMD_CHUNK) return;
        const start = self.sequence.items.len;
        // Each run's store writes a whole chunk, so the sequence holds a chunk of room past the end.
        const room = std.math.add(usize, start, window.len + SIMD_CHUNK) catch return error.InputTooLarge;
        try self.sequence.ensureTotalCapacity(self.allocator, room);
        const out_bytes = self.sequence.allocatedSlice();
        var in: usize = 0;
        var out = start;
        var taken: usize = 0;
        var taken_out = start;
        var lines: usize = 0;
        // A run's load reads a whole chunk from its start, so the loop keeps a chunk of input
        // past the current one.
        while (in + 2 * SIMD_CHUNK <= window.len) : (in += SIMD_CHUNK) {
            const chunk: SimdBytes = window[in..][0..SIMD_CHUNK].*;
            const upper = (chunk >= @as(SimdBytes, @splat('A'))) & (chunk <= @as(SimdBytes, @splat('Z')));
            const lower = (chunk >= @as(SimdBytes, @splat('a'))) & (chunk <= @as(SimdBytes, @splat('z')));
            const letters: u32 = @bitCast(@as(@Vector(SIMD_CHUNK, u1), @bitCast(upper | lower)));
            const newlines: u32 = @bitCast(@as(@Vector(SIMD_CHUNK, u1), @bitCast(chunk == @as(SimdBytes, @splat('\n')))));
            const other = ~(letters | newlines);
            const usable: u32 = if (other == 0) 0xffff_ffff else (@as(u32, 1) << @intCast(@ctz(other))) - 1;
            const ends = newlines & usable;
            // Each run is one full-width store loaded straight from the input; bytes past the run
            // are overwritten by the next store or cut off. A chunk holding lowercase letters is
            // uppercased first, through a copy on the stack.
            var keep: u64 = letters & usable;
            var at = out;
            if (@reduce(.Or, lower)) {
                var pair: [2 * SIMD_CHUNK]u8 = undefined;
                pair[0..SIMD_CHUNK].* = @select(u8, lower, chunk -% @as(SimdBytes, @splat('a' - 'A')), chunk);
                pair[SIMD_CHUNK..].* = @splat(0);
                while (keep != 0) {
                    const run_start = @ctz(keep);
                    const run_len = @ctz(~(keep >> @intCast(run_start)));
                    out_bytes[at..][0..SIMD_CHUNK].* = pair[run_start..][0..SIMD_CHUNK].*;
                    at += run_len;
                    keep &= ~((@as(u64, 1) << @intCast(run_start + run_len)) - 1);
                }
            } else if (keep == 0xffff_ffff) {
                out_bytes[at..][0..SIMD_CHUNK].* = chunk;
                at += SIMD_CHUNK;
            } else if (other == 0 and @popCount(newlines) == 1) {
                const p = @ctz(newlines);
                out_bytes[at..][0..SIMD_CHUNK].* = chunk;
                at += p;
                out_bytes[at..][0..SIMD_CHUNK].* = window[in + p + 1 ..][0..SIMD_CHUNK].*;
                at += SIMD_CHUNK - 1 - p;
            } else {
                while (keep != 0) {
                    const run_start = @ctz(keep);
                    const run_len = @ctz(~(keep >> @intCast(run_start)));
                    out_bytes[at..][0..SIMD_CHUNK].* = window[in + run_start ..][0..SIMD_CHUNK].*;
                    at += run_len;
                    keep &= ~((@as(u64, 1) << @intCast(run_start + run_len)) - 1);
                }
            }
            if (ends != 0) {
                const last = 31 - @clz(ends);
                taken = in + last + 1;
                taken_out = out + last - @popCount(newlines & ((@as(u32, 1) << @intCast(last)) - 1));
                lines += @popCount(ends);
            }
            out = at;
            if (other != 0) break;
        }
        self.sequence.items.len = taken_out;
        self.reader.seek += taken;
        self.consumed += taken;
        self.at.line = std.math.add(usize, self.at.line, lines) catch return error.CounterOverflow;
    }

    fn appendSequenceLine(self: *Reader, line: []const u8) Error!void {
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
                if (self.log()) |issues| return self.finishLineLeniently(issues, trimmed, first, index, start);
                self.sequence.items.len = start;
                self.at.column = first + index + 1;
                self.at.byte = byte;
                return error.InvalidSequenceByte;
            }
            destination[index] = normalized;
        }
    }

    fn finishLineLeniently(self: *Reader, issues: *IssueLog, trimmed: []const u8, first: usize, index: usize, start: usize) void {
        const destination = self.sequence.items[start..];
        var kept = index;
        for (trimmed[index..], index..) |byte, at| {
            const normalized = if (byte >= 'a' and byte <= 'z') byte - ('a' - 'A') else byte;
            if (normalized < 'A' or normalized > 'Z') {
                issues.add(.{ .kind = .invalid_sequence_byte, .input = self.input, .line = self.at.line, .column = first + at + 1, .byte = byte });
                continue;
            }
            destination[kept] = normalized;
            kept += 1;
        }
        self.sequence.items.len = start + kept;
    }
};

pub fn writeRecord(writer: *std.Io.Writer, name_parts: []const []const u8, description: []const u8, sequence: []const u8) std.Io.Writer.Error!void {
    try writer.writeByte('>');
    for (name_parts) |part| try writer.writeAll(part);
    if (description.len > 0) {
        try writer.writeByte(' ');
        try writer.writeAll(description);
    }
    try writer.writeByte('\n');
    try writer.writeAll(sequence);
    try writer.writeByte('\n');
}

const SIMD_CHUNK: usize = 32;
const SimdBytes = @Vector(SIMD_CHUNK, u8);

inline fn normalizeChunk(chunk: SimdBytes) ?[SIMD_CHUNK]u8 {
    const upper = (chunk >= @as(SimdBytes, @splat('A'))) & (chunk <= @as(SimdBytes, @splat('Z')));
    const lower = (chunk >= @as(SimdBytes, @splat('a'))) & (chunk <= @as(SimdBytes, @splat('z')));
    if (!@reduce(.And, upper | lower)) return null;
    return @select(u8, lower, chunk - @as(SimdBytes, @splat('a' - 'A')), chunk);
}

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

inline fn findControlByte(bytes: []const u8) ?usize {
    if (bytes.len < SIMD_CHUNK) {
        for (bytes, 0..) |byte, index| {
            if ((byte < 0x20 and byte != '\t') or byte == 0x7f) return index;
        }
        return null;
    }
    var pos: usize = 0;
    while (true) {
        const at = @min(pos, bytes.len - SIMD_CHUNK);
        const chunk: SimdBytes = bytes[at..][0..SIMD_CHUNK].*;
        const control = ((chunk < @as(SimdBytes, @splat(0x20))) & (chunk != @as(SimdBytes, @splat('\t')))) | (chunk == @as(SimdBytes, @splat(0x7f)));
        const lanes: @Vector(SIMD_CHUNK, u1) = @bitCast(control);
        const mask: u32 = @bitCast(lanes);
        if (mask != 0) return at + @ctz(mask);
        if (at + SIMD_CHUNK == bytes.len) return null;
        pos = at + SIMD_CHUNK;
    }
}

fn stripTrailingCr(bytes: []const u8) []const u8 {
    if (bytes.len > 0 and bytes[bytes.len - 1] == '\r') return bytes[0 .. bytes.len - 1];
    return bytes;
}

const HeaderSplit = struct {
    identifier_start: usize = 0,
    identifier_end: usize = 0,
    description_start: usize = 0,
    description_end: usize = 0,
};

inline fn isBlank(byte: u8) bool {
    return byte == ' ' or byte == '\t';
}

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

fn splitHeader(bytes: []const u8, invalid_offset: *usize) error{ EmptyIdentifier, InvalidIdentifierByte, InvalidDescriptionByte }!HeaderSplit {
    const split = splitHeaderAsRead(bytes);
    invalid_offset.* = split.identifier_start;
    if (split.identifier_start == split.identifier_end) return error.EmptyIdentifier;
    // One scan of both parts; only spaces and tabs lie between them, and the identifier holds no
    // tab, so the first control byte other than tab is the identifier's or the description's.
    const at = split.identifier_start + (findControlByte(bytes[split.identifier_start..split.description_end]) orelse return split);
    invalid_offset.* = at;
    return if (at < split.identifier_end) error.InvalidIdentifierByte else error.InvalidDescriptionByte;
}

fn copySplitHeader(out: []u8, bytes: []const u8, invalid_offset: *usize) error{ EmptyIdentifier, InvalidIdentifierByte, InvalidDescriptionByte }!HeaderSplit {
    if (bytes.len < SIMD_CHUNK) {
        @memcpy(out[0..bytes.len], bytes);
        return splitHeader(bytes, invalid_offset);
    }
    var begin: usize = 0;
    while (begin < bytes.len and isBlank(bytes[begin])) : (begin += 1) {}
    var end = bytes.len;
    while (end > begin and isBlank(bytes[end - 1])) : (end -= 1) {}
    var token_end: ?usize = null;
    var control: ?usize = null;
    var pos: usize = 0;
    while (true) {
        const at = @min(pos, bytes.len - SIMD_CHUNK);
        const chunk: SimdBytes = bytes[at..][0..SIMD_CHUNK].*;
        out[at..][0..SIMD_CHUNK].* = chunk;
        if (token_end == null) {
            const blanks = (chunk == @as(SimdBytes, @splat(' '))) | (chunk == @as(SimdBytes, @splat('\t')));
            var mask: u32 = @bitCast(@as(@Vector(SIMD_CHUNK, u1), @bitCast(blanks)));
            if (begin > at) mask = if (begin - at >= SIMD_CHUNK) 0 else mask & ~((@as(u32, 1) << @intCast(begin - at)) - 1);
            if (mask != 0) token_end = at + @ctz(mask);
        }
        if (control == null) {
            const controls = ((chunk < @as(SimdBytes, @splat(0x20))) & (chunk != @as(SimdBytes, @splat('\t')))) | (chunk == @as(SimdBytes, @splat(0x7f)));
            const mask: u32 = @bitCast(@as(@Vector(SIMD_CHUNK, u1), @bitCast(controls)));
            if (mask != 0) control = at + @ctz(mask);
        }
        if (at + SIMD_CHUNK == bytes.len) break;
        pos = at + SIMD_CHUNK;
    }
    invalid_offset.* = begin;
    if (begin == end) return error.EmptyIdentifier;
    const identifier_end = token_end orelse end;
    var description_start = identifier_end;
    while (description_start < end and isBlank(bytes[description_start])) : (description_start += 1) {}
    if (control) |offset| {
        invalid_offset.* = offset;
        return if (offset < identifier_end) error.InvalidIdentifierByte else error.InvalidDescriptionByte;
    }
    return .{ .identifier_start = begin, .identifier_end = identifier_end, .description_start = description_start, .description_end = end };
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
