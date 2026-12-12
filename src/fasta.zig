//! The record layer: residues, FASTA records, and the roles records are read in.
//!
//! - Residues: the A to Z alphabet, residue sets as 64-bit masks, and I read as L. Every letter
//!   is literal: an ambiguity code (B, J, X, Z) matches only itself and is never expanded.
//! - Records: reads normalized protein records from one FASTA input, and writes records back.
//!   A reader owns its current header and sequence; a returned record borrows them until the next
//!   call to `next`. Strict reading stops at the first malformed record and gives where as a value
//!   (`failure`); lenient reading, which `zpx check` uses, logs it and goes on. The mode is chosen
//!   when the reader is made. Three things common in published databases are no fault in either
//!   mode: a UTF-8 byte-order mark at the very start of an input is skipped, and the input reads as
//!   without it; a `*`, the stop codon of a translated sequence, ends the protein when no residue
//!   follows it and reads as X, a residue nobody knows, when one does, so coordinates stay those of
//!   the file (`stops` counts both); and the 0x01 between the merged headers of an NCBI nr record
//!   stays in its description. Opening an input is `streams.zig`'s.
//! - Roles: the role an input is declared with (target, contaminant, entrapment, decoy), the side
//!   it falls on, whether a record was read or generated, and whether an identifier carries a
//!   declared decoy tag.

const std = @import("std");

const Failure = @import("failure.zig").Failure;

// --- Residues ---

pub const LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";

pub const Set = struct {
    bits: u64 = 0,

    pub fn init(letters: []const u8) Set {
        var result: Set = .{};
        for (letters) |letter| {
            if (letter < 'A' or letter > 'Z') @panic("a residue set holds letters A to Z only");
            result.bits |= @as(u64, 1) << @as(u6, @truncate(letter));
        }
        return result;
    }

    pub inline fn contains(self: Set, byte: u8) bool {
        return byte >> 6 == 1 and self.containsLetter(byte);
    }

    pub inline fn containsLetter(self: Set, letter: u8) bool {
        return (self.bits >> @as(u6, @truncate(letter))) & 1 != 0;
    }

    pub inline fn eql(self: Set, other: Set) bool {
        return self.bits == other.bits;
    }

    pub inline fn isEmpty(self: Set) bool {
        return self.bits == 0;
    }

    pub inline fn count(self: Set) u32 {
        return @popCount(self.bits);
    }

    pub fn members(self: Set, out: *[26]u8) []const u8 {
        var len: usize = 0;
        var rest = self.bits;
        while (rest != 0) : (rest &= rest - 1) {
            out[len] = @as(u8, 64) + @as(u8, @intCast(@ctz(rest)));
            len += 1;
        }
        return out[0..len];
    }

    pub fn with(self: Set, other: Set) Set {
        return .{ .bits = self.bits | other.bits };
    }

    pub fn without(self: Set, excluded: Set) Set {
        return .{ .bits = self.bits & ~excluded.bits };
    }
};

pub const ALL = Set.init(LETTERS);

pub inline fn foldLetter(letter: u8) u8 {
    return if (letter == 'I') 'L' else letter;
}

pub inline fn foldWord(word: u64) u64 {
    const ones: u64 = 0x0101010101010101;
    const low7 = 0x7f * ones;
    const differ = word ^ ('I' * ones);
    const nonzero = ((differ & low7) + low7) | differ;
    const is_i = ~nonzero & (0x80 * ones);
    return word ^ ((is_i >> 7) * ('I' ^ 'L'));
}

pub fn foldInto(out: []u8, letters: []const u8) []u8 {
    if (letters.len < 8) {
        for (out[0..letters.len], letters) |*into, letter| into.* = foldLetter(letter);
        return out[0..letters.len];
    }
    var at: usize = 0;
    while (at + 8 <= letters.len) : (at += 8) {
        std.mem.writeInt(u64, out[at..][0..8], foldWord(std.mem.readInt(u64, letters[at..][0..8], .little)), .little);
    }
    if (at < letters.len) {
        const last = letters.len - 8;
        std.mem.writeInt(u64, out[last..][0..8], foldWord(std.mem.readInt(u64, letters[last..][0..8], .little)), .little);
    }
    return out[0..letters.len];
}

// --- Records ---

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

    fn failure(self: Location, path: []const u8, cause: ?anyerror) Failure {
        return .{
            .path = path,
            .position = if (self.line == 0) null else .{ .line = self.line, .column = self.column },
            .byte = self.byte,
            .cause = cause,
        };
    }
};

pub const Error = error{
    SequenceBeforeHeader,
    EmptyIdentifier,
    InvalidIdentifierByte,
    InvalidDescriptionByte,
    InvalidSequenceByte,
    RecordTooLarge,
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
    first: [CAPACITY]Issue = undefined,
    len: usize = 0,

    pub const CAPACITY = 100;

    fn add(self: *IssueLog, issue: Issue) void {
        self.counts.getPtr(issue.kind).* += 1;
        if (self.len == CAPACITY) return;
        self.first[self.len] = issue;
        self.len += 1;
    }

    pub fn total(self: *const IssueLog) usize {
        var sum: usize = 0;
        for (self.counts.values) |count| sum += count;
        return sum;
    }
};

pub const Stops = struct {
    ending: u64 = 0,
    inside: u64 = 0,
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
    failed_header: ?Stopped = null,
    byte_order_mark: bool = false,
    stops: Stops = .{},
    holds_stop: bool = false,
    uses_crlf: bool = false,
    line_letters: usize = 0,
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
        self.failed_header = null;
        self.at = .{};
        self.holds_stop = false;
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
            if (self.have_record) while (true) {
                if (self.uses_crlf) try self.letterLinesEnding(true) else try self.letterLinesEnding(false);
                if (self.line_letters == 0 or self.reader.end - self.reader.seek >= 2 * SIMD_CHUNK) break;
                self.reader.fillMore() catch |err| switch (err) {
                    error.EndOfStream => break,
                    error.ReadFailed => {
                        self.at.line = std.math.add(usize, self.at.line, 1) catch return error.CounterOverflow;
                        self.at.column = self.line_letters + 1;
                        return error.ReadFailed;
                    },
                };
            };
            const read = (try self.readLine()) orelse {
                self.line_letters = 0;
                break;
            };
            const continued = self.line_letters;
            self.line_letters = 0;
            if (continued > 0) {
                try self.appendSequenceLine(read, continued);
                continue;
            }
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
                if (self.issueLog()) |issues| {
                    issues.add(.{ .kind = .sequence_before_header, .input = self.input, .line = self.at.line, .column = self.at.column, .byte = null });
                    continue;
                }
                return error.SequenceBeforeHeader;
            }
            try self.appendSequenceLine(line, 0);
        }

        self.finished = true;
        if (!self.have_record) return null;
        self.returned_record = true;
        return try self.currentRecord();
    }

    pub fn failedAt(self: *const Reader) ?Location {
        if (self.failed == null) return null;
        return self.at;
    }

    pub fn failureIn(self: *const Reader, path: []const u8, cause: ?anyerror) ?Failure {
        const location = self.failedAt() orelse return null;
        var found = location.failure(path, cause);
        if (self.failed.? == error.ReadFailed) found.position = null;
        if (self.stoppedRecord()) |record| {
            found.record = record.record;
            found.identifier = .init(record.identifier);
        }
        return found;
    }

    const Stopped = struct { record: u64, identifier: []const u8 };

    fn stoppedRecord(self: *const Reader) ?Stopped {
        if (self.failed == null) return null;
        if (self.failed_header) |header| return header;
        if (!self.have_record) return null;
        return .{ .record = self.number, .identifier = self.identifier() };
    }

    pub fn identifier(self: *const Reader) []const u8 {
        return self.header.items[self.header_split.identifier_start..self.header_split.identifier_end];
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

    fn issueLog(self: *const Reader) ?*IssueLog {
        return switch (self.mode) {
            .strict => null,
            .lenient => |issues| issues,
        };
    }

    inline fn currentRecord(self: *Reader) Error!Record {
        if (self.number == std.math.maxInt(u32)) return error.TooManyRecords;
        if (self.holds_stop) self.readStops();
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

    noinline fn readStops(self: *Reader) void {
        self.holds_stop = false;
        const end = std.mem.trimEnd(u8, self.sequence.items, &.{STOP}).len;
        self.stops.ending += @intFromBool(end < self.sequence.items.len);
        self.sequence.items.len = end;
        for (self.sequence.items) |*letter| {
            if (letter.* != STOP) continue;
            letter.* = 'X';
            self.stops.inside += 1;
        }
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
                    self.at.column = self.line_letters + self.line.items.len + 1;
                    return error.ReadFailed;
                },
            };
        }
    }

    fn storeHeader(self: *Reader, destination: *std.ArrayList(u8), split: *HeaderSplit, bytes: []const u8) Error!void {
        destination.clearRetainingCapacity();
        try destination.ensureTotalCapacity(self.allocator, bytes.len);
        destination.items.len = bytes.len;
        var invalid_offset: usize = 0;
        split.* = copySplitHeader(destination.allocatedSlice(), bytes, &invalid_offset) catch |err| {
            self.at.column = invalid_offset + 2;
            if (err != error.EmptyIdentifier) self.at.byte = bytes[invalid_offset];
            const issues = self.issueLog() orelse {
                const named = std.mem.trimStart(u8, bytes, " \t");
                const end = std.mem.indexOfAny(u8, named, " \t") orelse named.len;
                self.failed_header = .{ .record = self.number + @intFromBool(self.have_record), .identifier = named[0..end] };
                return err;
            };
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

    inline fn letterLinesEnding(self: *Reader, comptime crlf: bool) Error!void {
        if (self.reader.buffer.len == 0) return;
        const window = self.reader.buffer[self.reader.seek..self.reader.end];
        if (window.len < 2 * SIMD_CHUNK) return;
        const start = self.sequence.items.len;
        const room = std.math.add(usize, start, window.len + SIMD_CHUNK) catch return error.RecordTooLarge;
        try self.sequence.ensureTotalCapacity(self.allocator, room);
        const out_bytes = self.sequence.allocatedSlice();
        var in: usize = 0;
        var out = start;
        var taken_out = start;
        var lines: usize = 0;
        var stop: ?usize = null;
        while (in + 2 * SIMD_CHUNK <= window.len) : (in += SIMD_CHUNK) {
            const chunk: SimdBytes = window[in..][0..SIMD_CHUNK].*;
            const upper = (chunk >= @as(SimdBytes, @splat('A'))) & (chunk <= @as(SimdBytes, @splat('Z')));
            const lower = (chunk >= @as(SimdBytes, @splat('a'))) & (chunk <= @as(SimdBytes, @splat('z')));
            const letters: u32 = @bitCast(@as(@Vector(SIMD_CHUNK, u1), @bitCast(upper | lower)));
            const newlines: u32 = @bitCast(@as(@Vector(SIMD_CHUNK, u1), @bitCast(chunk == @as(SimdBytes, @splat('\n')))));
            var other = ~(letters | newlines);
            var line_returns: u32 = 0;
            if (crlf and other != 0) {
                const returns: u32 = @bitCast(@as(@Vector(SIMD_CHUNK, u1), @bitCast(chunk == @as(SimdBytes, @splat('\r')))));
                const next_newline: u32 = @intFromBool(window[in + SIMD_CHUNK] == '\n');
                line_returns = returns & ((newlines >> 1) | (next_newline << (SIMD_CHUNK - 1)));
                other &= ~line_returns;
            }
            const usable: u32 = if (other == 0) 0xffff_ffff else (@as(u32, 1) << @intCast(@ctz(other))) - 1;
            const ends = newlines & usable;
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
            } else if (other == 0 and (!crlf or line_returns == 0) and @popCount(newlines) == 1) {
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
                taken_out = out + last - @popCount((newlines | line_returns) & ((@as(u32, 1) << @intCast(last)) - 1));
                lines += @popCount(ends);
            }
            out = at;
            if (other != 0) {
                stop = in + @ctz(other);
                if (!crlf and window[stop.?] == '\r' and window[stop.? + 1] == '\n') self.uses_crlf = true;
                break;
            }
        }
        const read = stop orelse in;
        self.line_letters = if (lines > 0) out - taken_out else self.line_letters + (out - start);
        self.sequence.items.len = out;
        self.reader.seek += read;
        self.consumed += read;
        self.at.line = std.math.add(usize, self.at.line, lines) catch return error.CounterOverflow;
    }

    fn appendSequenceLine(self: *Reader, line: []const u8, continued: usize) Error!void {
        var first: usize = 0;
        var last = line.len;
        while (continued == 0 and first < last and isBlank(line[first])) : (first += 1) {}
        while (last > first and isBlank(line[last - 1])) : (last -= 1) {}
        const trimmed = line[first..last];
        if (trimmed.len == 0) return;

        const start = self.sequence.items.len;
        const new_len = std.math.add(usize, start, trimmed.len) catch return error.RecordTooLarge;
        try self.sequence.ensureTotalCapacity(self.allocator, new_len);
        self.sequence.items.len = new_len;
        const destination = self.sequence.items[start..];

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
            if (normalized == STOP) {
                self.holds_stop = true;
            } else if (normalized < 'A' or normalized > 'Z') {
                if (self.issueLog()) |issues| return self.finishLineLeniently(issues, trimmed, continued + first, index, start);
                self.sequence.items.len = start;
                self.at.column = continued + first + index + 1;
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
            if (normalized == STOP) {
                self.holds_stop = true;
            } else if (normalized < 'A' or normalized > 'Z') {
                issues.add(.{ .kind = .invalid_sequence_byte, .input = self.input, .line = self.at.line, .column = first + at + 1, .byte = byte });
                continue;
            }
            destination[kept] = normalized;
            kept += 1;
        }
        self.sequence.items.len = start + kept;
    }
};

pub fn writeRecord(writer: *std.Io.Writer, identifier_parts: []const []const u8, description: []const u8, sequence: []const u8) std.Io.Writer.Error!void {
    try writer.writeByte('>');
    for (identifier_parts) |part| try writer.writeAll(part);
    if (description.len > 0) {
        try writer.writeByte(' ');
        try writer.writeAll(description);
    }
    try writer.writeByte('\n');
    try writer.writeAll(sequence);
    try writer.writeByte('\n');
}

const STOP = '*';
const HEADER_SEPARATOR = 0x01;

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

inline fn isControl(byte: u8) bool {
    return (byte < 0x20 and byte != '\t') or byte == 0x7f;
}

fn refusedAt(bytes: []const u8, start: usize, identifier_end: usize, end: usize) ?usize {
    for (bytes[start..end], start..) |byte, index| {
        if (isControl(byte) and (byte != HEADER_SEPARATOR or index < identifier_end)) return index;
    }
    return null;
}

inline fn findControlByte(bytes: []const u8) ?usize {
    if (bytes.len < SIMD_CHUNK) {
        for (bytes, 0..) |byte, index| {
            if (isControl(byte)) return index;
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
    const control = split.identifier_start + (findControlByte(bytes[split.identifier_start..split.description_end]) orelse return split);
    const at = refusedAt(bytes, control, split.identifier_end, split.description_end) orelse return split;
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
    if (control) |first| if (refusedAt(bytes, first, identifier_end, end)) |offset| {
        invalid_offset.* = offset;
        return if (offset < identifier_end) error.InvalidIdentifierByte else error.InvalidDescriptionByte;
    };
    return .{ .identifier_start = begin, .identifier_end = identifier_end, .description_start = description_start, .description_end = end };
}

fn appendChecked(
    allocator: std.mem.Allocator,
    destination: *std.ArrayList(u8),
    bytes: []const u8,
) (error{RecordTooLarge} || std.mem.Allocator.Error)!void {
    const new_len = std.math.add(usize, destination.items.len, bytes.len) catch
        return error.RecordTooLarge;
    try destination.ensureTotalCapacity(allocator, new_len);
    destination.appendSliceAssumeCapacity(bytes);
}

// --- Roles ---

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

// --- Tests ---

test "[edge] - [protein reader]: a sequence line longer than the input buffer reads whole and the line buffer stays within it" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x0ae1);
    const random = prng.random();
    var text: std.ArrayList(u8) = .empty;
    defer text.deinit(allocator);
    try text.appendSlice(allocator, ">long\n");
    const letters = 1 << 20;
    for (0..letters) |_| try text.append(allocator, 'A' + random.uintLessThan(u8, 26));
    try text.appendSlice(allocator, "\n>next\nMK\n");
    var buffer: [4096]u8 = undefined;
    var source = std.testing.Reader.init(&buffer, &.{.{ .buffer = text.items }});
    var reader = Reader.init(allocator, &source.interface, 0, .strict);
    defer reader.deinit();
    try std.testing.expectEqualStrings(text.items[6..][0..letters], (try reader.next()).?.sequence);
    try std.testing.expect(reader.line.capacity <= buffer.len);
    try std.testing.expectEqualStrings("MK", (try reader.next()).?.sequence);
}

test "[property] - [residue folding]: foldInto and foldWord fold every byte as foldLetter does, at every length" {
    var prng = std.Random.DefaultPrng.init(0xf01d);
    const random = prng.random();
    var letters: [40]u8 = undefined;
    var out: [40]u8 = undefined;
    for (0..2_000) |_| {
        const len = random.uintAtMost(usize, letters.len);
        for (letters[0..len]) |*letter| letter.* = if (random.boolean()) "IL"[random.uintLessThan(usize, 2)] else random.int(u8);
        const folded = foldInto(&out, letters[0..len]);
        try std.testing.expectEqual(len, folded.len);
        for (letters[0..len], folded) |letter, into| try std.testing.expectEqual(foldLetter(letter), into);
    }
}

test "[unit] - [residue]: the alphabet is the 26 uppercase letters" {
    for (0..256) |value| {
        const byte: u8 = @intCast(value);
        try std.testing.expectEqual(byte >= 'A' and byte <= 'Z', ALL.contains(byte));
    }
}

test "[unit] - [residue set]: with returns the union of both sets" {
    try std.testing.expect(Set.init("KR").with(Set.init("P")).eql(Set.init("PKR")));
}
