//! Writes checked tab-separated fields and rows.

const std = @import("std");

/// The most decimal digits a `usize` can need.
pub const max_decimal_digits = std.fmt.count("{d}", .{std.math.maxInt(usize)});

/// Writes fields and rows through a caller-owned buffered writer.
pub const Tsv = struct {
    writer: *std.Io.Writer,

    /// Creates a writer that borrows `writer` and does not flush or close it.
    pub fn init(writer: *std.Io.Writer) Tsv {
        return .{ .writer = writer };
    }

    /// Writes one field and rejects bytes that would change row structure.
    pub fn field(self: *Tsv, bytes: []const u8) !void {
        try checkField(bytes);
        try self.writer.writeAll(bytes);
    }

    /// Writes an unsigned integer field without allocating.
    pub fn number(self: *Tsv, value: usize) !void {
        var buffer: [max_decimal_digits]u8 = undefined;
        const len = decimalLength(value);
        writeDecimal(buffer[0..len], value);
        try self.writer.writeAll(buffer[0..len]);
    }

    pub fn delimiter(self: *Tsv) !void {
        try self.writer.writeByte('\t');
    }

    pub fn endRow(self: *Tsv) !void {
        try self.writer.writeByte('\n');
    }

    pub fn flush(self: *Tsv) !void {
        try self.writer.flush();
    }
};

/// Rejects bytes that would change row structure: control bytes and DEL.
pub fn checkField(bytes: []const u8) error{InvalidField}!void {
    for (bytes) |byte| {
        if (byte < 0x20 or byte == 0x7f) return error.InvalidField;
    }
}

/// Returns the number of decimal digits in `value`.
pub inline fn decimalLength(value: usize) usize {
    // Protein coordinates are almost always below 100,000. Below it, the length is a sum of
    // comparisons, with no branch to mispredict when neighbouring rows differ in digits.
    if (value < 100000) {
        @branchHint(.likely);
        return 1 + @as(usize, @intFromBool(value >= 10)) + @intFromBool(value >= 100) +
            @intFromBool(value >= 1000) + @intFromBool(value >= 10000);
    }
    var len: usize = 1;
    var rest = value;
    while (rest >= 100) : (rest /= 100) len += 2;
    return if (rest >= 10) len + 1 else len;
}

/// Writes `value` in decimal; `destination.len` must equal `decimalLength(value)`.
pub inline fn writeDecimal(destination: []u8, value: usize) void {
    std.debug.assert(destination.len == decimalLength(value));
    var end = destination.len;
    var rest = value;
    while (rest >= 100) : (rest /= 100) {
        end -= 2;
        destination[end..][0..2].* = std.fmt.digits2(@intCast(rest % 100));
    }
    if (rest >= 10) {
        destination[0..2].* = std.fmt.digits2(@intCast(rest));
    } else {
        destination[0] = '0' + @as(u8, @intCast(rest));
    }
}

/// Copies `source` into `destination`, which has the same length and does not overlap it.
/// Uses fixed-width moves that stay inside both slices, the last one overlapping the one before,
/// so a short field costs a few loads and stores instead of a library call.
pub inline fn copyShort(destination: []u8, source: []const u8) void {
    std.debug.assert(destination.len == source.len);
    const len = source.len;
    const to = destination.ptr;
    const from = source.ptr;
    if (len >= 16) {
        var at: usize = 0;
        while (at + 16 < len) : (at += 16) {
            const chunk: @Vector(16, u8) = from[at..][0..16].*;
            to[at..][0..16].* = chunk;
        }
        const last: @Vector(16, u8) = from[len - 16 ..][0..16].*;
        to[len - 16 ..][0..16].* = last;
    } else if (len >= 8) {
        const head = std.mem.readInt(u64, from[0..8], .little);
        const tail = std.mem.readInt(u64, from[len - 8 ..][0..8], .little);
        std.mem.writeInt(u64, to[0..8], head, .little);
        std.mem.writeInt(u64, to[len - 8 ..][0..8], tail, .little);
    } else if (len >= 4) {
        const head = std.mem.readInt(u32, from[0..4], .little);
        const tail = std.mem.readInt(u32, from[len - 4 ..][0..4], .little);
        std.mem.writeInt(u32, to[0..4], head, .little);
        std.mem.writeInt(u32, to[len - 4 ..][0..4], tail, .little);
    } else if (len > 0) {
        to[0] = from[0];
        to[len / 2] = from[len / 2];
        to[len - 1] = from[len - 1];
    }
}

/// Writes one row: each of `head`, then each of `numbers` in decimal followed by a tab,
/// then `text` and a newline. The caller checks `head` and `text`.
/// A row that fits the writer's buffer is built in place with one reservation;
/// a longer row is written piece by piece. Either way the bytes are the same.
pub inline fn writeRow(
    writer: *std.Io.Writer,
    comptime head_count: usize,
    head: [head_count][]const u8,
    comptime number_count: usize,
    numbers: [number_count]usize,
    text: []const u8,
) std.Io.Writer.Error!void {
    var lengths: [number_count]usize = undefined;
    var row_len = text.len + 1;
    inline for (head) |part| row_len += part.len;
    inline for (numbers, 0..) |value, index| {
        lengths[index] = decimalLength(value);
        row_len += lengths[index] + 1;
    }

    if (row_len > writer.buffer.len) {
        @branchHint(.unlikely);
        inline for (head) |part| try writer.writeAll(part);
        var digits: [max_decimal_digits]u8 = undefined;
        inline for (numbers, 0..) |value, index| {
            writeDecimal(digits[0..lengths[index]], value);
            try writer.writeAll(digits[0..lengths[index]]);
            try writer.writeByte('\t');
        }
        try writer.writeAll(text);
        try writer.writeByte('\n');
        return;
    }

    const row = try writer.writableSlice(row_len);
    var at: usize = 0;
    inline for (head) |part| {
        copyShort(row[at..][0..part.len], part);
        at += part.len;
    }
    inline for (numbers, 0..) |value, index| {
        writeDecimal(row[at..][0..lengths[index]], value);
        at += lengths[index];
        row[at] = '\t';
        at += 1;
    }
    copyShort(row[at..][0..text.len], text);
    row[at + text.len] = '\n';
}

// --- Tests ---

test "[unit] - [tsv]: writes fields, numbers, delimiters, and rows" {
    var buffer: [128]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var tsv = Tsv.init(&writer);

    try tsv.field("record");
    try tsv.delimiter();
    try tsv.number(@as(usize, 42));
    try tsv.endRow();

    try std.testing.expectEqualStrings("record\t42\n", writer.buffered());
}

test "[failure] - [tsv]: rejects structural control bytes in fields" {
    var buffer: [32]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var tsv = Tsv.init(&writer);

    try std.testing.expectError(error.InvalidField, tsv.field("bad\tfield"));
    try std.testing.expectEqual(@as(usize, 0), writer.buffered().len);
}

test "[failure] - [tsv]: propagates a flush failure" {
    var buffer: [1]u8 = undefined;
    var writer = std.Io.Writer{
        .vtable = &.{ .drain = std.Io.Writer.failingDrain },
        .buffer = &buffer,
    };
    try writer.writeByte('x');

    var tsv = Tsv.init(&writer);
    try std.testing.expectError(error.WriteFailed, tsv.flush());
}

test "[property] - [decimal]: matches std formatting at every digit boundary" {
    var values: std.ArrayList(usize) = .empty;
    defer values.deinit(std.testing.allocator);
    for (0..1000) |value| try values.append(std.testing.allocator, value);
    var power: usize = 1;
    while (true) {
        for ([_]usize{ power - 1, power, power + 1 }) |value| try values.append(std.testing.allocator, value);
        power = std.math.mul(usize, power, 10) catch break;
    }
    try values.append(std.testing.allocator, std.math.maxInt(usize));
    try values.append(std.testing.allocator, std.math.maxInt(usize) - 1);
    var prng = std.Random.DefaultPrng.init(0x5eed);
    for (0..10_000) |_| try values.append(std.testing.allocator, prng.random().int(usize) >> prng.random().int(u6));

    for (values.items) |value| {
        var expected: [max_decimal_digits]u8 = undefined;
        const want = try std.fmt.bufPrint(&expected, "{d}", .{value});
        var actual: [max_decimal_digits]u8 = undefined;
        const len = decimalLength(value);
        writeDecimal(actual[0..len], value);
        try std.testing.expectEqualStrings(want, actual[0..len]);
    }
}

/// Collects everything written, through a buffer of any size.
const Collector = struct {
    bytes: std.ArrayList(u8) = .empty,
    writer: std.Io.Writer,

    fn init(buffer: []u8) Collector {
        return .{ .writer = .{ .buffer = buffer, .vtable = &.{ .drain = drain } } };
    }

    fn drain(w: *std.Io.Writer, data: []const []const u8, splat: usize) std.Io.Writer.Error!usize {
        const self: *Collector = @alignCast(@fieldParentPtr("writer", w));
        self.append(w.buffered()) catch return error.WriteFailed;
        w.end = 0;
        var written: usize = 0;
        for (data[0 .. data.len - 1]) |slice| {
            self.append(slice) catch return error.WriteFailed;
            written += slice.len;
        }
        for (0..splat) |_| self.append(data[data.len - 1]) catch return error.WriteFailed;
        return written + splat * data[data.len - 1].len;
    }

    fn append(self: *Collector, bytes: []const u8) !void {
        try self.bytes.appendSlice(std.testing.allocator, bytes);
    }
};

test "[property] - [row]: writes the same bytes through every buffer size" {
    const head = [_][]const u8{ "12\t", "sp|P12345|LONG_IDENTIFIER", "\t" };
    const prefix = head[0] ++ head[1] ++ head[2];
    const text = "PEPTIDEK";
    const expected = prefix ++ "0\t18446744073709551615\t2\t" ++ text ++ "\n" ++ prefix ++ "7\t9\t0\t" ++ text ++ "\n";
    for ([_]usize{ 1, 2, 7, 16, 40, 63, 64, 65, 128, 4096 }) |capacity| {
        const buffer = try std.testing.allocator.alloc(u8, capacity);
        defer std.testing.allocator.free(buffer);
        var collector = Collector.init(buffer);
        defer collector.bytes.deinit(std.testing.allocator);

        try writeRow(&collector.writer, 3, head, 3, .{ 0, std.math.maxInt(usize), 2 }, text);
        try writeRow(&collector.writer, 3, head, 3, .{ 7, 9, 0 }, text);
        try collector.writer.flush();
        try std.testing.expectEqualStrings(expected, collector.bytes.items);
    }

    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeRow(&writer, 3, .{ ">", "protein", "\n" }, 0, .{}, "PEPTIDEK");
    try std.testing.expectEqualStrings(">protein\nPEPTIDEK\n", writer.buffered());
}

test "[failure] - [row]: a full writer fails and keeps a prefix of the rows" {
    const row = "0\tprotein\t3\t4\t0\tR\n";
    for (0..row.len * 2) |capacity| {
        var buffer: [row.len * 2]u8 = undefined;
        var writer = std.Io.Writer.fixed(buffer[0..capacity]);
        const first = writeRow(&writer, 3, .{ "0\t", "protein", "\t" }, 3, .{ 3, 4, 0 }, "R");
        const second = if (first) |_| writeRow(&writer, 3, .{ "0\t", "protein", "\t" }, 3, .{ 3, 4, 0 }, "R") else |err| err;
        try std.testing.expectError(error.WriteFailed, second);
        try std.testing.expect(std.mem.startsWith(u8, row ++ row, writer.buffered()));
    }
}

test "[property] - [copy]: short copies equal a byte copy at every length" {
    var source: [200]u8 = undefined;
    for (&source, 0..) |*byte, index| byte.* = @intCast(index % 251);
    for (0..source.len) |offset| {
        for (0..source.len - offset) |len| {
            var destination: [202]u8 = @splat(0xEE);
            copyShort(destination[1..][0..len], source[offset..][0..len]);
            try std.testing.expectEqualSlices(u8, source[offset..][0..len], destination[1..][0..len]);
            // Nothing outside the destination is written.
            try std.testing.expectEqual(@as(u8, 0xEE), destination[0]);
            try std.testing.expectEqual(@as(u8, 0xEE), destination[1 + len]);
        }
    }
}
