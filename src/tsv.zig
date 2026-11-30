//! The table format: the tab-separated rows every zpx table writes.
//!
//! - Fields: decimal numbers written without `std.fmt` (`decimalLength`, `writeDecimal`), short
//!   copies sized for a row's fields, and the refusal of the control bytes and DEL that would
//!   break a row (`checkField`).
//! - Rows: a row rendered straight into the writer's buffer when it fits (`writeRow`, `put`,
//!   `putDecimal`), and written field by field when it does not, with the same bytes either way.
//!   A job keeps its own columns and header; the `#` definition line is the set definition's
//!   canonical text (`definition.writeLine`).

const std = @import("std");

// --- Fields and rows ---

pub fn checkField(bytes: []const u8) error{InvalidField}!void {
    for (bytes) |byte| {
        if (byte < 0x20 or byte == 0x7f) return error.InvalidField;
    }
}

pub inline fn decimalLength(value: usize) usize {
    // 1233 / 4096 is just under log10(2): from the bit width it gives a digit count that is right or
    // one too many, and the power of ten settles which; `| 1` counts zero as one digit.
    const bits: usize = @bitSizeOf(usize) - @clz(value | 1);
    const guess = bits * 1233 >> 12;
    return guess + 1 - @intFromBool((value | 1) < POWERS_OF_TEN[guess]);
}

const POWERS_OF_TEN = blk: {
    var powers: [MAX_DECIMAL_DIGITS]usize = undefined;
    for (&powers, 0..) |*power, exponent| power.* = std.math.pow(usize, 10, exponent);
    break :blk powers;
};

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

pub const NumberField = struct {
    bytes: [MAX_DECIMAL_DIGITS + 1]u8 = undefined,
    len: usize = 0,

    pub fn set(self: *NumberField, value: usize) void {
        const len = decimalLength(value);
        writeDecimal(self.bytes[0..len], value);
        self.bytes[len] = '\t';
        self.len = len + 1;
    }

    pub inline fn slice(self: *const NumberField) []const u8 {
        return self.bytes[0..self.len];
    }
};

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
        var digits: [MAX_DECIMAL_DIGITS]u8 = undefined;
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

pub const MAX_DECIMAL_DIGITS = std.fmt.count("{d}", .{std.math.maxInt(usize)});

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

pub fn writeNumber(writer: *std.Io.Writer, value: usize) std.Io.Writer.Error!void {
    const digits = decimalLength(value);
    writeDecimal(try writer.writableSlice(digits), value);
}

pub inline fn put(out: []u8, at: usize, bytes: []const u8) usize {
    copyShort(out[at..][0..bytes.len], bytes);
    return at + bytes.len;
}

pub inline fn putDecimal(out: []u8, at: usize, value: usize) usize {
    const len = decimalLength(value);
    writeDecimal(out[at..][0..len], value);
    return at + len;
}

// --- Tests ---

test "[failure] - [tsv]: rejects control bytes and DEL in fields" {
    try checkField("sp|P12345|NAME desc");
    for ([_][]const u8{ "bad\tfield", "two\nlines", "cr\r", "nul\x00", "del\x7f" }) |field| {
        try std.testing.expectError(error.InvalidField, checkField(field));
    }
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
        var expected: [MAX_DECIMAL_DIGITS]u8 = undefined;
        const want = try std.fmt.bufPrint(&expected, "{d}", .{value});
        var actual: [MAX_DECIMAL_DIGITS]u8 = undefined;
        const len = decimalLength(value);
        writeDecimal(actual[0..len], value);
        try std.testing.expectEqualStrings(want, actual[0..len]);
    }
}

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
            try std.testing.expectEqual(@as(u8, 0xEE), destination[0]);
            try std.testing.expectEqual(@as(u8, 0xEE), destination[1 + len]);
        }
    }
}
