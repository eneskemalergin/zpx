//! Writes checked tab-separated fields and rows.

const std = @import("std");

/// Writes fields and rows through a caller-owned buffered writer.
pub const Tsv = struct {
    writer: *std.Io.Writer,

    /// Creates a writer that borrows `writer` and does not flush or close it.
    pub fn init(writer: *std.Io.Writer) Tsv {
        return .{ .writer = writer };
    }

    /// Writes one field and rejects bytes that would change row structure.
    pub fn field(self: *Tsv, bytes: []const u8) !void {
        for (bytes) |byte| {
            if (byte < 0x20 or byte == 0x7f) return error.InvalidField;
        }
        try self.writer.writeAll(bytes);
    }

    /// Writes an unsigned integer field without allocating.
    pub fn number(self: *Tsv, value: anytype) !void {
        var buffer: [32]u8 = undefined;
        const bytes = try std.fmt.bufPrint(&buffer, "{d}", .{value});
        try self.writer.writeAll(bytes);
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
