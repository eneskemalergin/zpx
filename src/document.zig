//! Diagnostics for the JSON documents zpx reads, rule files and definition files: where a
//! document was refused, by position or by field path, and why.

const std = @import("std");

/// Where a JSON document (a rule file, a definition file) was refused, without borrowing it.
/// Syntax positions are one-based; zero means unavailable. Field paths may be truncated.
/// Paths use dotted keys and zero-based array indices; unusual keys use JSON string brackets.
pub const Diagnostic = struct {
    line: u64 = 0,
    column: u64 = 0,
    cause: ?anyerror = null,
    message: ?[]const u8 = null,
    field_bytes: [128]u8 = undefined,
    field_len: ?usize = null,
    field_truncated: bool = false,

    pub fn field(self: *const Diagnostic) ?[]const u8 {
        return self.field_bytes[0 .. self.field_len orelse return null];
    }
};

/// Prefixes the recorded field path with `key`, and with element `index` of it when given: for
/// a document embedded under that key, or a field of an array element.
pub fn prependKey(diagnostic: ?*Diagnostic, key: []const u8, index: ?usize) void {
    const detail = diagnostic orelse return;
    const previous = detail.*;
    const recorded = previous.field() orelse "";
    const suffix = if (std.mem.eql(u8, recorded, "$")) "" else recorded;
    const separator = if (suffix.len != 0 and suffix[0] != '[') "." else "";
    var writer = std.Io.Writer.fixed(&detail.field_bytes);
    const written = if (index) |at|
        writer.print("{s}[{d}]{s}{s}", .{ key, at, separator, suffix })
    else
        writer.print("{s}{s}{s}", .{ key, separator, suffix });
    written catch {
        detail.field_truncated = true;
    };
    detail.field_len = writer.end;
}

/// Records `message` for field `key`, or for no field when `key` is null.
pub fn recordField(diagnostic: ?*Diagnostic, key: ?[]const u8, message: []const u8) void {
    if (diagnostic) |detail| {
        detail.message = message;
        detail.field_len = null;
        detail.field_truncated = false;
        if (key) |name| {
            var writer = std.Io.Writer.fixed(&detail.field_bytes);
            writeField(&writer, name) catch {
                detail.field_truncated = true;
            };
            detail.field_len = writer.end;
        }
    }
}

/// The first key of `object` that `allowed` does not list, or null.
pub fn unknownKey(object: *const std.json.ObjectMap, allowed: []const []const u8) ?[]const u8 {
    var iterator = object.iterator();
    while (iterator.next()) |entry| {
        for (allowed) |key| {
            if (std.mem.eql(u8, entry.key_ptr.*, key)) break;
        } else return entry.key_ptr.*;
    }
    return null;
}

fn writeField(writer: *std.Io.Writer, key: []const u8) std.Io.Writer.Error!void {
    const plain = blk: {
        if (std.mem.eql(u8, key, "$")) break :blk true;
        if (key.len == 0 or !(std.ascii.isAlphabetic(key[0]) or key[0] == '_')) break :blk false;
        for (key[1..]) |byte| {
            if (!(std.ascii.isAlphanumeric(byte) or byte == '_')) break :blk false;
        }
        break :blk true;
    };
    if (plain) return writer.writeAll(key);
    try writer.writeByte('[');
    try std.json.Stringify.value(key, .{}, writer);
    try writer.writeByte(']');
}
