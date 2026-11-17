//! The argument cursor every command parses with, and the exit statuses of `zpx`.

const std = @import("std");

pub const Status = enum(u8) {
    success = 0,
    failure = 1,
    usage = 2,
    findings = 3,
    closed = 141,
};

pub const Error = error{
    MissingOptionValue,
    UnexpectedArgument,
};

pub fn namesArgument(err: anyerror) bool {
    return err == error.UnknownOption or err == error.UnexpectedArgument or err == error.RepeatedOption or err == error.MissingOptionValue;
}

pub const Args = struct {
    values: []const []const u8,
    index: usize = 0,
    last: ?[]const u8 = null,

    pub fn init(values: []const []const u8) Args {
        return .{ .values = values };
    }

    pub fn next(self: *Args) ?[]const u8 {
        if (self.index == self.values.len) return null;
        const value = self.values[self.index];
        self.index += 1;
        self.last = value;
        return value;
    }

    pub fn peek(self: *const Args) ?[]const u8 {
        if (self.index == self.values.len) return null;
        return self.values[self.index];
    }

    pub fn requireValue(self: *Args) Error![]const u8 {
        return self.next() orelse error.MissingOptionValue;
    }

    pub fn help(self: *Args, writer: *std.Io.Writer, text: []const u8) !bool {
        const first = self.peek() orelse return false;
        if (!std.mem.eql(u8, first, "--help")) return false;
        _ = self.next();
        try self.requireEnd();
        try writer.writeAll(text);
        return true;
    }

    pub fn requireEnd(self: *Args) Error!void {
        if (self.next() != null) return error.UnexpectedArgument;
    }
};
