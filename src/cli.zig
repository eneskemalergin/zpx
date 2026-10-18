//! The argument cursor every command parses with, and the exit statuses of `zpx`.

const std = @import("std");

pub const Status = enum(u8) {
    success = 0,
    failure = 1,
    usage = 2,
    /// The command finished and found problems it reports (`zpx check`).
    findings = 3,
    /// The reader closed standard output before the command finished, as `head` does: the status a
    /// shell reports for a process the closed pipe stops, 128 + SIGPIPE.
    closed = 141,
};

pub const Error = error{
    MissingOptionValue,
    UnexpectedArgument,
};

/// Whether `err` is about one argument, the last one a command took, which its message names.
pub fn namesArgument(err: anyerror) bool {
    return err == error.UnknownOption or err == error.UnexpectedArgument or err == error.RepeatedOption or err == error.MissingOptionValue;
}

/// Advances through the arguments after the executable name.
pub const Args = struct {
    values: []const []const u8,
    index: usize = 0,
    /// The argument `next` returned last.
    last: ?[]const u8 = null,

    /// Creates a cursor over `values` without taking ownership of the slice.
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

    /// Returns the value following an option, or a missing-value error.
    pub fn requireValue(self: *Args) Error![]const u8 {
        return self.next() orelse error.MissingOptionValue;
    }

    /// Writes `text` when the arguments start with `--help`, which must come alone; true when it
    /// did, and the command has nothing more to do.
    pub fn help(self: *Args, writer: *std.Io.Writer, text: []const u8) !bool {
        const first = self.peek() orelse return false;
        if (!std.mem.eql(u8, first, "--help")) return false;
        _ = self.next();
        try self.requireEnd();
        try writer.writeAll(text);
        return true;
    }

    /// Rejects any argument left after a command has parsed its grammar.
    pub fn requireEnd(self: *Args) Error!void {
        if (self.next() != null) return error.UnexpectedArgument;
    }
};
