//! Counts the spans one enzyme profile produces from a FASTA file, through the `zpx` package,
//! with the digest's defaults: full specificity, no missed cleavage, any length. It prints the
//! count line of `zpx digest --format count`: records, residues, sites, occurrences.
//!
//! usage: digest_count FASTA PROFILE

const std = @import("std");

const zpx = @import("zpx");

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len != 3) return error.Usage;

    // Streaming writes go where the file's offset stands, after what a shell already wrote there.
    var buffer: [4096]u8 = undefined;
    var stdout = std.Io.File.stdout().writerStreaming(init.io, &buffer);
    var input = try zpx.inputs.openPath(init.gpa, init.io, args[1], 0, .strict);
    defer input.deinit();

    // Every setting but the rule takes its default: full specificity, no missed cleavage, any length.
    const set = try zpx.definition.init(.{ .rule = try zpx.rules.resolve(args[2]) }, null);
    _ = try zpx.digest.runReader(init.gpa, &input.reader, &set, .count, &stdout.interface);
    try stdout.interface.flush();
}
