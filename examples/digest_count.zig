//! Counts the peptides one enzyme profile produces from a FASTA file, through the `zpx` package,
//! with the digest's defaults: full specificity, no missed cleavage, any length. It prints the
//! count line of `zpx digest --format count`: records, residues, sites, peptides.
//!
//! usage: digest_count FASTA PROFILE

const std = @import("std");

const zpx = @import("zpx");

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len != 3) return error.Usage;

    var buffer: [4096]u8 = undefined;
    var stdout = std.Io.File.stdout().writer(init.io, &buffer);
    var reader = try zpx.fasta.Reader.open(init.gpa, init.io, args[1]);
    defer reader.deinit();

    _ = try zpx.digest.runReader(init.gpa, &reader, .{
        .set = .{ .profile = try zpx.rules.resolve(args[2]) },
        .format = .count,
    }, &stdout.interface);
    try stdout.interface.flush();
}
