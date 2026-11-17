//! Builds the search space of one enzyme profile through the `zpx` package, as an engine would,
//! with the defaults of `zpx space`: full specificity, no missed cleavage, no modifications,
//! enzyme-reverse decoys, and I read as L for collisions. It prints the targets, the decoys, and
//! the lightest entry's mass; an engine would read each entry's peptidoform and occurrences too.
//!
//! usage: space_count FASTA PROFILE

const std = @import("std");

const zpx = @import("zpx");

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len != 3) return error.Usage;

    // The proteins and the slices each pass serves after its first go to a scratch directory
    // under /var/tmp, removed with the scratch; an engine passes its own.
    var scratch = zpx.spill.Scratch.init(init.gpa, init.io, .{ .disk = "/var/tmp" });
    defer scratch.deinit();
    const set = try zpx.definition.init(.{ .rule = try zpx.rules.resolve(args[2]) }, null);
    var space = try zpx.space.Space.init(init.gpa, &set, &scratch);
    defer space.deinit();
    var input = try zpx.inputs.openPath(init.gpa, init.io, args[1], 0, .strict);
    defer input.deinit();
    try space.add(&input.reader, .target);

    // Entries come in peptide-mass order; each decoy follows the targets of its mass.
    var targets: usize = 0;
    var decoys: usize = 0;
    var lightest: ?u64 = null;
    var entries = try space.iterator();
    defer entries.deinit();
    while (try entries.next()) |entry| {
        if (entry.role == .target) targets += 1 else decoys += 1;
        lightest = lightest orelse entry.mass;
    }

    // Streaming writes go where the file's offset stands, after what a shell already wrote there.
    var buffer: [256]u8 = undefined;
    var stdout = std.Io.File.stdout().writerStreaming(init.io, &buffer);
    try stdout.interface.print("targets={d}\tdecoys={d}\tlightest=", .{ targets, decoys });
    try zpx.mass.formatDaltons(lightest orelse 0, &stdout.interface);
    try stdout.interface.writeByte('\n');
    try stdout.interface.flush();
}
