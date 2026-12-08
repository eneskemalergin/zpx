//! Writes the search space of one enzyme profile into a `zpx.space` file in memory through the
//! `zpx` package, with the defaults of `zpx space`, then reads it back as the stages after it do:
//! the file's peptides, the candidates of the lightest peptide's mass window as an engine sees
//! them, each target with its decoy, and the lightest peptidoforms with the keys later files name
//! them by and the mass at each of their positions, which add up to the fragments a search compares
//! with a spectrum. A file on disk opens the same way from its mapped bytes (`FileReader.openPath`,
//! or the bytes the mzPithos package mapped).
//!
//! usage: space_file FASTA PROFILE

const std = @import("std");

const zpx = @import("zpx");

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len != 3) return error.Usage;

    var scratch = zpx.spill.Scratch.init(init.gpa, init.io, .memory);
    defer scratch.deinit();
    var set = try zpx.definition.init(.{ .rule = try zpx.rules.resolve(args[2]) }, null);
    try set.fill(zpx.space.DEFAULT_DECOYS, zpx.space.DEFAULT_IDENTITY);
    var space = try zpx.space.Space.init(init.gpa, &set, &scratch);
    defer space.deinit();
    var bytes: zpx.mzpithos.Bytes = .empty;
    defer bytes.deinit(init.gpa);
    var file = try zpx.space.FileWriter.init(init.gpa, .{ .memory = &bytes }, &scratch, &set);
    defer file.deinit();
    space.file = &file;
    const inputs = try zpx.streams.Inputs.init(&.{.{ .path = args[1], .role = .target }});
    var failure: zpx.failure.Failure = .{};
    var input = try zpx.streams.openHashed(init.gpa, init.io, &inputs, 0, &failure);
    defer input.deinit();
    try space.add(&input.reader, .target);
    try file.input(.target, input.contentHash() orelse return error.Unhashed);
    _ = try space.writeFile(&file);

    var diagnostic: zpx.mzpithos.Diagnostic = .{};
    var reader = try zpx.space.FileReader.open(init.gpa, bytes.items, &diagnostic);
    defer reader.deinit();
    var buffer: [1024]u8 = undefined;
    var stdout = std.Io.File.stdout().writerStreaming(init.io, &buffer);
    const out = &stdout.interface;
    try out.print("peptides={d}\n", .{reader.rowCount()});

    const lightest = (reader.massRange() orelse return).low;
    const decoys = try init.gpa.alloc(u8, reader.decoyBound());
    defer init.gpa.free(decoys);
    var candidates = zpx.space.FileCandidates.init(&reader, lightest, lightest + zpx.mass.PER_DALTON, decoys);
    while (try candidates.next()) |candidate| {
        try out.print("candidate\t{s}\t{s}\tmissed={d}\n", .{ candidate.residues, if (candidate.decoy) "decoy" else "target", reader.rowMissed(candidate.row) });
    }

    var forms = try zpx.space.FilePeptidoforms.init(init.gpa, init.io, &reader, 0, std.math.maxInt(u64));
    defer forms.deinit();
    const slots = try init.gpa.alloc(zpx.mass.Delta, reader.decoyBound() + 2);
    defer init.gpa.free(slots);
    for (0..4) |_| {
        const form = (try forms.next()) orelse break;
        const key = form.key();
        try out.print("peptidoform\t{d}/{d}/{d}\t{s}\t", .{ key.row, key.rank, @intFromBool(key.decoy), form.residues });
        try zpx.mass.formatDaltons(form.mass, out);
        for (reader.set.slotMasses(form.residues, &form.placement, slots)) |slot| {
            try out.writeByte('\t');
            try zpx.mass.formatDelta(slot, out);
        }
        try out.writeByte('\n');
    }
    try out.flush();
}
