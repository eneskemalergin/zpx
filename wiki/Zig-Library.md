# Zig library

Everything the `zpx` executable does is a call into the `zpx` Zig package. The command line parses arguments, opens files, and prints errors; nothing else lives only there. A search engine can digest, place modifications, make decoys, and build its search space in-process, reading entries as values instead of parsing a table.

```mermaid
flowchart LR
    M[main.zig<br/>dispatch, exit status] --> C[the commands<br/>arguments and files]
    C --> J[the jobs<br/>digest, decoy, check, space]
    J --> K[the parts<br/>rules, cleavage, mods, mass,<br/>fasta, identity, transform]
    J --> S[spill<br/>sorting on scratch]
    E[your program] --> J
    E --> K
```

<p align="center"><sub><b>Figure 1.</b> The command line is one client of the package. Your program can call a whole job, or the parts a job is built from.</sub></p>

> [!NOTE]
> zpx is in early development. The API may change without notice until a release promises it.

## Add it to a build

zpx needs Zig 0.16.0 and has no dependencies. Add it to your `build.zig.zon` with `zig fetch --save` and the repository's URL, then import its module in `build.zig`:

```zig
const zpx = b.dependency("zpx", .{ .target = target, .optimize = optimize });
exe.root_module.addImport("zpx", zpx.module("zpx"));
```

zpx builds in Debug and ReleaseFast. Its build refuses ReleaseSmall.

## Count a digest

A whole job in one call: read a FASTA file and write what `zpx digest --format count` writes.

```zig
const std = @import("std");
const zpx = @import("zpx");

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len != 3) return error.Usage;

    var buffer: [4096]u8 = undefined;
    var stdout = std.Io.File.stdout().writerStreaming(init.io, &buffer);
    var input = try zpx.inputs.openPath(init.gpa, init.io, args[1], 0, .strict);
    defer input.deinit();

    _ = try zpx.digest.runReader(init.gpa, &input.reader, .{
        .set = .{ .profile = try zpx.rules.resolve(args[2]) },
        .format = .count,
    }, &stdout.interface);
    try stdout.interface.flush();
}
```

- `zpx.rules.resolve` turns a profile name into a rule.
- `zpx.inputs.openPath` opens a file as a FASTA reader; `.strict` stops at the first malformed record.
- `.set` holds the rule and every digestion setting, with the same defaults as the command line.

## Build a search space

The engine's use: add inputs, then read entries in order of mass.

```zig
var scratch = zpx.spill.Scratch.init(init.gpa, init.io, .{ .disk = "/var/tmp" });
defer scratch.deinit();
var space = try zpx.space.Space.init(init.gpa, .{ .set = .{ .profile = try zpx.rules.resolve("trypsin") } }, &scratch);
defer space.deinit();

var input = try zpx.inputs.openPath(init.gpa, init.io, path, 0, .strict);
defer input.deinit();
try space.add(&input.reader, .target);

var entries = try space.iterator();
defer entries.deinit();
while (try entries.next()) |entry| {
    // entry.role, entry.residues, entry.mass, entry.pair, entry.collision, entry.occurrences
}
```

An entry is a value, not text:

| Field         | Holds                                                      |
| ------------- | ---------------------------------------------------------- |
| `id`          | its position in the space's order                          |
| `role`        | `.target` or `.decoy`                                      |
| `residues`    | the peptide's residues                                     |
| `placement`   | its modifications, by slot                                 |
| `mass`        | its mass, in nanodaltons, as an integer                    |
| `pair`        | the `id` of its decoy or its target; `null` without decoys |
| `collision`   | for a decoy: whether its residues equal a target's         |
| `occurrences` | the proteins and positions that hold it                    |

- `space.add` takes a reader and its role: `.target`, `.contaminant`, `.entrapment`, or `.decoy`.
- `space.plan()` returns the counts before anything is built.
- `zpx.mass.formatDaltons` writes an integer mass as daltons with nine decimals.

Both programs are in the repository's `examples/` directory, and `zig build test` builds and runs them.

## The modules

`src/root.zig` lists what the package exports.

- **Reading**
  - `fasta`: the protein reader, strict or lenient, and the record writer.
  - `inputs`: a job's inputs with their roles, and opening one as a reader.
  - `residue`: the alphabet, residue sets, and I read as L.
- **Rules and digestion**
  - `rules`: the profile catalog, custom rules, and rule files.
  - `cleavage`: cleavage sites, and the spans of a protein under a digest's limits.
  - `digest`: the digest job.
  - `compare`: the bonds where two rules differ.
  - `definition`: definition files.
- **Modifications and masses**
  - `mass`: exact masses as integers of nanodaltons, formulas, and their text.
  - `mods`: modifications, placement, peptidoforms, and the Unimod table.
- **Decoys**
  - `transform`: the decoy transforms, as pure functions.
  - `random`: the named generators that shuffles use.
  - `decoy`: the decoy job.
- **Whole-database jobs**
  - `identity`: when two peptides are one, and their canonical order.
  - `overlap`: peptide and duplicate comparison across a whole job.
  - `check`: the check job.
  - `space`: the search space.
  - `spill`: sorting and grouping in fixed memory, on scratch or in memory.

`zpx.version` is the package's version, a `std.SemanticVersion`.

## How the library behaves

- **It does no I/O of its own beyond what you hand it.** Modules take readers, writers, and slices. Only `inputs` opens an input file, and only `spill` writes scratch, in the place you give it.
- **You own the memory.** Every call that allocates takes an allocator. A record borrows its reader's buffer until the next read; an entry borrows its iterator until the next entry.
- **Errors are named.** A failure is an error value, with a `Failure` saying which input, line, and column it happened at.
- **One thread.** The library starts none.
- **Input is untrusted.** Lengths, counts, and offsets are checked before use, and the parsers are fuzzed.
