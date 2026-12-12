# Zig library

The `zpx` executable is one client of the `zpx` Zig package. Its command modules parse arguments and read the rule and definition files a command names; `main.zig` prints the diagnostics and sets the exit status. The jobs they run (for example digest, rules, decoy, check, and space) are package modules that open their inputs and write their output, so a program can call them directly, and `space` hands each entry back as a value instead of a table row.

```mermaid
flowchart TB
    M[main.zig<br/>dispatch, exit status] --> C[the commands<br/>arguments and files]
    C --> J[the jobs<br/>digest, rules, decoy, check, space]
    C -->|direct| K
    C -->|direct| S
    J --> K[the parts<br/>rules, mods, mass, definition<br/>fasta, streams, overlap, failure]
    S[spill<br/>sorting, on disk or in memory]
    J -->|decoy, check, space| S
    E[your program] --> J
    E --> K
    E --> S
```

<p align="center"><sub><b>Figure 1.</b> The command line is one client of the package. Your program can call a whole job, or the parts a job is built from.</sub></p>

> [!NOTE]
> zpx is in early development. The API may change without notice until a release promises it.

## Add it to a build

zpx's `build.zig.zon` sets the minimum Zig version to 0.16.0 and lists no dependencies. Add zpx to the `.dependencies` field of your own `build.zig.zon`. For a package archive at a URL, `zig fetch --save=zpx URL` writes the entry with its `.url` and `.hash`; for a checkout on disk, the entry is a path, `.zpx = .{ .path = "../zpx" }`. A new project's `build.zig.zon` also needs a `.fingerprint` field: without one, `zig build` stops with `missing top-level 'fingerprint' field; suggested value: …` and prints the value to use.

Then import the module in `build.zig`, saved beside `build.zig.zon`. This file builds the two programs of the next sections, `src/digest_count.zig` and `src/space_count.zig`, with the package imported as `zpx`:

```zig
const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    const zpx = b.dependency("zpx", .{ .target = target, .optimize = optimize });
    for ([_][]const u8{ "digest_count", "space_count" }) |name| {
        const exe = b.addExecutable(.{
            .name = name,
            .root_module = b.createModule(.{
                .root_source_file = b.path(b.fmt("src/{s}.zig", .{name})),
                .target = target,
                .optimize = optimize,
            }),
        });
        exe.root_module.addImport("zpx", zpx.module("zpx"));
        b.installArtifact(exe);
    }
}
```

The package builds in Debug, ReleaseSafe, and ReleaseFast. Its build refuses ReleaseSmall: `zig build -Doptimize=ReleaseSmall` panics with `ReleaseSmall is not supported; use Debug or ReleaseFast`.

## Count a digest

`src/digest_count.zig` (the repository's copy is `examples/digest_count.zig`) reads a FASTA file and prints the count line that `zpx digest --format count` writes for the same file and profile, with the command's defaults: full specificity, no missed cleavage, and any length. The [output reference](Output-Reference#digest) lists the count fields.

```zig
const std = @import("std");
const zpx = @import("zpx");

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len != 3) return error.Usage;

    var buffer: [4096]u8 = undefined;
    var stdout = std.Io.File.stdout().writerStreaming(init.io, &buffer);
    var input = try zpx.streams.openPath(init.gpa, init.io, args[1], 0, .strict);
    defer input.deinit();

    const set = try zpx.definition.init(.{ .rule = try zpx.rules.resolve(args[2]) }, null);
    _ = try zpx.digest.runReader(init.gpa, &input.reader, &set, .count, &stdout.interface);
    try stdout.interface.flush();
}
```

- `zpx.rules.resolve` takes the name of a profile, one of the enzyme rules that `zpx rules --list` shows, such as `trypsin` ([Enzyme rules](Enzyme-Rules)).
- `zpx.streams.openPath` opens a path as a FASTA reader, or standard input for `-`; `.strict` stops at the first malformed record.
- `zpx.definition.init` makes a set definition, the settings that decide which peptides a set holds: among its fields, the rule, specificity, missed cleavages, length, a mass window (`mass`, the lowest and highest peptide mass, in nanodaltons), modifications, decoys, and identity. Fields left out take the command's defaults, except `decoys` and `identity`, which stay unset until a space applies its defaults. A refused field is named in the `Fault` given as its second argument: declare `var fault: zpx.definition.Fault = .{};` and pass `&fault`. After a refusal it holds `parent`, `key`, and `message`; for `.length = .{ .min = 0 }`, they are `length`, `min`, and `expected a positive integer`. The file form is in [Definition files](Definition-Files).

The program takes a FASTA path and a profile name. Here is a one-protein input:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

The command prints the count line, here with one field to a line:

```console
$ zpx digest example.fasta --digest trypsin --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=5
```

After `zig build` in the project, the program prints the same line for the same input and profile:

<!-- run: skip needs a Zig 0.16.0 build of src/digest_count.zig, which the transcript runner does not make -->
```console
$ zig-out/bin/digest_count example.fasta trypsin | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=5
```

## Build a search space

A program that builds a search space adds its inputs, then reads the entries. A peptidoform is a peptide with its modifications, in ProForma 2.1 notation ([Modifications and masses](Modifications-and-Masses)). `src/space_count.zig` builds the space of the same profile, using `/var/tmp` for its temporary files ([Memory and disk](Memory-and-Disk)), and prints the number of targets, the number of decoys, and the mass of the lightest entry. Decoys count as entries here; an enzyme-reverse decoy has the mass of its target, so the lightest entry is the lightest target or decoy. The defaults are those of `zpx space`: one enzyme-reverse decoy for each target peptidoform (the target's residues reversed, with its cleavage residue kept in place; see [Decoys](Decoys)). A collision is a decoy whose residues equal a target's, with I read as L.

```zig
const std = @import("std");
const zpx = @import("zpx");

pub fn main(init: std.process.Init) !void {
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    if (args.len != 3) return error.Usage;

    var scratch = zpx.spill.Scratch.init(init.gpa, init.io, .{ .disk = "/var/tmp" });
    defer scratch.deinit();
    const set = try zpx.definition.init(.{ .rule = try zpx.rules.resolve(args[2]) }, null);
    var space = try zpx.space.Space.init(init.gpa, &set, &scratch);
    defer space.deinit();
    var input = try zpx.streams.openPath(init.gpa, init.io, args[1], 0, .strict);
    defer input.deinit();
    try space.add(&input.reader, .target);

    var targets: usize = 0;
    var decoys: usize = 0;
    var lightest: ?u64 = null;
    var entries = try space.iterator();
    defer entries.deinit();
    while (try entries.next()) |entry| {
        if (entry.side == .target) targets += 1 else decoys += 1;
        lightest = if (lightest) |least| @min(least, entry.mass) else entry.mass;
    }

    var buffer: [256]u8 = undefined;
    var stdout = std.Io.File.stdout().writerStreaming(init.io, &buffer);
    try stdout.interface.print("targets={d}\tdecoys={d}\tlightest=", .{ targets, decoys });
    try zpx.mass.formatDaltons(lightest orelse 0, &stdout.interface);
    try stdout.interface.writeByte('\n');
    try stdout.interface.flush();
}
```

The command prints the same counts for the same input, with its count fields:

```console
$ zpx space example.fasta --digest trypsin --format count | tr '\t' '\n'
records=1
residues=31
occurrences=5
skipped=0
peptidoforms=5
targets=5
decoys=5
collisions=0
```

After `zig build`, the program prints the targets, the decoys, and the lightest mass:

<!-- run: skip needs a Zig 0.16.0 build of src/space_count.zig, which the transcript runner does not make -->
```console
$ zig-out/bin/space_count example.fasta trypsin | tr '\t' '\n'
targets=5
decoys=5
lightest=421.199504899
```

An entry is a value, not text. A span is a peptide's place in its protein, `[start, end)` ([Digestion](Digestion#coordinates)), and a record is a protein's number in its input, counted from 0:


| Field         | Holds                                              |
| ------------- | -------------------------------------------------- |
| `id`          | its position in the space's order                  |
| `side`        | `.target` or `.decoy`                              |
| `residues`    | the peptide's residues                             |
| `placement`   | its modifications and their positions              |
| `mass`        | its mass, in nanodaltons, as an integer            |
| `pair`        | its partner's `id`; `null` without decoys          |
| `collision`   | `true` for a decoy whose residues equal a target's, I as L |
| `occurrences` | the spans that hold it, each in a record           |

- `placement` numbers the positions of its span from 0: position 0 is the N-terminal group, `i + 1` is residue `i` (residues count from 0), and the last position, `len + 1`, is the C-terminal group, where `len` is the number of residues.
- `Definition.slotMasses(residues, &placement, out)` gives the exact mass at each of those positions, in nanodaltons, for a target or a decoy: a residue counts with the modification it carries, and a terminal group is 0 without one. They add up, with `mass.WATER`, to the peptidoform's `mass`. The sum from one end to a bond is the neutral mass of what lies on that side of it, from which an engine makes its fragment ions. A space file's definition is `reader.set`.
- `mods.writePeptidoform` writes the residues with their modifications as declared, such as `M[Oxidation]K`, and `mods.writeUnimodPeptidoform` with accessions, `M[UNIMOD:35]K`; a formula or a mass has no accession and keeps its text in both.
- `space.add` takes a reader and its role: `.target`, `.contaminant`, `.entrapment`, or `.decoy`. Contaminant and entrapment inputs are target-side, as `--contaminants` and `--entrapment` are in `zpx space`; a `.decoy` input already holds decoys, as `--decoy-input` does. See [More inputs](Decoys#more-inputs) and [Entrapment](Decoys#entrapment).
- `space.plan()` returns the build's records, residues, occurrences, and peptidoforms, and its passes, before any entry is read.
- `entries.finish()` reads the rest of the entries and returns the build's counts, among them targets, decoys, and collisions.
- Entries come in order of a key: the residue masses, the fixed modifications placed on residues, and water. The `mass` field is the full mass, so the order can differ from it. The key leaves out variable modifications and fixed modifications on a terminus: with `[Oxidation]@M` declared as variable, `M[Oxidation]K` (293.14 Da) comes before the lighter `HK` (283.16 Da). Within equal keys, targets come before decoys, then residues, then modifications by position. [The search space](Search-Space) gives the order in full.
- Where the set definition leaves `decoys` and `identity` null, the space makes enzyme-reverse decoys and reads I as L when it compares residues for collisions.
- `zpx.mass.formatDaltons` writes an integer mass in nanodaltons as daltons with nine decimals.
- The `examples/` directory holds a digest program and two space programs, one that counts a space and one that writes a space file and reads it back as an engine and a prediction stage would, each explained in its opening comment. `zig build examples` builds them and checks their output.
- `Space.holdings` gives the peptides of [each input and role](Search-Space#what-each-input-holds) once a build has counted them, when there are two inputs or more; they belong to the space. `space.run` hands a copy to `Request.holdings`, and `FileReader.holdings` counts them again from a file; the caller frees both with `Holdings.deinit`.
- `streams.Inputs` points at the list its caller holds, in the order of the roles: targets, contaminants, entrapment, decoys. `Inputs.init` refuses another order, and `Inputs.order` sorts the list first.
- `FilePeptidoforms` reads one stream for each distinct mass shift, so its memory grows with the modifications a peptidoform may carry: 13 MiB for the phosphopeptides of *E. coli* with up to 5, and 185 MiB with up to 12.
- For one row, `FileReader.peptideSources` gives the roles whose inputs hold its peptide, spellings with I and L joined under `il`; a row's own `sources` are those of its spelling. A search that accepts an entrapment peptide can ask it whether a target holds the peptide too.
- A space file the mzPithos package opened, with its kind and lineage checks, is read by passing the bytes it mapped to `space.FileReader.openMapped`; `FileReader.openPath` maps a path itself. A file of version 4, which a space past 4,294,967,295 residues or span occurrences gives, opens with `space.wide.Reader` and its iterators (`space.wide.Candidates`, `space.wide.Entries`, `space.wide.Peptidoforms`, `space.wide.Keys`), which answer as `FileReader` and its iterators do; each refuses the other's file (`error.WideSpaceFile`, `error.NarrowSpaceFile`), and code that reads both takes the reader type as a parameter.

## The modules

`src/root.zig` lists what the package exports.

- **Reading**
  - `fasta`: the protein reader, strict or lenient, and the record writer; the roles inputs are declared with; the alphabet, residue sets, and I read as L.
  - `streams`: a job's inputs in reading order, and opening one as a reader, standard input included; mapping a file read-only; an output written under a temporary name that replaces a regular file or a new path when the job succeeds.
- **Rules and digestion**
  - `rules`: the profile catalog, custom rules, rule files, and a protein's cleavage sites; the bonds that exactly one of two rules cuts; and the `rules` job: the catalog listing and the explanation of one rule.
  - `digest`: the spans of a protein under a digest's limits, and the digest job.
  - `definition`: the set definition, its validation, definition files, and the mass at each position of a peptidoform.
- **Modifications and masses**
  - `mass`: exact masses as integers of nanodaltons.
  - `mods`: modifications, placement, and peptidoforms; the Unimod table, looked up by name or by accession, with `mods.MassMatches` for the records near a mass shift; and the `mods` job: the table as TSV, the explanation of one modification, and the mass search.
- **Decoys**
  - `decoy`: the decoy transforms, as pure functions; the named pseudo-random generators; and the decoy job.
- **Whole-database jobs**
  - `overlap`: when two peptides are one, and their canonical order; what the decoy and check reports compare across a whole job.
  - `check`: the check job.
  - `space`: the search space, and its file. `FileWriter` writes it during the build; `FileReader` maps it and answers mass windows, peptides, occurrences, proteins, and decoys; `FileCandidates` gives an engine's window of peptides, each with its decoy; `FileEntries` reads it back as the table's entries, each form with its rank; `FilePeptidoforms` gives the peptidoforms of a mass range in ascending mass, each named by its row, rank, and decoy flag, and `FileReader.parts` splits the masses into ranges of equal work; `FileKeys` resolves one key to its peptidoform, and a record gives its description and gene name.
  - `mzpithos`: the mzPithos file frame, version 0: a file written section by section, opened with its header, table, and placement checks, and `verify` to check every section's bytes.
  - `spill`: sorting, spooling, and grouping, with runs in a scratch directory or in memory.
- **Failures**
  - `failure`: every failure a job can end with, as a code, a fault, and a text; and the `Failure` a job fills where it stops, which `write` prints as the command line does.

`zpx.version` is the package's version, a `std.SemanticVersion`.

## How the library behaves

- **Files open where a job names them.** `streams.openPath` and `streams.open` open a FASTA input by path, and `-` is standard input. `check` and `decoy` also open input files themselves: `check` to read them, `decoy` to add up their sizes. The command line reads rule and definition files, and `definition.parse` takes their bytes.
- **Scratch is a directory you name.** `spill.Scratch` with `.disk` writes its runs to a directory it creates inside the parent you give; with `.memory` it keeps them in memory. `deinit` deletes the runs and the directory.
- **Jobs take an allocator.** `streams.openPath`, `digest.runReader`, and `space.Space.init` each take one. A record borrows its reader's buffer until the next call to `next`. An entry's `residues` and `occurrences` borrow the iterator's buffers, so copy what must outlive the next call to `next`.
- **A failure names where it happened.** A strict read stops at the first malformed record with an error value, such as `InvalidSequenceByte`. `streams.openPath` returns an `Opened`, whose `failure()` method gives an optional `failure.Failure`, null when the reader has no failure. A failure has the path, position, and byte: for a FASTA file whose fourth line is `MS1GK`, its path, line 4, column 3, byte 49, the `1`. A refused definition field is named in its `Fault` by `parent` and `key`, such as `length` and `min`.
- **One thread.** The library starts none.
- **Input is untrusted.** `zig build test` runs the protein reader, the argument parser, the modification declarations, the rule and definition file parsers, and the search space each on a corpus and then on seeded mutations of it: 2,000 mutations by default.
