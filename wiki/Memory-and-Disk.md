# Memory and disk

A zpx job's memory is bounded by constants, not by the size of the database. Swiss-Prot is 18 times the human proteome, and the largest job, the search space, peaks at 34 MiB on it against 23 MiB on human. When a job's answer needs more than its memory holds, the excess goes to scratch disk and comes back sorted, and the output is the same either way.

I built it this way because database preparation runs beside other things: a search, a pipeline of forty samples. A job whose memory is known before it starts needs no watching.

## Peak memory by job

Peak resident memory of the release build, on the human proteome (11.5 million residues) and on whole Swiss-Prot (209 million), measured with GNU `time` by the `memory` stage of `validation/run.sh --full`:

| Job                           | Human    | Swiss-Prot | Stated limit |
| ----------------------------- | -------- | ---------- | ------------ |
| `digest`, rows or count       | 1.6 MiB  | 1.6 MiB    | one protein  |
| `digest --format forms`       | 2.1 MiB  | 2.1 MiB    | one protein  |
| `decoy`, any method           | 1.6 MiB  | 1.6 MiB    | one protein  |
| `decoy --entrapment-copies 1` | 23.6 MiB | 52.8 MiB   | 55 MiB       |
| `check`                       | 2.9 MiB  | 4.8 MiB    | 6 MiB        |
| `check --definition`          | 15.4 MiB | 19.4 MiB   | 24 MiB       |
| `space`                       | 22.6 MiB | 34.1 MiB   | 40 MB        |

- The settings are trypsin, 2 missed cleavages, lengths 7 to 50, carbamidomethyl fixed on C, and oxidation variable on M, at most 2 per form.
- The limit is what each command's `--help` states, and that stage fails a job that passes it.
- The benchmark reports measure the same jobs with their own harness and settings, and read a little lower: 1.2 MiB for `digest` on human, for example.
- There is no `--memory` option.

## Two kinds of job

**Streaming jobs** hold one protein at a time: `digest`, `rules --compare`, and `decoy` without entrapment or an overlap report. Their memory is the longest protein plus fixed buffers, and they write nothing to disk.

**Whole-database jobs** have an answer that depends on every record at once: which identifiers repeat, which peptides are distinct, which decoys equal a target. They are `check`, `space`, and `decoy` with `--entrapment-copies` or `--overlap`. These keep a fixed amount in memory and put the rest on scratch disk.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/scratch-sort-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/scratch-sort-light.png">
    <img alt="Records arrive in any order. Each time a 16 MiB buffer fills, it is sorted and written to scratch disk as one run. The runs are then merged, up to 512 at once, into output identical to what sorting everything in memory would give." src="assets/scratch-sort-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Sorting more than fits in memory. A full buffer is sorted and written to scratch as a run; the runs are merged back. Records that fit one buffer never leave memory, and then no scratch directory is made at all.</sub></p>

## Where scratch goes

- A job makes one directory under `$TMPDIR`, or under `/var/tmp` when `TMPDIR` is unset, and removes it when it ends, whether it succeeds or fails.
- A job that is killed cannot clean up ([Errors and exit codes](Errors-and-Exit-Codes#a-scratch-directory-was-left-behind)).
- Scratch is read and written at disk speed. Use a fast local disk, not a network mount.

```bash
TMPDIR=/fast/scratch zpx space human.fasta --definition peptides.json > space.tsv
```

## How much scratch

| Job                         | Fully tryptic                              | Semi-specific |
| --------------------------- | ------------------------------------------ | ------------- |
| `space`                     | about 8 bytes per residue                  | about 150     |
| `check --definition`        | about 6 bytes per residue                  | about 55      |
| `decoy --overlap`           | about 13 bytes per residue                 | about 110     |
| `decoy --entrapment-copies` | about 2 to 2.6 bytes per residue | the same   |

- The figures are for trypsin with 2 missed cleavages and lengths 7 to 50.
- `space` also spools the proteins themselves, about 1.1 bytes per residue, and writes at most 2 GiB in any one pass.
- `check` without `--definition` sorts one 16-byte entry per identifier and per sequence.
- `decoy --overlap` writes twice what `check --definition` does, since the decoys double the peptides.
- Entrapment writes about 1 byte per target-side residue, and 1 to 1.6 more per target residue for each copy; the table's figure is for one copy.

## Keeping it in memory

`--in-memory` keeps the scratch data in memory instead. It uses as much memory as the disk it saves, so it is for a machine whose scratch disk is slow or small, or for a small database. The output does not change.

```bash
zpx space example.fasta --digest trypsin --in-memory
```

## Where memory can exceed the constant

Two cases:

- **One very common peptide mass, in `space`.** The space is built in slices of peptide mass, each within 16 MiB. A single exact mass that occurs more often than a slice holds gets a slice of its own. With no length bound on Swiss-Prot, the single residue K occurs 1.5 million times and takes about 90 MB. Bound `--length` and it does not arise.
- **The longest protein.** Every job holds its current protein, so a single enormous record adds its own length.

> [!NOTE]
> zpx is single-threaded, and that will not change. Pipelines already run many files at once, one process per file; threads inside a tool would compete with that instead of adding to it. One thread also keeps the output order, and the memory, exactly predictable.
