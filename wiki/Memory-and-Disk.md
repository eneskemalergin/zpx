# Memory and disk

A zpx job keeps some of its data in memory. What outgrows its buffers goes to scratch, a directory the job makes under `$TMPDIR` ([Where scratch goes](#where-scratch-goes)), and comes back sorted. The output does not depend on the buffer size or on where the data sat. `space`, the command that builds a [search space](Search-Space), peaks at 17.3 to 17.9 MiB on the human proteome (11.5 million residues) and at 24.3 MiB on whole Swiss-Prot (209 million residues, 18 times as many), with zpx 0.3.0, ReleaseFast. The longest protein, a [crowded peptide mass](#a-crowded-peptide-mass) in `space`, and [`--in-memory`](#keeping-it-in-memory), which keeps scratch in memory, raise a peak further.

## Peak memory by job

Peak resident memory of one run per job on the human proteome (11.5 million residues in 20,652 records), with zpx 0.3.0, ReleaseFast. Each figure is the result of three runs; repeated runs differ by up to 0.5 MiB. `space` writes its table (the default `--format tsv`), and `decoy` writes its FASTA. GNU `time` reports the peak in KiB (`%M`), and the tables give MiB. The memory stage is `validation/memory.sh`, which the repository's test script `validation/run.sh` runs; it measures the same way and checks each row against its limit. That script also runs on whole Swiss-Prot.

| Job                                        | Settings                         | Human (MiB)  | Limit (MiB) | Limit from      |
| ------------------------------------------ | -------------------------------- | ------------ | ----------- | --------------- |
| `digest`                                   | trypsin, 2 missed, 7 to 50       | 1.6          | 8           | memory stage    |
| `digest --format count --specificity semi` | trypsin, semi, 2 missed, 7 to 50 | 1.3          | 8           | memory stage    |
| `digest --format forms`                    | the definition below             | 1.8 to 2.1   | 8           | memory stage    |
| `decoy`                                    | reverse, no rule                 | 1.3          | 8           | memory stage    |
| `decoy --overlap`                          | the definition below             | 15.8 to 15.9 | 40          | `decoy --help`  |
| `decoy --entrapment-copies 1`              | trypsin                          | 15.6         | 55          | `decoy --help`  |
| `check`                                    | no rule                          | 2.3 to 2.6   | 6           | `check --help`  |
| `check --definition`                       | the definition below             | 14.6 to 15.0 | 24          | `check --help`  |
| `space`                                    | the definition below             | 17.4 to 17.9 | 40          | `space --help`  |

The rows that say "the definition below" use this set definition, which `--definition` reads. [Definition files](Definition-Files) explains its fields.

```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "missed": 2, "length": {"min": 7, "max": 50},
 "fixed": ["[Carbamidomethyl]@C"], "variable": ["[Oxidation]@M"], "max_variable": 2}
```

- The limit is the figure `--help` states for the job. `digest`, and `decoy` without `--entrapment-copies` or `--overlap`, state none, so the memory stage uses 8 MiB for them. `space --help` says 40 MiB, the limit the stage compares with. The stage fails a job whose peak is over its limit.
- The figures `--help` states name no input, and a long protein goes past them ([The longest protein](#the-longest-protein)).
- `decoy --entrapment-copies N` writes N shuffled copies of each target protein after it. Each piece between cleavage sites is shuffled among letters the rule treats alike. A piece of five or more residues that equals a target piece is shuffled again, up to 20 draws in all, and otherwise kept as the target's, so a copy can keep some pieces unchanged ([Decoys](Decoys#entrapment) explains entrapment). `decoy --overlap` adds a peptide section to its report: the distinct peptides on each side, and how many the two sides share ([The report](Decoys#the-report)). The row writes its report.
- On whole Swiss-Prot, `space` with `validation/definition.json`, the definition below, peaks at 24.3 MiB writing its table, and at 18.3 MiB with `--format count`, one run each. The other rows are not given for whole Swiss-Prot.
- `space --format mzpithos` with the same definition peaks at 19.1 to 19.3 MiB on the human proteome, against 16.0 to 16.2 MiB with `--format count`, and at 22.7 MiB on whole Swiss-Prot, against 18.3 MiB. The file's buffers come to about 2.3 MiB, which the help rounds up to 2.5 MiB, and 5 bytes a protein, kept in arrays that grow by half again as they fill, so up to 8 bytes a protein, as the help says; Swiss-Prot has 575,748 proteins. Its file is 58.6 MB for the human proteome and 991.8 MB for Swiss-Prot ([Save it as a file](Search-Space#save-it-as-a-file)).
- On the human proteome, the largest row is `space` at 17.4 to 17.9 MiB, then `decoy --overlap` at 15.8 to 15.9 MiB.

## Two kinds of job

**Streaming jobs** hold one protein at a time: `digest`, `rules --compare`, and `decoy` without `--entrapment-copies` or `--overlap`. On the human proteome, each ran to the end with a `TMPDIR` that does not exist, so none of them needed scratch. Their peak grows with the longest protein.

**Whole-database jobs** have an answer that depends on every record at once: which identifiers repeat, which peptides are distinct, which decoys equal a target. They are `check`, `space`, and `decoy` with `--entrapment-copies` or `--overlap`. They sort in fixed-size buffers and put what does not fit on scratch. The longest record is still held whole while it is read, so their peaks grow with it too.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/scratch-sort-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/scratch-sort-light.png">
    <img alt="Records arrive in any order. Each time a 16 MiB buffer fills, it is sorted and written to scratch disk as one run. The runs are then merged, up to 512 at once, into output identical to what sorting everything in memory would give." src="assets/scratch-sort-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Sorting more than fits in memory, in the sorter that decoy uses for entrapment pieces. Each full 16 MiB buffer is sorted and written to scratch as a run (one sorted piece), and up to 512 runs are merged back. Records that fit in one buffer stay in memory. <code>check</code> sorts in 1 MiB runs merged 64 at a time, and <code>space</code> keeps its proteins in 128 KiB buffers; the figure shows neither.</sub></p>

## Where scratch goes

- A job makes one directory under `$TMPDIR`, or under `/var/tmp` when `TMPDIR` is unset or empty, and removes it when the job ends. A job that fails while writing its output removes it too; a test with the output on a full device confirmed this.
- A job stopped by Ctrl-C or `kill` removes it as well. Only `kill -9` leaves it behind ([Errors and exit codes](Errors-and-Exit-Codes#systemscratch)).
- The help says scratch is read and written at disk speed, and to use a fast SSD.

A job uses scratch only when its data does not fit in its buffers. The table gives each buffer and the first input that needs scratch, measured with `TMPDIR` set to a directory that does not exist, so that the job fails when it needs scratch:

| Job                                   | Buffer                                    | Scratch starts at                                    |
| ------------------------------------- | ----------------------------------------- | ---------------------------------------------------- |
| `space`, proteins                     | 128 KiB, for all proteins                 | 131,068 residues in one protein                      |
| `space`, identifiers                  | 128 KiB, for all identifiers              | 131,062 letters in one identifier                    |
| `check`, standard input or a pipe     | 64 KiB, a copy of the input               | 65,537 bytes                                         |
| `decoy`, stdin or a pipe read twice   | 64 KiB, a copy of the input               | 65,537 bytes                                         |
| `check`, a file                       | 65,536 pairs of identifier and sequence   | 32,769 records with no repeats                       |
| `check`, a repeated sequence          | the same pairs                            | 27,236 records of one sequence, short identifiers    |
| `check --definition`                  | a 16 MiB table of distinct peptides       | 727,345 bytes of a human FASTA prefix                |
| `decoy --overlap`                     | a 16 MiB table of distinct peptides       | between 358,750 and 359,375 bytes of a human prefix  |
| `decoy --entrapment-copies`           | 128 KiB, for the target proteins         | between 156,339 and 157,507 bytes of a human prefix  |

A prefix is the first N bytes of the file, made with `head -c N`.

- `space` keeps all its proteins in one store, so its 128 KiB fills across proteins: a 155,000-byte prefix of the human proteome stays in memory, and a 156,875-byte prefix needs scratch.
- `check` counts repeated identifiers and sequences in a second read. The first read collects a hash of each; the second reads again only the records whose hash another record shares, so the counts are exact and a hash collision costs time, not a count. Records that share a sequence reach the scratch limit sooner, since the second read sorts each sequence with its identifier: with identifiers of 6 bytes (`P0xxxx` to `P27235`) on one 15-residue sequence, 27,236 records need scratch and 27,235 do not, and with identifiers of 39 bytes, 19,066 records need it. Longer identifiers or sequences need scratch sooner. A repeated identifier also spills: 40,000 records that share one identifier need scratch, and 32,000 do not.
- `check --definition` and `decoy --overlap` count peptides in the same table. `decoy` digests its decoys too, so its table fills sooner on the same input.
- The example below is 31 residues, far below every threshold here. Nothing spills, so a `TMPDIR` that does not exist does not stop it:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```console
$ mkdir scratch
$ TMPDIR=$PWD/scratch zpx space example.fasta --digest trypsin --format count | tr '\t' '\n'
records=1
residues=31
occurrences=5
skipped=0
peptidoforms=5
targets=5
decoys=5
collisions=0
$ ls -A scratch
$ TMPDIR=$PWD/missing zpx space example.fasta --digest trypsin --format count > /dev/null; echo $?
0
```

On the human proteome, `space --definition` with a `TMPDIR` that does not exist stops with status 1 and the `system.scratch` code, because its proteins do not fit in the 128 KiB buffer.

## How much scratch

Bytes written to scratch per residue of the human proteome (11,456,418 residues). The count adds the bytes of the `writev` and `pwritev` calls under the scratch directory, traced with `strace`. The settings are trypsin with 2 missed cleavages, lengths 7 to 50, and no modifications; the semi-specific column changes only the specificity; the entrapment row has one copy.

| Job                         | Fully tryptic | Semi-specific |
| --------------------------- | ------------- | ------------- |
| `space`                     | 9.2           | 160           |
| `space --format count`      | 2.8           | 32            |
| `space --format mzpithos`   | 3.3           | 38            |
| `check --definition`        | 6.4           | 118           |
| `decoy --overlap`           | 14.9          | 467           |
| `decoy --entrapment-copies` | 2.0           | n/a           |

- Scratch is about the bytes per residue times the residues of the input. `space` on the human proteome writes about 106 MB. `decoy --overlap` with semi-specific peptides wrote 5.35 GB.
- The help gives 9 and 160 for `space` (`space --help`), 6.4 and 118 for `check` (`check --help`), and 15 and 470 for the peptide part of `decoy --overlap`, plus about 2.4 bytes per residue for its duplicate counts (`decoy --help`). Only the `space` help names its settings. The figures above are the ones measured here.
- The help gives about 1 byte per target-side residue, and 1 to 1.6 bytes per residue for each entrapment copy. The measured 2.0 is for one copy.
- `space` builds its table in slices, up to 1,024 of them from one pass over the proteins; the constant is in `space.zig`.
- `space --format count` and `--format mzpithos` build most spaces without slices ([Search space](Search-Space#memory)). They write 8 bytes for each occurrence of a peptide, all in one pass, so their scratch follows the number of occurrences, which `--format plan` gives. With no enzyme, that is 1.25 GB for the human proteome at lengths 12 to 25, and about 4.8 GB at 8 to 63.

## Keeping it in memory

`--in-memory` keeps the scratch data in memory instead, on `decoy`, `check`, and `space`. The help says to use it only where the scratch disk is slow or small. Its effect on the peak, in MiB, on the human proteome and on E. coli (1.35 million residues in 4,403 records). Each figure is three runs; the runs differ by at most 0.8 MiB:

| Job                           | Human, scratch | Human, in memory | E. coli, scratch | E. coli, in memory |
| ----------------------------- | -------------- | ---------------- | ---------------- | ------------------ |
| `space`                       | 17.3 to 17.8   | 37.8 to 38.6     | 15.3             | 7.8 to 8.3         |
| `decoy --overlap`             | 15.7 to 15.9   | 170.5 to 170.8   | 16.3 to 16.5     | 25.5 to 25.6       |
| `decoy --entrapment-copies 1` | 15.6           | 31.0 to 31.1     | 8.1 to 8.3       | 8.3                |
| `check --definition`          | 15.3           | 76.3 to 76.4     | 15.4 to 15.5     | 18.4 to 18.7       |
| `check`                       | 2.6            | 2.1 to 2.6       | 1.5 to 1.6       | 1.6                |

- For `space`, the help says `--in-memory` holds the proteins at one byte per residue, their identifiers, and 16 bytes per record. On the human proteome the peak rises by about 20 MiB, against 10.9 MiB of residues.
- On the human proteome, the peak of `decoy --overlap` rises by about 155 MiB, about 14 bytes per residue, and that of `check --definition` by about 61 MiB, about 6 bytes per residue.
- On E. coli, `space` peaks lower in memory, at most 8.3 against 15.3 MiB, so the effect depends on the input. Plain `check` does not change.
- The output does not change. The two runs below print the same count line:

```console
$ zpx space example.fasta --digest trypsin --format count > plain.txt
$ zpx space example.fasta --digest trypsin --format count --in-memory > memory.txt
$ cmp plain.txt memory.txt; echo $?
0
```

## Where memory can exceed the constant

Three things raise a peak above the limits in the table, which this page calls the constant: a long protein, long identifiers in the table of `space`, and `--in-memory`. A peptide mass that occurs very often does not.

### The longest protein

The peak of every job measured here grows with the longest protein of its input. Each row compares ten proteins of 1 million residues with one protein of 10 million. Both inputs hold 10 million residues drawn from the 20 standard letters with a seed of 1. The generator below writes them, one line per protein unless a width is given:

```python
import random, sys
# usage: python3 -I make_proteins.py OUT COUNT RESIDUES [WIDTH]
out, count, residues = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
width = int(sys.argv[4]) if len(sys.argv) > 4 else 0
rng = random.Random(1)
letters = "ACDEFGHIKLMNPQRSTVWY"
with open(out, "w") as f:
    for i in range(count):
        seq = "".join(rng.choice(letters) for _ in range(residues))
        f.write(f">synthetic{i}\n")
        if width:
            for j in range(0, len(seq), width):
                f.write(seq[j:j + width] + "\n")
        else:
            f.write(seq + "\n")
```

| Job                                        | Settings                         | 10 proteins of 1 M (MiB) | 1 protein of 10 M (MiB) | Bytes per residue |
| ------------------------------------------ | -------------------------------- | ------------------------ | ----------------------- | ----------------- |
| `digest --format count --specificity semi` | trypsin, semi, 2 missed, 7 to 50 | about 3                  | about 18                | about 2           |
| `digest --format forms`                    | the definition below             | about 19                 | about 175               | about 18          |
| `decoy`                                    | reverse, no rule                 | about 3                  | about 20                | about 2           |
| `check`                                    | no rule                          | about 2                  | about 11                | about 1           |
| `check --definition`                       | the definition below             | about 17                 | about 32                | about 2           |
| `decoy --overlap`                          | the definition below             | about 18                 | about 43                | about 3           |
| `decoy --entrapment-copies 1`              | trypsin                          | about 19                 | about 78                | about 7           |
| `space`                                    | the definition below             | about 20                 | about 104               | about 10          |

- The inputs have one line per protein, as the generator writes them by default. Bytes per residue is the extra peak, in bytes, divided by the 9 million extra residues.
- The line layout does not change the cost: the 10-million-residue protein wrapped at 60 columns (`make_proteins.py ... 60`) peaks as it does on one line, at about 18 MiB for `digest --format count, semi` and at about 11 MiB for `check`.
- One protein of 10 million residues goes past the figures `--help` states: `decoy --entrapment-copies 1` peaks at about 78 MiB against its 55 MiB, and `space` at about 104 MiB against 40 MiB.
- A long header costs the same way: a record whose header is 50 MB takes `check` to about 96 MiB, about 2 bytes per header byte.
- With no length maximum, `check --definition` and `decoy --overlap` count peptides by length up to the longest one counted, 8 bytes per residue of it on each side. One protein of 10 million residues with no K or R, under trypsin with lengths from 1 and no maximum, takes `check --definition` to about 87 MiB and `decoy --overlap`, which counts its decoys too, to about 184 MiB.

### Long identifiers

The table names the first protein of each row, so `space` holds the identifiers of the proteins in a slice, the range of peptide masses it builds at a time. A slice can draw on every protein of the input. 50,000 proteins of 60 residues, each with an identifier of 1,000 characters, peak at about 63 MiB when the table is written without an enzyme at lengths 8 to 12. `--format count` peaks at about 13 MiB on them and `--format mzpithos` at about 15 MiB, because neither holds identifiers.

### Many peptides of one mass

A slice holds at most 12 MiB, and one exact mass can need more. Low-complexity sequence repeats a peptide very often, and residues that weigh the same give different peptides one mass: I and L, or N and two G. `space` sorts such a mass on scratch and builds it one peptide at a time. It does the same with a mass whose peptides and [modified forms](Modifications-and-Masses) would take more than 8 MiB beside their slice. The peak then stays under the constant, and the mass costs scratch disk and time instead:

| Input                               | Settings                       | Peak (MiB) |
| ----------------------------------- | ------------------------------ | ---------: |
| Swiss-Prot                          | trypsin, `--format count`      |         18 |
| one protein, 40 M and a K           | trypsin, 5 oxidations          |         10 |
| 4 million residues of I and L       | no enzyme, 12 to 25, `count`   |          7 |
| 4 million residues of A, G, Q and N | no enzyme, 12 to 25, `count`   |         27 |

- On Swiss-Prot at default lengths, which start at 1, the single residue K occurs 1.5 million times.
- `[Oxidation]@M` at up to five gives the 40 M and a K 658,008 forms of one mass with five, all in the table.
- The residues of the last two inputs are drawn evenly from the letters named, in proteins of 400.
