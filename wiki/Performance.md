# Performance

zpx's time grows with the work it does. In the 3451d86 reports, digest and the reversed decoy database (each protein written backwards) held their peak memory at 1.3 MiB across the Swiss-Prot tiers (nested subsets of the database, defined below), and the check (`zpx check`), the peptide overlap (`zpx decoy --overlap DEFINITION --report PATH`), and the search space (`zpx space`) rose with the database. The current build has a higher floor: its digest peak on the human proteome is about 1.6 MiB, and the peak grows with the longest protein in the input ([Memory and disk](Memory-and-Disk)).

The numbers below are the four benchmark suites' figures from the 3451d86 reports, not from the current build. Each suite times zpx beside other tools on the same inputs, with the zpx settings that reproduce each tool's rule.

## How it is measured

- A tool is timed only where its output agreed with zpx's, except for rows that differ for a named reason ([Comparing with other tools](Comparing-with-Other-Tools)).
- Every command is pinned to one CPU and runs under a memory cap. Where a suite sets a thread count, it is one: OpenMS Digestor runs with `-threads 1`, and the Sage space adapter with one thread.
- All tools of a case are timed in one batch, so they see the same machine load. Read the ratios; absolute times move with the machine.
- zebrac, an external batch runner, starts each command and gives the wall time. zexec, the repository's wrapper (`bench/lib/zexec.zig`), records each run's peak resident memory, the largest the tool's process reached.
- Time and peak memory come from the same run.
- The figures were measured with zpx 0.0.1-dev at 3451d86, a commit of this repository, on one AMD Ryzen 9 3950X, one CPU per run, with zebrac 0.6.2. They have not been rerun on the current code, which is later than 3451d86 and whose build reports 0.2.0-dev.

The inputs are the human and mouse UniProt reference proteomes and Swiss-Prot, in nested tiers of 1, 10, and 100 MiB and the whole database, 275 MiB. The published search-space figures use only the 1 and 10 MiB tiers.

## Headline numbers

Each row is one job on the human reference proteome (20,652 proteins). The Suite column names the report the row comes from.

Two terms first. A whole-job tool writes what zpx writes. A partial tool does part of the job, or writes another format; its suite report calls it descriptive and does not rank it. A search space is the full list of target peptidoforms that a database gives under one definition, with one decoy per target. A peptidoform is one peptide with one choice of its variable modifications. With oxidation allowed on M, the peptide `AMK` has two, unmodified and oxidized:

<!-- file: example.fasta -->
```text
>P1 example
AMKLR
```

```console
$ zpx digest example.fasta --digest trypsin --missed 0 --length 1: --variable '[Oxidation]@M' --max-variable 1 --format forms | sed 1d
record	identifier	start	end	missed	peptidoform	mass
0	P1	0	3	0	AMK	348.183126561
0	P1	0	3	0	AM[Oxidation]K	364.178041180
0	P1	3	5	0	LR	287.195739676
```

`sed 1d` drops the `#` line that starts forms output; that line holds the whole definition ([Digestion](Digestion) shows it).

An entrapment protein is a protein made of shuffled peptides from the targets. It is absent from the sample, so a search match to one of its peptides is a false match ([Decoys](Decoys#entrapment)).

| Job                                 | Suite  | zpx time | zpx memory | Fastest whole-job tool | Time as multiple of zpx | Memory as multiple of zpx |
| ----------------------------------- | ------ | -------- | ---------- | ---------------------- | ----------------------: | ------------------------: |
| digest, every peptide written       | digest | 81.2 ms  | 1.2 MiB    | Sage                   |                      7x |                       27x |
| digest, semi-specific               | digest | 900 ms   | 1.2 MiB    | Sage                   |                     11x |                       54x |
| digest, peptidoforms with masses    | digest | 461 ms   | 1.8 MiB    | pyOpenMS               |                     38x |                       96x |
| decoy, reversed proteins            | decoy  | 7.9 ms   | 1.3 MiB    | OpenMS DecoyDatabase   |                     33x |                       44x |
| decoy, target-decoy peptide overlap | decoy  | 1.07 s   | 15.5 MiB   | Pyteomics              |                    9.2x |                       71x |
| decoy, entrapment proteins          | decoy  | 338 ms   | 23.3 MiB   | none                   |                       - |                         - |
| check a database                    | check  | 13.5 ms  | 2.5 MiB    | OpenMS FileInfo        |                     26x |                       24x |
| search space, every peptidoform     | space  | 1.68 s   | 22.2 MiB   | Sage                   |                     11x |                       96x |

- The Suite column names `bench/digest/README.md`, `bench/decoy/README.md`, `bench/check/README.md`, and `bench/space/README.md` in the repository. Each table on this page comes from one of them.
- The digest rows use 2 missed cleavages (`--missed 2`) and lengths 7 to 50 (`--length 7:50`), as the [Digestion](Digestion) page describes them. The semi-specific row frees one end of each peptide (`--specificity semi`) within the same lengths. The peptide overlap cuts after K and R with up to 2 missed cleavages.
- The search-space row cuts after K and R unless the next residue is P, with 2 missed cleavages, lengths 7 to 50, masses 500 to 5000, a fixed shift of +57.0216 on C and a variable shift of +15.9949 on M, at most 2 variable per peptidoform. The suite gives both tools these settings, which the report calls Sage's defaults.
- In the table, the fastest whole-job tool peaks at 24 to 96 times zpx's memory.
- Two headline rows hold declared differences, which the suite names and accepts. The pyOpenMS peptidoform row differs in 97,934 of its 3,886,214 rows (`mass-constants`: its own residue masses, within 1 ppm of zpx's). The Sage search-space row differs in 1,688,962 of its 7,021,010 rows on the human proteome (`f32-mass`: Sage sums single-precision masses, within 1 ppm). [Comparing with other tools](Comparing-with-Other-Tools) lists the declared causes.
- In the entrapment row, pyOpenMS `shufflePeptides` is a partial tool. It takes 14 times as long and peaks at 10 times zpx's memory, but the ratio is not like-for-like: the decoy report says it checks a shuffle against its own peptide only, not against the other target peptides as zpx does, so it does less work.
- On every timed input of these suites, on one CPU, every other tool took longer and peaked higher. None of the suites times a tool on many cores, where a tool built for them may do better. Each report's findings say where zpx was not fastest or smallest: in all four, nowhere.

## Memory against database size

Peak memory at the smallest and largest Swiss-Prot tiers, 1 MiB and 275 MiB, in the 3451d86 reports:

| Job                    | zpx, 1 MiB | zpx, 275 MiB | Other tool           | Other, 1 MiB | Other, 275 MiB |
| ---------------------- | ---------: | -----------: | -------------------- | -----------: | -------------: |
| digest                 |    1.3 MiB |      1.3 MiB | Sage                 |      4.7 MiB |         619 MiB |
| decoy                  |    1.3 MiB |      1.3 MiB | OpenMS DecoyDatabase |     38.9 MiB |         513 MiB |
| check                  |    1.3 MiB |      4.1 MiB | OpenMS FileInfo      |     39.0 MiB |         604 MiB |
| decoy, peptide overlap |    9.8 MiB |     18.8 MiB | DecoyPyrat           |     25.1 MiB |       1,457 MiB |

The digest peak on the human input was 1.2 MiB, in the headline table; the Swiss-Prot tiers peaked at 1.3 MiB.

Sage, OpenMS DecoyDatabase, OpenMS FileInfo, and DecoyPyrat grew with the database. OpenMS Digestor did not: its memory was 37.9 to 38.2 MiB across the sizes it was run at.

For the search space, from 1 MiB to 10 MiB of Swiss-Prot, zpx peaked at 11.8 to 21.8 MiB while Sage grew from 176 MiB to 1,530 MiB.

Jobs whose answer spans the whole database, such as the search space, can use scratch disk. See [Memory and disk](Memory-and-Disk).

## Work that grows

- **Missed cleavages.** From 0 to 3 on the human proteome, zpx's time grew 2.5 times while the peptides it wrote grew 6.2 times, and its memory stayed at 1.2 MiB.
- **Variable modifications.** From 0 to 3 oxidized methionines in the search space, zpx's time grew 1.3 times and its memory stayed at 22.2 MiB.

## Why it is fast

zpx starts no threads, so it runs on one. The suites time one CPU per tool, so these figures do not say how it compares with tools that use many cores. The digest report's hardware counters, which count user-space instructions only, give 80.5 instructions per residue for zpx and 380.4 for Sage (geometric means over the human and mouse runs).

- A peptide is two offsets into its protein, not a string. Text is produced only when a row is written, and `--format count` writes none: it prints one line with the records, residues, cleavage sites, and peptide occurrences.
- Finding cleavage sites uses the CPU's vector instructions, which compare 32 residues in one step, for trypsin and for the rules the scan supports: cut residues in sets of at most 10 letters, and context patterns at most 4 positions wide.
- Masses are whole numbers of nanodaltons. Adding a peptide's residue masses gives the same total in any order, and equal peptides always get equal masses.

The validation runs on whole proteomes before a release are described in [For contributors](For-Contributors).

## The reports

The four suite reports hold the tables behind these figures, with every input, size, and case:

- `bench/digest/README.md`: digestion, with missed cleavages, semi-specific digestion, peptidoforms, and database size.
- `bench/decoy/README.md`: decoy databases, peptide overlap, and entrapment.
- `bench/check/README.md`: database checks.
- `bench/space/README.md`: search spaces.

The commands that run the suites are under Reproduce in `bench/README.md`.
