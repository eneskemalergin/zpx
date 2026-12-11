# Performance

zpx's time grows with the work it does, and its memory hardly does. From 1 MiB to all of Swiss-Prot, 275 MiB, digest peaks at 1.6 MiB and the reversed decoy database (each protein written backwards) at 1.3 MiB. The check (`zpx check`), the peptide overlap (`zpx decoy --overlap DEFINITION --report PATH`), and the search space (`zpx space`) rise with the database and stay within the limits their help states. A peak also grows with the longest protein in the input ([Memory and disk](Memory-and-Disk)).

The numbers below are the four benchmark suites' figures for zpx 0.3.0. Each suite times zpx beside other tools on the same inputs, with the zpx settings that reproduce each tool's rule.

## How it is measured

- A tool is timed only where its output agreed with zpx's, except for rows that differ for a named reason ([Comparing with other tools](Comparing-with-Other-Tools)).
- Every command is pinned to one CPU and runs under a memory cap. Where a suite sets a thread count, it is one: OpenMS Digestor runs with `-threads 1`, and the Sage space adapter with one thread.
- All tools of a case are timed in one batch, so they see the same machine load. Read the ratios; absolute times move with the machine.
- zebrac, an external batch runner, starts each command and gives the wall time. zexec, the repository's wrapper (`bench/lib/zexec.zig`), records each run's peak resident memory, the largest the tool's process reached.
- Time and peak memory come from the same run.
- The figures were measured with zpx 0.3.0 at e370321, a commit of this repository, on one AMD Ryzen 9 3950X, one CPU per run, with zebrac 0.6.2. Other programs ran on the machine at the same time, and each report states the load.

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
| digest, every peptide written       | digest | 83.2 ms  | 1.6 MiB    | Sage                   |                    6.9x |                       21x |
| digest, semi-specific               | digest | 1.28 s   | 1.6 MiB    | Sage                   |                     10x |                       44x |
| digest, peptidoforms with masses    | digest | 452 ms   | 2.1 MiB    | pyOpenMS               |                     44x |                       83x |
| decoy, reversed proteins            | decoy  | 7.5 ms   | 1.3 MiB    | OpenMS DecoyDatabase   |                     31x |                       46x |
| decoy, target-decoy peptide overlap | decoy  | 818 ms   | 15.8 MiB   | Pyteomics              |                     13x |                       70x |
| decoy, entrapment proteins          | decoy  | 317 ms   | 15.6 MiB   | none                   |                       - |                         - |
| check a database                    | check  | 21.7 ms  | 2.6 MiB    | OpenMS FileInfo        |                     22x |                       24x |
| search space, every peptidoform     | space  | 1.39 s   | 17.7 MiB   | Sage                   |                     14x |                      121x |

- The Suite column names `bench/digest/README.md`, `bench/decoy/README.md`, `bench/check/README.md`, and `bench/space/README.md` in the repository. Each table on this page comes from one of them.
- The digest rows use 2 missed cleavages (`--missed 2`) and lengths 7 to 50 (`--length 7:50`), as the [Digestion](Digestion) page describes them. The semi-specific row frees one end of each peptide (`--specificity semi`) within the same lengths. The peptide overlap cuts after K and R with up to 2 missed cleavages.
- The search-space row cuts after K and R unless the next residue is P, with 2 missed cleavages, lengths 7 to 50, masses 500 to 5000, a fixed shift of +57.0216 on C and a variable shift of +15.9949 on M, at most 2 variable per peptidoform. The suite gives both tools these settings, which the report calls Sage's defaults.
- In the table, the fastest whole-job tool peaks at 21 to 121 times zpx's memory.
- Two headline rows hold declared differences, which the suite names and accepts. The pyOpenMS peptidoform row differs in 97,934 of its 3,886,214 rows (`mass-constants`: its own residue masses, within 1 ppm of zpx's). The Sage search-space row differs in 1,688,962 of its 7,021,010 rows on the human proteome (`f32-mass`: Sage sums single-precision masses, within 1 ppm). [Comparing with other tools](Comparing-with-Other-Tools) lists the declared causes.
- In the entrapment row, pyOpenMS `shufflePeptides` is a partial tool. It takes 16 times as long and peaks at 16 times zpx's memory, but the ratio is not like-for-like: the decoy report says it checks a shuffle against its own peptide only, not against the other target peptides as zpx does, so it does less work.
- On every timed input that another tool shares, on one CPU, that tool took longer and peaked higher. None of the suites times a tool on many cores, where a tool built for them may do better. Each report's findings say where zpx was not fastest or smallest: in all four, nowhere.

## Memory against database size

Peak memory at the smallest and largest Swiss-Prot tiers, 1 MiB and 275 MiB:

| Job                    | zpx, 1 MiB | zpx, 275 MiB | Other tool           | Other, 1 MiB | Other, 275 MiB |
| ---------------------- | ---------: | -----------: | -------------------- | -----------: | -------------: |
| digest                 |    1.6 MiB |      1.6 MiB | Sage                 |      4.8 MiB |        620 MiB |
| decoy                  |    1.3 MiB |      1.3 MiB | OpenMS DecoyDatabase |     40.5 MiB |        515 MiB |
| check                  |    1.3 MiB |      3.9 MiB | OpenMS FileInfo      |     41.0 MiB |        605 MiB |
| decoy, peptide overlap |   10.3 MiB |     19.1 MiB | DecoyPyrat           |     26.9 MiB |      1,458 MiB |

Sage, OpenMS DecoyDatabase, OpenMS FileInfo, and DecoyPyrat grew with the database. OpenMS Digestor did not: its memory was 39.7 to 40.1 MiB across the sizes it was run at.

For the search space, from 1 MiB to 10 MiB of Swiss-Prot, zpx peaked at 12.1 to 17.7 MiB while Sage grew from 176 MiB to 1,530 MiB.

Jobs whose answer spans the whole database, such as the search space, can use scratch disk. See [Memory and disk](Memory-and-Disk).

## Work that grows

- **Missed cleavages.** From 0 to 3 on the human proteome, zpx's time grew 2.4 times while the peptides it wrote grew 6.2 times, and its memory stayed at 1.6 MiB.
- **Variable modifications.** From 0 to 3 oxidized methionines in the search space, zpx's time grew 1.3 times and its memory stayed at 17.7 MiB.
- **No enzyme.** With every span of 8 to 12 residues, as HLA class I peptides are searched ([HLA spaces](HLA-Spaces)), 1 MiB of Swiss-Prot takes zpx 1.87 s and 15.3 MiB, and Sage 12 times as long and 2,420 MiB. The whole human proteome takes zpx 25.8 s and 18.8 MiB; Sage was not run at that size.

## Why it is fast

zpx starts no threads, so it runs on one. The suites time one CPU per tool, so these figures do not say how it compares with tools that use many cores. The digest report's hardware counters, which count user-space instructions only, give 77.5 instructions per residue for zpx and 372.9 for Sage (geometric means over the human and mouse runs).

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
