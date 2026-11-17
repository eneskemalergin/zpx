# Performance

zpx's time grows with the work and its memory is set by constants. The numbers below are from the benchmark suites in the repository, which time zpx beside other tools on the same inputs, the same settings, and one CPU.

## How it is measured

- A tool is timed only where its output passed the check against zpx's ([Comparing with other tools](Comparing-with-Other-Tools)).
- Every command runs on one CPU, under a memory cap, with one thread where the tool has the option.
- All tools of a case are timed in one batch, so they see the same machine load. Read the ratios; absolute times move with the machine.
- Time and peak memory come from the same run.

The inputs are the human and mouse UniProt reference proteomes and Swiss-Prot, in nested tiers from 1 MiB to all 275 MiB.

## Headline numbers

On the human reference proteome (20,652 proteins), tryptic, 2 missed cleavages, lengths 7 to 50:

| Job                                 | zpx time | zpx memory | Fastest other tool        |
| ----------------------------------- | -------- | ---------- | ------------------------- |
| digest, every peptide written       | 81 ms    | 1.2 MiB    | Sage, 7x the time         |
| digest, semi-specific               | 900 ms   | 1.2 MiB    | Sage, 11x                 |
| digest, peptidoforms with masses    | 461 ms   | 1.8 MiB    | pyOpenMS, 38x             |
| decoy, reversed proteins            | 7.9 ms   | 1.3 MiB    | OpenMS DecoyDatabase, 33x |
| decoy, target-decoy peptide overlap | 1.07 s   | 15.5 MiB   | Pyteomics, 9.2x           |
| decoy, entrapment proteins          | 338 ms   | 23.3 MiB   | none does the whole job   |
| check                               | 13.5 ms  | 2.5 MiB    | OpenMS FileInfo, 26x      |
| space, every peptidoform and decoy  | 1.68 s   | 22.1 MiB   | Sage, 11x                 |

- The other tools peak at 24 to 188 times zpx's memory, depending on the job.
- For entrapment, pyOpenMS's `shufflePeptides` does part of the job, without checking a shuffle against the other target peptides, and takes 14 times as long.
- On every timed input of these suites, every other tool takes longer and peaks higher. Each report has a line for the cases where that is not so.

## Memory against database size

The point of the design shows when the database grows. From 1 MiB to 275 MiB of Swiss-Prot:

| Job                    | zpx peak              | Another tool's peak                     |
| ---------------------- | --------------------- | --------------------------------------- |
| digest                 | 1.3 MiB at every size | Sage: 4.7 MiB to 619 MiB                |
| decoy                  | 1.3 MiB at every size | OpenMS DecoyDatabase: 39 MiB to 513 MiB |
| check                  | 1.3 MiB to 4.1 MiB    | OpenMS FileInfo: 39 MiB to 604 MiB      |
| decoy, peptide overlap | 9.8 MiB to 18.9 MiB   | DecoyPyrat: 25 MiB to 1,457 MiB         |

For the search space, from 1 MiB to 10 MiB of Swiss-Prot, zpx peaks at 11.8 to 21.8 MiB while Sage grows from 176 MiB to 1,530 MiB.

Several tools load the whole database, which is the simplest correct design and fine for one proteome. OpenMS Digestor streams as zpx does, and holds 38 MiB at every size. For the jobs that cannot stream, zpx sorts on scratch disk ([Memory and disk](Memory-and-Disk)).

## Work that grows

- **Missed cleavages.** From 0 to 3 on the human proteome, zpx's time grows 2.5 times, in step with the peptides it writes, and its memory does not move.
- **Variable modifications.** From 0 to 3 in the search space, zpx's time grows 1.3 times and its memory stays at 22 MiB.

## Why it is fast

zpx is single-threaded ([Memory and disk](Memory-and-Disk)); the speed comes from doing less per residue:

- A peptide is two offsets into its protein, not a string. Text is produced only when a row is written, and `--format count` produces none.
- Cleavage sites are found many residues at a time with vector instructions, for the rules where that applies.
- Masses are integers, so a peptide's mass is a sum of table lookups with no rounding to manage.
- Counts come from closed forms where one exists, so sizing a digest does not enumerate it.

> [!NOTE]
> Every fast path is tested against a plain second implementation: in the tests on small inputs, and on whole proteomes before a release ([For contributors](For-Contributors)).

## The reports

The four reports hold every table and figure: screening, speed and memory, scaling with database size, and the per-case ratios. They are `bench/digest/README.md`, `bench/decoy/README.md`, `bench/check/README.md`, and `bench/space/README.md` in the repository, and each says how to run its suite yourself.
