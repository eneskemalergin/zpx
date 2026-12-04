<!-- markdownlint-disable MD013 MD033 MD041 -->

# Benchmarks

How zpx compares with the tools that do the same jobs in other proteomics software, at a glance. Each suite report below holds the detail: every input and size, the edge cases, scaling, and the commands. This page is written by `bench/lib/summary.sh` from the suites' stored results.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="summary/01-jobs-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="summary/01-jobs-light.png">
    <img src="summary/01-jobs-light.png" alt="Each job: the fastest tool that does the whole job and the fastest that does part of it, as multiples of zpx's wall time and peak memory, with every input shown" width="100%">
  </picture>
</p>

| Job                          | zpx time | zpx memory | Whole-job tool       | Its time | Its memory | Partial tool             | Its time | Its memory |
| ---------------------------- | -------: | ---------: | -------------------- | -------: | ---------: | ------------------------ | -------: | ---------: |
| Digest a proteome            |  81.9 ms |    1.2 MiB | Sage                 |       7x |        27x | OpenMS Digestor          |      31x |        31x |
| Digest, semi-specific        |   900 ms |    1.2 MiB | Sage                 |      11x |        54x | -                        |        - |          - |
| Peptidoforms with masses     |   461 ms |    1.8 MiB | pyOpenMS             |      38x |        96x | -                        |        - |          - |
| Target-decoy database        |   7.9 ms |    1.3 MiB | OpenMS DecoyDatabase |      33x |        45x | -                        |        - |          - |
| Target-decoy peptide overlap |   1.05 s |   15.5 MiB | Pyteomics            |     9.1x |        71x | -                        |        - |          - |
| Entrapment proteins          |   281 ms |   23.2 MiB | -                    |        - |          - | pyOpenMS shufflePeptides |      14x |       9.9x |
| Check a database             |  13.6 ms |    2.5 MiB | OpenMS FileInfo      |      26x |        24x | seqkit                   |     3.1x |        11x |
| Build the search space       |   1.70 s |   22.2 MiB | Sage                 |      11x |        98x | -                        |        - |          - |

- A *whole-job* tool writes what zpx writes, and its output passed the check against zpx's. A *partial* tool does part of the job, or writes another format; it is shown and never ranked with the others.
- zpx's own time and memory first, then each tool's as a multiple of zpx's, every tool on one CPU: geometric means over every timed input of the job. A suite report gives each input on its own, so its figures can differ from these.
- In the figure, a faint mark is one input and the large mark the mean, so an input where a tool does better than its mean stays visible.

## How the numbers are taken

Every tool's output is compared with zpx's on the facts they share before any timing, and every row that differs must have a named cause; a tool is timed only where it passed. Each case runs every tool in one batch, on one CPU each, under a memory cap, so all of them see the same machine load. Read the ratios: absolute times move with the machine. zebrac starts each command without a shell, and a tool that only writes files writes them to scratch.

## Time against memory

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="summary/02-isocost-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="summary/02-isocost-light.png">
    <img src="summary/02-isocost-light.png" alt="Every tool of every suite on one plane: wall time and peak memory as multiples of zpx's, with each tool's spread over its inputs and curves of equal cost" width="100%">
  </picture>
</p>

| Suite  | Tool                 | Does          | Inputs | Time | Memory |
| ------ | -------------------- | ------------- | -----: | ---: | -----: |
| digest | Sage                 | the whole job |     10 | 6.4x |    34x |
| digest | OpenMS Digestor      | part of it    |     10 |  31x |    30x |
| digest | Pyteomics            | the whole job |      6 |  47x |   103x |
| digest | pyOpenMS             | the whole job |      6 |  35x |    91x |
| decoy  | OpenMS DecoyDatabase | the whole job |      9 |  50x |    62x |
| decoy  | Pyteomics            | the whole job |      7 |  57x |    86x |
| decoy  | pyOpenMS             | the whole job |      9 |  91x |   131x |
| decoy  | DecoyPyrat           | the whole job |      6 |  13x |    29x |
| check  | OpenMS FileInfo      | the whole job |      6 |  22x |    39x |
| check  | Pyteomics            | the whole job |      6 |  65x |    61x |
| check  | seqkit               | part of it    |      6 | 2.8x |    11x |
| space  | Sage                 | the whole job |      8 |  11x |    70x |

Each large mark is one tool in one suite, at the geometric mean of its time and memory ratios to zpx over every timed input of that suite: the reference proteomes, the parameter sweeps, and the size tiers. The faint marks are those inputs one by one, the whiskers the 95% interval of the mean, and the ellipse the region where about half the inputs fall, drawn for a tool with four inputs or more. The dashed curves join points of equal cost, C = (time + memory) / 2 in multiples of zpx's; they are a reading aid, not a verdict, and the numbers rank the tools by it. The tinted corner is where a tool would be both faster and smaller than zpx.

## Memory as the database grows

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="summary/03-memory-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="summary/03-memory-light.png">
    <img src="summary/03-memory-light.png" alt="Peak memory against database size per job: zpx beside every other tool, from 1 MiB to all of Swiss-Prot" width="100%">
  </picture>
</p>

| Job             | Tool                 | Smallest | Its memory | Largest | Its memory |
| --------------- | -------------------- | -------: | ---------: | ------: | ---------: |
| Digest          | zpx                  |    1 MiB |    1.3 MiB | 275 MiB |    1.3 MiB |
| Digest          | Sage                 |    1 MiB |    4.7 MiB | 275 MiB |    619 MiB |
| Digest          | OpenMS Digestor      |    1 MiB |   37.9 MiB | 275 MiB |   38.2 MiB |
| Decoy database  | zpx                  |    1 MiB |    1.3 MiB | 275 MiB |    1.3 MiB |
| Decoy database  | OpenMS DecoyDatabase |    1 MiB |   38.9 MiB | 275 MiB |    513 MiB |
| Decoy database  | Pyteomics            |    1 MiB |    111 MiB | 275 MiB |    112 MiB |
| Decoy database  | pyOpenMS             |    1 MiB |    161 MiB | 275 MiB |    162 MiB |
| Check           | zpx                  |    1 MiB |    1.3 MiB | 275 MiB |    4.1 MiB |
| Check           | OpenMS FileInfo      |    1 MiB |   39.0 MiB | 275 MiB |    604 MiB |
| Check           | Pyteomics            |    1 MiB |    112 MiB | 275 MiB |    380 MiB |
| Check           | seqkit               |    1 MiB |   24.1 MiB | 275 MiB |   24.3 MiB |
| Peptide overlap | zpx                  |    1 MiB |    9.8 MiB | 275 MiB |   18.8 MiB |
| Peptide overlap | DecoyPyrat           |    1 MiB |   25.1 MiB | 275 MiB |  1,457 MiB |
| Search space    | zpx                  |    1 MiB |   11.8 MiB |  10 MiB |   21.8 MiB |
| Search space    | Sage                 |    1 MiB |    176 MiB |  10 MiB |  1,530 MiB |

Swiss-Prot in nested tiers, each holding the one below it. A level line is a tool whose memory does not depend on the size of the database. zpx streams, and where a job's answer spans the whole database it sorts on scratch disk in memory set by constants.

## Malformed input

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="summary/04-malformed-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="summary/04-malformed-light.png">
    <img src="summary/04-malformed-light.png" alt="Of the malformed FASTA inputs each tool was given, the share it refused, passed on with exit status 0, or crashed on" width="100%">
  </picture>
</p>

| Tool                 | Given | Refused | Passed on, exit 0 | Crashed |
| -------------------- | ----: | ------: | ----------------: | ------: |
| zpx                  |    48 |      48 |                 0 |       0 |
| OpenMS Digestor      |    12 |       8 |                 4 |       0 |
| pyOpenMS             |    24 |      12 |                12 |       0 |
| OpenMS DecoyDatabase |    12 |       5 |                 7 |       0 |
| OpenMS FileInfo      |    12 |       5 |                 7 |       0 |
| Pyteomics            |    36 |       3 |                33 |       0 |
| Sage                 |    24 |       2 |                15 |       7 |
| seqkit               |    12 |       0 |                12 |       0 |

Small files a FASTA reader must refuse: text before the first header, an empty identifier, a control byte, a byte that is not a letter in a sequence. A tool counts on every suite it is in. A tool that passes such a file on with exit status 0 leaves a script no way to tell; zpx stops with the line and column.

## Where zpx is not fastest or smallest

Nowhere, on these inputs: on each of the 99 timed comparisons, the other tool takes longer and peaks higher than zpx. That is a statement about these suites, on one CPU; a tool built for many cores may do better with them, and none of the suites times one.

## Agreement

Before any timing, 119 comparisons of a tool's output with zpx's were made across the suites, the screening runs included, and all passed. Rows that differ by a declared cause, which a check accepts, summed over those comparisons, so a suite report, which leaves out its screening, can show fewer:

| Suite  | Tool                 | Cause            |       Rows |
| ------ | -------------------- | ---------------- | ---------: |
| digest | pyOpenMS             | `mass-constants` |     97,934 |
| digest | Pyteomics            | `mass-constants` |         96 |
| digest | AlphaBase            | `initiator-met`  |        195 |
| decoy  | OpenMS DecoyDatabase | `terminal-kept`  |     72,026 |
| decoy  | DecoyPyrat           | `switch-wrap`    |     18,888 |
| decoy  | OpenMS DecoyDatabase | `mutated`        |     17,332 |
| space  | Sage                 | `f32-mass`       | 11,995,438 |
| space  | Crux                 | `f32-mass`       |    321,036 |
| space  | Crux                 | `mass-window`    |      3,637 |
| space  | Crux                 | `rare-residue`   |        116 |

Each suite report says what its causes mean and which inputs they come from.

## Suite reports

- [digest](digest/README.md): Digestion; zpx 0.0.1-dev at `3451d86`, 2026-11-16.
- [decoy](decoy/README.md): Decoys; zpx 0.0.1-dev at `3451d86`, 2026-11-16.
- [check](check/README.md): Database checks; zpx 0.0.1-dev at `3451d86`, 2026-11-16.
- [space](space/README.md): Search spaces; zpx 0.0.1-dev at `3451d86`, 2026-11-16.

`zpx mods` and `zpx rules` have no suite yet.

## Levels

- **Routine** (the default): the families run on every version or feature, a few minutes a suite.
- **Heavy** (`BENCH_LEVEL=heavy`): the search-space suite adds the spaces of whole Swiss-Prot and of semi-specific digestion, where a peer needs tens of GiB. The other suites have no heavy families and run whole Swiss-Prot at the routine level.

## Limits

- One CPU per tool in every comparison. zpx is single-threaded; a tool built for many cores may do better with them.
- The reference proteomes are human and mouse, and the size tiers are cut from Swiss-Prot; other databases may behave differently.
- A partial tool's time is not comparable with a whole-job tool's, since it does less.
- Absolute times are one machine's, under whatever else it was running; the ratios within a batch are what compares.

## Reproduce

```bash
tools/install.sh all                 # the peers and the Python packages
bench/lib/corpus/make.sh all         # the real inputs, pinned by size and SHA-256
bench/lib/shapes/make.sh all         # the synthetic shapes
bash bench/check/run.sh release      # one suite: checks, timing, its README; repeat for decoy, digest, space
bash bench/check/run.sh summary      # this page and its figures, from every suite's stored results
```

Each `run.sh` takes a mode: `list` lists the cases; `init` checks the tools, inputs, and machine; `check` compares every tool's output; `release` checks, times what is not timed yet, and writes the report; `report` writes it from stored results; `ab REV` times zpx at another commit; `summary` writes this page; `help` lists them. Checks and timings are kept under `bench/SUITE/results/` (ignored by git) and reused until a tool, zpx, the input, or the checking code changes. `CASES=REGEX` keeps some cases, `ZPX=PATH` times another build, and `BENCH_RUNS=N` makes a smoke run that the report names as such.
