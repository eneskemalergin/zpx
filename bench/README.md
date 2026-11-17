<!-- markdownlint-disable MD013 MD033 MD041 -->

# Benchmarks

Each suite runs one zpx job beside the tools that do the same job in other proteomics software: the same input, the same settings, one CPU. Before anything is timed, every tool's output is compared with zpx's on the facts they share, and every difference must have a named cause or the tool is not timed. Then [zebrac](https://github.com/eneskemalergin/zebrac) times every tool of a case in one batch, so all of them see the same machine load. Each suite's README is its report.

## Suites

- [digest](digest/README.md): `zpx digest` against Sage, OpenMS Digestor, Pyteomics, and pyOpenMS, with AlphaBase and RPG screened; peptidoforms with their masses against pyOpenMS, and Pyteomics checked. Compared: each protein's distinct peptides; each occurrence's forms and masses.
- [decoy](decoy/README.md): `zpx decoy` against OpenMS DecoyDatabase, Pyteomics, pyOpenMS, and DecoyPyrat; the peptide overlap of a target-decoy database; entrapment proteins beside pyOpenMS's peptide shuffle. Compared: every target and decoy; the overlap counts.
- [check](check/README.md): `zpx check` against OpenMS FileInfo and a Pyteomics recount, with seqkit as the floor of reading a FASTA file; the peptide section of a target-decoy database, checked. Compared: the facts each tool reports.
- [space](space/README.md): `zpx space` against Sage's peptide database build, with Crux screened. Compared: every target with its proteins and mass, and the decoys in each tool's convention.

`zpx mods` and `zpx rules` have no suite yet.

## Levels

- **Routine** (the default): the families run on every version or feature, a few minutes a suite.
- **Heavy** (`BENCH_LEVEL=heavy`): adds the search spaces of whole Swiss-Prot and of semi-specific digestion, where a peer needs tens of GiB. The other suites run whole Swiss-Prot at the routine level.

## Run

```bash
tools/install.sh all                          # the peers and the Python packages
bench/lib/corpus/make.sh all                  # the real inputs, pinned by size and SHA-256
bench/lib/shapes/make.sh all                  # the synthetic shapes
bash bench/check/run.sh release               # then decoy, digest, and space, one at a time
```

Each `run.sh` takes a mode: `init` checks the tools, inputs, and machine; `check` compares every tool's output; `release` checks, times what is not timed yet, and writes the report; `report` writes it from stored results; `ab REV` times zpx at another commit; `help` lists them. Checks and timings are kept under `bench/SUITE/results/` (ignored by git) and reused until a tool, zpx, the input, or the checking code changes. `CASES=REGEX` keeps some cases, `ZPX=PATH` times another build, and `BENCH_RUNS=N` makes a smoke run that the report names as such.

## How the suites measure

- Every command runs on one CPU (`BENCH_CPU` names it, by default CPU 4), with its child processes, under a memory cap; zpx is single-threaded, and every other tool runs with one thread where it has the option.
- zebrac starts each command without a shell; a tool that only writes files writes them to scratch.
- The inputs are UniProt reference proteomes and Swiss-Prot in nested size tiers (`bench/lib/corpus/`), and synthetic shapes that each change one property a reader depends on (`bench/lib/shapes/`).
