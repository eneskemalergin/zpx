<!-- markdownlint-disable MD013 MD033 MD041 -->

# Benchmarks

Each suite here runs one zpx job beside the tools that do the same job in other proteomics software: the same input, the same settings, one CPU. Before any timing, the suite compares every tool's output with zpx's on the facts they share and stops at the first difference. Then [zebrac](https://github.com/eneskemalergin/zebrac) records wall time, peak RSS, and page faults. This repository runs them on Linux x86-64 only.

## Suites

- [digest](digest/REPORT.md): `zpx digest` against Sage, OpenMS Digestor, Pyteomics, and pyOpenMS. Agreement: each protein's distinct peptides.
- [forms](forms/REPORT.md): `zpx digest` with modifications against Pyteomics and pyOpenMS. Agreement: peptide and peptidoform counts.
- [decoy](decoy/REPORT.md): `zpx decoy` against OpenMS DecoyDatabase, Pyteomics, and pyOpenMS. Agreement: every target and every decoy.
- [check](check/REPORT.md): `zpx check` against OpenMS FileInfo and a Pyteomics recount. Agreement: records, residues, letter counts, duplicates.
- [space](space/REPORT.md): `zpx space` against Sage's peptide database build. Agreement: every target, its proteins and mass, and every decoy.

## Summary

zpx against the fastest other tool of each workload, from each suite's latest full run. Times are means; memory is the mean peak resident set.

<!-- summary -->
| Suite                      | Workload                            | zpx (s) | zpx (MiB) | Fastest other tool   | Tool (s) | Tool (MiB) | Time × | RSS × |
| :------------------------- | :---------------------------------- | ------: | --------: | :------------------- | -------: | ---------: | -----: | ----: |
| [digest](digest/REPORT.md) | Tryptic peptides, human             |   0.082 |       1.1 | Sage                 |    0.563 |       33.6 |  6.85× | 31.9× |
| [digest](digest/REPORT.md) | Semi-tryptic peptides, human        |   0.879 |       1.1 | Sage                 |     9.80 |       72.0 |  11.2× | 68.5× |
| [digest](digest/REPORT.md) | Tryptic peptides, Swiss-Prot        |    1.47 |       1.1 | Sage                 |    10.36 |        633 |  7.05× |  602× |
| [forms](forms/REPORT.md)   | Peptidoforms, human                 |   0.470 |       1.8 | pyOpenMS             |    10.67 |        128 |  22.7× | 70.9× |
| [decoy](decoy/REPORT.md)   | Reversed decoys, human              |   0.011 |       1.4 | OpenMS DecoyDatabase |    0.347 |       46.9 |  32.8× | 34.5× |
| [decoy](decoy/REPORT.md)   | Peptide-reversed decoys, human      |   0.023 |       1.4 | pyOpenMS             |     1.79 |        123 |  77.3× | 90.2× |
| [decoy](decoy/REPORT.md)   | Shuffled decoys, human              |   0.036 |       1.4 | Pyteomics            |     3.02 |       73.5 |  83.9× | 54.0× |
| [decoy](decoy/REPORT.md)   | Peptide-reversed decoys, Swiss-Prot |   0.434 |       1.4 | OpenMS DecoyDatabase |    48.14 |        386 |   111× |  284× |
| [check](check/REPORT.md)   | Database check, human               |   0.030 |      14.1 | OpenMS FileInfo      |    0.333 |       49.5 |  11.1× | 3.51× |
| [check](check/REPORT.md)   | Database check, mouse               |   0.039 |      14.8 | OpenMS FileInfo      |    0.436 |       50.8 |  11.1× | 3.44× |
| [check](check/REPORT.md)   | Database check, Swiss-Prot          |   0.845 |       249 | OpenMS FileInfo      |     6.05 |        468 |  7.16× | 1.88× |
| [space](space/REPORT.md)   | Search space, human                 |    2.49 |      37.5 | Sage                 |    23.90 |      2,140 |  9.61× | 57.0× |
<!-- /summary -->

- Time × and RSS ×: the other tool's value over zpx's. Above 1×, the other tool takes more.
- The space suite also builds two larger spaces once with each tool under a 40 GiB cap; its report has them.

## How the suites measure

- Every tool of one workload runs in the same zebrac batch, in rotating order, so all of them see the same machine load.
- Every command is pinned to one CPU (`BENCH_CPU`, default 4), with its child processes. zpx is single-threaded; each other tool runs with one thread where it has the option.
- Zebrac starts each command without a shell and discards its standard output. A tool that only writes files writes them to a scratch directory.
- The inputs are UniProt reference proteomes and all of Swiss-Prot. `bench/shared/download_data.sh` downloads them and records each file's size, records, residues, SHA-256, and UniProt release; each report lists its inputs.

## Run

```bash
tools/install.sh all                        # Sage, OpenMS, and the Python packages
tools/install.sh --check all
bash bench/shared/download_data.sh --all    # the inputs, about 330 MB
bash bench/digest/run.sh                    # then forms, decoy, check, and space, one at a time
tools/venv/bin/python -I -B bench/shared/summary.py
```

Each `run.sh` takes `--quick`, which uses E. coli in place of human, yeast in place of the other inputs, and three runs to bring a suite up; its report says so and is not a result. `--skip-agreement`, `--skip-timing`, and `--skip-report` skip a step; a run that only rewrites the report reuses the latest results. `BENCH_RUNS`, `BENCH_WARMUP`, `BENCH_DURATION_MS`, and `BENCH_CPU` set the sampling. `ZPX`, `ZEBRAC`, and the other variables in `bench/shared/tools.sh` select other executables. Raw results stay untracked in `bench/<suite>/results/<timestamp>/`; each `REPORT.md` and its figure are tracked.
