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
<!-- /summary -->

- Time x and RSS x: the other tool's value over zpx's. Above 1x, the other tool takes more.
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

Each `run.sh` takes `--quick`, which uses E. coli and yeast and three runs to bring a suite up; its report says so and is not a result. `--skip-agreement`, `--skip-timing`, and `--skip-report` skip a step; a run that only rewrites the report reuses the latest results. `BENCH_RUNS`, `BENCH_WARMUP`, `BENCH_DURATION_MS`, and `BENCH_CPU` set the sampling. `ZPX`, `ZEBRAC`, and the other variables in `bench/shared/tools.sh` select other executables. Raw results stay untracked in `bench/<suite>/results/<timestamp>/`; each `REPORT.md` and its figure are tracked.
