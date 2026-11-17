# Validation

The long and heavy checks of zpx: whole proteomes, every way a job can run, injected system faults, leak detection, and long fuzzing. They are development checks, run before a release and whenever a change calls for one. They are not part of the package and not what `zig build test` runs; the fast tests that ship with zpx are in [tests/](../tests). Nothing here is timed; [bench/](../bench/README.md) times.

## Run

```bash
bench/lib/corpus/make.sh all          # the real inputs, shared with the benchmarks
validation/run.sh                     # every stage on the human proteome
validation/run.sh --full              # adds whole Swiss-Prot and the long fuzz run
validation/run.sh determinism faults  # some stages
```

The run builds zpx from the checkout twice, into a directory of its own, so it never checks a stale binary:

- The **Debug** build runs the in-depth stages. Its bounds and overflow checks stop a job at the first fault, and its allocator reports every allocation a job did not free.
- The **ReleaseFast** build is the one that ships. Its stages run only when no Debug stage of the run has failed; otherwise they are reported as skipped.

Each check prints one line, `pass`, `fail`, or `skip`, and the run ends with the totals. The exit status is 1 when a check fails or is skipped; `--allow-skip` accepts skips. `VALIDATION_DATA` names the corpus directory (default `bench/data`), and `VALIDATION_JOBS` the most checks and compiler jobs running at once (default 4).

The oracle also writes `tests/golden/mods/forms.tsv`, the tracked expected peptidoforms of `tests/data/mods.fa`: `oracle forms tests/data/mods.fa 1 1 0 2`.

The run needs Zig 0.16.0 on `PATH`, GNU `time` at `/usr/bin/time`, and Linux's `/dev/full`. The rules stage also needs the peers of [tools/](../tools/README.md): the Python environment, OpenMS's sources, and for cleaver its pinned sources and `Rscript`. A comparison whose peer is missing is a reported skip. It writes under a directory of its own in `/var/tmp` and removes it; a check that finds a scratch directory zpx left behind keeps it there and names it.

## Debug stages

- **determinism**: each job's output, byte for byte, equals that of a second run, of a run with `--in-memory`, and of a run reading standard input. The runs go at the same time and are compared through pipes, so nothing is stored, sorted, or hashed. Every run must also leave stderr empty, which is where the allocator reports a leak. A failed job leaves before that report, so the leak check covers the runs that succeed.
- **faults**: a full scratch disk, a missing or read-only scratch parent, and a full output device each end the job with status 1 and a diagnostic; a reader that leaves early ends it with 141; and no scratch directory is left in any case.
- **fuzz**: every fuzz target of the test suites on 100,000 seeded mutations of its corpus, 2,000,000 with `--full`.
- **oracle**: zpx against [oracle.zig](oracle.zig), a plain second implementation that shares no code with it. Occurrence counts for full, semi-specific, and non-specific digestion and the initiator methionine; peptidoform counts with two variable modifications, at most 1, 3, and 5 per form; every peptidoform row with its mass to the nanodalton; and the target and reversed records of a decoy database, with and without the initiator kept.
- **rules**: every catalog profile against the sources its evidence names. The expression the catalog records must be the source's own, and zpx's cleavage sites must be the sites that expression gives, on every sequence of one to three letters and on the contexts the rules distinguish. The sources are Pyteomics' and OpenMS's rule tables, Bioconductor's cleaver, and Expasy's PeptideCutter, whose answer for trypsin on one sequence is kept in [peptidecutter.txt](peptidecutter.txt).

## ReleaseFast stages

- **release**: on every job the ReleaseFast build writes the bytes the Debug build writes, so nothing the optimizer does changes a result; then the same faults and the same oracle comparisons as above.
- **memory**: each job's peak resident memory stays within what its `--help` states. The limit is the same for the human proteome and for whole Swiss-Prot, so a job that grows with its input fails.

## The quick check

```bash
ZIG=/path/to/zig-0.16.0/zig validation/check.sh
```

`check.sh` is the check of every change, a few minutes long: formatting, the Debug and ReleaseFast tests, that ReleaseSmall is rejected, the stripped ReleaseFast build, and the built executable's behavior on the fixtures in `tests/data` for every command, its formats, its diagnostics, and its exit statuses. It takes no arguments and builds from the checkout.

The jobs every stage of `run.sh` runs are the `CASES` of [run.sh](run.sh): digestion as rows, counts, and peptidoforms; each decoy method and entrapment; the database check alone and with its peptide section; and the search space of [definition.json](definition.json).
