# For contributors

How to build zpx, test a change, run the long checks, and time it against other tools.

## Build and test

Building zpx needs Zig 0.16.0 and no other tool.

<!-- run: skip builds in the checkout, which writes zig-out and a cache there -->
```console
$ zig build
$ zig build -Doptimize=ReleaseFast
```

A job is one zpx command with its options, run on one input. A plain `zig build` makes the Debug build, and both commands write `zig-out/bin/zpx`, so the second replaces the first. The Debug build stops a job at its first bounds or overflow fault. If a Debug job succeeds, the allocator, the part of the program that hands out and frees memory, then reports on stderr each allocation the job did not free; a job that fails exits before that report. The ReleaseFast build is the optimized one, with Zig's bounds and overflow checks off. It is the build that ships, and the one to run and to time.

<!-- run: skip runs every test, which takes minutes -->
```console
$ zig build test --summary all
```

While you work, run only the suite that covers your change. `-Dsuite=NAME` runs `tests/test_NAME.zig`, and `-Dsuite=src` the tests inside `src/`; give it more than once for several suites. The test binaries are the ones the whole step builds, so a narrow run adds nothing to the build cache:

<!-- run: skip builds and runs a test suite -->
```console
$ zig build test -Dsuite=rules --summary all
```

The repository is laid out by what a file is for:

- **`src/`**: the library and the command line, one file per job or shared subject.
- **`tests/`**: tests of the commands and of some internal modules, small fixtures, and expected outputs.
- **`examples/`**: programs on the package, built and run by `zig build examples`.
- **`validation/`**: the checks beyond `zig build test`: the quick check, and the long checks on whole proteomes. Not part of the package.
- **`bench/`**: the benchmark suites and their reports.
- **`tools/`**: the installer and adapters for the tools zpx is compared with, and the Unimod generator.
- **`wiki/`**: these pages, and the script that draws their figures.

## Three levels of checking

There are three levels of checking:

1. **The quick check**, `validation/check.sh`: formatting, the tests in Debug and in ReleaseFast, the ReleaseFast build, and the built executable on the fixtures in `tests/data`. Run it once before a push, or after a larger change.
2. **The validation stages**, `validation/run.sh`: the long checks on whole proteomes and on synthetic shapes. Run them before a release, or after a change to how a job reads, digests, or holds a database.
3. **The benchmark suites**, `bench/SUITE/run.sh`: each tool's output is checked against zpx's, and only then timed. Run them to compare zpx with other tools, or to time a change. The suites are listed below.

Run the quick check before a push:

<!-- run: skip needs ZIG set to Zig 0.16.0, and builds and tests the checkout -->
```console
$ ZIG="$(command -v zig)" validation/check.sh
```

Before a release, or after a change to how a job reads, digests, or holds a database, build the inputs and run the validation stages. The corpus is the proteome FASTA files that `bench/lib/corpus/make.sh` downloads into `bench/data/real`: human, mouse, yeast, ecoli, and whole Swiss-Prot. A shape is a generated FASTA file that stresses one property. `bench/lib/shapes/make.sh` builds them, and some are made from the corpus, so the corpus comes first:

<!-- run: skip downloads the proteomes and builds the shapes -->
```console
$ bench/lib/corpus/make.sh all
$ bench/lib/shapes/make.sh all
```

<!-- run: skip runs the validation stages, and is not run for this page -->
```console
$ validation/run.sh
$ validation/run.sh --full
```

The run builds zpx in the Debug and the ReleaseFast mode first, in a directory of its own. Without `--full` it is the quick run, for a larger change: every stage but fuzz and rules, on four shapes: `titin`, proteins of titin's length; `repeats`, low-complexity repeats; `short`, 30-residue proteins; and `ambiguous`, sequences with ambiguity codes. The faults stage also uses the human proteome. `--full`, before a release, runs every stage on the human proteome, whole Swiss-Prot, and the shapes, and each fuzz target on 100,000 mutations. A stage named on the command line, such as `validation/run.sh rules`, runs in either mode. Each check prints `pass`, `fail`, or `skip`. The run exits with 1 when a check fails or is skipped, unless `--allow-skip` is given.

A job here is one of the 18 cases in `CASES` in `validation/run.sh`, each a `digest`, `decoy`, `check`, or `space` command with fixed options: `digest-rows`, `digest-semi`, `digest-forms`, `digest-mass`, `digest-reject`, `digest-asp-n`, `digest-fasta`, `decoy-reverse`, `decoy-switch`, `decoy-shuffle`, `decoy-pseudo`, `decoy-overlap`, `decoy-entrap`, `check`, `check-peptides`, `space`, `space-semi`, and `space-file`. The `mods` command is in no stage, and `rules` is covered only by the rules stage.

The stages on the Debug build:

- **determinism**: each case's output, byte for byte, equals that of a second run, of a run with `--in-memory` where the case takes that option (it keeps the job's scratch data in memory instead of on disk), and of a run that reads standard input where the case reads its input once. Every run leaves stderr empty, which is where the allocator reports a leak.
- **edges**: every case on each file of the edge set, which the benchmark suites write to `bench/data/edges` when their `check` mode runs. The files are FASTA that is empty, malformed, oddly laid out, or holds bytes a reader must refuse. A job succeeds with stderr empty (`check` may also exit 3 for malformed records), or refuses with status 1 or 2 and one diagnostic. No job crashes, and none leaves scratch behind.
- **faults**: a scratch disk that fills, a scratch directory whose parent is missing or read-only, and a full output device each end the job with status 1 and its diagnostic. Scratch is the directory a job writes to on disk when its data outgrows memory; it is made under `$TMPDIR`, else `/var/tmp`, and removed when the job exits. A reader that leaves the output early ends the job with status 141 and nothing on stderr. The stage checks these exits only: a job killed by a signal leaves its scratch behind, as the help of `space`, `decoy`, and `check` says.
- **fuzz**: a fuzz target is a reader or parser that the tests feed random byte changes, called mutations, drawn from a seed, applied to a small set of seed inputs, its corpus. There are seven: the protein reader, argument lists, definition files, custom rule files, modification declarations, the search space, and a space file read back, one in each of `tests/test_fasta.zig`, `test_cli.zig`, `test_digest.zig`, `test_rules.zig`, and `test_mods.zig`, and two in `test_space.zig`. Each runs on 100,000 mutations of its corpus here, and `zig build test` runs 2,000 per target by default. The stage stops after 15 minutes, its build included, and fails if it reaches that limit.
- **oracle**: zpx's occurrence counts (the peptide spans a digest writes), peptidoforms with their masses (each modified form of a peptide and its mass), decoy records, the database census (record and residue counts, the count of each letter, and repeated identifiers and sequences), and the peptide overlap of a target-decoy database (peptides shared by targets and decoys) equal those of `validation/oracle.zig`, a second implementation that shares no code with zpx. On the Debug build, peptidoform rows skip whole Swiss-Prot. The space, census, and overlap comparisons skip it on both builds.
- **rules**: a catalog profile is a named cleavage rule, and `zpx rules --list` shows each with its sources. A rule table is a library's list of cleavage expressions. For each source the stage compares, the expression the catalog records must be that source's own, and zpx must cut where the expression cuts, on every sequence of one to three letters and on the contexts the rules tell apart. The stage compares Pyteomics' `expasy_rules` and `psims_rules` tables, OpenMS's enzyme table, Bioconductor's cleaver (an R package of cleavage rules), and a saved answer of ExPASy's PeptideCutter web tool for trypsin, which it checks against the `trypsin-with-exceptions` profile. The Sage adapter and project evidence in the catalog are not compared here.

The stages on the ReleaseFast build run only when no Debug stage in the run failed:

- **release**: for every case, the ReleaseFast build writes the bytes the Debug build writes. The faults and oracle checks then run on the ReleaseFast build. With `--full`, its oracle peptidoform rows include whole Swiss-Prot, which the Debug run skips.
- **memory**: each case keeps its peak resident memory within the figure its command's `--help` states. A case whose command states no figure gets 8 MiB: the `digest` cases, and the plain `decoy` runs, since `decoy --help` gives figures only for `--overlap` and `--entrapment-copies`. The `space` help allows more memory for a peptide mass that occurs more often than a slice holds, but the stage uses the flat 40 MiB limit for every input. The limit does not depend on the tier, so a case that grows past its limit on whole Swiss-Prot with `--full` fails.

**To compare with other tools:** install the peers once, then run one suite. The suites are `digest` (digestion), `decoy` (decoy databases), `check` (database checks), and `space` (search spaces), each in `bench/NAME/`. A suite checks every tool's output against zpx's before it times anything, and times a tool only where its output passed. On systems other than Fedora 44 x86_64, set `OPENMS_PREFIX` before the install, or its OpenMS part fails.

A fresh bench run needs these, in this order:

1. `zebrac` 0.6.x on `PATH`. The repository does not install it, and this page gives no source for it.
2. The peers, from `tools/install.sh` (below).
3. The corpus, from `bench/lib/corpus/make.sh all`.
4. The suite, then its `release` mode.

<!-- run: skip downloads and builds the peer tools -->
```console
$ tools/install.sh all
```

<!-- run: skip downloads the corpus -->
```console
$ bench/lib/corpus/make.sh all
```

The check mode builds zpx in ReleaseFast in the checkout first, so the binary it runs is the checkout's. It writes its check tables under `bench/digest/results`, which git ignores, and the edge files under `bench/data/edges`.

<!-- run: skip compares outputs with zpx's and times nothing; needs the peers and the corpus -->
```console
$ bash bench/digest/run.sh check
```

<!-- run: skip times every case not yet timed, and writes the report under bench/digest -->
```console
$ bash bench/digest/run.sh release
```

## What the checks need

- **Zig**: 0.16.0 for the build and every check. `validation/check.sh` reads its path from `ZIG`, and the path must be absolute.
- **`validation/run.sh`**: Zig 0.16.0 on `PATH`, `jq`, and Linux's `/dev/full`; without `/dev/full` the output-device fault is a skip. The memory stage needs GNU `time` at `/usr/bin/time`, and is a skip without it.
- **The edges stage** reads `bench/data/edges`, which the benchmark suites write when their `check` mode runs. Until a suite's check has run once, the stage is a skip.
- **The rules stage** needs the peers that `tools/install.sh` installs: the Python environment, OpenMS's sources, and cleaver's sources with `Rscript`. A missing peer is a skip.
- **The benchmark suites** need `systemd-run` and `taskset`, which place each timed run under its own CPU and memory limits, and a user systemd session that can set those limits. They need `zebrac` 0.6.x on `PATH`, the timing harness, and `perf_event_paranoid` at 2 or lower, the kernel setting that lets `zebrac` read its counters. They also need Zig 0.16.0; `flock`, `git`, `awk`, `cksum`, and `jq`; the corpus; and the peers, which `tools/install.sh` builds. A suite does not install them: a missing peer is reported as not executable, with `tools/install.sh` named as the step. `init` exits 1 on such a peer. When `init` finds a required tool, limit, or input missing it exits with status 2; when only a peer is missing it exits with status 1.
- **The peers** (`tools/install.sh`; the install steps of each are in `tools/README.md`): `uv` for the Python environment; Rust and Cargo, with `strip`, for Sage; CMake, Ninja, a C++ toolchain, and `patchelf` for OpenMS; `curl`, `tar`, `unzip`, `sha256sum`, and `flock` for the downloads; and `Rscript` for cleaver. OpenMS's default dependencies are Fedora 44 x86_64 RPMs, which need `rpm`, `dnf`, `rpmkeys`, `rpm2cpio`, and `cpio`. On another system, set `OPENMS_PREFIX` to an existing development-dependency prefix.

## What a change needs

- A test that shows it. Tests are named `[type] - [target]: behavior`, where the type is one of `property`, `unit`, `integration`, `failure`, `edge`, `cli`, `fuzz`, or `regression`. Tests live in `tests/`, which covers the commands and some internal modules, and beside the code they test in `src/`. Their fixtures sit under `tests/data`.
- A job that has an optimized route for a count or a check is tested against a plain recount, as the naive recounts in `tests/test_check.zig` are.
- The FASTA parser reports malformed input with named errors, the `Error` set in `src/fasta.zig`. The edges and fuzz stages check that no job crashes on the edge files or on mutated inputs.
- Output a change does not mean to alter stays byte for byte what it was.
- A change to zpx's speed is checked with a suite's `ab REV` mode, which first checks that zpx at `REV` and the working tree give the same rows, then times them in batches on the same machine.

## The wiki

These pages live in `wiki/` in the repository. One script draws their figures, a light and a dark version of each, into `wiki/assets/`. It runs in the Python environment that `tools/install.sh python` creates:

<!-- run: skip rewrites the figures in wiki/assets of the checkout -->
```console
$ tools/venv/bin/python -I -B wiki/assets/figures.py
```
