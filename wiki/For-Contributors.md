# For contributors

How to build zpx, test a change, run the long checks, and time it against other tools.

## Build and test

zpx needs Zig 0.16.0 and nothing else.

```bash
zig build                              # Debug: every bound and allocation checked
zig build -Doptimize=ReleaseFast       # the build to run and to time
zig build test --summary all           # the tests that ship with zpx
```

The repository is laid out by what a file is for:

- **`src/`**: the library and the command line, with one folder per command.
- **`tests/`**: the tests of public behavior, small fixtures, and expected outputs.
- **`examples/`**: programs on the package, built and run by the tests.
- **`validation/`**: the long checks, on whole proteomes. Not part of the package.
- **`bench/`**: the benchmark suites and their reports.
- **`tools/`**: the installer and adapters for the tools zpx is compared with.
- **`wiki/`**: these pages, and the script that draws their figures.

## Three levels of checking

```mermaid
flowchart LR
    A[zig build test<br/>fixtures, seconds to minutes<br/>every change] --> B[validation/check.sh<br/>both build modes and<br/>the built executable]
    B --> C[validation/run.sh<br/>whole proteomes, faults,<br/>leaks, long fuzzing]
    C --> D[bench/SUITE/run.sh<br/>against other tools,<br/>checked then timed]
```

<p align="center"><sub><b>Figure 1.</b> From the quickest check to the longest. Each level assumes the one before it passed.</sub></p>

**Every change:** the quick check runs formatting, the tests in Debug and in ReleaseFast, the release build, and the built executable on the fixtures.

```bash
ZIG="$(command -v zig)" validation/check.sh
```

**Before a release, or after a change to how a job reads, digests, or holds a database:** the validation stages run on whole proteomes.

```bash
bench/lib/corpus/make.sh all       # download the proteomes, once
validation/run.sh                  # the human proteome
validation/run.sh --full           # adds whole Swiss-Prot and the long fuzz run
```

- **On the Debug build**, which checks every bound and allocation:
  - `determinism`: the same bytes on a second run, with scratch in memory, and from standard input; and no leaks.
  - `faults`: a full disk or a closed pipe ends the job cleanly, with no scratch left.
  - `fuzz`: the parsers survive many more mutated inputs than the tests try.
  - `oracle`: zpx equals a second implementation written only for checking.
  - `rules`: every catalog profile equals the published rule it is named for.
- **On the ReleaseFast build**, only after Debug is clean:
  - `release`: the release build writes the Debug build's bytes.
  - `memory`: each job stays within the memory its `--help` states.

**To compare with other tools:** install them once, then run a suite. Each suite checks every tool's output against zpx's before it times anything.

```bash
tools/install.sh all
bash bench/digest/run.sh check       # compare outputs, no timing
bash bench/digest/run.sh release     # check, time, and write the report
```

## What a change needs

- A test that shows it. Tests are named `[type] - [target]: behavior`, live in `tests/` when they are about public behavior, and never read files outside the repository.
- Every fast path keeps a plain reference in the tests that it is compared with.
- Untrusted input still cannot crash zpx: lengths, offsets, and counts are checked before use, and a failure returns a named error.
- Output a change does not mean to alter stays byte for byte what it was.
- A speed claim comes with timings from before and after on the same machine, and equal outputs.

## The wiki

These pages live in `wiki/` in the repository. The figures are drawn by one script, in a light and a dark version:

```bash
tools/venv/bin/python -I -B wiki/assets/figures.py
```

The example outputs on these pages are real zpx output, the proteome counts come from `validation/run.sh`, and the timings from the benchmark reports. If you change what zpx writes, run the commands on the page again and update it.
