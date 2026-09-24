# Local tools

Status: **Active** (last updated: 2026-09-10)

This directory holds local development tools, peer source snapshots, and narrow adapters. It is not the old Zig digest experiment; that remains under `experiments/digest/`.

Git exposes the maintained scripts, dependency pins, documentation, and adapter source. Installations, downloads, source snapshots, and build outputs stay ignored. None are production imports, supported runtime dependencies, or release artifacts.

## Check the repository

From the repository root:

```bash
ZIG=/path/to/zig-0.16.0/zig tools/check.sh
```

`check.sh` checks formatting, runs Debug and ReleaseFast tests, rejects ReleaseSmall, builds the ReleaseFast executable, and checks its CLI behavior. It accepts no arguments and does not install or compare peers. Both `check.sh` and `install.sh` resolve paths from their own location, so you can invoke them by absolute path from another directory.

Checks build from the existing checkout. Do not add source copies, package archives, or extracted-tree builds to routine verification. CLI checks use small temporary fixtures that are removed on exit; they include exact digest help, canonical profile listing and inspection, supported-profile validation, and closed-pipe failures in count, TSV, and FASTA modes.

The ignored local checker `tools/check-rule-sources.py` records the audit's source-mapping checks. After building ReleaseFast, run it with `tools/venv/bin/python tools/check-rule-sources.py`. It reads Pyteomics 5.0.1 dictionaries and the pinned local OpenMS enzyme XML, checks exact selectors and expressions, and compares internal cuts on every A-Z sequence of length zero through three plus longer context fixtures. It does not compare complete peer digestion policies. This optional local check is separate from `check.sh` and is not a clean-checkout dependency.

## Path-selected tools

The local workflow uses two path-selected tools:

- `ZIG`: the pinned Zig 0.16.0 compiler.
- `ZEBRAC`: the local benchmark and resource-measurement runner.

Set these variables when invoking local work:

```bash
ZIG=/path/to/zig-0.16.0/zig
ZEBRAC=/path/to/zebrac
```

Pass these paths explicitly or through the corresponding environment variables. Do not silently substitute a system `zig`, an unrelated benchmark runner, or a similarly named executable.

Neither executable is stored in this repository. The external installations below support the private root checks and the [September 9 comparison](../experiments/digest-tools-bench/results/root-20260909/README.md). Their source revisions and acquisition procedures are not retained, so they are not reproduced clean-checkout dependencies. No accepted product performance gate exists.

The September 9 digest comparison uses these observed installations:

- `/home/eke/bin/zig`, selecting `/home/eke/.local/share/mise/installs/zig/0.16.0/zig`. `version` reports `0.16.0`; both digest builds use `-Doptimize=ReleaseFast` and the local native target.
- `/home/eke/bin/zebrac`, reporting `0.6.2`. A two-sample probe succeeds with hardware counters. This version records wall time, peak RSS, faults, and hardware counters, but no CPU-time field or individual samples.

The September 9 timing record keeps its original `tools/peers/digest/bin/python` path. That duplicate Python environment has been removed: its interpreter and package versions match `tools/venv/`, and its installed package code and native libraries are identical. Use `tools/venv/bin/python` for new runs of `experiments/digest-tools-bench/compare_root.py`. Historical commands and measurements are not rewritten.

The comparison harness does not install tools or build artifacts. `shared/common.py` supplies its streaming FASTA iterator. Python comparisons normalize inputs to uppercase and include imports, parsing, digestion, and counting when timed. Filtered pyOpenMS jobs use `ProteaseDigestion.digest`; open-length jobs use `peptideCount`. The existing `StringView(bytes)` probe returns incorrect bytes, so `digestUnmodified` remains excluded. The old OpenMS 2.6 bundle under `experiments/digest-tools-bench/.deps/openms/` still fails to load `libQt5Core.so.5`; the new native build does not use it.

## Install the peers

From the repository root, run the following commands. The installer builds all peers by default:

```bash
tools/install.sh all
tools/install.sh --check all
```

Use `python`, `sage`, or `openms` instead of `all` to select one tool. `--check` checks versions and actual digestion output without downloading, compiling, or changing installed tools. It creates and removes temporary fixtures. Every installation runs the same checks before publishing executable links.

The verified host is Fedora 44 x86_64, with GCC 16.2.1, CMake, Ninja, Rust/Cargo 1.98.0, uv, and CPython 3.14.7. The installer also needs `curl`, `tar`, `flock`, and `strip`; the default OpenMS dependency setup uses `dnf`, `rpmkeys`, `rpm2cpio`, and `cpio`. It downloads signed Fedora packages and unpacks them locally. It never installs a system package, changes shell startup files, or activates a venv. These builds still use the host's standard runtime libraries; this is not a portable binary bundle.

`TOOL_JOBS` controls parallel builds (default 8). `PYTHON` selects an already installed interpreter when creating the venv. `OPENMS_PREFIX` may name an existing OpenMS development-dependency prefix; otherwise the installer uses the pinned Fedora 44 packages in `versions.sh`. Wheels must be available for the selected Python and platform. Missing prerequisites or unavailable pinned downloads fail the installation rather than selecting a different version. A failed peer check does not publish its executable link.

The current local layout is:

```text
tools/
  check.sh          repository format, test, build, and installed-CLI checks
  install.sh        peer builds and their version and digestion checks
  versions.sh       source revisions and native dependency pins
  requirements.txt  Python distribution pins, including transitive dependencies
  adapters/sage/    digest-only caller of the pinned sage-core library
  bin/              sage, sage-digest, and Digestor links
  venv/             active Pyteomics and pyOpenMS environment
  src/              unpacked Sage and OpenMS source snapshots
  build/            native builds, downloads, local dependencies, and Cargo cache
```

Keep `src/` and the OpenMS build and dependency directories: `Digestor` uses their library and enzyme-data paths. The executable carries the local dependency paths, so no `LD_LIBRARY_PATH` setup is required. Repeated installs reuse sources and build outputs. The installer refuses to replace a non-symlink in `bin/` and prevents concurrent installs.

Do not install tools while running comparisons: the executable links point into the mutable build directories.

## Built peers and comparison limits

- `tools/venv/bin/python`: CPython 3.14.7, Pyteomics 5.0.1, and pyOpenMS 3.5.0, provisioned with `uv pip sync` from `requirements.txt`. These are pinned Python distributions, not local source builds of their libraries. Version checks and explicit cleavage fixtures pass.
- `tools/bin/sage`: built from Sage tag `v0.14.7`, commit `99407db6e3754b31a9b88b7316a0aee67293c93f`. The upstream Cargo packages and executable report `0.14.6`. The upstream lockfile's `time 0.3.34` fails with the installed Rust compiler; the recipe pins `time 0.3.36` and its `time-macros 0.2.18` dependency before the locked Release build. Sage digestion source is unchanged.
- `tools/bin/sage-digest`: the small adapter in `adapters/sage/`, built against that same `sage-core` snapshot with its own retained Cargo lockfile. It uses Sage's FASTA parser, one Rayon thread, full-specific digestion, and no fragment index, modifications, decoy generation, hashes, or internal benchmark loop. It keeps input records with decoy-tagged names. Sage drops empty records and deduplicates peptide sequences within each protein. Its counts are not occurrence counts. It does not normalize lowercase input. `missed` is limited to 254 because the upstream loop adds one in `u8`.
- `tools/bin/Digestor`: the native OpenMS executable and library, built with GCC in Release mode. The official `release/3.5.0` tag points to commit `c49149d47d6fcc76d1271d87d3a7fad15d2219de`, but that commit declares and reports `3.6.0`. The snapshot directory names retain the tag spelling; do not call this a verified 3.5.0 binary or assume it is the wheel's exact source. GUI, docs, tool-description generation, and update checks are disabled. The build produces the `Digestor` target and its required libraries, not the entire OpenMS tool suite. The pinned enzyme definitions are in `src/openms-3.5.0/share/OpenMS/CHEMISTRY/Enzymes.xml`. Help emits an upstream `stty` warning without a terminal; digestion succeeds. Use `.fasta` for output, or explicitly set `-out_type fasta`.

Example invocations, with explicit settings:

```bash
tools/bin/sage-digest data/digest/ecoli.fasta sage:trypsin_p 2 6 40 count
tools/bin/Digestor -in data/digest/ecoli.fasta -out /tmp/ecoli-peptides.fasta \
    -enzyme Trypsin/P -missed_cleavages 2 -min_length 6 -max_length 40 -threads 1
tools/venv/bin/python experiments/digest-tools-bench/compare_root.py verify \
    --fasta data/digest/ecoli.fasta --profile trypsin-with-x
tools/venv/bin/python experiments/digest-tools-bench/compare_root.py verify-tools \
    --fasta data/digest/ecoli.fasta --profile trypsin-with-x
```

`verify` compares ordered root and experiment occurrences with the Python oracle, including the known Pyteomics terminal duplicates. `verify-tools` compares root identifier/peptide multiplicities with native `Digestor` for the four OpenMS-derived canonical profiles. For `trypsin-no-proline` and `lys-c`, it compares with Sage after per-record sequence deduplication. This projection is explicit; it does not establish coordinate or occurrence-count parity with Sage. There is no equivalent Sage profile for the trypsin exception context. Restricted Sage profiles are named separately (`sage:trypsin`, `sage:lysc`) and are not root aliases for the OpenMS-derived profiles with their `X` cuts.

These verification jobs are not timing jobs. Native `Digestor` writes FASTA, the Sage adapter builds peptide strings, and root count mode does neither. Any future zebrac comparison must name those different jobs and check their results first. The [validation record](../experiments/digest-tools-bench/results/root-tools-20260909/README.md) records the checks made after this installation; the older timing report remains unchanged.

## Tool ownership

This README owns the current peer records. For additional tools, record here or in a tool-specific README:

- tool name, version, source revision, and platform;
- whether it is built, downloaded, unpacked, or wrapped locally;
- the command used to build or obtain it;
- required dependencies and environment;
- verification or identity checks;
- the experiment or product gate that consumes it;
- known failures, unsupported modes, and replacement plans.

Document broken or incomplete tools as unavailable. Do not silently replace a historical experiment peer with a new build or change the meaning of its recorded results.

Production code must not import from or invoke tools under this directory. Production gates may use a local tool only when the owning active plan records its trust boundary, exact path contract, version or source identity, and failure behavior.
