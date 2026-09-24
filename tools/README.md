# Local tools

Status: **Active** (last updated: 2026-09-24)

This directory holds repository checks, peer installation scripts, dependency pins, adapters, and local peer installations. Installed tools, downloaded sources, and build outputs stay ignored. Production code does not import or invoke them.

## Current verification

These checks run from the repository root and check different things:

```bash
ZIG=/path/to/zig-0.16.0/zig tools/check.sh
tools/install.sh --check all
# Optional, when the local checker and peers are present.
tools/venv/bin/python -I tools/check-rule-sources.py
```

- `check.sh` checks formatting, runs Debug and ReleaseFast tests, rejects ReleaseSmall, builds the ReleaseFast executable, and checks its CLI behavior. The September 24 run passes 79 tests in each mode and the installed CLI checks. Those checks cover profile inspection, custom rules, path/stdin input, diagnostics, and output failures in count, TSV, and FASTA modes. It does not install or compare peers.
- `install.sh --check all` checks installed Python distribution versions, Sage's reported version, and the native OpenMS version token. It checks small digestion fixtures, including Sage's per-protein sequence deduplication and decoy-tagged records, four Sage profiles, four pyOpenMS profiles, and native OpenMS Trypsin/P peptide multiplicities. These checks pass on September 24. They do not invoke `zpx` or compare full datasets.
- The ignored local `check-rule-sources.py` checks the catalog against installed Pyteomics dictionaries and the local OpenMS enzyme XML. The September 24 run passes 39 source mappings and 713,154 internal-site comparisons: every A-Z sequence of length zero through three plus seven longer fixtures. It checks selectors, expressions, recorded revisions, fixture references, and internal cuts. It rejects Python's `-O` mode, which would disable its assertions. This optional file is separate from `check.sh` and is not required for a clean checkout.

Build `zpx` before running the source checker; it uses `zig-out/bin/zpx` without rebuilding it. The checker reads Pyteomics 5.0.1 and `src/openms-3.5.0/share/OpenMS/CHEMISTRY/Enzymes.xml` under this directory. It checks the catalog's recorded OpenMS revision against its expected pin, but does not authenticate the local XML against an upstream checkout. Internal-site agreement does not establish equality of peptide coordinates, occurrence counts, missed-cleavage behavior, or complete peer digestion output.

The September 24 catalog contains 71 runnable profiles and 84 source mappings. Of those mappings, 43 are marked `validated` and 41 are marked `missing` (40 Cleaver and one PeptideCutter). Thirty-five profiles have only mappings marked `missing`. The fixture labels are recorded metadata; listing profiles or running the root tests does not rerun external checks.

Both shell scripts resolve paths from their own location. `check.sh` accepts no arguments. `install.sh --check` creates temporary fixtures but does not download, compile, or change installed tools.

Checks build from the existing checkout. Do not add source copies, package archives, or extracted-tree builds to routine verification. Never run `zig fetch` or `zig build --fetch` against the live repository or worktree. Local package staging can recursively copy itself when its destination is inside the source tree.

## Path-selected tools

Set the compiler and benchmark runner paths explicitly:

```bash
ZIG=/path/to/zig-0.16.0/zig
ZEBRAC=/path/to/zebrac
```

The September 24 checks use `/home/eke/bin/zig`, reporting `0.16.0`, and `/home/eke/bin/zebrac`, reporting `0.6.2`. Neither executable is stored here, and their acquisition procedures are not retained in this repository. Do not silently substitute a system compiler or another benchmark runner.

Use ReleaseFast builds for timing. This zebrac version measures wall time, peak RSS, page faults, and hardware counters. Its JSON contains summaries rather than individual samples and has no CPU-time field. No accepted product performance threshold exists.

## Install the peers

The installer builds all peers by default:

```bash
tools/install.sh all
tools/install.sh --check all
```

Use `python`, `sage`, or `openms` instead of `all` to select one peer. Each installation runs the same version and digestion checks before publishing executable links.

The verified host is Fedora 44 x86_64 with GCC 16.2.1, CMake 4.3.0, Ninja 1.13.2, Rust/Cargo 1.98.0, uv 0.12.15, and CPython 3.14.7. The installer also needs `curl`, `tar`, `flock`, and `strip`; the default OpenMS dependency setup uses `dnf`, `rpmkeys`, `rpm2cpio`, and `cpio`. It downloads signed Fedora packages and unpacks them locally. It does not install system packages, change shell startup files, or activate a venv. Builds use the host's standard runtime libraries and are not portable binary bundles.

`TOOL_JOBS` controls parallel builds (default 8). `PYTHON` selects an installed interpreter when creating the venv. `OPENMS_PREFIX` may name an existing OpenMS development-dependency prefix; otherwise the installer uses the Fedora 44 package pins in `versions.sh`. Wheels must exist for the selected Python and platform. Missing prerequisites or unavailable pinned downloads fail installation. A failed peer check does not publish its executable link.

The local layout is:

```text
tools/
  check.sh              repository format, test, build, and installed-CLI checks
  check-rule-sources.py  optional ignored local source-table and cut comparison
  install.sh            peer builds and version and digestion checks
  versions.sh           source revisions and native dependency pins
  requirements.txt      Python distribution pins, including transitive dependencies
  adapters/sage/        digest-only caller of the local sage-core snapshot
  bin/                  sage, sage-digest, and Digestor links
  venv/                 Pyteomics and pyOpenMS environment
  src/                  unpacked Sage and OpenMS source snapshots
  build/                native builds, downloads, local dependencies, and Cargo cache
```

Keep the source, OpenMS build, and dependency directories: native `Digestor` uses their library and enzyme-data paths. No `LD_LIBRARY_PATH` setup is required by the current build. The installer refuses to replace a non-symlink in `bin/` and prevents concurrent installs. Do not install while running comparisons because the executable links point into mutable build directories.

### Source and build checks that remain missing

`versions.sh` records the requested source revisions. `source_tree()` reuses a nonempty download archive and an existing source directory without checking their contents against those revisions. `--check` does not compare cached sources with upstream, establish that binaries were rebuilt from current adapter source, or rebuild peers. OpenMS's reported revision is supplied by the build recipe, so that banner is not independent proof of source identity. The September 24 review checks existing installations; it does not repeat installation or verify cached source contents against upstream.

Before attributing a new measurement to a source revision, check the source and build used for that measurement. Passing the version and fixture checks alone is insufficient.

## Peer versions and behavior

- `tools/venv/bin/python`: reports CPython 3.14.7. Pyteomics 5.0.1, pyOpenMS 3.5.0, and the other distribution pins pass the checks against `requirements.txt`. The installation command is `uv pip sync` through `install.sh python`; these are installed Python distributions, not local source builds.
- `tools/bin/sage`: reports `sage 0.14.6`. The recipe requests tag `v0.14.7`, commit `99407db6e3754b31a9b88b7316a0aee67293c93f`; the upstream package version differs from that tag. The recipe pins `time` to `0.3.36` before the locked Release build for compiler compatibility.
- `tools/bin/sage-digest`: calls `sage-core` through `adapters/sage/` with its retained Cargo lockfile. It uses Sage's FASTA parser, one Rayon thread, and full-specific digestion. It does not build a fragment index or generate decoys. It retains records with decoy-tagged identifiers. Sage drops empty records, does not uppercase lowercase input, and deduplicates peptide sequences within each protein. Its counts are not occurrence counts. The adapter limits missed cleavages to 254 because the upstream loop adds one in `u8`.
- `tools/bin/Digestor`: reports `3.6.0` and revision `c49149d`. The recipe requests tag `release/3.5.0`, commit `c49149d47d6fcc76d1271d87d3a7fad15d2219de`, and builds the native executable and required libraries with GCC in Release mode. The source and build directory names retain `3.5.0`; the executable reports `3.6.0`. Do not treat it as the same build as the pyOpenMS 3.5.0 wheel. GUI, docs, tool-description generation, and update checks are disabled. Help still emits an upstream `stty` warning without a terminal; digestion checks pass. Use a `.fasta` output path or set `-out_type fasta`.

Example peer invocations with explicit settings:

```bash
tools/bin/sage-digest data/digest/ecoli.fasta sage:trypsin_p 2 6 40 count
tools/bin/Digestor -in data/digest/ecoli.fasta -out /tmp/ecoli-peptides.fasta \
    -enzyme Trypsin/P -missed_cleavages 2 -min_length 6 -max_length 40 -threads 1
```

These commands run peers; they do not compare them with `zpx`. On normalized uppercase A-Z sequences with matching length and missed-cleavage settings, `sage:trypsin_p` corresponds to root `trypsin-no-proline`, and `sage:lysc_p` corresponds to root `lys-c`, after explicitly deduplicating peptide sequences per input record. This does not compare coordinates or occurrence counts. Restricted Sage profiles (`sage:trypsin` and `sage:lysc`) are different from the OpenMS-derived root profiles that also cut at literal `X`.

Native `Digestor` writes FASTA, and the Sage adapter creates peptide strings even in count mode. Root count mode does neither. Name the work performed by each timed command and compare its results before interpreting elapsed times.

### pyOpenMS StringView limitation

The September 24 `StringView(bytes)` probe fails with the installed pyOpenMS 3.5.0: inputs of 7, 112, and 1,792 bytes return different bytes from `getString()`, even while the Python input remains alive. The probes use repeated `AKPAKXR`; reported lengths match, but contents do not. Do not use this construction as evidence for `digestUnmodified` comparisons. The current peer fixtures use `AASequence.fromString()` and `ProteaseDigestion.digest()` instead.

## Unavailable comparison records

The previously documented `experiments/digest-tools-bench/compare_root.py` and `shared/common.py` are absent. Its `verify` and `verify-tools` commands cannot run. The referenced September 9 reports under `results/root-20260909/` and `results/root-tools-20260909/` are also absent. This checkout cannot substantiate their reported dataset equality or timing results from those files.

The old `tools/peers/digest/bin/python` environment and `experiments/digest-tools-bench/.deps/openms/` bundle are absent too. Claims that the removed Python environment is byte-identical to the current one or that the removed OpenMS bundle still fails to load Qt5 cannot be checked here.

Restoring a repeatable root-versus-peer comparison requires an available driver, exact input records, peer settings, and a stated comparison for each peer. Retain the resulting commands and reports. The working checks above do not replace the missing dataset comparisons.

## Tool records

Record each tool's version, requested source revision, platform, acquisition command, dependencies, checks, callers, and known limitations here or in a tool-specific README. Distinguish a configured source pin from a checked source tree and a passing fixture from a full dataset comparison.

Document unavailable tools as unavailable. Do not replace a historical peer with a new build and attribute the old measurements to it. A required product check may use a local tool only when its active plan records the tool path, version or source checks, and failure behavior.
