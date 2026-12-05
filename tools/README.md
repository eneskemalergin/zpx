# Comparison tools

The peers zpx is compared with: the scripts here install them at pinned versions and adapt them, so that the benchmarks in [bench/](../bench/README.md) can check their output against zpx's and time them. They are separate from the `zpx` runtime, and nothing here checks zpx itself; [validation/](../validation/README.md) does.

## Install

```bash
tools/install.sh all
tools/install.sh --check all
```

Use `python`, `sage`, `openms`, `crux`, `seqkit`, `decoypyrat`, or `cleaver` instead of `all` to select one installation. The script resolves the repository from its own location. `install.sh --check` verifies existing installations using version checks and small digestion fixtures; it does not download or rebuild them.

- [requirements.txt](requirements.txt) pins Pyteomics, pyOpenMS, AlphaBase (with its `numba` extra), RPG, matplotlib, and their Python dependencies.
- [versions.sh](versions.sh) pins the Sage and OpenMS source revisions, the Crux and seqkit release archives, the DecoyPyrat source, and Bioconductor's cleaver source package, each with its SHA-256, plus expected executable versions and OpenMS's native dependency packages.
- [adapters/sage/](adapters/sage/) contains two callers of `sage-core` and their Cargo lockfile: `sage-digest`, Sage's digest alone, and `sage-space`, Sage's peptide database build without its fragment index, with `space.sh`, which writes the database settings `sage-space` reads.
- [adapters/python/](adapters/python/) holds the Python lanes: `digest.py`, `decoy.py`, `check.py`, `forms.py`, and `overlap.py`, each running one job with Pyteomics, pyOpenMS, or (for `digest.py`) AlphaBase. `rules.py` writes the cleavage sites of Pyteomics' and OpenMS's rule expressions. They are Python because those peers are Python libraries.
- [adapters/r/](adapters/r/) holds `cleaver.R`, which writes the cleavage sites of Bioconductor's cleaver from the package's own R sources. cleaver is not installed into R and needs `Rscript` alone; only the rule check of [validation/](../validation/README.md) runs it, once, since R is the slowest peer here.

The installed executables are linked from `tools/bin/`: `sage`, `sage-digest`, `sage-space`, OpenMS's `Digestor`, `DecoyDatabase`, and `FileInfo`, `crux`, `seqkit`, `decoypyrat` (a wrapper that runs its script with the tools Python), and `rpg`.

Python installation needs `uv` and an interpreter with compatible wheels. Sage installation needs Rust/Cargo and `strip`. Native OpenMS installation needs CMake, Ninja, a C++ toolchain, and `patchelf`, which gives the built executable a path relative to its own location. The installer also uses `curl`, `tar`, `unzip`, and `flock`.

The default OpenMS dependency recipe requires Fedora 44 x86_64, with `dnf`, `rpmkeys`, `rpm2cpio`, and `cpio`. It verifies downloaded RPM signatures and unpacks dependencies locally. OpenMS 3.6 also needs Apache Arrow and Parquet 23 or newer, linked shared; the build turns off its Bruker and Thermo raw-file readers, which would fetch more code at configure time, and still fetches three pinned header-only libraries (pylmcf, wnet, wnetalign) while it configures. Set `OPENMS_PREFIX` to an existing development-dependency prefix to use another setup. The recipe does not install system packages.

`TOOL_JOBS` sets parallel build jobs (default 4). `PYTHON` selects the interpreter used to create the Python environment. Installation does not activate an environment or change shell startup files.

Each installation must pass its checks before executable links are created. The installer rejects an existing non-symlink at a link destination and prevents concurrent installations. Run installation separately from comparisons because rebuilding changes the executables being used.

### What the checks establish

The Python check verifies pinned distribution versions and small Pyteomics, pyOpenMS, and AlphaBase digestion examples, and the RPG check one RPG digestion. The Sage check verifies its version, the digest adapter's four profiles, per-protein duplicate handling, decoy-tagged input records, and output, and the database build's counts on a small protein. The native OpenMS check verifies the version token, Trypsin/P peptide multiplicities, a peptide-level reversed decoy, and a FASTA statistics report. The Crux check verifies its version, a digestion, and peptide-reversed decoys; the seqkit check its version, statistics, and duplicate removal; the DecoyPyrat check one reversed and switched protein.

These checks do not compare complete datasets with `zpx`. Every downloaded archive is checked against its pinned SHA-256 before use; a source directory already unpacked is reused as it is. OpenMS's revision string is supplied by the build recipe. Version strings and passing fixtures do not prove that cached source or an executable matches an upstream commit.

## Run the Sage adapter

After installation:

```bash
tools/bin/sage-digest tests/data/digest.fa sage:trypsin_p 2 1 40 count
tools/bin/sage-digest tests/data/digest.fa sage:trypsin_p 2 1 40 tsv
```

Arguments are `INPUT PROFILE MISSED MIN MAX count|tsv [semi]`. The optional `semi` selects Sage's semi-enzymatic digestion: every prefix and suffix of each full peptide, filtered by the length bounds. Profiles are `sage:trypsin`, `sage:trypsin_p`, `sage:lysc`, and `sage:lysc_p`. Missed cleavages must be at most 254; length bounds must satisfy `1 <= MIN <= MAX`.

The adapter uses Sage's FASTA parser and Sage's per-protein full- or semi-specific digestion, writing each protein's peptides before the next, so memory holds one protein's peptides. It retains input records with decoy-tagged identifiers and does not generate decoys or build a search index. Sage deduplicates peptide sequences within each protein, so its counts are not occurrence counts. The adapter creates peptide strings even in count mode. Compare output definitions and settings before comparing elapsed time with another program.

## Run the Sage database build

```bash
tools/bin/sage-space DATABASE.json count
tools/bin/sage-space DATABASE.json tsv
```

`DATABASE.json` is the `database` object of a Sage configuration, `fasta` included. The adapter builds Sage's peptide database on one thread: it reads the whole FASTA, digests it, places static and variable modifications, keeps peptides in the mass window, makes reversed decoys, drops decoys equal to a target, and deduplicates. It does not build the fragment index a search adds. `count` writes the peptide, target, and decoy counts; `tsv` writes one row per peptide: label (1 target, -1 decoy), peptidoform, `f32` mass, protein count, and proteins.

## Run the Python lanes

```bash
tools/venv/bin/python -I -B tools/adapters/python/digest.py pyteomics|pyopenms FASTA MISSED MIN MAX full|semi
tools/venv/bin/python -I -B tools/adapters/python/digest.py alphabase FASTA MISSED MIN MAX full
tools/venv/bin/python -I -B tools/adapters/python/decoy.py pyteomics reverse|shuffle FASTA
tools/venv/bin/python -I -B tools/adapters/python/decoy.py pyopenms reverse|pseudo-reverse|shuffle FASTA
tools/venv/bin/python -I -B tools/adapters/python/check.py FASTA
tools/venv/bin/python -I -B tools/adapters/python/forms.py pyteomics|pyopenms FASTA MISSED MIN MAX MAX_VARIABLE
```

Each script's docstring states the library calls it makes and the zpx profile or method its output matches.
