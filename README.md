<!-- markdownlint-disable MD033 MD041 -->

<p align="center">
  <img src="assets/zpx-icon.svg" alt="zpx" width="180">
</p>

<p align="center">
  Exactly defined peptide sets from protein FASTA. Streaming, native, in Zig.
</p>

<p align="center">
  <a href="https://ziglang.org/download/"><img src="https://img.shields.io/badge/zig-0.16.0-F7A41D?style=flat-square&logo=zig&logoColor=white" alt="Zig 0.16.0"></a>
  <a href="#status"><img src="https://img.shields.io/badge/status-early%20development-C17D10?style=flat-square" alt="Status: early development"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-Apache%202.0-4B9D6E?style=flat-square" alt="Apache 2.0"></a>
</p>

<p align="center">
  <a href="#commands">Commands</a> | <a href="#quick-start">Quick start</a> | <a href="#definition-files">Definition files</a> | <a href="#rule-files">Rule files</a> | <a href="#zig-api">Zig API</a> | <a href="#benchmarks">Benchmarks</a> | <a href="#status">Status</a>
</p>

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/footer-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/footer-light.svg">
    <img src="assets/footer-light.svg" alt="" width="480">
  </picture>
</p>

zpx turns a protein database into the peptides a proteomics search will look for, and says exactly which ones: the enzyme rule, the specificity, the missed cleavages, the length and mass limits, and where each peptide sits in its protein. I am building it as the peptide side of my Zig mass-spectrometry tools, next to [zmz](https://github.com/eneskemalergin/zmz) and mzBridge: digestion, decoys, and database checks for search engines and for people preparing their databases.

It reads one protein at a time, so memory stays bounded by the longest protein. A job whose answer spans the whole database says what it holds: duplicate identifiers and sequences and the peptide comparisons are grouped, and entrapment generation sorted, on scratch disk in buffers of fixed size, and the search space spools its proteins and peptides to that disk and builds in slices of fixed size too. The same input and settings always give the same bytes.

## Commands

The executable is `zpx`:

- `zpx rules`: lists the built-in enzyme rules, explains one rule, and compares two rules bond by bond on a database. Custom rules come from options or a rule file.
- `zpx digest`: full, semi-specific, or non-specific digestion with missed cleavages, length limits, the initiator methionine, and a neutral mass window. Fixed and variable modifications, named from Unimod or by formula in ProForma 2.1 notation, give peptidoforms with exact masses. Writes TSV with coordinates, FASTA, peptidoforms, or counts.
- `zpx decoy`: writes a target-decoy FASTA by reverse, reverse-switch, pseudo-reverse, or shuffle, with contaminant, entrapment, and decoy inputs, shuffled-peptide entrapment proteins, and a JSON report of the target-decoy peptide overlap.
- `zpx mods`: lists the compiled Unimod table, explains one modification (its record, delta, formula, and Unimod's sites), and finds the records, or pairs of records, whose mass matches a shift an open search observed.
- `zpx check`: reads a database to the end and reports malformed records with their line and column, the residue census, duplicate identifiers and sequences, existing decoy tags, and per-role peptide counts.
- `zpx space`: builds the target-decoy search space of a definition: every distinct target peptidoform with its exact mass, how many proteins hold it and the first of them, its peptide-level decoy, and whether that decoy equals a target. Span and peptidoform counts come before the build, which spools the proteins and works in slices of peptide mass, in the same memory however large the space. `--format mzpithos` saves it as one file that processes map and share.

## Quick start

A definition file holds the settings that define a peptide set, so the commands that take one agree on it. The examples below use this one as `peptides.json`:

```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "missed": 2, "length": {"min": 7, "max": 50},
 "fixed": ["[Carbamidomethyl]@C"], "variable": ["[Oxidation]@M"], "max_variable": 2}
```

```bash
zig build -Doptimize=ReleaseFast
zig build test --summary all

zpx rules --explain trypsin
zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 --format count
zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 \
    --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --variable '[Acetyl]@Protein-N-term' \
    --max-variable 2 --format forms
zpx decoy human.fasta --method reverse-switch --digest trypsin > target-decoy.fasta
zpx check target-decoy.fasta --definition peptides.json --decoy-tag rev_
zpx space human.fasta --definition peptides.json --format count
```

A modification is written as in ProForma 2.1's global modifications, `[TERM]@POSITIONS`: a Unimod name (`Oxidation`) or accession (`UNIMOD:35`), a formula (`Formula:C2H3NO`), or a signed mass, then residues and termini (`M`, `S,T,Y`, `N-term:Q`, `Protein-N-term`), and for a variable one an optional cap (`[Phospho]@S,T,Y^2`). A variable modification may replace a fixed one on its position, as with fixed TMT and a variable protein N-terminal acetyl. Masses come from elemental compositions and the AME2020 atomic masses, as exact integers.

Every command exits 0 on success, 1 when it fails, 2 for a usage or settings error, and 141 when the reader closes its output early (`zpx digest ... | head`); `zpx check` also exits 3 when its report is complete but a problem is logged. `zpx --help` lists the commands, and each command's `--help` its options.

## Definition files

A `zpx.definition.v3` JSON object. Unknown fields and repeated keys are refused. Errors name the field path, except a repeated key's, which gives its line, column, and `duplicate field`. Every command checks the whole definition, also the fields it does not use.

Every output records the definition it was made under. The TSV and forms tables of `zpx digest` and the table of `zpx space` start with one line above the column header, `#` and the whole definition with every default written out; without the `#`, that line is a definition file that gives the same peptides. The `check` and `decoy` reports hold it as their `definition` field. A reader of a table skips lines that start with `#`.

- `schema`: `"zpx.definition.v3"`, required. A `zpx.definition.v2` document, which has every field below but `decoys` and `identity`, is also read.
- `rule`: required; a profile name (`"trypsin"`) or a rule object as below.
- `specificity`: `"full"` (default), `"semi"`, or `"none"`.
- `missed`: missed cleavages, 0 by default; not with `"none"`.
- `length`: `{"min": 1, "max": null}`; `null` means unbounded.
- `initiator_met`: also start peptides after a protein-initial M; `false` by default.
- `mass`: `{"min": 0, "max": null}` in daltons; peptides outside it are left out.
- `ambiguity`: `"skip"` (default) leaves out the peptides that need a mass and hold B, J, X, or Z; `"reject"` leaves out every record holding one.
- `fixed`, `variable`: arrays of modifications written as above; `max_variable` (0 to 5) is required with `variable`.
- `strict_sites`: refuse a Unimod modification on a position none of its Unimod sites covers; `false` by default.
- `decoys`: the peptide-level decoys of the search space, `{"method": "enzyme-reverse", "collisions": "flag"}`; `method` may be `"none"`. Not stated by default, and `zpx space` then takes `--decoys`.
- `identity`: `"il"` reads I as L when a decoy is compared with the targets, `"exact"` compares residues as written. Not stated by default, and `zpx space` then takes `--identity`.

## Rule files

`--rule-file PATH`, or a definition's `rule`, takes a `zpx.rule.v1` JSON object for a rule the catalog lacks. `tests/data/digest-rule-*.json` holds one of each kind.

- Every rule has `schema` (`"zpx.rule.v1"`), `name` (its own, not a catalog profile's), `kind`, `alphabet` (`"ABCDEFGHIJKLMNOPQRSTUVWXYZ"`), and `boundary` (`"internal"`).
- `"pockets"`: `direction` (`"after"` or `"before"`), the residues it cuts at (`cut`), and optionally the residues that block a cut (`restrict`: the next residue for `after`, the cut residue for `before`).
- `"context"`: `accept` lists patterns of residues `before` and `after` the bond, nearest first, each with an optional `reject` that vetoes it; a top-level `reject` vetoes any cut. A position is a residue string or `{"include": "...", "exclude": "..."}`.
- `"no_cleavage"`: each protein is one peptide.

Residues are uppercase A to Z, each literal: `X` matches X only.

Requires **Zig 0.16.0** exactly and nothing else. Only x86_64 Linux is tested.

## Zig API

The same jobs are available as the `zpx` package module, exported by `build.zig`; [`src/root.zig`](src/root.zig) lists its modules, and [`examples/`](examples/) has programs, built and run by `zig build examples`, that count a digest and build a search space through it.

## Benchmarks

<p align="center">
  <a href="bench/README.md">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="bench/summary/01-jobs-dark.png">
      <source media="(prefers-color-scheme: light)" srcset="bench/summary/01-jobs-light.png">
      <img src="bench/summary/01-jobs-light.png" alt="Each zpx job against the fastest other tools, as multiples of zpx's wall time and peak memory" width="100%">
    </picture>
  </a>
</p>

Every tool on one CPU and the same inputs, timed only where its output passed the check against zpx's. [bench/](bench/README.md) has time against memory for every tool, memory against database size, what each tool does with a malformed file, and a report per job.

## Status

Early development. The commands, their output, and the API may still change; nothing is promised until a release. Mapping a list of peptides back to their proteins may come in a later version.

zpx stops at the neutral peptide and its mass. It does not read spectra, score matches, estimate FDR, or infer proteins.

## License

Apache 2.0. See [LICENSE](LICENSE). The Unimod table in `src/unimod.zig` is derived from Unimod and distributed under the Design Science License ([DSL.txt](DSL.txt)). The logo and icons in `assets/` adapt the Zig logo and are licensed CC BY-SA 4.0. [NOTICE](NOTICE) has the details.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/footer-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/footer-light.svg">
    <img src="assets/footer-light.svg" alt="" width="480">
  </picture>
</p>

<p align="center"><sub>Cut after each K,<br>a thousand fragments counted,<br>none of them misplaced.</sub></p>
