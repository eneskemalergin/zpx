<!-- markdownlint-disable MD024 MD034 -->

# Changelog

All notable changes to zpx are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project follows [Semantic Versioning](https://semver.org/). Until 1.0, a minor version may change the commands, their output, and the API.

## [Unreleased]

### Changed

- `zpx space --format mzpithos` and `--format count` take about a third to two thirds of the CPU time where no peptide may be longer than 63 residues, and write about a sixth to a third of the scratch. The bytes and the counts are the same. It applies by itself when no input holds decoys, the variable modifications take at most four groups of residues, and the proteins have at most about 30 million residues, or about 24 million where every span of 12 to 25 residues is a peptide.
- The library's `FilePeptidoforms` starts without a first pass over the file and gives each form in less time: it places only the peptides whose sites and protein ends allow the mass it is reading. This holds when no residue is open to two variable modifications, no terminal modification is fixed, and none is for a residue at an end; other definitions take the time they took. `FileCandidates` asks for residues before it reaches them. Both give the same results in the same order.

### Fixed

- **Damaged space files** (`space.FileReader`): a peptide row whose start is damaged is refused with `error.BadSpaceFile`. Before, reading such a row could crash the program.
- `zpx check`, and `zpx decoy` with `--order targets-first` or `--entrapment-copies`, read a named pipe such as `<(zcat db.fa.gz)` as they read standard input: copied to scratch first, so each pass reads the whole input. A second pass used to find the pipe empty, so `decoy` wrote no decoys with exit status 0, and `check` failed on any duplicate as an input that changed between its reads.
- `zpx space` stops when a protein read back from scratch is not the one it wrote (`system.scratch`). A damaged one could give wrong peptides with exit status 0. It also stops when the modified forms of a crowded mass end early on scratch, where it could crash.
- `zpx decoy --help` states that a restriction changes the sites `pseudo-reverse` keeps, while `reverse-switch` moves the same residues with or without it; the help said a restriction changed neither.
- `zpx space --help` states the build's memory in MiB.
- `zpx rules --explain` leaves no space after `note:` when a source has no note.

## [0.2.0] - 2026-12-04

The first public release of zpx, a streaming Zig library and command line that turns protein FASTA into exactly defined peptide sets. Every job's memory is set by constants, except that it grows with the longest protein, and `space` with a peptide mass that occurs very often; the same input and settings always give the same bytes.

### Added

- **Digestion** (`zpx digest`): full, semi-specific, and non-specific digestion with missed cleavages, length limits, the initiator methionine, and a neutral mass window; output as TSV with coordinates, FASTA, peptidoforms, or counts.
- **Rules** (`zpx rules`): a catalog of named enzyme profiles, each with the sources it was checked against; custom rules from options or a `zpx.rule.v1` file; and a comparison of two rules, bond by bond, on a database.
- **Modifications** (`zpx mods`, and `--fixed` and `--variable` on the digesting commands): Unimod names and accessions, formulas, and mass deltas in ProForma 2.1 notation; exact neutral masses from elemental compositions and the AME2020 atomic masses; lookup of Unimod records by name, accession, or mass.
- **Decoys** (`zpx decoy`): target-decoy FASTA by reverse, reverse-switch, pseudo-reverse, or shuffle, with contaminant, entrapment, and decoy inputs, shuffled-peptide entrapment proteins, and a JSON report of the target-decoy peptide overlap.
- **Database checks** (`zpx check`): malformed records with their line and column, the residue census, duplicate identifiers and sequences, decoy tags, and per-role peptide counts, as a JSON report.
- **Search space** (`zpx space`): every distinct target peptidoform of a definition with its exact mass, the proteins that hold it, its peptide-level decoy, and whether that decoy equals a target; counts before the build.
- **Search-space file** (`zpx space --format mzpithos --output PATH`): the space as one mzPithos file of kind `zpx.space`, holding its peptides with their missed cleavages and site counts, every occurrence, the proteins with their descriptions, and the inputs by content, with decoys and modified forms derived from its definition when it is read; the library maps it read-only, answers mass windows, renders the table from it, and gives the peptidoforms of any mass range in ascending mass, each with a stable key. A space past 4,294,967,295 residues or occurrences, such as a metaproteomic catalog, is written as kind version 4 and read through `space.wide`.
- **Definition files**: one `zpx.definition.v3` JSON document holds the settings that define a peptide set, the search space's decoys and identity policy included, so the commands that take one agree on it. The `tsv` and `forms` tables of `digest` and the table of `space` start with a `#` line that records the definition, and both reports hold it as `definition`.
- **Library**: the same jobs as the `zpx` Zig package module, with example programs under `examples/`.
- **Bounded buffers**: a job whose answer spans the whole database groups and sorts on scratch disk in buffers of fixed size; `--in-memory` keeps that data in memory instead.
- **Errors**: every failure prints one line, `zpx: [WHERE: ]FAULT error: WHAT [CODE]`, naming the file and position or the option at fault, whose fault it is, and a code a script can read, then a hint line where the fix is known; the exit status follows the fault. A library caller gets the same line from `failure.Failure.write`.

[Unreleased]: https://github.com/eneskemalergin/zpx/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/eneskemalergin/zpx/releases/tag/v0.2.0
