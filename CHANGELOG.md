<!-- markdownlint-disable MD024 MD034 -->

# Changelog

All notable changes to zpx are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project follows [Semantic Versioning](https://semver.org/). Until 1.0, a minor version may change the commands, their output, and the API.

## [Unreleased]

## [0.3.0] - 2026-12-10

Two changes need action:

- **Give `--length` a maximum with `--specificity none`.** `zpx digest` and `zpx space` stop with status 2 without one, because every substring of a protein is then a peptide. A definition file that leaves it open is read as before.
- **Write decoy databases again that 0.2.0 made from a named pipe.** With `--order targets-first` or `--entrapment-copies`, a pipe such as `<(zcat db.fa.gz)` gave a file without decoys or entrapment proteins, and exit status 0.

### Added

- **Sets without an enzyme** (`--specificity none`): `zpx digest` and `zpx space` need no rule with it. The set records the profile `no-cleavage`, and its peptides are the same as with any rule.
- **Peptides by input** (`zpx space --format count`, `--format mzpithos`): with two inputs or more, a line for each input and each role says how many distinct peptides it holds, and how many no other input or role holds. I and L count as one letter unless `--identity exact` is given.
  - For entrapment, that is the number of peptides a target or a contaminant does not also hold.
  - In the library, `space.Built.holdings` has the same counts, `FileReader.holdings` counts them from a space file, and `FileReader.peptideSources` gives the roles that hold one peptide.
- **Peptidoforms by accession** (`mods.writeUnimodPeptidoform`): writes a peptidoform with `[UNIMOD:35]` for each modification that has a Unimod record, where `mods.writePeptidoform` writes the terms as they were declared.
- **Row fields by name** (`space.FileReader`): `rowCollision`, `rowStartsProtein`, and `rowEndsProtein` give one field of a space file's row from its index, without the bit masks `rowFlags` needs.
- **Masses by position** (`definition.Definition.slotMasses`): the exact mass at each position of a peptidoform, terminal groups included, so a caller can build fragment masses without a residue table of its own.

### Changed

- **Speed** (`zpx space`, `space.FilePeptidoforms`, `space.FileCandidates`): `--format mzpithos` and `--format count` take less time where no peptide is longer than 63 residues, and reading peptidoforms or candidates from a space file takes less time too.
- **Scratch disk** (`zpx space`): `--format mzpithos` and `--format count` write less to scratch where no peptide is longer than 63 residues. A count without an enzyme over a wide range of lengths can hold more there at once than before, about 5 GB for the human proteome at lengths 8 to 63.
- **Memory** (`zpx space`): a peptide mass that occurs by the hundred thousand, or that as many peptides share, no longer takes the build past the 40 MiB its help states. Counting Swiss-Prot with trypsin at default lengths peaks at 18 MiB instead of 57, and proteins of isobaric residues without an enzyme under 30 MiB instead of up to 110. Slices are smaller, so the table of the human proteome peaks at 16 MiB instead of 21.
- **Speed on crowded masses** (`zpx space`): a database with many such masses is planned in a few passes over the proteins instead of two for each mass.
- **Library**: `space.GROUP_BYTES` takes the place of `space.GROUP_FORMS`: it bounds what the peptides and forms of one mass may take in memory.

### Fixed

- **Exact identity** (`zpx space --identity exact`): the time no longer grows with the square of the number of peptides that differ only in I and L.
- **Named pipes** (`zpx decoy`, `zpx check`): a pipe is copied to scratch first, as standard input is, so every pass over it reads the whole input. `check` stopped with an error on a pipe that held a duplicate.
- **Damaged scratch files** (`zpx space`): the command stops with `system.scratch` when a protein or a peptide it reads back is not the one it wrote. Before, a damaged protein could give wrong peptides with exit status 0.
- **Damaged space files** (`space.FileReader`): a peptide row whose start is damaged is refused with `error.BadSpaceFile`. Before, reading such a row could crash the program.
- **Restrictions** (`zpx decoy --help`): the help says that a restriction changes the sites `pseudo-reverse` keeps. In 0.2.0 it said that no restriction changes which residues move.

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

[Unreleased]: https://github.com/eneskemalergin/zpx/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/eneskemalergin/zpx/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/eneskemalergin/zpx/releases/tag/v0.2.0
