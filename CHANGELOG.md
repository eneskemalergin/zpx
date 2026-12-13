<!-- markdownlint-disable MD024 MD034 -->

# Changelog

All notable changes to zpx are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project follows [Semantic Versioning](https://semver.org/). Until 1.0, any version may change the commands, their output, and the API.

## [Unreleased]

## [0.3.1] - 2026-12-13

zpx no longer overwrites or floods a file it is reading, and it reads databases that it refused before: those with stop codons, such as Ensembl's, and NCBI's nr. Jobs take more input files and more modifications on a peptide. Space files, tables, and definitions made with 0.3.0 stay valid, and the same settings give the same peptides, masses, and decoys.

Two changes need action:

- **Check every database whose path you also gave as an output.** Versions 0.2.0 and 0.3.0 replaced it with the report or the space file, and ended with exit status 0.
- **Change library calls that list inputs or read the peptides of each input.** The entries under Changed name the new calls.

### Added

- **More input files** (`zpx decoy`, `zpx check`, `zpx space`): a job takes up to 65,535 files instead of 64, such as a metaproteome with one file an organism. `zpx space` counts the peptides of each file, and those that only this file holds, for all of them.
- **More modifications** (`--max-variable`, `^N`): a peptide carries up to 12 variable modifications instead of 5. Version 0.3.0 cannot read a definition or a space file that allows more than 5.
- **Stop codons counted** (`zpx check`): each input in the report has `ending_stops`, the proteins that end in a `*`, and `inside_stops`, the `*` inside a protein.

### Changed

- **Lifted limits**:
  - Rule files and definition files may be of any size, and a rule may have any number of patterns and positions.
  - A decoy or entrapment tag may be of any length.
  - `--entrapment-copies` takes up to 255, and `zpx check` takes up to 49 tags of your own.
- **Largest mass change** (`--fixed`, `--variable`): a modification changes a mass by at most 288,230,376 Da, half of what it was.
- **Modification declared twice** (`--fixed`, `--variable`): the message now says to give all the sites in one declaration.
- **Library**:
  - `streams.Inputs` points at the caller's list, which has to be in the order of the roles. `streams.Inputs.order` sorts a list, and takes the place of `streams.Inputs.add`.
  - `space.Space.holdings` takes the place of `space.Built.holdings`. `space.run` copies the counts to `space.Request.holdings`, and `space.FileReader.holdings` takes an allocator. The caller frees both with `space.Holdings.deinit`.
  - `mods.Placement` has room for 16 modifications instead of 9.
  - `space.FilePeptidoforms` reads a space file faster.

### Fixed

- **Outputs that are inputs** (`zpx digest`, `zpx decoy`, `zpx check`, `zpx space`): a job stops with status 2, before it writes anything, when an output would go into a file it reads.
  - Before, `--report` or `--output` with the path of an input replaced that input.
  - Before, a job that appended to its own input read its own output without end and filled the disk.
- **Interrupted jobs**: a job stopped by Ctrl-C, `kill`, or a closed terminal removes its scratch files and its unfinished output. Before, it left them behind.
- **Stop codons** (every command that reads FASTA): a `*` no longer stops a job, so the protein files of Ensembl, SGD, and PomBase can be read.
  - A `*` at the end of a protein is left out.
  - A `*` inside a protein is read as X. The peptide that holds it has no mass, and coordinates stay those of the file.
- **NCBI nr** (every command that reads FASTA): the byte 0x01 between the merged headers of one sequence is kept in the description. Before, it stopped the job.

## [0.3.0] - 2026-12-10

zpx builds search spaces without an enzyme, as searches for HLA peptides need them, and counts how many peptides only one input holds. It writes and reads space files faster, and keeps to its stated memory on databases where many peptides share a mass. Space files, tables, and definitions made with 0.2.0 stay valid, and the same settings give the same peptides, masses, and decoys.

Three changes need action:

- **Give `--length` a maximum with `--specificity none`.** `zpx digest` and `zpx space` stop with status 2 without one, because every substring of a protein is then a peptide. A definition file that leaves it open still works.
- **Write decoy databases again that 0.2.0 made from a named pipe.** With `--order targets-first` or `--entrapment-copies`, a pipe such as `<(zcat db.fa.gz)` gave a file without decoys or entrapment proteins, and exit status 0.
- **Read only the first line where a script expects one count line.** `zpx space` with `--format count` or `--format mzpithos` prints more lines after it when the space has two inputs or more.

### Added

- **Sets without an enzyme** (`--specificity none`): `zpx digest` and `zpx space` need no rule with it. The set records the profile `no-cleavage`, and its peptides are the same as with any rule.
- **Peptides by input** (`zpx space --format count`, `--format mzpithos`):
  - A line for each input and each role says how many distinct peptides it holds, and how many of them no other input or role holds. For entrapment, the second number leaves out the peptides that a target or a contaminant holds too.
  - I and L count as one letter unless `--identity exact` is given.
  - The library has the same counts in `space.Built.holdings` and `space.FileReader.holdings`, and `space.FileReader.peptideSources` gives the roles that hold one peptide.
- **Masses by position** (`definition.Definition.slotMasses`): a caller gets the exact mass at each position of a peptidoform, terminal groups included, and can build fragment masses without a residue table of its own.
- **Peptidoforms by accession** (`mods.writeUnimodPeptidoform`): the library can write each modification that has a Unimod record as its accession, such as `[UNIMOD:35]`.
- **Row fields by name** (`space.FileReader`): `rowCollision`, `rowStartsProtein`, and `rowEndsProtein` give one field of a space file's row each, so a caller needs no bit masks.

### Changed

- **Speed** (`zpx space`):
  - `--format count` and `--format mzpithos` take less time where no peptide is longer than 63 residues.
  - Peptidoforms and candidates are read faster from a space file.
  - Databases where many peptides share a mass are planned in fewer passes over the proteins.
- **Memory** (`zpx space`): a mass that very many peptides or occurrences share no longer takes a build past the limit its help states, and the table needs less memory.
- **Scratch disk** (`zpx space`): `--format count` and `--format mzpithos` write less where no peptide is longer than 63 residues. A count without an enzyme over a wide range of lengths can hold more there at once than before ([Memory and disk](https://github.com/eneskemalergin/zpx/wiki/Memory-and-Disk)).
- **Library**:
  - `streams.spoolStreams` takes the place of `streams.spoolStandardInput`. It copies named pipes as well as standard input, and `streams.open` takes what it returns.
  - `space.GROUP_BYTES` takes the place of `space.GROUP_FORMS`. It limits the memory for the peptides and forms of one mass, not their number.

### Fixed

- **Named pipes** (`zpx decoy`, `zpx check`):
  - A pipe is copied to scratch first, as standard input is, so every pass over it reads the whole input.
  - `zpx check` no longer stops with an error on a pipe that holds a duplicate.
- **Damaged scratch files** (`zpx space`): the command stops with `system.scratch` when a protein or a peptide it reads back is not the one it wrote. Before, a damaged protein could give wrong peptides with exit status 0.
- **Damaged space files** (`space.FileReader`): a peptide row whose start is damaged is refused with `error.BadSpaceFile`. Before, reading such a row could crash the program.
- **Exact identity** (`zpx space --identity exact`): databases with many peptides that differ only in I and L no longer take far longer than others.
- **Help of `zpx decoy`**: it says that a restriction changes the sites `pseudo-reverse` keeps. The help of 0.2.0 said that no restriction changes which residues move.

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

[Unreleased]: https://github.com/eneskemalergin/zpx/compare/v0.3.1...HEAD
[0.3.1]: https://github.com/eneskemalergin/zpx/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/eneskemalergin/zpx/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/eneskemalergin/zpx/releases/tag/v0.2.0
