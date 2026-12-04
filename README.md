<!-- markdownlint-disable MD033 MD041 -->

<p align="center">
  <img src="assets/zpx-icon.svg" alt="zpx" width="180">
</p>

<p align="center">
  Exactly defined peptide sets from protein FASTA. Streaming, native, in Zig.
</p>

<p align="center">
  <a href="https://ziglang.org/download/"><img src="https://img.shields.io/badge/zig-0.16.0-F7A41D?style=flat-square&logo=zig&logoColor=white" alt="Zig 0.16.0"></a>
  <!-- From the first GitHub release on; the version comes from the latest release tag:
  <a href="https://github.com/eneskemalergin/zpx/releases/latest"><img src="https://img.shields.io/github/v/release/eneskemalergin/zpx?sort=semver&style=flat-square&label=version&color=8B5CF6" alt="Latest version"></a>
  -->
  <!-- When CI runs on pushes and pull requests:
  <a href="https://github.com/eneskemalergin/zpx/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/eneskemalergin/zpx/ci.yml?branch=main&style=flat-square&logo=github&label=CI" alt="CI"></a>
  -->
  <!-- When test coverage is measured and uploaded:
  <a href="https://codecov.io/gh/eneskemalergin/zpx"><img src="https://img.shields.io/codecov/c/github/eneskemalergin/zpx?style=flat-square&logo=codecov&label=coverage" alt="Coverage"></a>
  -->
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-Apache%202.0-4B9D6E?style=flat-square" alt="Apache 2.0"></a>
</p>

<p align="center">
  <a href="CHANGELOG.md"><img src="https://img.shields.io/badge/changelog-CHANGELOG-E05D44?style=flat-square" alt="Changelog"></a>
  <a href="https://github.com/eneskemalergin/zpx/wiki"><img src="https://img.shields.io/badge/documentation-wiki-4B9D6E?style=flat-square" alt="Documentation"></a>
  <a href="bench/README.md"><img src="https://img.shields.io/badge/benchmarks-8%20jobs-0066CC?style=flat-square" alt="Benchmarks"></a>
  <a href="CITATION.cff"><img src="https://img.shields.io/badge/cite-CITATION.cff-C17D10?style=flat-square" alt="Citation"></a>
  <!-- When the repository is public:
  <a href="https://github.com/eneskemalergin/zpx/issues"><img src="https://img.shields.io/badge/issues-GitHub-8B5CF6?style=flat-square" alt="GitHub issues"></a>
  -->
  <!-- When a release is archived on Zenodo, with its concept DOI:
  <a href="https://doi.org/10.5281/zenodo.RECORD"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.RECORD-1682D4?style=flat-square" alt="DOI"></a>
  -->
</p>

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/footer-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/footer-light.svg">
    <img src="assets/footer-light.svg" alt="" width="480">
  </picture>
</p>

zpx turns a protein database into the peptides a proteomics search will look for, and says exactly which ones: the enzyme rule, the specificity, the missed cleavages, the length and mass limits, and where each peptide sits in its protein. I am building it as the peptide side of my Zig mass-spectrometry tools, next to [zmz](https://github.com/eneskemalergin/zmz) and mzBridge: digestion, decoys, and database checks for search engines and for people preparing their databases.

It reads one protein at a time, so memory stays bounded by the longest protein, and a job whose answer spans the whole database sorts on scratch disk in buffers of fixed size. The same input and settings always give the same bytes. [Memory and disk](https://github.com/eneskemalergin/zpx/wiki/Memory-and-Disk) says what each job holds.

## Commands

- [`zpx rules`](https://github.com/eneskemalergin/zpx/wiki/Enzyme-Rules): lists the built-in enzyme rules, explains one, and compares two bond by bond on a database. Custom rules come from options or a rule file.
- [`zpx digest`](https://github.com/eneskemalergin/zpx/wiki/Digestion): full, semi-specific, or non-specific digestion, and peptidoforms with exact masses under fixed and variable modifications. Writes TSV, FASTA, or counts.
- [`zpx decoy`](https://github.com/eneskemalergin/zpx/wiki/Decoys): a target-decoy FASTA by reverse, reverse-switch, pseudo-reverse, or shuffle, with contaminants, entrapment, and a report of the target-decoy peptide overlap.
- [`zpx mods`](https://github.com/eneskemalergin/zpx/wiki/Modifications-and-Masses): looks Unimod modifications up by name, accession, or the mass shift an open search observed.
- [`zpx check`](https://github.com/eneskemalergin/zpx/wiki/Checking-a-Database): reads a database to the end and reports malformed records, duplicates, decoy tags, and peptide counts.
- [`zpx space`](https://github.com/eneskemalergin/zpx/wiki/Search-Space): the target-decoy search space of a definition, as a table or as one mzPithos file that processes map and share.

## Quick start

zpx needs [**Zig 0.16.0**](https://ziglang.org/download/) exactly and nothing else; only x86_64 Linux is tested. Build it from a checkout:

```bash
git clone https://github.com/eneskemalergin/zpx.git
cd zpx
zig build -Doptimize=ReleaseFast        # writes zig-out/bin/zpx
export PATH="$PWD/zig-out/bin:$PATH"
```

Then run it on a protein FASTA, here `human.fasta`, such as the [UniProt human reference proteome](https://www.uniprot.org/proteomes/UP000005640):

```bash
zpx rules --explain trypsin
zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 --format count
zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 \
    --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --variable '[Acetyl]@Protein-N-term' \
    --max-variable 2 --format forms
zpx decoy human.fasta --method reverse-switch --digest trypsin > target-decoy.fasta
```

A definition file holds those settings once, so every command that takes one agrees on them. Save this as `peptides.json`:

```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "missed": 2, "length": {"min": 7, "max": 50},
 "fixed": ["[Carbamidomethyl]@C"], "variable": ["[Oxidation]@M"], "max_variable": 2}
```

```bash
zpx check target-decoy.fasta --definition peptides.json --decoy-tag rev_
zpx space human.fasta --definition peptides.json --format count
```

Every command exits 0 on success, 1 when it fails, 2 for a usage or settings error, and 141 when the reader closes its output early (`zpx digest ... | head`); `zpx check` also exits 3 when its report is complete but a problem is logged. `zpx --help` lists the commands, and each command's `--help` its options.

[Getting started](https://github.com/eneskemalergin/zpx/wiki/Getting-Started) runs each command on one small protein and shows what it prints, and [Recipes](https://github.com/eneskemalergin/zpx/wiki/Recipes) has command lines for common jobs.

## Documentation

The [wiki](https://github.com/eneskemalergin/zpx/wiki/Home) explains each job with worked examples:

- **Start:** [Installation](https://github.com/eneskemalergin/zpx/wiki/Installation), [Getting started](https://github.com/eneskemalergin/zpx/wiki/Getting-Started)
- **Make peptide sets:** [Digestion](https://github.com/eneskemalergin/zpx/wiki/Digestion), [Enzyme rules](https://github.com/eneskemalergin/zpx/wiki/Enzyme-Rules), [Modifications and masses](https://github.com/eneskemalergin/zpx/wiki/Modifications-and-Masses)
- **Prepare a database:** [Checking a database](https://github.com/eneskemalergin/zpx/wiki/Checking-a-Database), [Decoys](https://github.com/eneskemalergin/zpx/wiki/Decoys), [The search space](https://github.com/eneskemalergin/zpx/wiki/Search-Space), [Definition files](https://github.com/eneskemalergin/zpx/wiki/Definition-Files)
- **Look things up:** [Command cheat sheet](https://github.com/eneskemalergin/zpx/wiki/Command-Cheat-Sheet), [Output reference](https://github.com/eneskemalergin/zpx/wiki/Output-Reference), [Recipes](https://github.com/eneskemalergin/zpx/wiki/Recipes), [Errors and exit codes](https://github.com/eneskemalergin/zpx/wiki/Errors-and-Exit-Codes), [Memory and disk](https://github.com/eneskemalergin/zpx/wiki/Memory-and-Disk), [Limits](https://github.com/eneskemalergin/zpx/wiki/Limits)
- **Compare:** [Comparing with other tools](https://github.com/eneskemalergin/zpx/wiki/Comparing-with-Other-Tools), [Performance](https://github.com/eneskemalergin/zpx/wiki/Performance), [References](https://github.com/eneskemalergin/zpx/wiki/References)
- **Develop:** [Zig library](https://github.com/eneskemalergin/zpx/wiki/Zig-Library), [For contributors](https://github.com/eneskemalergin/zpx/wiki/For-Contributors)

Topics by question:

- **Writing modifications:** ProForma 2.1 notation (`[Oxidation]@M`, `[Phospho]@S,T,Y^2`), Unimod names and accessions, formulas, and exact masses from the AME2020 atomic masses: [Modifications and masses](https://github.com/eneskemalergin/zpx/wiki/Modifications-and-Masses).
- **Every field of a definition file**, its defaults, and how the tables record it: [Definition files](https://github.com/eneskemalergin/zpx/wiki/Definition-Files).
- **A rule the catalog lacks**, as a `zpx.rule.v1` file: [Rule files](https://github.com/eneskemalergin/zpx/wiki/Enzyme-Rules#rule-files).
- **Every column and report field:** [Output reference](https://github.com/eneskemalergin/zpx/wiki/Output-Reference).
- **What a failure means** and every error code: [Errors and exit codes](https://github.com/eneskemalergin/zpx/wiki/Errors-and-Exit-Codes).

## Zig library

The same jobs are available as the `zpx` package module, exported by `build.zig`; [`src/root.zig`](src/root.zig) lists its modules, and [`examples/`](examples/) has programs, built and run by `zig build examples`, that count a digest and build a search space through it. [Zig library](https://github.com/eneskemalergin/zpx/wiki/Zig-Library) shows how to add zpx to a build and call it.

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

Every tool on one CPU and the same inputs, timed only where its output passed the check against zpx's. [bench/](bench/README.md) has time against memory for every tool, memory against database size, what each tool does with a malformed file, and a report per job. [Comparing with other tools](https://github.com/eneskemalergin/zpx/wiki/Comparing-with-Other-Tools) says what each comparison measures, and [Performance](https://github.com/eneskemalergin/zpx/wiki/Performance) how time and memory grow.

## Status

Early development. The commands, their output, and the API may still change; nothing is promised until a release. Mapping a list of peptides back to their proteins may come in a later version.

zpx stops at the neutral peptide and its mass. It does not read spectra, score matches, estimate FDR, or infer proteins. [Limits](https://github.com/eneskemalergin/zpx/wiki/Limits) has the bounds on what it accepts.

## Citation

If you use zpx in your work, please cite it. [CITATION.cff](CITATION.cff) holds the reference, and GitHub's "Cite this repository" button gives it as APA or BibTeX.

## License

Apache 2.0. See [LICENSE](LICENSE). The Unimod table in `src/unimod.zig` is derived from Unimod and distributed under the Design Science License ([DSL.txt](DSL.txt)). The logo, icons, and social card in `assets/` adapt the Zig logo and are licensed CC BY-SA 4.0. [NOTICE](NOTICE) has the details.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/footer-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/footer-light.svg">
    <img src="assets/footer-light.svg" alt="" width="480">
  </picture>
</p>

<p align="center"><sub>Cut after each K,<br>a thousand fragments counted,<br>none of them misplaced.</sub></p>
