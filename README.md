<!-- markdownlint-disable MD033 MD041 -->

<h1 align="center">zpx</h1>

<p align="center">
  Exactly defined peptide sets from protein FASTA. Streaming, native, in Zig.
</p>

<p align="center">
  <img src="https://img.shields.io/badge/zig-0.16.0-F7A41D?style=flat-square&logo=zig&logoColor=white" alt="Zig 0.16.0">
  <img src="https://img.shields.io/badge/status-early%20development-C17D10?style=flat-square" alt="Status: early development">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-Apache%202.0-4B9D6E?style=flat-square" alt="Apache 2.0"></a>
</p>

---

zpx turns a protein database into the peptides a proteomics search will look for, and says exactly which ones: the enzyme rule, the specificity, the missed cleavages, the length and mass limits, and where each peptide sits in its protein. I am building it as the peptide side of my Zig mass-spectrometry tools, next to [zmz](https://github.com/eneskemalergin/zmz) and [mzBridge](https://github.com/eneskemalergin/mzBridge): digestion, decoys, and database checks for search engines and for people preparing their databases.

It reads one protein at a time, so memory stays bounded by the longest protein unless a job needs the whole set (duplicates, overlap, unique peptides), and then it says so. The same input and settings always give the same bytes.

## Commands

The executable is `zpx`:

- `zpx rules`: lists the built-in enzyme rules, explains one rule, and compares two rules bond by bond on a database. Custom rules come from options or a rule file.
- `zpx digest`: full, semi-specific, or non-specific digestion with missed cleavages, length limits, the initiator methionine, and a neutral mass window. Fixed and variable modifications, named from Unimod or by formula in ProForma 2.1 notation, give peptidoforms with exact masses. Writes TSV with coordinates, FASTA, peptidoforms, or counts.
- `zpx decoy`: writes a target-decoy FASTA by reverse, reverse-switch, pseudo-reverse, or shuffle, with contaminant, entrapment, and decoy inputs, shuffled-peptide entrapment proteins, and a JSON report of the target-decoy peptide overlap.
- `zpx mods`: lists the compiled Unimod table, explains one modification (its record, delta, formula, and Unimod's sites), and finds the records, or pairs of records, whose mass matches a shift an open search observed.
- `zpx check`: reads a database to the end and reports malformed records with their line and column, the residue census, duplicate identifiers and sequences, existing decoy tags, and per-role peptide counts.
- `zpx space`: builds the target-decoy search space of a definition: every distinct target peptidoform with its exact mass and the proteins it occurs in, its peptide-level decoy, and whether that decoy equals a target. Exact counts come before the build, which runs in a small fixed working set however large the space.

## Quick start

```bash
zig build -Doptimize=ReleaseFast
zig build test --summary all

zpx rules --explain trypsin
zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 --format count
zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 \
    --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --variable '[Acetyl]@Protein-N-term' \
    --max-variable 2 --format forms
zpx decoy human.fasta --method reverse-switch --digest trypsin > target-decoy.fasta
zpx check target-decoy.fasta --definition peptides.json
zpx space human.fasta --definition peptides.json --format count
```

A definition file holds the settings that define a peptide set, so the commands that take one agree on it:

```json
{"schema": "zpx.definition.v2", "rule": "trypsin", "missed": 2, "length": {"min": 7, "max": 50},
 "fixed": ["[Carbamidomethyl]@C"], "variable": ["[Oxidation]@M"], "max_variable": 2}
```

A modification is written as in ProForma 2.1's global modifications, `[TERM]@POSITIONS`: a Unimod name (`Oxidation`) or accession (`UNIMOD:35`), a formula (`Formula:C2H3NO`), or a signed mass, then residues and termini (`M`, `S,T,Y`, `N-term:Q`, `Protein-N-term`), and for a variable one an optional cap (`[Phospho]@S,T,Y^2`). A variable modification may replace a fixed one on its position, as with fixed TMT and a variable protein N-terminal acetyl. Masses come from elemental compositions and the AME2020 atomic masses, as exact integers.

`zpx check` exits 0 for a clean database, 3 when its report is complete but some record is malformed, 1 when it fails, and 2 for a usage error. Each command's `--help` lists its options.

Requires **Zig 0.16.0** exactly and nothing else. Only x86_64 Linux is tested.

## Zig API

The same jobs are available as the `zpx` package module, exported by `build.zig`; [`src/root.zig`](src/root.zig) lists its modules, and [`examples/`](examples/) has programs, built and run by `zig build test`, that count a digest and build a search space through it.

## Status

Early development. The commands, their output, and the API may still change; nothing is promised until a release. Next comes mapping peptides back to proteins.

zpx stops at the neutral peptide and its mass. It does not read spectra, score matches, estimate FDR, or infer proteins.

## License

Apache 2.0. See [LICENSE](LICENSE). The Unimod table in `src/mods/unimod.zig` is derived from Unimod and distributed under the Design Science License ([DSL.txt](DSL.txt)); [NOTICE](NOTICE) has the details.

---

<p align="center"><em>
Cut after each K,<br>
a thousand fragments counted,<br>
none of them misplaced.
</em></p>
