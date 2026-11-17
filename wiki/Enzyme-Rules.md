# Enzyme rules

A rule says which bonds of a protein an enzyme cuts. Everything else about a digest follows from it, and it is where tools disagree: "trypsin" is at least five different rules, depending on whose trypsin you mean. zpx gives each one its own name, so a digest always says which rule made it.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/trypsin-variants-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/trypsin-variants-light.png">
    <img alt="Five trypsin profiles against six bonds. All five cut K before A. Only trypsin-no-proline cuts R before P. trypsin, trypsin-with-exceptions, and trypsin-no-proline cut K before P after W, and R before P after M; trypsin-low and trypsin-with-x do not. trypsin-with-exceptions alone leaves K before D after C whole. Only trypsin-with-x cuts after X." src="assets/trypsin-variants-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Five rules called trypsin, on six bonds. The bar marks the bond; the letters are the residues around it. Every profile cuts after K before A. They part ways before proline, in the two contexts where trypsin cuts before proline after all, in one of Expasy's exception patterns, and on the ambiguity code X.</sub></p>

[The catalog](#the-catalog) | [Which trypsin is whose](#which-trypsin-is-whose) | [Compare two rules](#compare-two-rules) | [Rules of your own](#rules-of-your-own) | [Rule files](#rule-files)

## The catalog

```bash
zpx rules --list
```

`--list` writes the catalog as a table: each profile's name, its kind, a one-line summary, and the sources it was checked against. There are 73 profiles: trypsin and its variants, Lys-C, Lys-N, Arg-C, Asp-N, glutamyl endopeptidase (Glu-C), chymotrypsin at high and low specificity, pepsin, thermolysin, proteinase K, CNBr, the caspases, and more.

A few of them:

| Profile                   | Cuts                                               |
| ------------------------- | -------------------------------------------------- |
| `trypsin`                 | after K or R; not before P; but yes in WKP and MRP |
| `trypsin-with-exceptions` | as `trypsin`, minus four exception patterns        |
| `trypsin-low`             | after K or R; not before P                         |
| `trypsin-no-proline`      | after K or R, always                               |
| `trypsin-with-x`          | after K, R, or X; not before P                     |
| `lys-c`                   | after K, always                                    |
| `asp-n`                   | before D, B, or X                                  |
| `no-cleavage`             | nowhere: each protein is one peptide               |

`zpx rules --explain NAME` prints one profile in full: the compiled rule, how zpx applies it, and its evidence, the published rule tables it was compared with and whether it matches each exactly.

```bash
zpx rules --explain trypsin
```

```text
profile: trypsin
summary: after KR; block P; allow WKP and MRP
```

Profile names are case-sensitive: `trypsin`, not `Trypsin`.

> [!NOTE]
> Two rules that differ on any bond have different names, even when every tool calls both trypsin.

## Which trypsin is whose

When you compare zpx with another tool, or reproduce a published search, pick the profile that tool's setting means:

| Tool and setting              | zpx profile                 |
| ----------------------------- | --------------------------- |
| Pyteomics `expasy_rules`      | `trypsin`                   |
| Expasy PeptideCutter, trypsin | `trypsin-with-exceptions`   |
| PSI-MS `Trypsin/P`            | `trypsin-no-proline`        |
| Sage, cleaving before proline | `trypsin-no-proline`        |
| OpenMS `Trypsin`              | `trypsin-with-x`            |
| OpenMS `Trypsin/P`            | `trypsin-with-x-no-proline` |

- The OpenMS profiles cut after X because OpenMS's own rule does: it lists X beside K and R. That is why they carry `-with-x`.
- The Pyteomics, Sage, and OpenMS `Trypsin` rows are checked on whole proteomes: each tool's peptides against zpx's under that profile ([Comparing with other tools](Comparing-with-Other-Tools)). The other rows are checked rule against rule: zpx's cleavage sites equal the source's own expression on 21,615 short sequences.

## Compare two rules

`--compare` runs two rules over a database and reports only the bonds where exactly one of them cuts. On the example protein, `trypsin` and `trypsin-no-proline` differ at one bond:

```bash
zpx rules --compare trypsin trypsin-no-proline example.fasta
```

| `record` | `identifier` | `bond` | `cut_by` | `context` |
| ---: | --- | ---: | --- | --- |
| 0 | P1 | 9 | trypsin-no-proline | `DECR\|PAEY` |

The `context` column shows up to four residues on each side of the bond. `--format count` gives the totals alone:

```text
records=1  residues=31  first_sites=4  second_sites=5  first_only=0  second_only=1
```

On a real proteome this tells you, before any search, how many peptides a change of rule will move.

## Rules of your own

Three options describe a rule on the command line, for `digest`, `decoy`, `space`, and `rules --explain`:

- `--cut-after RESIDUES`: cut after any of these residues.
- `--cut-before RESIDUES`: cut before any of them.
- `--restrict RESIDUES`: with `--cut-after`, do not cut when the next residue is one of these; with `--cut-before`, when the cut residue is.

```bash
zpx digest example.fasta --cut-after KR --restrict P --format count
```

```text
records=1  residues=31  sites=4  occurrences=5
```


## Rule files

A rule that needs more than one residue of context goes in a `zpx.rule.v1` JSON file, given as `--rule-file PATH`. The simplest kind lists residues, like the options above:

```json
{
  "schema": "zpx.rule.v1",
  "name": "example-pockets",
  "kind": "pockets",
  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
  "boundary": "internal",
  "direction": "after",
  "cut": "KR",
  "restrict": "P"
}
```

A `context` rule lists patterns of the residues before and after the bond, nearest first, each with optional exceptions:

```json
{
  "schema": "zpx.rule.v1",
  "name": "example-context",
  "kind": "context",
  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
  "boundary": "internal",
  "accept": [
    { "before": ["KR"], "reject": [{ "after": ["P"] }] },
    { "before": ["K", "W"], "after": ["P"] }
  ],
  "reject": [{ "before": ["K", "C"], "after": ["D"] }]
}
```

Read it as: cut after K or R, unless P follows; cut after K when W comes before it and P after; and never cut K before D when C comes before the K.

- Every rule has `schema`, `name` (its own, not a catalog profile's), `kind`, `alphabet`, and `boundary`.
- `kind` is `pockets`, `context`, or `no_cleavage`.
- An `accept` pattern's own `reject` vetoes that pattern only; a top-level `reject` vetoes every cut.
- A position is a string of residues, or `{"include": "...", "exclude": "..."}`.
- Unknown fields and repeated keys are refused, and the error names the field. Regular expressions are not accepted: a rule file is a table, so zpx can say exactly what it cuts.

`zpx rules --explain --rule-file PATH` prints a rule file as zpx compiled it, which is the way to check one before a long run.
