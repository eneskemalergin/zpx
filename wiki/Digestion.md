# Digestion

A protease cuts a protein at particular bonds, and the pieces between the cuts are the peptides a mass spectrometer measures. `zpx digest` does the same on a protein database: it finds every cleavage site of a rule, then writes the peptides the settings admit, each with where it sits in its protein.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/cleavage-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/cleavage-light.png">
    <img alt="A 31-residue protein with trypsin's four cleavage sites at offsets 4, 15, 21, and 26. With 0 missed cleavages it gives 5 peptides; allowing 1 adds 4 longer peptides that each span one site; allowing 2 adds 3 that each span two sites. The bond between R and P at offset 9 is not cut." src="assets/cleavage-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Trypsin on the example protein. It cuts after K or R, but not when P follows, so the bond after the first R stays whole; the last R ends the protein, so no bond follows it. Each row holds the peptides with that many cleavage sites left uncut inside them: the number of dashed lines a bar crosses is its <code>missed</code> value. Four sites give 5 peptides, then 4 more, then 3 more.</sub></p>

[Run it](#run-it) | [Missed cleavages and length](#missed-cleavages-and-length) | [Specificity](#specificity) | [Coordinates](#coordinates) | [Output formats](#output-formats) | [Mass window](#mass-window) | [Ambiguity codes](#ambiguity-codes) | [Order](#order)

## Run it

The examples on this page use one protein, saved as `example.fasta`:

```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```bash
zpx digest example.fasta --digest trypsin
```

| `record` | `identifier` | `start` | `end` | `missed` | `peptide` |
| ---: | --- | ---: | ---: | ---: | --- |
| 0 | P1 | 0 | 4 | 0 | `MSGK` |
| 0 | P1 | 4 | 15 | 0 | `LDECRPAEYVK` |
| 0 | P1 | 15 | 21 | 0 | `QTMNLR` |
| 0 | P1 | 21 | 26 | 0 | `GWSFK` |
| 0 | P1 | 26 | 31 | 0 | `ADLTR` |

The rule is one of:

- `--digest NAME`: a profile from the catalog. `zpx rules --list` shows them all, and [Enzyme rules](Enzyme-Rules) explains how they differ.
- `--cut-after RESIDUES` or `--cut-before RESIDUES`, with an optional `--restrict RESIDUES` that blocks a cut: `--cut-after KR --restrict P` is the textbook trypsin. Without `--restrict P` the example protein has five sites, not four, because the bond before its proline is cut too.
- `--rule-file PATH`: a rule the catalog lacks, as a JSON file.

A [definition file](Definition-Files) holds the rule and every setting below in one place: `zpx digest example.fasta --definition peptides.json`.

## Missed cleavages and length

Real digestion is never complete, so searches allow a few sites to stay uncut.

- `--missed N` writes peptides with 0 through N cleavage sites inside them, the three rows of Figure 1 for `--missed 2`. The default is 0.
- `--length MIN:MAX` keeps peptides of MIN to MAX residues, both included. An empty MAX is unbounded, as in `--length 7:`. The default keeps every length.
- `--initiator-met` also starts peptides after a protein's first M, since cells often remove it. That bond is not a cleavage site and never counts as missed. Here it adds `SGK`, from offset 1, beside `MSGK`.

```bash
zpx digest example.fasta --digest trypsin --missed 2
```

| `record` | `identifier` | `start` | `end` | `missed` | `peptide` |
| ---: | --- | ---: | ---: | ---: | --- |
| 0 | P1 | 0 | 4 | 0 | `MSGK` |
| 0 | P1 | 0 | 15 | 1 | `MSGKLDECRPAEYVK` |
| 0 | P1 | 0 | 21 | 2 | `MSGKLDECRPAEYVKQTMNLR` |
| 0 | P1 | 4 | 15 | 0 | `LDECRPAEYVK` |
| 0 | P1 | 4 | 21 | 1 | `LDECRPAEYVKQTMNLR` |
| 0 | P1 | 4 | 26 | 2 | `LDECRPAEYVKQTMNLRGWSFK` |
| 0 | P1 | 15 | 21 | 0 | `QTMNLR` |
| 0 | P1 | 15 | 26 | 1 | `QTMNLRGWSFK` |
| 0 | P1 | 15 | 31 | 2 | `QTMNLRGWSFKADLTR` |
| 0 | P1 | 21 | 26 | 0 | `GWSFK` |
| 0 | P1 | 21 | 31 | 1 | `GWSFKADLTR` |
| 0 | P1 | 26 | 31 | 0 | `ADLTR` |

On this one protein:

| `--missed` | Peptides |
| ---------- | -------- |
| 0          | 5        |
| 1          | 9        |
| 2          | 12       |
| 3          | 14       |
| 4          | 15       |

`--format count` gives those totals without building any peptide, so it is the way to size a digest before writing it:

```bash
zpx digest example.fasta --digest trypsin --missed 2 --length 6: --format count
```

```text
records=1  residues=31  sites=4  occurrences=9
```

> [!NOTE]
> A peptide that occurs twice is written twice. zpx counts occurrences, one per place in a protein. A tool that reports distinct peptides gives smaller numbers for the same digest; `sort -u` on the peptide column makes the two comparable.

## Specificity

`--specificity` says how many ends of a peptide must sit at a cleavage site or at an end of the protein.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/specificity-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/specificity-light.png">
    <img alt="Spans of the example protein under each specificity. Full: the five peptides whose both ends sit at a cleavage site or protein end. Semi: two spans with one such end and one free end. None: two spans with both ends free." src="assets/specificity-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> A few of the spans each specificity admits. A solid dot is an end at a site or a protein end; a ring is a free end.</sub></p>

| Specificity | Ends at a site | `--missed` applies | Typical use                            |
| ----------- | -------------- | ------------------ | -------------------------------------- |
| `full`      | both           | yes                | standard enzymatic searches            |
| `semi`      | at least one   | yes                | degradation, signal peptides           |
| `none`      | neither needed | no                 | immunopeptidomics, endogenous peptides |

- `full` is the default.
- The example protein, at 5 residues or more, has 11 fully specific peptides and 101 semi-specific ones with 2 missed cleavages, and 378 non-specific ones. The human proteome, at 7 to 50 residues, has 2.5 million, 45 million, and 479 million. Bound the length.

## Coordinates

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/coordinates-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/coordinates-light.png">
    <img alt="Residues 12 to 23 of the example protein with their zero-based offsets. The peptide QTMNLR starts at offset 15 and ends at offset 21, one past its last residue, so its length is 6." src="assets/coordinates-light.png" width="700">
  </picture>
</p>
<p align="center"><sub><b>Figure 3.</b> A peptide's place in its protein. Offsets count from zero and sit between residues, so <code>end - start</code> is the length.</sub></p>

Record numbers and coordinates count from zero, and a peptide spans `[start, end)` of its protein: `start` is its first residue and `end` is one past its last. In Figure 1, `QTMNLR` is `start` 15 and `end` 21, and its length is `end - start`, 6.

Lowercase residues are read as uppercase.

## Output formats

`--format` chooses what is written. The default is `tsv`.

- **`tsv`**: one row per peptide occurrence, with its record, identifier, start, end, missed cleavages, and residues.
- **`fasta`**: one record per peptide occurrence, headed by its protein's identifier.
- **`forms`**: one row per peptidoform: the `tsv` columns, with the peptidoform and its mass in place of the bare peptide.
- **`count`**: one line for the whole run: records, residues, sites, and occurrences.

The `tsv` and `forms` tables start with one line above the column header: `#` and the [definition](Definition-Files#every-table-records-its-definition) the peptides were made under, every setting written out. A reader of the table skips lines that start with `#`.

With modifications, `forms` writes each combination as its own row ([Modifications and masses](Modifications-and-Masses)):

```bash
zpx digest example.fasta --digest trypsin \
    --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 1 --format forms
```

| `record` | `identifier` | `start` | `end` | `missed` | `peptidoform` | `mass` |
| ---: | --- | ---: | ---: | ---: | --- | ---: |
| 0 | P1 | 0 | 4 | 0 | `MSGK` | 421.199504899 |
| 0 | P1 | 0 | 4 | 0 | `M[Oxidation]SGK` | 437.194419518 |
| 0 | P1 | 4 | 15 | 0 | `LDEC[Carbamidomethyl]RPAEYVK` | 1378.655100626 |
| 0 | P1 | 15 | 21 | 0 | `QTMNLR` | 761.385408166 |
| 0 | P1 | 15 | 21 | 0 | `QTM[Oxidation]NLR` | 777.380322785 |
| 0 | P1 | 21 | 26 | 0 | `GWSFK` | 623.306746673 |
| 0 | P1 | 26 | 31 | 0 | `ADLTR` | 574.307474947 |

Every column of every format is in the [Output reference](Output-Reference).

## Mass window

`--mass MIN:MAX` keeps peptides whose neutral monoisotopic mass, residues plus water, is within MIN to MAX daltons, both included.

```bash
zpx digest example.fasta --digest trypsin --mass 700:1300
```

| `record` | `identifier` | `start` | `end` | `missed` | `peptide` |
| ---: | --- | ---: | ---: | ---: | --- |
| 0 | P1 | 15 | 21 | 0 | `QTMNLR` |

## Ambiguity codes

B, J, X, and Z stand for more than one residue, so a peptide holding one has no mass. Every letter is literal in digestion: `X` matches X only and is never expanded. `--ambiguity` decides what happens to a peptide that needs a mass and has none:

- `skip` (the default) leaves out only the peptides that need a mass and hold one of those letters.
- `reject` leaves out every record that holds one, with or without `--mass`.

Either way the count line says how many were left out, as `skipped` or `rejected`. U and O, selenocysteine and pyrrolysine, are ordinary residues with masses.

## Order

Rows come in input order, then by start, then by end. The same input and settings always give the same bytes, so two runs can be compared with `cmp`.

Digestion reads one protein at a time, so its memory is bounded by the longest protein: under 3 MiB on whole Swiss-Prot ([Memory and disk](Memory-and-Disk)).
