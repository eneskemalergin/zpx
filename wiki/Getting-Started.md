# Getting started

Six short steps on one small protein, a few minutes in all. Each step runs one command and shows what it prints, so you can check your build against this page.

Save this as `example.fasta`:

```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

## 1. Check the database

```bash
zpx check example.fasta
```

`check` reads the file to the end and writes a JSON report: how many records and residues, each letter's count, malformed records, duplicates, and decoy tags. The last field is the verdict:

```text
  "valid": true
```

The exit status is 0 for a sound database and 3 when the report is complete but a record is malformed, so a script can branch on it. [Checking a database](Checking-a-Database) explains every section.

## 2. See what a rule does

```bash
zpx rules --explain trypsin
```

```text
profile: trypsin
summary: after KR; block P; allow WKP and MRP
```

That is the first two lines; the rest lists the exact rule and the sources it was checked against. zpx's `trypsin` cuts after K or R, not before P, except in WKP and MRP. Other tools mean slightly different things by "trypsin", and [Enzyme rules](Enzyme-Rules) shows where.

## 3. Digest

```bash
zpx digest example.fasta --digest trypsin
```

| `record` | `identifier` | `start` | `end` | `missed` | `peptide`     |
| -------: | ------------ | ------: | ----: | -------: | ------------- |
|        0 | P1           |       0 |     4 |        0 | `MSGK`        |
|        0 | P1           |       4 |    15 |        0 | `LDECRPAEYVK` |
|        0 | P1           |      15 |    21 |        0 | `QTMNLR`      |
|        0 | P1           |      21 |    26 |        0 | `GWSFK`       |
|        0 | P1           |      26 |    31 |        0 | `ADLTR`       |

<sub>Shown as a table, as on every page. zpx writes these columns separated by tabs.</sub>

Five peptides, each with where it sits in its protein: `start` is the first residue, counted from 0, and `end` is one past the last. Notice `LDECRPAEYVK`: the R before P was not cut. [Digestion](Digestion) covers missed cleavages, length limits, and specificity.

## 4. Add modifications

```bash
zpx digest example.fasta --digest trypsin \
    --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 1 --format forms
```

| `record` | `identifier` | `start` | `end` | `missed` | `peptidoform`                  |         `mass` |
| -------: | ------------ | ------: | ----: | -------: | ------------------------------ | -------------: |
|        0 | P1           |       0 |     4 |        0 | `MSGK`                         |  421.199504899 |
|        0 | P1           |       0 |     4 |        0 | `M[Oxidation]SGK`              |  437.194419518 |
|        0 | P1           |       4 |    15 |        0 | `LDEC[Carbamidomethyl]RPAEYVK` | 1378.655100626 |
|        0 | P1           |      15 |    21 |        0 | `QTMNLR`                       |  761.385408166 |
|        0 | P1           |      15 |    21 |        0 | `QTM[Oxidation]NLR`            |  777.380322785 |
|        0 | P1           |      21 |    26 |        0 | `GWSFK`                        |  623.306746673 |
|        0 | P1           |      26 |    31 |        0 | `ADLTR`                        |  574.307474947 |

A fixed modification sits on every residue it matches; a variable one is optional, so each peptide with an M now comes twice. Each row is a peptidoform with its exact neutral mass. [Modifications and masses](Modifications-and-Masses) explains the notation.

## 5. Make decoys

```bash
zpx decoy example.fasta > target-decoy.fasta
```

```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 example protein
RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM
```

Each protein is followed by its decoy, here the protein read backwards, with `rev_` in front of its identifier. [Decoys](Decoys) compares the four methods.

## 6. Build the search space

```bash
zpx space example.fasta --digest trypsin --length 5: --format count
```

```text
records=1  residues=31  occurrences=4  skipped=0  peptidoforms=4  targets=4  decoys=4  collisions=0
```

`space` is the whole job in one: it digests, keeps each distinct peptidoform once, gives each a decoy of its own, and flags any decoy that equals a target. Without `--format count` it writes one row per entry, ordered by mass. [The search space](Search-Space) explains each column.

## Where next

- One file can hold the settings so that every command agrees on them: [Definition files](Definition-Files).
- Every command and option on one page: [Command cheat sheet](Command-Cheat-Sheet).
- Ready-made command lines for common jobs: [Recipes](Recipes).
