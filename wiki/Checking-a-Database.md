# Checking a database

A protein database is a text file that many hands have touched: downloaded, merged with contaminants, edited, concatenated with decoys. Small damage survives all of that, and a search runs anyway. `zpx check` reads a database to the end and says what it holds and what is wrong with it, before the search.

[Run it](#run-it) | [What is checked](#what-is-checked) | [Malformed records](#malformed-records) | [Duplicates](#duplicates) | [Decoy tags](#decoy-tags) | [Peptides](#peptides) | [Exit status](#exit-status)

## Run it

```bash
zpx check example.fasta
```

`check` writes one JSON document, `zpx.check-report.v4`, to standard output. For a clean database it ends:

```json
  "valid": true
```

A file with problems still gets a full report. Here is `messy.fasta`, with five of them:

```text
stray line before any header
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>P2 has a digit
MSGK1LDE
>P1 same name again
AAAK
>rev_P3 looks like a decoy
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```bash
zpx check messy.fasta > report.json
```

The command exits with status 3, and the report names each problem.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/messy-file-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/messy-file-light.png">
    <img alt="The nine lines of messy.fasta with five problems marked: text before the first header on line 1; a digit in a sequence at line 5, column 5; the identifier P1 on lines 2 and 6; the same sequence on lines 3 and 9; and the decoy tag rev_ on line 8." src="assets/messy-file-light.png" width="720">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> What <code>check</code> finds in <code>messy.fasta</code>. Two problems make records malformed, in orange. The others are worth knowing but leave the file readable: a repeated identifier, a repeated sequence, and a decoy tag.</sub></p>

## What is checked

- **`inputs`**, one entry per file:
  - records, residues, and empty records
  - the shortest and the longest sequence
  - whether the file starts with a byte-order mark
- **`roles`**: records and residues for each role: target, contaminant, entrapment, decoy.
- **`residues`**: how often each letter A to Z occurs.
- **`records_with`**: how many records hold B, J, O, U, X, or Z.
- **`malformed`**: a count for each kind of problem, and the first 100 with their place.
- **`duplicates`**: repeated identifiers and repeated sequences, with examples.
- **`decoy_tags`**: records whose identifier carries a known decoy tag.
- **`peptides`**, with `--definition`: peptide counts per role, and how the decoy side compares with the target side.
- **`valid`**: `true` when no record is malformed.

Every field is in the [Output reference](Output-Reference).

## Malformed records

`check` reads leniently: it logs a malformed record and goes on, so one run finds every problem. The other commands read strictly and stop at the first one.

```json
  "malformed": {
    "count": {
      "sequence_before_header": 1,
      "empty_identifier": 0,
      "invalid_identifier_byte": 0,
      "invalid_description_byte": 0,
      "invalid_sequence_byte": 1
    },
    "first": [
      {
        "input": "messy.fasta",
        "line": 1,
        "column": 1,
        "kind": "sequence_before_header",
        "byte": null
      },
      {
        "input": "messy.fasta",
        "line": 5,
        "column": 5,
        "kind": "invalid_sequence_byte",
        "byte": 49
      }
    ]
  },
```

| Kind                       | What it is                                     | What lenient reading does |
| -------------------------- | ---------------------------------------------- | ------------------------- |
| `sequence_before_header`   | a non-blank line before the first `>`          | skips the line            |
| `empty_identifier`         | a `>` with nothing, or a blank, right after it | keeps the record as read  |
| `invalid_identifier_byte`  | a control byte in an identifier                | keeps the record as read  |
| `invalid_description_byte` | a control byte other than tab in a description | keeps the record as read  |
| `invalid_sequence_byte`    | a byte in a sequence that is not a letter      | drops the byte            |

Lines and columns count from 1, and `byte` is the offending byte's value: 49 is the digit `1`. All problems are counted; the first 100 are listed.

The same file stops a strict command at once, with the same place:

```text
error: sequence before FASTA header
  source: "messy.fasta":1:1
```

> [!NOTE]
> `check` never repairs anything and never writes a cleaned file. A malformed record usually means a broken download or a broken step upstream.

## Duplicates

```json
  "duplicates": {
    "identifiers": 1,
    "sequences": 1,
    "examples": {
      "identifiers": [{"identifier": "P1", "records": 2}],
      "sequences": [{"identifier": "P1", "records": 2}]
    }
  },
```

- `identifiers` counts records whose identifier repeats an earlier one. With two records named `P1`, an identifier no longer names one protein.
- `sequences` counts records whose sequence repeats an earlier one, under any name. Here the "decoy" `rev_P3` has the same sequence as `P1`, so it is no decoy at all.

The counts are exact, not estimated, and take the same memory for any database: under 6 MiB ([Memory and disk](Memory-and-Disk)).

## Decoy tags

```json
  "decoy_tags": [{"tag": "rev_", "position": "prefix", "records": 1}],
```

`check` looks for the tags decoy databases usually carry: the prefixes `rev_`, `REV_`, `DECOY_`, `decoy_`, `XXX_`, `##`, `shuffled_`, and `random_`, and the suffixes `_REVERSED`, `-REVERSED`, `_reversed`, `_DECOY`, `_decoy`, `_shuffled`, and `_random`. `--tag TEXT` adds a prefix of your own, up to 16 of them.

A tag that is found is reported, never acted on. A database that already holds decoys will get decoys of its decoys if you pass it to a decoy generator, so this section is worth a look first.

## Peptides

`--definition PATH` digests every record under a [definition file](Definition-Files) and adds the peptide section that [`zpx decoy --overlap`](Decoys#the-report) writes: how many peptides each role holds, how many are shared between records, and how the decoy side compares with the target side.

```bash
zpx check target-decoy.fasta --definition peptides.json --decoy-tag rev_
```

The section's fields are shown in [Decoys](Decoys#the-report) and defined in the [Output reference](Output-Reference#the-peptide-section). `--decoy-tag TEXT` declares which records are decoys, by the start of their identifier; without it only `--decoy-input` files are on the decoy side. This is how to audit a target-decoy database someone else made: how many target peptides are also decoy peptides, and whether the decoys' lengths look like the targets'.

## More inputs

`check` takes any number of files, each with a role: plain arguments are targets, and `--contaminants`, `--entrapment`, and `--decoy-input` add the others. One input may be `-` for standard input. Duplicates are counted across all of them.

## Exit status

`check` exits 0 when no record is malformed and 3 when the report is complete but some record is. Status 3 is the one to test for in a pipeline: the report is good to read, and the database is not good to search ([Errors and exit codes](Errors-and-Exit-Codes)).
