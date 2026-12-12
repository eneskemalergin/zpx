# Checking a database

A protein database is a text file that many hands have touched: downloaded, merged with contaminants, edited, concatenated with decoys. Each of those steps can leave damage in it. `zpx check` reads a database to the end and says what it holds and what is wrong with it, before the search.

[Run it](#run-it) | [What is checked](#what-is-checked) | [Memory and scratch](#memory-and-scratch) | [Malformed records](#malformed-records) | [Duplicates](#duplicates) | [Decoy tags](#decoy-tags) | [Peptides](#peptides) | [More inputs](#more-inputs) | [Exit status](#exit-status)

## Run it

`check` writes one JSON document, `zpx.check-report.v4`, to standard output. A clean database has `"valid": true`:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```console
$ zpx check example.fasta | jq '{schema, valid}'
{
  "schema": "zpx.check-report.v4",
  "valid": true
}
$ zpx check example.fasta > report.json; echo $?
0
```

A malformed line makes the command exit with status 3, and the report is still complete. Duplicates and decoy tags are reported but do not change the status. Here is `messy.fasta`, with five problems:

<!-- file: messy.fasta -->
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

```console
$ zpx check messy.fasta > report.json; echo $?
3
```

The report counts every problem and gives the place of the first 100.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/messy-file-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/messy-file-light.png">
    <img alt="The nine lines of messy.fasta with five problems marked: text before the first header on line 1; a digit in a sequence at line 5, column 5; the identifier P1 on lines 2 and 6; the same sequence on lines 3 and 9; and the decoy tag rev_ on line 8." src="assets/messy-file-light.png" width="720">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> What <code>check</code> finds in <code>messy.fasta</code>. The two problems in orange are malformed: the stray line on line 1, before the first header, which is no record, and the digit in the sequence on line 5, which belongs to record P2. Either one makes <code>valid</code> false. The others are not malformed: a repeated identifier, a repeated sequence, and a decoy tag.</sub></p>

## What is checked

- **`inputs`**, one entry per input, in reading order: targets first, then contaminants, `--entrapment` records (a proteome that is not in the sample, see [Decoys](Decoys#entrapment)), and decoys (`--decoy-input`), each role in the order given:
  - `path`, `role`, and whether the file starts with a byte-order mark: a UTF-8 mark as the first three bytes of a file is skipped, is not a problem, and is reported here
  - records, residues, and empty records
  - the shortest and the longest sequence
  - the proteins that end in a `*`, and the `*` inside a protein: the [stop codons](Digestion#stop-codons) of translated sequences, which are not a problem
- **`roles`**: records and residues for each role: target, contaminant, entrapment (see [Decoys](Decoys#entrapment)), and decoy. A record counts under the role of its input, whatever its identifier.
- **`residues`**: how often each letter A to Z occurs.
- **`records_with`**: how many records hold B, J, O, U, X, or Z, the six letters outside the twenty standard amino acids. A peptide holding B, J, X, or Z has no mass ([Modifications and masses](Modifications-and-Masses)).
- **`malformed`**: a count for each kind of problem, and the first 100 with their place.
- **`duplicates`**: repeated identifiers and repeated sequences, with examples.
- **`decoy_tags`**: each tag found, with the number of records that carry it.
- **`peptides`**, with `--definition`: peptide counts per role, and how the decoy side compares with the target side.
- **`definition`** and **`settings`**: the `--definition` file as parsed, with every default written out (not the file's text), or `null`; and `settings.decoy_tag`, the `--decoy-tag` text, or `null`.
- **`valid`**: `false` when any count under `malformed` is above 0, even for a stray line before the first header; duplicates and decoy tags leave it `true`.

Each field is described in [The check report](Output-Reference#the-check-report).

## Memory and scratch

Peak memory follows the longest record, which is held whole while it is read. Measured without `--definition`, with `/usr/bin/time` under a 2 GiB cap:

| Records | Residues per record | Layout        | Peak memory    |
| ------- | ------------------- | ------------- | -------------- |
| 1       | 20 million          | 60 columns    | 20.6 MiB       |
| 1       | 20 million          | one line      | 39.6 MiB       |
| 1       | 10 million          | 60 columns    | 11.1 MiB       |
| 300,000 | 30                  | one line each | 3.6 MiB        |

- A sequence wrapped at 60 columns costs about one byte per residue. A sequence on one line costs about two, since the whole line is held before its letters are copied.
- The 300,000-record row gave 3.6 MiB for `>R<n>` headers and for `>P<n> protein <k>` headers, with random residues.
- [Memory and disk](Memory-and-Disk) compares the commands.

Scratch is a temporary directory on disk, under `$TMPDIR`, else `/var/tmp`, where `check` keeps data that does not fit its in-memory buffers: the duplicate tables, and with `--definition`, the peptide table past 16 MiB. A small input needs no scratch. A file of a million records does, and if the scratch directory cannot be used, the check fails with a `system.scratch` error and status 1. The directory is removed when the check ends, also when it is interrupted.

`--in-memory` keeps that data in memory instead. For a file of 1,000,000 records of 10 residues on one line each, the peak was 3.6 MiB with scratch and 34.1 MiB with `--in-memory`.

## Malformed records

`check` reads leniently: it counts each malformed line or record in the report and goes on, printing nothing to standard error, so one run counts every problem in the file. Commands that read strictly stop at the first problem instead: `digest` ([Digestion](Digestion)), `decoy` ([Decoys](Decoys)), `space` ([Search space](Search-Space)), and `rules --compare` ([Enzyme rules](Enzyme-Rules)). For `messy.fasta`, `digest` stops on its first line:

```console
$ zpx digest messy.fasta --digest trypsin > /dev/null; echo $?
zpx: messy.fasta:1:1: input error: sequence before the first header [input.sequence-before-header]
1
```

`check` writes the same file's problems into its report:

```console
$ jq .malformed report.json
{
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
}
```

| Kind                       | What it is                                       | What lenient reading does |
| -------------------------- | ------------------------------------------------ | ------------------------- |
| `sequence_before_header`   | a non-blank line before the first `>`            | skips the line            |
| `empty_identifier`         | nothing but blanks after the `>`                 | keeps the record as read  |
| `invalid_identifier_byte`  | a control byte in an identifier                  | keeps the record as read  |
| `invalid_description_byte` | a control byte in a description                  | keeps the record as read  |
| `invalid_sequence_byte`    | a byte in a sequence that is no letter and no `*` | drops the byte            |

A control byte is a byte below 0x20 other than tab, or 0x7F. In a description, 0x01 is none: it stands between the merged headers of an NCBI nr record. A blank is a space or a tab. Lines and columns count from 1, and `byte` is the offending byte's value: 49 is the digit `1`. `byte` is `null` for `sequence_before_header` and `empty_identifier`. Lowercase letters are read as capitals. A space inside a sequence line is an `invalid_sequence_byte`; spaces at the ends of a line are not.

A carriage return that ends a line is not part of the line, whether a line feed follows it or the file ends there. A carriage return elsewhere in a sequence line is an `invalid_sequence_byte`, and one in a header is a control byte:

```console
$ printf '>P1\nMSG\rK\n' | zpx check - | jq -c '.malformed.first'
[{"input":"-","line":2,"column":4,"kind":"invalid_sequence_byte","byte":13}]
```

> [!NOTE]
> `check` never repairs anything and never writes a cleaned file. Its only output is the report.

## Duplicates

```console
$ jq .duplicates report.json
{
  "identifiers": 1,
  "sequences": 1,
  "examples": {
    "identifiers": [
      {
        "identifier": "P1",
        "records": 2
      }
    ],
    "sequences": [
      {
        "identifier": "P1",
        "records": 2
      }
    ]
  }
}
```

- `identifiers` counts records whose identifier repeats an earlier one.
- `sequences` counts records whose sequence repeats an earlier one, under any name. Here `rev_P3` has the same sequence as `P1`, so the sequence repeats. The check compares bytes only and does not judge whether a sequence is a reversal.
- Two records with an empty identifier make one duplicate, and the empty name is its example.
- `examples` holds at most 20 of each kind, in sorted order: by identifier, or by sequence. A sequence's example is the identifier of the first record in reading order that has it ([What is checked](#what-is-checked) gives the order of the inputs).

The counts are exact. A hash is a number computed from a record's bytes, and records with equal identifiers or sequences always have equal hashes. The first read finds the records that may repeat by their hashes. The second read goes back to only those records and counts their actual identifiers and sequences. A hash collision therefore adds a record to the second read, where it is found not to repeat: it costs time and never changes a count.

## Decoy tags

`check` looks for the common decoy tags: the prefixes `rev_`, `REV_`, `DECOY_`, `decoy_`, `XXX_`, `##`, `shuffled_`, and `random_`, and the suffixes `_REVERSED`, `-REVERSED`, `_reversed`, `_DECOY`, `_decoy`, `_shuffled`, and `_random`. `--tag TEXT` adds a prefix of your own. Up to 49 distinct extra prefixes are held. A repeat of one adds nothing and is always accepted; a 50th distinct prefix is refused (`limit.tags`, exit 1). A tag holds no space or control byte.

A tag that is found is counted and reported. It moves no record, unless `--decoy-tag` declares it for [the peptide section](#peptides). Save this as `target-decoy.fasta`:

<!-- file: target-decoy.fasta -->
```text
>P1 target protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 decoy
RTLDAFKSWGRLNMTQKVYEAPRCEDLKGSM
>rev_P2 decoy
MSGKADITR
```

```console
$ zpx check target-decoy.fasta | jq .decoy_tags
[
  {
    "tag": "rev_",
    "position": "prefix",
    "records": 2
  }
]
```

[`decoy`](Decoys) refuses a record that already starts with its own `--tag`, which defaults to `rev_`:

```console
$ zpx decoy target-decoy.fasta > decoys.fasta; echo $?
zpx: target-decoy.fasta: input error: record 2 (rev_P1) already carries the decoy tag rev_ [input.decoy-tag]
  hint: pass --tagged pass, or give its decoys with --decoy-input
1
```

Record numbers in a message count from 1, so `record 2` is `rev_P1`. `decoy` knows the same common tags as `check`, so a record with another of them is refused too, and the message names it. Save this as `decoy-tag.fasta`:

<!-- file: decoy-tag.fasta -->
```text
>DECOY_P1 decoy
RTLDAFKSWGRLNMTQKVYEAPRCEDLKGSM
```

```console
$ zpx decoy decoy-tag.fasta > out.txt; echo $?
zpx: decoy-tag.fasta: input error: record 1 (DECOY_P1) already carries the decoy tag DECOY_ [input.decoy-tag]
  hint: pass --tagged pass, or give its decoys with --decoy-input
1
```

## Peptides

`--definition PATH` digests the records under a [definition file](Definition-Files) and adds the peptide section that [`zpx decoy --overlap`](Decoys#the-report) writes to its report. The target side holds the target, contaminant, and entrapment records, except those whose identifier starts with the `--decoy-tag` text: those count on the decoy side. The decoy side also holds the `--decoy-input` files. `--decoy-tag` needs `--definition`. The tag changes the peptide counts only: `roles` counts each record under the role of its input, so a tagged record from a target input still counts as a target.

Save this definition as `peptides.json`:

<!-- file: peptides.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin"}
```

```console
$ zpx check target-decoy.fasta --definition peptides.json --decoy-tag rev_ > peptides-report.json; echo $?
0
$ jq '.peptides | {target_side, decoys, collisions_exact, collisions_il, distinct_ratio, length_distance}' peptides-report.json
{
  "target_side": 5,
  "decoys": 9,
  "collisions_exact": 1,
  "collisions_il": 2,
  "distinct_ratio": 1.800000,
  "length_distance": 0.377778
}
```

- `target_side` and `decoys` count distinct peptides on each side.
- `collisions_exact` counts peptides on both sides. Here `MSGK` is one: `trypsin` cuts after K or R unless P follows, except that K in WKP and R in MRP are cut, and the target `P1` yields it too ([Digestion](Digestion)). `collisions_il` counts the same with I and L read as one residue, which also matches `ADITR` to the target's `ADLTR`.
- `distinct_ratio` is `decoys` divided by `target_side`: 1.8 means 1.8 distinct decoy peptides for each distinct target peptide. `check` gives no threshold for it or for the collision counts.
- `length_distance` is half the sum of the differences between the two sides' peptide length distributions, each taken as fractions of its side. It is 0 when the distributions match, `null` when either side has no peptides, and 1 when no length occurs on both sides. Here it is 0.377778.

Per role, the peptide section gives `occurrences`, `distinct`, `shared`, and `unique`, as described in [The peptide section](Output-Reference#the-peptide-section). Without `--decoy-tag`, only the `--decoy-input` files are on the decoy side. To audit a target-decoy database made elsewhere, pass its decoy tag: `collisions_exact` then counts how many target peptides are also decoy peptides.

## More inputs

`check` takes any number of inputs up to 65,535, each with a role. Plain arguments are targets, and `--contaminants`, `--entrapment`, and `--decoy-input` add the others; each may repeat. Duplicates are counted across all the inputs. One input may be `-` for standard input. A stream can be read only once, so the check first copies it to scratch and then reads the copy twice, like a file, for the second read of duplicates:

```console
$ zpx check - < example.fasta | jq '.inputs[0].path'
"-"
$ zpx check - --decoy-input - < example.fasta > /dev/null; echo $?
zpx: usage error: standard input (-) given for two inputs [usage.stdin]
2
```

## Exit status

`check` exits 0 when `valid` is true. It exits 3 when the report is complete and `valid` is false, so a pipeline can read the report and still stop on the status. It exits 1 when the check fails, and then its output may be partial and must be discarded. An input that changes between the check's two reads can fail the check with status 1: the second read compares only the records that may repeat, so a change to a record that repeats nothing goes unseen, and the other counts come from the first read. A usage error exits 2. [Errors and exit codes](Errors-and-Exit-Codes) lists every status.
