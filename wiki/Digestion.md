# Digestion

A proteomics search looks for peptides, and `zpx digest` turns a protein database into them. It finds the cleavage sites of a rule, then writes the peptides the settings admit, each with where it sits in its protein.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/cleavage-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/cleavage-light.png">
    <img alt="A 31-residue protein with four cleavage sites, at offsets 4, 15, 21, and 26, where trypsin cuts this protein. With 0 missed cleavages it gives 5 peptides; allowing 1 adds 4 longer peptides that each span one site; allowing 2 adds 3 that each span two sites. The bond at offset 9, between R at offset 8 and P at offset 9, is not cut." src="assets/cleavage-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> The example protein cut by trypsin. The catalog <code>trypsin</code>, <code>trypsin-low</code>, and <code>--cut-after KR --restrict P</code> give the same peptides here. The rule cuts after K or R, but not when P follows, so the bond after the first R stays whole; the last R ends the protein, so no bond follows it. Each row holds the peptides with that many cleavage sites left uncut inside them: the number of dashed lines a bar crosses is its <code>missed</code> value. Four sites give 5 peptides, then 4 more, then 3 more.</sub></p>

[Run it](#run-it) | [Missed cleavages and length](#missed-cleavages-and-length) | [Specificity](#specificity) | [Coordinates](#coordinates) | [Output formats](#output-formats) | [Mass window](#mass-window) | [Ambiguity codes](#ambiguity-codes) | [Stop codons](#stop-codons) | [Order](#order)

## Run it

The examples on this page use one protein, saved as `example.fasta`, unless a section names another input:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```console
$ zpx digest example.fasta --digest trypsin | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          0      4    0       MSGK
0       P1          4      15   0       LDECRPAEYVK
0       P1          15     21   0       QTMNLR
0       P1          21     26   0       GWSFK
0       P1          26     31   0       ADLTR
```

`sed 1d` drops the `#` line that starts tsv output, and `sed 1,2d` below also drops the column header; [Output formats](#output-formats) shows that line. Each row is one peptide occurrence, one place in a protein: `record` is the FASTA entry, numbered from 0, and `start` and `end` place it ([Coordinates](#coordinates)).

A digest takes one rule, given in one of three ways:

- `--digest NAME`: a named rule from the catalog. `zpx rules --list` shows the names, and [Enzyme rules](Enzyme-Rules) explains how they differ.
- `--cut-after RESIDUES` or `--cut-before RESIDUES`, with an optional `--restrict RESIDUES` that blocks a cut: `--cut-after KR --restrict P` cuts after K or R unless P follows.
- `--rule-file PATH`: a rule written as a `zpx.rule.v1` JSON file; [Enzyme rules](Enzyme-Rules#rule-files) describes it.

`--cut-after KR --restrict P` is the rule of the catalog's `trypsin-low`, not of `trypsin`. The catalog `trypsin` also cuts the bond after K in WKP and after R in MRP. This protein has neither, so both give the same peptides. `wkp.fasta` shows the difference:

<!-- file: wkp.fasta -->
```text
>W1 wkp and mrp
AAWKPAAMRPAAK
```

```console
$ zpx digest wkp.fasta --digest trypsin | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       W1          0      4    0       AAWK
0       W1          4      9    0       PAAMR
0       W1          9      13   0       PAAK
$ zpx digest wkp.fasta --digest trypsin-low | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       W1          0      13   0       AAWKPAAMRPAAK
$ zpx digest wkp.fasta --cut-after KR --restrict P | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       W1          0      13   0       AAWKPAAMRPAAK
```

Without `--restrict P`, the example protein has five sites, not four, because the bond before its proline is cut too:

```console
$ zpx digest example.fasta --cut-after KR --format count | tr '\t' '\n'
records=1
residues=31
sites=5
occurrences=6
```

A [definition file](Definition-Files) holds the rule and the settings in one JSON file. Its `schema` and `rule` fields are required, and a setting it leaves out takes its default. Only `--format` may come with it:

<!-- file: peptides.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "missed": 2}
```

```console
$ zpx digest example.fasta --definition peptides.json --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=12
$ zpx digest example.fasta --definition peptides.json --missed 1; echo $?
zpx: usage error: --missed given with --definition; the file states the settings [usage.conflict]
2
```

## Missed cleavages and length

- `--missed N` writes peptides with 0 through N cleavage sites inside them. The default is 0. The three rows of Figure 1 are the peptides for `--missed 0`, `1`, and `2`.
- `--length MIN:MAX` keeps peptides of MIN to MAX residues, both included. An empty MAX is unbounded, as in `6:` below. The default, `1:`, keeps every length.
- `--initiator-met` also starts peptides after a protein's first residue when that residue is M. Under trypsin that bond is not a cleavage site, so it does not count as missed; under a rule that cuts after M it is one. Here it adds `SGK`, from offset 1, beside `MSGK`:

```console
$ zpx digest example.fasta --digest trypsin --initiator-met | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          0      4    0       MSGK
0       P1          1      4    0       SGK
0       P1          4      15   0       LDECRPAEYVK
0       P1          15     21   0       QTMNLR
0       P1          21     26   0       GWSFK
0       P1          26     31   0       ADLTR
```

An M later in the protein adds nothing. In `mm.fasta`, the extra start is at offset 1, after the first residue, and none follows the second M:

<!-- file: mm.fasta -->
```text
>M1 two Ms
MMKAAK
```

```console
$ zpx digest mm.fasta --digest trypsin --initiator-met | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       M1          0      3    0       MMK
0       M1          1      3    0       MK
0       M1          3      6    0       AAK
```

`--missed 2` writes these twelve peptides:

```console
$ zpx digest example.fasta --digest trypsin --missed 2 | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          0      4    0       MSGK
0       P1          0      15   1       MSGKLDECRPAEYVK
0       P1          0      21   2       MSGKLDECRPAEYVKQTMNLR
0       P1          4      15   0       LDECRPAEYVK
0       P1          4      21   1       LDECRPAEYVKQTMNLR
0       P1          4      26   2       LDECRPAEYVKQTMNLRGWSFK
0       P1          15     21   0       QTMNLR
0       P1          15     26   1       QTMNLRGWSFK
0       P1          15     31   2       QTMNLRGWSFKADLTR
0       P1          21     26   0       GWSFK
0       P1          21     31   1       GWSFKADLTR
0       P1          26     31   0       ADLTR
```

The number of peptides at each `--missed` value on this protein:

```console
$ for m in 0 1 2 3 4; do zpx digest example.fasta --digest trypsin --missed $m --format count | tr '\t' '\n' | tail -n 1; done
occurrences=5
occurrences=9
occurrences=12
occurrences=14
occurrences=15
```

`--format count` writes those totals without writing peptides, so it sizes a digest before the digest is written:

```console
$ zpx digest example.fasta --digest trypsin --missed 2 --length 6: --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=9
```

A peptide that occurs twice is written twice, and the count is of occurrences, one per place in a protein. In `repeats.fasta`, `AAK` occurs twice in the first record:

<!-- file: repeats.fasta -->
```text
>R1 first
AAKAAK
>R2 second
GGKAAK
```

```console
$ zpx digest repeats.fasta --digest trypsin | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       R1          0      3    0       AAK
0       R1          3      6    0       AAK
1       R2          0      3    0       GGK
1       R2          3      6    0       AAK
```

To count distinct peptides, take the peptide column, sort it unique, and count the lines:

```console
$ zpx digest repeats.fasta --digest trypsin | sed 1,2d | cut -f 6 | sort -u | wc -l
2
```

## Specificity

`--specificity` says how many ends of a peptide must sit at a cleavage site or at an end of the protein. `full` is the default.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/specificity-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/specificity-light.png">
    <img alt="Spans of the example protein under each specificity. Full: the five peptides whose both ends sit at a cleavage site or protein end. Semi: two spans with one such end and one free end. None: two spans with both ends free." src="assets/specificity-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> A few of the spans each specificity admits. A solid dot is an end at a site or a protein end; a ring is a free end.</sub></p>

| Specificity      | Ends at a site or protein end | `--missed` |
| ---------------- | ----------------------------- | ---------- |
| `full`           | both                          | 0 to N     |
| `semi`           | at least one                  | 0 to N     |
| `none`           | not required                  | refused    |

Figure 2 shows a few spans. The example protein has 57 semi-specific occurrences with no `--missed` and no length limit:

```console
$ zpx digest example.fasta --digest trypsin --specificity semi --format count | tr '\t' '\n' | tail -n 1
occurrences=57
```

Under `none`, `--missed` is refused, not ignored:

```console
$ zpx digest example.fasta --digest trypsin --specificity none --missed 1; echo $?
zpx: --missed 1: settings error: missed cleavages do not apply to --specificity none [settings.missed]
2
```

On the example protein, at 5 residues or more:

```console
$ zpx digest example.fasta --digest trypsin --specificity full --missed 2 --length 5: --format count | tr '\t' '\n' | tail -n 1
occurrences=11
$ zpx digest example.fasta --digest trypsin --specificity semi --missed 2 --length 5: --format count | tr '\t' '\n' | tail -n 1
occurrences=101
$ zpx digest example.fasta --specificity none --length 5:31 --format count | tr '\t' '\n' | tail -n 1
occurrences=378
```

`none` cuts nowhere, so it needs no rule. Without one, the set records the profile `no-cleavage`; a rule given with it is recorded and changes no peptide. It needs a longest peptide, because every substring of a protein is a peptide:

```console
$ zpx digest example.fasta --specificity none --format count; echo $?
zpx: --specificity none: settings error: a set without an enzyme needs a longest peptide, such as --length 8:12 for HLA class I or 12:25 for class II [settings.length]
2
$ zpx digest example.fasta --specificity none --length 8:12 | grep -m 1 -o '"rule":"[a-z-]*"'
"rule":"no-cleavage"
```

A [definition file](Definition-Files) that states `none` with no maximum length is still read as it is. [HLA search spaces](HLA-Spaces) builds sets like this for a search.

The UniProt human reference proteome (UP000005640, release 2026_03, 20,652 proteins; [References](References)) is not shipped with the wiki, so the three commands below are not run here. At 7 to 50 residues, they count 2.5 million occurrences for full with `--missed 2`, 45 million for semi with `--missed 2`, and 479 million for none, which takes no `--missed`:

<!-- run: skip needs the UniProt human reference proteome UP000005640 (release 2026_03), which the wiki does not ship -->
```console
$ zpx digest human.fasta --digest trypsin --specificity full --missed 2 --length 7:50 --format count | tail -n 1
occurrences=2531396
$ zpx digest human.fasta --digest trypsin --specificity semi --missed 2 --length 7:50 --format count | tail -n 1
occurrences=44922080
$ zpx digest human.fasta --specificity none --length 7:50 --format count | tail -n 1
occurrences=479167736
```

## Coordinates

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/coordinates-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/coordinates-light.png">
    <img alt="Residues 12 to 23 of the example protein with their zero-based offsets. The peptide QTMNLR starts at offset 15 and ends at offset 21, one past its last residue, so its length is 6." src="assets/coordinates-light.png" width="700">
  </picture>
</p>
<p align="center"><sub><b>Figure 3.</b> A peptide's place in its protein. Offsets count from zero and sit between residues, so <code>end - start</code> is the length.</sub></p>

Record numbers and coordinates count from zero, and a peptide spans `[start, end)` of its protein: `start` is its first residue and `end` is one past its last. In Figure 1, `QTMNLR` is `start` 15 and `end` 21, so its length is `end - start`, 6.

Lowercase residues are read as uppercase:

<!-- file: lower.fasta -->
```text
>L1 lowercase
mskgldecr
```

```console
$ zpx digest lower.fasta --digest trypsin | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       L1          0      3    0       MSK
0       L1          3      9    0       GLDECR
```

## Output formats

`--format` chooses what is written. The default is `tsv`.

- **`tsv`**: one row per peptide occurrence, with its record, identifier, start, end, missed cleavages, and peptide.
- **`fasta`**: one record per peptide occurrence, headed by its protein's identifier.
- **`forms`**: one row per [peptidoform](Modifications-and-Masses): the `tsv` columns, with the peptidoform and its mass in place of the peptide.
- **`count`**: one line for the whole run: records, residues, sites (internal cleavage sites, protein ends excluded), and occurrences. Further fields follow when they apply: `skipped`, `rejected`, and the forms fields, listed in the [Output reference](Output-Reference).

The `tsv` and `forms` tables start with one line above the column header: `#` and the [definition](Definition-Files#the-tables-record-their-definition) the peptides were made under, every setting written out. A reader of the table skips lines that start with `#`. This is the start of the `tsv` output for `example.fasta`:

```console
$ zpx digest example.fasta --digest trypsin | head -n 1 | cut -c 1-60
#{"schema":"zpx.definition.v3","rule":"trypsin","specificity
```

`fasta` writes each peptide as a record. Here the length is limited to 4 to 5 residues:

```console
$ zpx digest example.fasta --digest trypsin --length 4:5 --format fasta
>P1
MSGK
>P1
GWSFK
>P1
ADLTR
```

With modifications, `forms` writes each combination as its own row ([Modifications and masses](Modifications-and-Masses)):

```console
$ zpx digest example.fasta --digest trypsin \
    --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 1 --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform                   mass
0       P1          0      4    0       MSGK                          421.199504899
0       P1          0      4    0       M[Oxidation]SGK               437.194419518
0       P1          4      15   0       LDEC[Carbamidomethyl]RPAEYVK  1378.655100626
0       P1          15     21   0       QTMNLR                        761.385408166
0       P1          15     21   0       QTM[Oxidation]NLR             777.380322785
0       P1          21     26   0       GWSFK                         623.306746673
0       P1          26     31   0       ADLTR                         574.307474947
```

Every column of every format is in the [Output reference](Output-Reference).

## Mass window

`--mass MIN:MAX` keeps peptides whose neutral monoisotopic mass is within MIN to MAX daltons, both included. The mass is the residues plus water, with the fixed modifications included; with `--format forms` each peptidoform is tested with its variable modifications as well.

```console
$ zpx digest example.fasta --digest trypsin --mass 700:1300 | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          15     21   0       QTMNLR
```

Without a modification, `LDECRPAEYVK` has a mass of about 1321.63, outside 1378:1379. With the fixed `[Carbamidomethyl]@C`, its mass is 1378.655100626 and the same window keeps it:

```console
$ zpx digest example.fasta --digest trypsin --mass 1378:1379; echo $?
0
$ zpx digest example.fasta --digest trypsin --fixed '[Carbamidomethyl]@C' --mass 1378:1379 | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          4      15   0       LDECRPAEYVK
```

A tsv run with a fixed modification is refused without a mass range:

```console
$ zpx digest example.fasta --digest trypsin --fixed '[Carbamidomethyl]@C'; echo $?
zpx: settings error: a fixed modification changes span output only with --mass [settings.needs-mass]
2
```

A window of one mass keeps the peptide with exactly that mass, because both ends are included:

```console
$ zpx digest example.fasta --digest trypsin --mass 761.385408166:761.385408166 | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          15     21   0       QTMNLR
```

## Ambiguity codes

B, J, X, and Z each stand for more than one residue, so a peptide that holds one has no mass. The protein below holds two of them, X and B:

<!-- file: ambiguous.fasta -->
```text
>A1 ambiguous
AAKXELRBPEK
```

```console
$ zpx digest ambiguous.fasta --digest trypsin | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       A1          0      3    0       AAK
0       A1          3      7    0       XELR
0       A1          7      11   0       BPEK
$ zpx digest ambiguous.fasta --digest trypsin --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform  mass
0       A1          0      3    0       AAK          288.179755260
$ zpx digest ambiguous.fasta --digest trypsin --format count | tr '\t' '\n'
records=1
residues=11
sites=2
occurrences=3
$ zpx digest ambiguous.fasta --digest trypsin --mass 0: --format count | tr '\t' '\n'
records=1
residues=11
sites=2
occurrences=1
skipped=2
$ zpx digest ambiguous.fasta --digest trypsin --ambiguity reject --format count | tr '\t' '\n'
records=1
residues=11
sites=0
occurrences=0
rejected=1
```

- `skip` (the default) leaves out the peptides that need a mass and hold one of those letters. A peptide needs a mass when `--mass` is set or the output is `forms`, which writes a mass on every row. So `forms` leaves them out, and `tsv` keeps them unless `--mass` is set.
- `count` keeps them in `occurrences` and writes no `skipped` field, unless `--mass` is set or the count is modified. A count is modified when a variable modification is declared, or a fixed one has sites that are not residues, such as `[Acetyl]@N-term`. Then they are counted in `skipped` instead, and the count also writes `peptidoforms` (the forms of the occurrences it counts), `modifiable` (occurrences a variable modification can take), and `most_forms` (the most forms of one occurrence).
- `reject` leaves out every record that holds one, with or without `--mass`. The count line reports those records as `rejected`.

A fixed modification on the N-terminus makes the count modified; a fixed modification on residues, such as `[Carbamidomethyl]@C`, does not:

```console
$ zpx digest ambiguous.fasta --digest trypsin --fixed '[Acetyl]@N-term' --format count | tr '\t' '\n'
records=1
residues=11
sites=2
occurrences=1
skipped=2
peptidoforms=1
modifiable=0
most_forms=1
$ zpx digest ambiguous.fasta --digest trypsin --fixed '[Carbamidomethyl]@C' --format count | tr '\t' '\n'
records=1
residues=11
sites=2
occurrences=3
```

With `--ambiguity reject` and the default `tsv` output, a result with no rows prints nothing, not even the header:

```console
$ zpx digest ambiguous.fasta --digest trypsin --ambiguity reject; echo $?
0
```

U and O, selenocysteine and pyrrolysine, are ordinary residues with masses:

<!-- file: rare.fasta -->
```text
>U1 rare residues
AAUKMLPO
```

```console
$ zpx digest rare.fasta --digest trypsin --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform  mass
0       U1          0      4    0       AAUK         439.133390804
0       U1          4      8    0       MLPO         596.335604445
```

A letter in a rule is a residue, not a wildcard: `--cut-after X` cuts after the X of `ambiguous.fasta` and at no other residue of it:

```console
$ zpx digest ambiguous.fasta --cut-after X | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       A1          0      4    0       AAKX
0       A1          4      11   0       ELRBPEK
```

## Stop codons

Databases translated from genes, such as those of Ensembl, SGD, and PomBase, write the stop codon as `*`. Usually it ends the protein. A pseudogene or a disrupted gene can also have one inside:

<!-- file: translated.fasta -->
```text
>Y1 ends in a stop
MAAKLDER*
>Y2 a stop inside
MAAKLD*ERGGK*
```

```console
$ zpx digest translated.fasta --digest trypsin | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       Y1          0      4    0       MAAK
0       Y1          4      8    0       LDER
1       Y2          0      4    0       MAAK
1       Y2          4      9    0       LDXER
1       Y2          9      12   0       GGK
```

- A `*` at the end of a protein is left out, so its last peptide is the one that ends there.
- A `*` inside a protein is read as X, a residue nobody knows. It keeps its place, so the coordinates are those of the file. The peptide that holds it has no mass, so it is left out as [any peptide with an X](#ambiguity-codes) is, and `--ambiguity reject` leaves out the whole protein. The two shorter peptides that would end and start at the stop are not made.
- A rule that cuts at X, such as `trypsin-with-x`, cuts there too.

[`zpx check`](Checking-a-Database#what-is-checked) counts both kinds for each input.

## Order

Rows come in input order, then by start, then by end. Forms of one span start with the form that carries no variable modification: in the `forms` example above, `MSGK` comes before `M[Oxidation]SGK` ([Modifications and masses](Modifications-and-Masses) gives the full order). In the `repeats.fasta` output above, the two `AAK` rows of record R1 come before the rows of R2.

Two runs on the same input and settings write the same bytes:

```console
$ zpx digest example.fasta --digest trypsin > first.tsv
$ zpx digest example.fasta --digest trypsin > second.tsv
$ cmp first.tsv second.tsv; echo $?
0
```

Digestion holds one protein at a time, so the longest protein sets its memory and the number of proteins does not. How much it takes per residue depends on the output format and on how the sequence lines are wrapped; [Memory and disk](Memory-and-Disk) has the measured sizes.
