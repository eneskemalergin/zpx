# Output reference

Every column of every table and every field of both reports. The FASTA that `zpx decoy` writes is not a table or a report; [Decoys](Decoys) describes it. zpx writes tables as tab-separated text with a header row above the rows; these pages show them as tables. The `digest` tables (`tsv`, `forms`) and the `space` table have one more line above the header: `#` and the [set definition](Definition-Files#the-tables-record-their-definition) they were made under. With no rows, a `digest` table and `rules --compare` write nothing, not even the header. `space` writes both lines anyway, and `mods --mass` writes its header.

Record numbers, entry and input numbers, bonds, and coordinates count from zero, and a span is `[start, end)` ([Digestion](Digestion#coordinates)). The check report's line and column count from one. Masses are in daltons, printed with nine decimals, except `unimod_delta`, which keeps the digits Unimod prints; peptide masses are neutral and monoisotopic.

[digest](#digest) | [space](#space) | [rules](#rules) | [mods](#mods) | [The check report](#the-check-report) | [The decoy report](#the-decoy-report) | [The peptide section](#the-peptide-section)

## digest

The transcripts on this page use the protein below, saved as `example.fasta`, unless a section names another input:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

**`--format tsv`**, one row per peptide occurrence:

| Column       | Meaning                                 |
| ------------ | --------------------------------------- |
| `record`     | the protein's number in the input       |
| `identifier` | the protein's identifier                |
| `start`      | offset of the peptide's first residue   |
| `end`        | one past the offset of its last residue |
| `missed`     | [internal cleavage sites](Digestion#missed-cleavages-and-length) in the peptide |
| `peptide`    | its residues                            |

The rows come in input order, then by `start`, then by `end`; a peptide that occurs twice is written twice. The first line of the output is the `#` line. This transcript shows it once, with `cut` to keep it short:

```console
$ zpx digest example.fasta --digest trypsin | head -n 1 | cut -c 1-60
#{"schema":"zpx.definition.v3","rule":"trypsin","specificity
```

The next one drops that line with `sed 1d` and aligns the columns with `column`:

```console
$ zpx digest example.fasta --digest trypsin | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          0      4    0       MSGK
0       P1          4      15   0       LDECRPAEYVK
0       P1          15     21   0       QTMNLR
0       P1          21     26   0       GWSFK
0       P1          26     31   0       ADLTR
```

**`--format forms`**, one row per peptidoform, a way the modifications can sit on one peptide: the first five columns, then

| Column        | Meaning                                                    |
| ------------- | ---------------------------------------------------------- |
| `peptidoform` | the peptide with every modification inline, in [ProForma 2.1](Modifications-and-Masses#declare-a-modification) |
| `mass`        | the form's mass in daltons; `--mass` keeps the forms inside its bounds |

```console
$ zpx digest example.fasta --digest trypsin --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 1 --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform                   mass
0       P1          0      4    0       MSGK                          421.199504899
0       P1          0      4    0       M[Oxidation]SGK               437.194419518
0       P1          4      15   0       LDEC[Carbamidomethyl]RPAEYVK  1378.655100626
0       P1          15     21   0       QTMNLR                        761.385408166
0       P1          15     21   0       QTM[Oxidation]NLR             777.380322785
0       P1          21     26   0       GWSFK                         623.306746673
0       P1          26     31   0       ADLTR                         574.307474947
```

**`--format fasta`**, one record per peptide occurrence: a line with `>` and the protein's identifier, then the peptide on the next line.

```console
$ zpx digest example.fasta --digest trypsin --format fasta | head -n 2
>P1
MSGK
```

`tsv` and `fasta` write peptides, not peptidoforms. A fixed modification on residues anywhere is one placed on a residue letter with no terminus, such as `[Carbamidomethyl]@C`; `[Carbamidomethyl]@N-term:C` is not. `tsv` and `fasta` take it only with `--mass`, whose masses it shifts; without `--mass` the command refuses it with status 2:

```console
$ zpx digest example.fasta --digest trypsin --fixed '[Carbamidomethyl]@C' --format tsv > /dev/null; echo $?
zpx: settings error: a fixed modification changes span output only with --mass [settings.needs-mass]
2
$ zpx digest example.fasta --digest trypsin --format tsv --variable '[Oxidation]@M' --max-variable 1 > /dev/null; echo $?
zpx: settings error: variable and terminal modifications need --format forms or count [settings.needs-forms]
2
```

**`--format count`**, one line of `key=value` fields. The transcripts below show each field on its own line.

| Field          | Meaning                                       | Present           |
| -------------- | --------------------------------------------- | ----------------- |
| `records`      | proteins read                                 | always            |
| `residues`     | residues read                                 | always            |
| `sites`        | internal cleavage sites, in records not rejected | always         |
| `occurrences`  | peptide occurrences counted (see the B, J, X, Z note below) | always |
| `skipped`      | occurrences left out for [B, J, X, or Z](Digestion#ambiguity-codes) | with `--mass`, or modified |
| `rejected`     | records left out                              | with `--ambiguity reject` |
| `peptidoforms` | forms of the occurrences, within `--mass`     | modified          |
| `modifiable`   | occurrences a declared variable modification can take, even when `--max-variable 0` leaves none | modified |
| `most_forms`   | the most forms of one occurrence              | modified          |

- **Modified** means a variable modification is declared, or a fixed one is not on residues anywhere. `[Acetyl]@N-term` counts; `[Carbamidomethyl]@C` does not, because it is on residues anywhere. Then the counts agree with the rows `--format forms` writes: `peptidoforms` is their number, `occurrences` the distinct spans they fill, `most_forms` the most rows for one span, and `modifiable` the spans a variable modification can be placed on, whether or not the window or `--max-variable` keeps a modified form. With `--max-variable 0`, the example gives `modifiable=2` and `most_forms=1`.
- Without `--mass`, and with no modification or only fixed ones on residues anywhere, `count` keeps the peptides that hold B, J, X, or Z in `occurrences` and writes no `skipped`; `--format forms` drops them. With `--mass`, or when the count is modified, those peptides are counted in `skipped` and not in `occurrences`.

The `ambiguous.fasta` protein digests into `AAK`, which has no ambiguity code, `XELR`, which has an X, and `BPEK`, which has a B:

<!-- file: ambiguous.fasta -->
```text
>B1 ambiguous
AAKXELRBPEK
```

```console
$ zpx digest ambiguous.fasta --digest trypsin --format count | tr '\t' '\n'
records=1
residues=11
sites=2
occurrences=3
$ zpx digest ambiguous.fasta --digest trypsin --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform  mass
0       B1          0      3    0       AAK          288.179755260
$ zpx digest ambiguous.fasta --digest trypsin --format count --mass 0: | tr '\t' '\n'
records=1
residues=11
sites=2
occurrences=1
skipped=2
$ zpx digest ambiguous.fasta --digest trypsin --format count --ambiguity reject | tr '\t' '\n'
records=1
residues=11
sites=0
occurrences=0
rejected=1
$ zpx digest ambiguous.fasta --digest trypsin --format count --fixed '[Acetyl]@N-term' | tr '\t' '\n'
records=1
residues=11
sites=2
occurrences=1
skipped=2
peptidoforms=1
modifiable=0
most_forms=1
$ zpx digest example.fasta --digest trypsin --variable '[Oxidation]@M' --max-variable 1 --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=5
skipped=0
peptidoforms=7
modifiable=2
most_forms=2
```

The 7 peptidoforms are `MSGK` and `QTMNLR` with two forms each (plain, and with an oxidized M), and `LDECRPAEYVK`, `GWSFK`, and `ADLTR` with one each: 2 + 2 + 1 + 1 + 1, over five occurrences.

## space

Contaminant and entrapment inputs are the `--contaminants` and `--entrapment` files, which [Decoys](Decoys#more-inputs) and [Decoys](Decoys#entrapment) describe.

**`--format tsv`**, one row per entry:

| Column         | Meaning                                                   |
| -------------- | --------------------------------------------------------- |
| `entry`        | the row's number                                          |
| `role`         | `target` or `decoy`                                       |
| `peptidoform`  | the peptide with its modifications, in ProForma 2.1       |
| `mass`         | its mass                                                  |
| `pair`         | the entry of a target's decoy, or of a decoy's target; blank with `--decoys none` |
| `collision`    | decoys only: 1 when its residues equal those of a target, contaminant, or entrapment peptide, else 0 |
| `records`      | proteins that hold it                                     |
| `occurrences`  | places that hold it, in all proteins                      |
| `sources`      | the roles of the inputs that hold it, joined by commas    |
| `input`        | the input of its first occurrence, numbered from zero in role order (targets, contaminants, entrapment, decoys), then in the order given |
| `record`       | that occurrence's protein, by number from zero in its input |
| `identifier`   | that protein's identifier                                 |
| `start`, `end` | where the peptide sits in that protein                    |

- Entries are ordered by a key: the mass of the residues, the fixed modifications on residues anywhere, and water (one water, H2O, for the peptide's two ends). The key leaves out variable modifications and fixed modifications on a terminus. Then targets come before decoys, then residues letter by letter with I read as L, then variable modifications by position: for `MMK` with a variable oxidation on M, the entries are `MMK`, `M[Oxidation]MK`, then `MM[Oxidation]K`. Residues equal once I reads as L are ordered by their letters as written, so `ILK` comes before `LLK`. Residues alone do not set the order: `GGK` (260.15) comes before `AAK` (288.18), although `AAK` sorts first by its letters. The `mass` column can fall, since a variable modification, or a fixed one on a terminus, can put a heavier form before a lighter one.
- A target-side peptide is one of a target, contaminant, or entrapment input ([Decoys](Decoys)). Its entry's `role` is `target` whichever input holds it.
- A decoy carries its target's occurrences, `sources`, `input`, and `record`. A peptide that comes only from a `--decoy-input` file reads `decoy` as its role and source.
- `collision` compares residues. Under the default `--identity il`, I and L count as equal; `--identity exact` compares them as written. Modifications are not compared.

The transcripts use a second protein, `ilr.fasta`, so that a decoy has an I and an L to swap:

<!-- file: ilr.fasta -->
```text
>P2 second
AAKILRLLK
```

```console
$ zpx space ilr.fasta --digest trypsin | sed 1d | head -n 6 | cut -f 1-6 | column -t -s $'\t' | sed 's/ *$//'
entry  role    peptidoform  mass           pair  collision
0      target  AAK          288.179755260  1
1      decoy   AAK          288.179755260  0     1
2      target  LLK          372.273655642  3
3      decoy   LLK          372.273655642  2     1
4      target  ILR          400.279803650  5
$ zpx space ilr.fasta --digest trypsin --identity exact | sed 1d | tail -n 2 | cut -f 1-6 | column -t -s $'\t' | sed 's/ *$//'
4  target  ILR  400.279803650  5
5  decoy   LIR  400.279803650  4  0
```

A variable oxidation is not in the order key, so with it the `mass` column of `example.fasta` is not rising:

```console
$ zpx space example.fasta --digest trypsin --variable '[Oxidation]@M' --max-variable 1 | sed 1d | head -n 4 | cut -f 1-4 | column -t -s $'\t'
entry  role    peptidoform      mass
0      target  MSGK             421.199504899
1      target  M[Oxidation]SGK  437.194419518
2      decoy   GSMK             421.199504899
```

A fixed modification on a terminus is not in the key either. In `terminal.fasta`, `AK` has the lower key: its residue masses and water give 217.14, against 233.14 for `SK`. So its acetylated mass, 259.15, comes before `SK`:

<!-- file: terminal.fasta -->
```text
>P1 x
AKSKLR
```

```console
$ zpx space terminal.fasta --digest trypsin --fixed '[Acetyl]@N-term:A' --decoys none | sed 1d | cut -f 3-4 | column -t -s $'\t'
peptidoform  mass
A[Acetyl]K   259.153206160
SK           233.137556096
LR           287.195739676
```

`sources` lists the roles of the inputs that hold the peptide, in the order target, contaminant, entrapment, decoy, joined by commas with no spaces. The roles are defined on [Decoys](Decoys#more-inputs) and [Decoys](Decoys#entrapment). A peptide held by a target and a contaminant reads `target,contaminant`.

**`--format count`** and **`--format plan`**, one line each. `plan` is counted before the build, which constructs the search space from all inputs ([Search space](Search-Space)); `count` is counted after it.

| Field          | Meaning                                            | `plan` | `count` |
| -------------- | -------------------------------------------------- | ------ | ------- |
| `records`      | proteins read                                      | yes    | yes     |
| `residues`     | residues read                                      | yes    | yes     |
| `occurrences`  | peptide occurrences with a form in the mass bounds | yes    | yes     |
| `skipped`      | occurrences left out for B, J, X, or Z             | yes    | yes     |
| `peptidoforms` | their forms, before distinct forms are merged      | yes    | yes     |
| `rejected`     | records left out, under `--ambiguity reject`       | yes    | yes     |
| `targets`      | distinct target entries                            | no     | yes     |
| `decoys`       | decoy entries                                      | no     | yes     |
| `collisions`   | decoys that equal a target-side peptide            | no     | yes     |

```console
$ zpx space example.fasta --digest trypsin --format count | tr '\t' '\n'
records=1
residues=31
occurrences=5
skipped=0
peptidoforms=5
targets=5
decoys=5
collisions=0
$ zpx space example.fasta --digest trypsin --format plan | tr '\t' '\n'
records=1
residues=31
occurrences=5
skipped=0
peptidoforms=5
```

With two inputs or more, `count` writes a line for each input after the first line, and then one for each role ([Search space](Search-Space#what-each-input-holds)). `plan` does not, since it builds nothing.

| Field      | Value                                                                | Input lines | Role lines |
| ---------- | -------------------------------------------------------------------- | ----------- | ---------- |
| `input`    | the input's number, from 0 in reading order, as in the table         | yes         | no         |
| `role`     | `target`, `contaminant`, `entrapment`, or `decoy`                    | yes         | yes        |
| `peptides` | distinct peptides it holds                                           | yes         | yes        |
| `only`     | those held by no other input, or no other role                       | yes         | yes        |
| `path`     | the input as given, quoted when it holds a space or a control byte   | yes         | no         |

**`--format mzpithos`** writes one file to `--output`, and standard output gets the `--format count` line with the file's `identity=` added, and the lines by input and role ([Search space](Search-Space#save-it-as-a-file)). It is an [mzPithos](https://github.com/Zenteomics/mzPithos) file, frame version 0, of kind `zpx.space`, version 3 (version 4 for a space past 4,294,967,295 residues or span occurrences, below): a 128-byte header, a table of sections, and the sections, each checked by its XXH3-64 hash; mzPithos's own `mzpithos info` and `mzpithos verify` read it. The twenty-one sections, in file order, hold little-endian integers, masses in nanodaltons:

| Section                      | Layout   |  Width | Count             |
| ---------------------------- | -------- | -----: | ----------------- |
| `definition`                 | bytes    |      1 | text bytes        |
| `record.residues.bytes`      | bytes    |      1 | residues          |
| `record.residues.offsets`    | offsets  |      8 | records + 1       |
| `record.identifier.bytes`    | bytes    |      1 | identifier bytes  |
| `record.identifier.offsets`  | offsets  |      8 | records + 1       |
| `record.role`                | unsigned |      1 | records           |
| `record.input`               | unsigned |      2 | records           |
| `record.ordinal`             | unsigned |      4 | records           |
| `record.description.bytes`   | bytes    |      1 | description bytes |
| `record.description.offsets` | offsets  |      8 | records + 1       |
| `input.role`                 | unsigned |      1 | inputs            |
| `input.size`                 | unsigned |      8 | inputs            |
| `input.hash`                 | unsigned |      8 | inputs            |
| `peptide.row`                | records  | 12 + k | peptides          |
| `peptide.missed`             | unsigned |      1 | peptides          |
| `peptide.bucket`             | unsigned |      4 | buckets + 1       |
| `form.bin.forms`             | unsigned |      8 | bins + 1          |
| `form.bin.residues`          | unsigned |      8 | bins + 1          |
| `repeat.peptide`             | unsigned |      4 | repeats           |
| `repeat.start`               | unsigned |      4 | repeats           |
| `meta`                       | records  |    144 | 1                 |

- `definition` is the set definition as one `zpx.definition.v3` document, with the decoys and the identity policy used. Decoys and modified forms are derived from it when the file is read.
- The `record` sections hold every protein the space kept, in reading order: its residues, its identifier, its role (0 target, 1 contaminant, 2 entrapment, 3 decoy), its input, numbered as the table's `input` column numbers it, its record number in that input, and its FASTA description (the header after the identifier). Each `offsets` section runs from 0 to the length of its `bytes` section.
- The `input` sections hold each input in that order: its role, its size in bytes, and the XXH3-64 hash, seed 0, of those bytes. No path or time is stored, so the file does not depend on where the inputs sit or when they were read.
- `peptide.row` holds one record per distinct peptide of the target side and of supplied decoys with a form in the mass bounds, in the table's order: by `mass`, the mass without variable and terminal modifications, then targets first, then residues with I read as L. From byte 0, a record holds the 32-bit offset of `mass` from its bucket's floor, the 32-bit `start`, the 16-bit `length`, the flags byte, the `sources` byte, and the site counts. `start` is the offset of its first occurrence in `record.residues.bytes`, and `length` its residues; `sources` has bit r set when a protein of role r holds it.
- In the flags byte, bits 0 to 3 mark the protein ends its occurrences take: bit 0 neither end, bit 1 the protein's N-terminus, bit 2 its C-terminus, bit 3 both. An end counts only when a modification sits on that protein terminus: with one on the N-terminus alone, bits 0 and 1 are the only ones of the four that are set, and with none, bit 0. Bit 4 is a collision: of the row's decoy for a target-side row, of the row itself for a supplied decoy. Bit 5 says the row has further occurrences. Bit 6 says some occurrence starts its protein (at its first residue, or its second after an initiator M under `--initiator-met`), and bit 7 that some occurrence ends it, whatever modifications are declared.
- `peptide.missed` counts the rule's cleavage sites inside the row's first occurrence, as `zpx digest` counts them in its `missed` column, up to 255.
- The site counts are one byte per site column, up to 255: a site column is a variable modification that may sit on residues anywhere in a peptide, in declaration order, and its byte is the count of the row's residues it may take. k is the number of site columns; with none, a record is 12 bytes.
- `peptide.bucket` finds a mass window without a search of every row: bucket b holds the rows whose mass m has `(m >> shift) - first == b`, from entry b up to, not including, entry b + 1. Its floor is `(first + b) << shift`; `shift` is at most 32, so a row's offset from the floor fits in 32 bits.
- `form.bin.forms` holds, for each bin of the target-side forms' own masses, the forms in the bins before it, and `form.bin.residues` their residues. Bin i holds the forms whose mass m has `(m >> form_shift) - form_first == i`; `form_shift` is the least from 20 (about 1 mDa) that keeps the bins to 16,384. Each protein-end combination a row takes counts its forms on its own, so a form that two of them give counts twice, and the last entry of `form.bin.forms` is at least the targets of `--format count`. The bins split the space into parts of equal work without reading the rows.
- The `repeat` sections hold every occurrence after a row's first: its row and its offset in `record.residues.bytes`, sorted by row, then offset.
- Version 4, written for a space past 4,294,967,295 residues or span occurrences, differs in three places: a `peptide.row` record is 16 + k bytes, with the high 32 bits of `start` after the site counts and every other field where version 3 has it; `peptide.bucket`, `repeat.peptide`, and `repeat.start` are 8 bytes a value. A space that fits gives the version-3 file.
- `meta` holds eighteen 64-bit numbers: records, residues, rejected, skipped, occurrences, peptides, peptidoforms, targets, decoys, collisions, the buckets' `first` and `shift`, the form bins' `form_first` and `form_shift`, then the forms of the rows that proteins of each role hold, roles 0 to 3. Of the first ten, all but `peptides`, the row count, are `--format count`'s.

## rules

**`--list`:**

| Column    | Meaning                                              |
| --------- | ---------------------------------------------------- |
| `name`    | the name of the catalog profile ([Enzyme rules](Enzyme-Rules#the-catalog)) |
| `kind`    | `pockets`, `context`, or `no_cleavage`, as [Enzyme rules](Enzyme-Rules#the-catalog) defines them |
| `summary` | one line on what it cuts                             |
| `sources` | the sources the catalog checks it against, separated by `,`; the peer tools are on [Comparing with other tools](Comparing-with-Other-Tools) |

```console
$ zpx rules --list | head -n 3 | column -t -s $'\t'
name                     kind     summary                                                               sources
trypsin                  context  after KR; block P; allow WKP and MRP                                  Pyteomics expasy_rules,Sage adapter
trypsin-with-exceptions  context  after KR; block P; allow WKP and MRP; reject four exception patterns  ExPASy PeptideCutter,Bioconductor cleaver
```

**`--explain NAME`** writes `profile:` and `summary:`, then the compiled `rule:` block (its pattern lines are explained on [Enzyme rules](Enzyme-Rules#the-catalog)), then one `evidence` record for each comparison with a source, so a source can appear more than once. Each record has these keys, as the catalog records them:

- `class`: the kind of evidence. `primary_semantic` is the source that states the cut, such as ExPASy PeptideCutter; `implementation_exact` is a software implementation of the same rule, such as Pyteomics; `project_owned` is the project's own record (source `project`); `peer_comparator` is a peer tool compared with the profile, such as Sage.
- `relation`: `exact`, `equivalent`, or `variant`, how the profile agrees with the source. A `variant`'s `note` says where they differ.
- `source`, `selector`, and `revision`: the source's name, the entry in it, and the revision the catalog gives.
- `expression`: the rule as the catalog gives it for that source.
- `note`: a comment, which may be empty.

```console
$ zpx rules --explain lys-c | tail -n 8
  [1]
    class: peer_comparator
    relation: equivalent
    source: Sage adapter
    selector: sage:lysc_p
    revision: v0.15.0-beta.2@df921995
    expression: cut after K; no suffix restriction
    note: Sage additionally deduplicates peptide strings per protein
```

**`--compare`, `--format tsv`**, one row per bond where exactly one rule cuts:

| Column       | Meaning                                                 |
| ------------ | ------------------------------------------------------- |
| `record`     | the protein's number                                    |
| `identifier` | the protein's identifier                                |
| `bond`       | the bond, between residues `bond - 1` and `bond`        |
| `cut_by`     | the rule that cuts it                                   |
| `context`    | up to four residues on each side, with `\|` at the bond |

**`--compare`, `--format count`:** `records`, `residues`, `first_sites` and `second_sites` (each rule's sites), `first_only` and `second_only` (the bonds only that rule cuts). `first` is the rule named first on the command line.

```console
$ zpx rules --compare trypsin trypsin-no-proline example.fasta
record	identifier	bond	cut_by	context
0	P1	9	trypsin-no-proline	DECR|PAEY
$ zpx rules --compare trypsin trypsin-no-proline example.fasta --format count | tr '\t' '\n'
records=1
residues=31
first_sites=4
second_sites=5
first_only=0
second_only=1
```

## mods

Here a record is one Unimod modification entry, and a pair is two of them.

**`--list`:**

| Column         | Meaning                                                 |
| -------------- | ------------------------------------------------------- |
| `accession`    | the accession in Unimod, which [Modifications and masses](Modifications-and-Masses#declare-a-modification) describes |
| `name`         | the Unimod name                                         |
| `delta`        | the mass zpx uses, summed from the formula              |
| `unimod_delta` | the mass as Unimod prints it                            |
| `formula`      | the composition, usable after `Formula:`                |
| `unimod_sites` | where Unimod records it, as positions, joined by commas |

```console
$ zpx mods --list | head -n 3 | column -t -s $'\t'
accession  name      delta         unimod_delta  formula  unimod_sites
1          Acetyl    42.010564683  42.010565     H2C2O    T,Protein-N-term,S,C,N-term,K,Y,H,R
2          Amidated  -0.984015583  -0.984016     HNO-1    C-term,Protein-C-term
```

**`--explain`** writes `key: value` lines, `term` first. For a Unimod name or accession it writes the six `--list` columns after `term`. For a mass, or a `Formula:` term, it writes only what it has: `delta`, and `formula` for a formula. For a declaration (`[TERM]@POSITIONS`, such as `[Oxidation]@M^2`; [Modifications and masses](Modifications-and-Masses#declare-a-modification)) it adds `positions`; `cap`, the most of that modification one peptidoform carries, when the declaration has `^N`; and `within_unimod_sites`, whether Unimod's sites cover every position, when Unimod has a record for the term.

```console
$ zpx mods --explain '[Oxidation]@M^2'
term: Oxidation
accession: 35
name: Oxidation
delta: 15.994914619
unimod_delta: 15.994915
formula: O
unimod_sites: T,E,S,Q,L,I,U,C-term:G,W,C,H,V,R,M,Y,F,P,N,K,D
positions: M
cap: 2
within_unimod_sites: true
```

**`--mass`:**

| Column       | Meaning                                    |
| ------------ | ------------------------------------------ |
| `error`      | the record's delta minus the mass you gave |
| `delta`      | the record's delta, or a pair's sum        |
| `accessions` | the accession, or a pair's joined by `+`   |
| `names`      | the name, or a pair's joined by `+`        |

The rows come closest first, by absolute error. The default tolerance is 0.01 Da. `--combinations 2` adds the pairs of records whose summed deltas fall within it, and a record may pair with itself (`35+35` is Oxidation twice). A pair's accessions and names are joined by `+`.

```console
$ zpx mods --mass 15.994915 | head -n 4 | column -t -s $'\t'
error         delta         accessions  names
-0.000000381  15.994914619  35          Oxidation
-0.000000381  15.994914619  540         Ala->Ser
-0.000000381  15.994914619  569         Phe->Tyr
$ zpx mods --mass 42.010565 --combinations 2 | head -n 4 | column -t -s $'\t'
error         delta         accessions  names
-0.000000316  42.010564684  299+1210    Carboxy+Thr->Val
-0.000000316  42.010564684  425+652     Dioxidation+Ser->Pro
-0.000000316  42.010564684  542+1210    Ala->Asp+Thr->Val
```

## The check report

`zpx check` writes one JSON object, `zpx.check-report.v4`. The transcripts use a small file with three of the five problem kinds, `messy.fasta`: a line before the first header, a digit in a sequence, and an empty identifier. It is not valid, so the command exits with status 3, and `jq` picks out the fields:

<!-- file: messy.fasta -->
```text
stray line
>P1 first
MSGK1LDECR
>P1
MSGKLDECR
>
ACDE
>rev_P2
ACILMNK
```

```console
$ zpx check messy.fasta > report.json; echo $?
3
$ jq -c '.inputs[0] | {records, residues, empty_records, shortest, longest}' report.json
{"records":4,"residues":29,"empty_records":0,"shortest":4,"longest":9}
$ jq -c '.malformed.count' report.json
{"sequence_before_header":1,"empty_identifier":1,"invalid_identifier_byte":0,"invalid_description_byte":0,"invalid_sequence_byte":1}
$ jq -c '.malformed.first[]' report.json
{"input":"messy.fasta","line":1,"column":1,"kind":"sequence_before_header","byte":null}
{"input":"messy.fasta","line":3,"column":5,"kind":"invalid_sequence_byte","byte":49}
{"input":"messy.fasta","line":6,"column":2,"kind":"empty_identifier","byte":null}
$ jq -c '{duplicates, decoy_tags, valid}' report.json
{"duplicates":{"identifiers":1,"sequences":1,"examples":{"identifiers":[{"identifier":"P1","records":2}],"sequences":[{"identifier":"P1","records":2}]}},"decoy_tags":[{"tag":"rev_","position":"prefix","records":1}],"valid":false}
```

- **`schema`**: `"zpx.check-report.v4"`.
- **`definition`**: the definition of `--definition`, every field written out ([Definition files](Definition-Files#fields)), or `null`.
- **`settings`**
  - `decoy_tag`: the tag given with `--decoy-tag`, or `null`. `--decoy-tag` needs `--definition`.
- **`inputs`**, one object per input, in role order (targets, then contaminants, entrapment, and decoy inputs), each role in the order given. `malformed.first` names an input by its path, not by a number.
  - `path`, `role`; a path that is not UTF-8 is written as such an identifier is (`duplicates`).
  - `byte_order_mark`: whether the input starts with a UTF-8 byte-order mark.
  - `records` and `residues` read, and `empty_records`: the records with no residues.
  - `shortest`, `longest`: the shortest and longest sequence. Both are `null` for an input with no records.
  - `ending_stops`, `inside_stops`: the records that end in a `*`, and the `*` with a residue after them, each read as X ([Stop codons](Digestion#stop-codons)).
- **`roles`**: `records` and `residues` for each of `target`, `contaminant`, `entrapment`, and `decoy`, summed over the inputs of that role.
- **`residues`**: a count for each letter `A` to `Z`, over all the inputs together.
- **`records_with`**: the number of records holding each of `B`, `J`, `O`, `U`, `X`, `Z`.
- **`malformed`**
  - `count`: the problems of each kind. A sequence line logs one problem for each dropped byte; a header line logs one problem, for its first bad byte. The kinds are `sequence_before_header` (a non-blank line before the first header, skipped), `empty_identifier` (a `>` with no identifier), `invalid_identifier_byte` (a control byte in the identifier, kept as read), `invalid_description_byte` (a control byte in the description other than a tab, kept as read), and `invalid_sequence_byte` (a byte that is not a letter, dropped; a space or tab at either end of a sequence line, and a CR that ends it, are not counted).
  - `first`: up to 100 problems, in input order, each with `input`, `line`, `column`, `kind`, and `byte`. `line` and `column` count from one; for an empty identifier the column is the one after the `>` and any spaces or tabs that follow it. `byte` is the byte's decimal value, `49` for `1`, and `null` for `sequence_before_header` and `empty_identifier`.
- **`duplicates`**
  - `identifiers`, `sequences`: the records beyond the first in each group of equal identifiers, or of equal sequences. Four records named `P1` count 3.
  - `examples`: at most 20 of each kind, in sorted order (by identifier, or by sequence), each with `identifier` and `records`, the number of records that share it. In `sequences`, `identifier` is the identifier of the first record in the file that holds the sequence. An identifier that is not UTF-8 is written as a string, as an error message writes it: `\xNN` for each byte outside printable ASCII and `\\` for a backslash.
- **`decoy_tags`**: one object per tag found, with `tag`, `position` (`prefix` or `suffix`), and `records`, the number of records that carry it. The built-in tags are on [Checking a database](Checking-a-Database#decoy-tags); `--tag TEXT` adds a prefix to look for.
- **`peptides`**: [the peptide section](#the-peptide-section), or `null` without `--definition`.
- **`valid`**: `true` when every count under `malformed` is 0. A stray line before the first header is not a record, but it is counted as `sequence_before_header`, so it makes `valid` `false`.

With `--definition`, the report adds the peptide section. The decoy side there is the `--decoy-input` files ([Decoys](Decoys#more-inputs)), plus the records whose identifier starts with `--decoy-tag`:

<!-- file: peptides.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin"}
```

```console
$ zpx check messy.fasta --definition peptides.json --decoy-tag rev_ > report.json; echo $?
3
$ jq -c '.settings' report.json
{"decoy_tag":"rev_"}
$ jq -c '.peptides | {target_side, decoys, distinct_ratio, collisions_exact}' report.json
{"target_side":3,"decoys":1,"distinct_ratio":0.333333,"collisions_exact":0}
```

## The decoy report

`zpx decoy --report PATH` writes one JSON object, `zpx.decoy-report.v4`. The first transcript has no `--overlap` and no entrapment, so the sections that need them are `null`:

```console
$ zpx decoy example.fasta --report report.json > target-decoy.fasta; echo $?
0
$ jq -c '{peptides, duplicates, entrapment}' report.json
{"peptides":null,"duplicates":null,"entrapment":null}
```

- **`schema`**: `"zpx.decoy-report.v4"`.
- **`definition`**: the definition of `--overlap`, every field written out ([Definition files](Definition-Files#fields)), or `null`.
- **`settings`**, the job as it ran:
  - `inputs`: each input's `path` and `role`, in role order (targets, contaminants, entrapment, decoys), each role in the order given. A path that is not UTF-8, here or in `overlap`, is written as the check report writes one.
  - `method`, `rule`, `seed`, `keep_initiator`: `rule` is the rule's name, and `null` unless the method takes a rule or `--entrapment-copies` is set. `seed` is `null` unless the method or the entrapment generation uses one. `keep_initiator` is `true` only when the method uses it and `--keep-initiator` is given.
  - `tag` (the decoy prefix, `rev_` by default), `tagged` (`fail` or `pass`, `fail` by default), and `order` (`interleaved`, `targets-first`, or `decoys-only`, `interleaved` by default); [Decoys](Decoys#tags-and-order) explains them.
  - `contaminant_decoys`: whether contaminants get decoys, `true` by default.
  - `entrapment_copies`, `entrapment_tag`: the tag is `null` without copies.
  - `overlap`: the path given to `--overlap`, or `null`. It is a path, not the file's contents.
- **`roles`**: `records` and `residues` read, and `decoys` written, for each of `target`, `contaminant`, `entrapment`, `generated_entrapment`, `decoy`. `generated_entrapment` counts the entrapment proteins that `--entrapment-copies` makes. Under `--order decoys-only`, the target-side records are counted as read but not written. For `decoy`, `decoys` equals `records`: a decoy-input record is itself written as a decoy, with the tag in front when it lacks one, so the `decoys` of all roles add up to the decoys in the output.
- **`tagged_records`**: records that `--tagged pass` lets through. With the interleaved and targets-first orders such a record is written as it is, never decoyed again; with `--order decoys-only` it is not written. It is counted here, and its peptides count as decoys in the peptide section, while `roles` does not count it as a decoy ([Decoys](Decoys#tags-and-order)).
- **`entrapment`**: `null` without `--entrapment-copies`. Otherwise:
  - `pieces`: the pieces cut from the target records, counted once for each copy. A piece is the stretch of protein between two [cleavage sites](Digestion), or between a site and a protein end.
  - `pieces_reshuffled`: pieces drawn again, because a draw matched a target-side piece of five or more residues, reading I as L. A draw is one shuffle of a piece ([Decoys](Decoys#entrapment)).
  - `pieces_kept`: pieces still matching after their draws (20 draws in all), left as the target's.
- **`peptides`**: [the peptide section](#the-peptide-section), or `null` without `--overlap`.
- **`duplicates`**: `identifiers` and `sequences`, counted as in the check report, over the records the job reads and the decoys it writes, generated entrapment included. Identifiers carry the decoy tag in front, so a decoy and its target are not duplicates. `null` without `--overlap`.

The second transcript adds entrapment and `--overlap`, which fills the `entrapment` and `peptides` sections. It needs `--digest` because the entrapment proteins are shuffled by a rule:

```console
$ zpx decoy example.fasta --digest trypsin --entrapment-copies 1 --report report.json --overlap peptides.json > target-decoy.fasta; echo $?
0
$ jq -c '{settings: .settings | {method, rule, seed, entrapment_copies, entrapment_tag, overlap}, generated: .roles.generated_entrapment, entrapment}' report.json
{"settings":{"method":"reverse","rule":"trypsin","seed":0,"entrapment_copies":1,"entrapment_tag":"entrap_","overlap":"peptides.json"},"generated":{"records":1,"residues":31,"decoys":1},"entrapment":{"pieces":5,"pieces_reshuffled":0,"pieces_kept":0}}
$ jq -c '.peptides | {occurrences, target_side, decoys}' report.json
{"occurrences":{"target":5,"contaminant":0,"entrapment":5,"decoy":14},"target_side":9,"decoys":12}
$ jq -c '.duplicates' report.json
{"identifiers":0,"sequences":0}
```

## The peptide section

Written by `zpx check --definition` and `zpx decoy --overlap`. Every record is digested under the definition. A record is one protein of an input. Peptides are compared as whole residue strings; `collisions_il`, `entrapment_known_il`, and `entrapment_ratio` read I as L. Variable modifications take no part. A fixed modification on residues anywhere shifts each peptide's mass, so under a mass window it decides which peptides count; a fixed modification on a terminus does not shift it here: with `[Acetyl]@N-term` and a window of 1360 to 1370, `digest` keeps `LDECRPAEYVK`, and the section counts none. Peptides holding B, J, X, or Z are counted like others with the default `skip` and no mass window (`ambiguous.fasta` gives three target occurrences); with a mass window they are left out (one).

- **Per role** (`target`, `contaminant`, `entrapment`, `decoy`):
  - `occurrences`: peptide occurrences.
  - `distinct`: each different peptide string the role's records hold, counted once.
  - `shared`: distinct peptides held by two or more of the role's records.
  - `unique`: `distinct` less `shared`: the peptides that exactly one of the role's records holds. The counts are per role, so a peptide in one target record and one contaminant record is unique for each role.
- **Per side:**
  - `target_side`: distinct peptides of the targets, contaminants, and entrapment together.
  - `decoys`: distinct peptides of every decoy: generated decoys, decoy inputs, and records passed through under `--tagged pass`.
- **Between the sides:**
  - `collisions_exact`: target-side peptides that are also decoy peptides.
  - `collisions_il`: the same, reading I as L, so peptides that differ only in I and L count once.
  - `distinct_ratio`: `decoys` over `target_side`; `null` when `target_side` is `0`.
  - `length_distance`: the total variation distance between the two sides' length distributions over distinct peptides: half the sum, over lengths, of the absolute difference between each side's share of that length. It is `0` when the distributions are identical and `1` when they share no length; `null` when either side has no peptides.
- **With entrapment**, otherwise `null`: that is, when the section holds no entrapment peptides, so an entrapment input with no peptides also gives `null`. The keys are present whenever the section is:
  - `entrapment_known_il`: entrapment peptides, from the entrapment inputs and the generated copies, that are also target or contaminant peptides, reading I as L, so peptides that differ only in I and L count once.
  - `entrapment_ratio`: the entrapment peptides, from the inputs and the generated copies, that are not also target or contaminant peptides, over the distinct target and contaminant peptides, reading I as L; `null` when there are none.
