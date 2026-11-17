# Output reference

Every column of every table and every field of both reports. zpx writes tables as tab-separated text with one header row; these pages show them as tables. Above the header, the `digest` tables (`tsv`, `forms`) and the `space` table have one more line: `#` and the [set definition](Definition-Files#every-table-records-its-definition) they were made under. A table without rows has neither line, except `space`, which always writes both. Record numbers and coordinates count from zero, and a span is `[start, end)` ([Digestion](Digestion#coordinates)). Masses are neutral, monoisotopic, in daltons, with nine decimals.

[digest](#digest) | [space](#space) | [rules](#rules) | [mods](#mods) | [The check report](#the-check-report) | [The decoy report](#the-decoy-report) | [The peptide section](#the-peptide-section)

## digest

**`--format tsv`**, one row per peptide occurrence:

| Column       | Meaning                                 |
| ------------ | --------------------------------------- |
| `record`     | the protein's number in the input       |
| `identifier` | the protein's identifier                |
| `start`      | offset of the peptide's first residue   |
| `end`        | one past the offset of its last residue |
| `missed`     | cleavage sites inside the peptide       |
| `peptide`    | its residues                            |

**`--format forms`**, one row per peptidoform: the first five columns, then

| Column        | Meaning                                              |
| ------------- | ---------------------------------------------------- |
| `peptidoform` | the peptide with every modification, in ProForma 2.1 |
| `mass`        | the form's mass                                      |

**`--format fasta`**, one record per peptide occurrence: a header line with the protein's identifier, then the peptide.

**`--format count`**, one line of `key=value` fields:

| Field          | Meaning                                      | Present                                 |
| -------------- | -------------------------------------------- | --------------------------------------- |
| `records`      | proteins read                                | always                                  |
| `residues`     | residues read                                | always                                  |
| `sites`        | internal cleavage sites                      | always                                  |
| `occurrences`  | peptide occurrences written                  | always                                  |
| `skipped`      | occurrences left out for B, J, X, or Z       | with `--mass` or modifications          |
| `rejected`     | records left out                             | with `--ambiguity reject`               |
| `peptidoforms` | forms of every occurrence                    | with variable or terminal modifications |
| `modifiable`   | occurrences a variable modification can take | the same                                |
| `most_forms`   | the most forms of one occurrence             | the same                                |

Rows come in input order, then by `start`, then by `end`.

## space

**`--format tsv`**, one row per entry:

| Column         | Meaning                                                   |
| -------------- | --------------------------------------------------------- |
| `entry`        | the row's number                                          |
| `role`         | `target` or `decoy`                                       |
| `peptidoform`  | the peptide with its modifications, in ProForma 2.1       |
| `mass`         | its mass                                                  |
| `pair`         | the entry of a target's decoy, or of a decoy's target     |
| `collision`    | decoys only: 1 when its residues equal a target's, else 0 |
| `records`      | proteins that hold it                                     |
| `occurrences`  | places that hold it, in all proteins                      |
| `sources`      | the roles of the inputs that hold it                      |
| `input`        | the input of its first occurrence, by number              |
| `record`       | that occurrence's protein, by number in its input         |
| `identifier`   | that protein's identifier                                 |
| `start`, `end` | where the peptide sits in that protein                    |

Entries come by peptide mass, then targets before decoys, then residues, then modifications by position. A decoy carries its target's occurrences.

**`--format count`** and **`--format plan`**, one line each:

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
| `collisions`   | decoys that equal a target                         | no     | yes     |

## rules

**`--list`:**

| Column    | Meaning                                              |
| --------- | ---------------------------------------------------- |
| `name`    | the profile's name                                   |
| `kind`    | `pockets`, `context`, or `no_cleavage`               |
| `summary` | one line on what it cuts                             |
| `sources` | the sources it was checked against, separated by `,` |

`zpx rules --explain NAME` gives each source's record: what the source says, at which revision, and how the profile agrees with it.

**`--compare`, `--format tsv`**, one row per bond where exactly one rule cuts:

| Column       | Meaning                                                 |
| ------------ | ------------------------------------------------------- |
| `record`     | the protein's number                                    |
| `identifier` | the protein's identifier                                |
| `bond`       | the bond, between residues `bond - 1` and `bond`        |
| `cut_by`     | the rule that cuts it                                   |
| `context`    | up to four residues on each side, with `\|` at the bond |

**`--compare`, `--format count`:** `records`, `residues`, `first_sites`, `second_sites` (each rule's sites), `first_only`, `second_only` (the bonds only that rule cuts).

## mods

**`--list`:**

| Column         | Meaning                                                 |
| -------------- | ------------------------------------------------------- |
| `accession`    | the Unimod accession                                    |
| `name`         | the Unimod name                                         |
| `delta`        | the mass zpx uses, summed from the formula              |
| `unimod_delta` | the mass as Unimod prints it                            |
| `formula`      | the composition, usable after `Formula:`                |
| `unimod_sites` | where Unimod records it, as positions, joined by commas |

**`--explain`** writes the same six as `key: value` lines, with `term` first. For a declaration it adds `positions`, `cap`, and `within_unimod_sites`.

**`--mass`:**

| Column       | Meaning                                    |
| ------------ | ------------------------------------------ |
| `error`      | the record's delta minus the mass you gave |
| `delta`      | the record's delta, or a pair's sum        |
| `accessions` | the accession, or a pair's joined by `+`   |
| `names`      | the name, or a pair's joined by `+`        |

The closest come first.

## The check report

`zpx.check-report.v4`, one JSON object.

- **`schema`**: `"zpx.check-report.v4"`.
- **`definition`**: the definition of `--definition`, every field written out ([Definition files](Definition-Files#fields)), or `null`.
- **`settings`**
  - `decoy_tag`: the declared tag, or `null`.
- **`inputs`**, one object per input:
  - `path`, `role`
  - `byte_order_mark`
  - `records`, `residues`, `empty_records`
  - `shortest`, `longest`
- **`roles`**: `records` and `residues` for each of `target`, `contaminant`, `entrapment`, `decoy`.
- **`residues`**: a count for each letter `A` to `Z`.
- **`records_with`**: records holding each of `B`, `J`, `O`, `U`, `X`, `Z`.
- **`malformed`**
  - `count`: a count for each kind.
  - `first`: up to 100 problems, each with `input`, `line`, `column`, `kind`, `byte`.
- **`duplicates`**
  - `identifiers`, `sequences`: the counts.
  - `examples`: some of each, with how many records share them.
- **`decoy_tags`**, one object per tag found: `tag`, `position` (`prefix` or `suffix`), `records`.
- **`peptides`**: [the peptide section](#the-peptide-section), or `null` without `--definition`.
- **`valid`**: `true` when no record is malformed.

## The decoy report

`zpx.decoy-report.v4`, one JSON object, written by `--report`.

- **`schema`**: `"zpx.decoy-report.v4"`.
- **`definition`**: the definition of `--overlap`, every field written out ([Definition files](Definition-Files#fields)), or `null`.
- **`settings`**, the job as it ran:
  - `inputs`: each input's `path` and `role`
  - `method`, `rule`, `seed`, `keep_initiator`
  - `tag`, `tagged`, `order`
  - `contaminant_decoys`
  - `entrapment_copies`, `entrapment_tag`
  - `overlap`: the definition file, or `null`
- **`roles`**: `records`, `residues`, and `decoys` written, for each of `target`, `contaminant`, `entrapment`, `generated_entrapment`, `decoy`.
- **`tagged_records`**: records passed through under `--tagged pass`.
- **`entrapment`**: the pieces shuffled, or `null` without `--entrapment-copies`.
- **`peptides`**: [the peptide section](#the-peptide-section), or `null` without `--overlap`.
- **`duplicates`**: `identifiers` and `sequences`.

## The peptide section

Written by `zpx check --definition` and `zpx decoy --overlap`. Every record is digested under the definition, and peptides are compared as whole strings.

- **Per role** (`target`, `contaminant`, `entrapment`, `decoy`):
  - `occurrences`: peptide occurrences.
  - `distinct`: distinct peptides.
  - `shared`: distinct peptides held by two or more of the role's records.
  - `unique`: `distinct` less `shared`.
- **Per side:**
  - `target_side`: distinct peptides of the targets, contaminants, and entrapment together.
  - `decoys`: distinct peptides of every decoy, generated or read.
- **Between the sides:**
  - `collisions_exact`: target-side peptides that are also decoy peptides.
  - `collisions_il`: the same, reading I as L.
  - `distinct_ratio`: `decoys` over `target_side`.
  - `length_distance`: the total variation distance between the two sides' length distributions.
- **With entrapment**, otherwise `null`:
  - `entrapment_known_il`: entrapment peptides that are also target or contaminant peptides, reading I as L.
  - `entrapment_ratio`: the other entrapment peptides, over the distinct target and contaminant peptides.
