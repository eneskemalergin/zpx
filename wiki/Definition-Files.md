# Definition files

A peptide set is defined by a handful of settings: the rule, the specificity, the missed cleavages, the length and mass limits, the modifications, and for a search space, its decoys and when two peptides count as one. A definition file holds them once, so every command that takes it works on the same peptide set.

```json
{
  "schema": "zpx.definition.v3",
  "rule": "trypsin",
  "missed": 2,
  "length": { "min": 7, "max": 50 },
  "fixed": ["[Carbamidomethyl]@C"],
  "variable": ["[Oxidation]@M"],
  "max_variable": 2
}
```

```bash
zpx digest human.fasta --definition peptides.json --format count
zpx space  human.fasta --definition peptides.json
zpx check  target-decoy.fasta --definition peptides.json --decoy-tag rev_
zpx decoy  human.fasta --report report.json --overlap peptides.json > target-decoy.fasta
```

```mermaid
flowchart LR
    P[peptides.json<br/>one set definition] --> D[digest<br/>the peptides]
    P --> S[space<br/>the search space]
    P --> C[check<br/>peptide counts]
    P --> Y[decoy --overlap<br/>target-decoy overlap]
```

<p align="center"><sub><b>Figure 1.</b> One definition, four commands. Two results are comparable only when they come from the same definition.</sub></p>

## Fields

A definition is one JSON object.

| Field           | Value                                            | Default      |
| --------------- | ------------------------------------------------ | ------------ |
| `schema`        | `"zpx.definition.v3"`                            | required     |
| `rule`          | a profile name, or a rule object                 | required     |
| `specificity`   | `"full"`, `"semi"`, or `"none"`                  | `"full"`     |
| `missed`        | missed cleavages; not with `"none"`              | 0            |
| `length`        | `{"min": 1, "max": null}`                        | every length |
| `initiator_met` | also start peptides after a protein's first M    | `false`      |
| `mass`          | `{"min": 0, "max": null}`, in daltons            | every mass   |
| `ambiguity`     | `"skip"` or `"reject"`                           | `"skip"`     |
| `fixed`         | an array of modifications                        | none         |
| `variable`      | an array of modifications                        | none         |
| `max_variable`  | 0 to 5; required with `variable`                 |              |
| `strict_sites`  | refuse a Unimod modification off its known sites | `false`      |
| `decoys`        | `{"method": ..., "collisions": "flag"}`          | not stated   |
| `identity`      | `"exact"` or `"il"`                              | not stated   |

- `null` as a maximum means unbounded.
- `rule` is a name from the catalog, such as `"trypsin"`, or a whole [rule object](Enzyme-Rules#rule-files) for a rule the catalog lacks.
- Modifications are written as on the command line: `"[Phospho]@S,T,Y^2"` ([Modifications and masses](Modifications-and-Masses)).
- Every omitted field takes the same default as its command-line option, so a definition and the options it replaces mean the same thing.
- `decoys` and `identity` belong to the [search space](Search-Space). `method` is `"enzyme-reverse"` or `"none"`; `"il"` reads I as L when a decoy is compared with the targets, and `"exact"` compares residues as written. `null` states nothing, as leaving the field out does, and `zpx space` then takes `--decoys` and `--identity`, or its defaults.
- A definition is checked whole by every command, also for the fields that command does not use: `"enzyme-reverse"` decoys need a rule that cuts on one side of its residues, and `"il"` needs I and L to weigh the same after fixed modifications.

## Strict reading

A definition is read strictly, because a silently ignored field is a setting you thought you had:

```json
{
  "schema": "zpx.definition.v3",
  "rule": "trypsin",
  "missed": 2,
  "lenght": { "min": 7 }
}
```

```text
error: invalid definition file
  source: "bad.json"
  field: "lenght"
  detail: unknown field
```

Unknown fields and repeated keys are refused, and the error names the field's path. A file may be up to 1 MiB.

With `--definition`, the command line may add only what the definition does not hold: `--format` for `digest`, and the input roles, `--format`, and `--in-memory` for `space`. `--decoys` and `--identity` fill a field the file leaves unstated, and are refused for one it states.

## See what a definition means

`zpx rules --explain --definition peptides.json` prints the rule and every setting as zpx read them, defaults included. Run it once when you write a definition; it is the quickest way to catch a setting that is not what you meant.

```text
settings:
  specificity: full
  missed: 1
```

## Every table records its definition

A table of peptides is only as good as the knowledge of how it was made. The `tsv` and `forms` tables of `zpx digest` and the table of `zpx space` start with one line above the column header: `#`, then the whole definition on one line, every default written out.

```text
#{"schema":"zpx.definition.v3","rule":"trypsin","specificity":"full","missed":2,"length":{"min":7,"max":50},"initiator_met":false,"ambiguity":"skip","mass":null,"fixed":["[Carbamidomethyl]@C"],"variable":["[Oxidation]@M"],"max_variable":2,"strict_sites":false,"decoys":null,"identity":null}
```

- The line is the same whether the settings came from options or from a file, and two runs with equal definitions write the same line.
- Without the `#`, it is a definition file that gives the same peptides: `head -n 1 peptides.tsv | cut -c2- > peptides.json`.
- A rule given by options or a rule file is written whole, as a rule object, so the line needs no other file. A rule from `--cut-after` or `--cut-before` gets a name made from its residues, such as `custom-after-KR-restrict-P`.
- `zpx space` writes the decoys and the identity policy it used. `zpx digest` uses neither, and writes `null` unless the definition states them.
- FASTA output and the one-line counts have no header and carry no definition line. The `check` and `decoy` reports hold the same object as their `definition` field.

## Versions

The schema name carries its version. zpx writes and documents `zpx.definition.v3`, and still reads `zpx.definition.v2`, which has every field but `decoys` and `identity`. A `zpx.definition.v1` document is refused, with a message that names the version.
