# Definition files

A peptide set is defined by a handful of settings: the rule, the specificity, the missed cleavages, the length and mass limits, the modifications, and, for a search space, its decoys and how a decoy is compared with the targets. A definition file holds them once. `digest`, `space`, `check`, and `decoy --overlap` all digest with the same rule and settings from it; only `space` also uses its `decoys` and `identity`.

Save this as `peptides.json`:

<!-- file: peptides.json -->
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

The examples on this page digest `example.fasta`, a file with one protein:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

With `--format count`, `digest` and `space` print their counts instead of their tables. The fields of each line are listed in the [output reference](Output-Reference):

```console
$ zpx digest example.fasta --definition peptides.json --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=8
skipped=0
peptidoforms=16
modifiable=6
most_forms=4
$ zpx space example.fasta --definition peptides.json --format count | tr '\t' '\n'
records=1
residues=31
occurrences=8
skipped=0
peptidoforms=16
targets=16
decoys=16
collisions=0
```

A span is a peptide's `[start, end)` in its protein ([Digestion](Digestion#coordinates)). `occurrences` counts the spans written, `peptidoforms` the forms written, and `most_forms` the most forms one span has. `skipped` counts the spans left out for B, J, X, or Z, when a mass is needed.

```mermaid
flowchart LR
    P[peptides.json<br/>one set definition] --> D[digest<br/>the peptides]
    P --> S[space<br/>the search space]
    P --> C[check<br/>peptide section]
    P --> Y[decoy --overlap<br/>peptides of targets and decoys]
```

<p align="center"><sub><b>Figure 1.</b> One definition, four commands. The `tsv` and `forms` tables and the `space` table record it on their `#` line, and the `check` and `decoy` reports in a `definition` field.</sub></p>

## Fields

A definition is one JSON object.

| Field           | Value                                            | Default      |
| --------------- | ------------------------------------------------ | ------------ |
| `schema`        | `"zpx.definition.v3"`                            | required     |
| `rule`          | a catalog profile name, or a rule object         | required     |
| `specificity`   | `"full"`, `"semi"`, or `"none"`                  | `"full"`     |
| `missed`        | a non-negative integer; not with `"none"`        | 0            |
| `length`        | `{"min": 1, "max": null}`                        | every length |
| `initiator_met` | `true` or `false`                                | `false`      |
| `mass`          | `{"min": 0, "max": null}`, in daltons            | no window    |
| `ambiguity`     | `"skip"` or `"reject"`                           | `"skip"`     |
| `fixed`         | an array of modifications                        | none         |
| `variable`      | an array of modifications                        | none         |
| `max_variable`  | 0 to 5; required with `variable`                 | no default   |
| `strict_sites`  | `true` or `false`                                | `false`      |
| `decoys`        | `{"method": ..., "collisions": "flag"}`          | not stated   |
| `identity`      | `"exact"` or `"il"`                              | not stated   |

- In a `zpx.definition.v3` file, `null` in place of `missed`, `mass`, `max_variable`, `decoys`, or `identity` is the same as leaving the field out. A `zpx.definition.v2` file refuses those nulls. In `length` and `mass`, a `null` maximum means no maximum.
- `rule` is a catalog profile name, such as `"trypsin"`. `zpx rules --list` prints the names, and [Enzyme rules](Enzyme-Rules) explains them. A rule the catalog lacks is a whole [rule object](Enzyme-Rules#rule-files).
- `specificity` sets how many ends of a peptide must be cleavage sites or protein ends. `full` needs both, `semi` one, and `none` keeps every substring, so `missed` is refused with it. A file states a rule under `none` too: `"no-cleavage"` when the set has no enzyme. [Digestion](Digestion#specificity) has the rule.
- `ambiguity` sets what happens to a peptide that holds B, J, X, or Z, which has no mass. A peptide needs a mass when the output writes one: `forms` always does, `count` does when the file declares a variable modification or a fixed one that is not on residues, such as `[Acetyl]@N-term`, and `tsv` and `fasta` do when the file sets `mass`. `skip` leaves out the peptides that need a mass and keeps the others. `reject` leaves out every record that holds one of those letters, whether or not a mass is needed. A record is one FASTA entry. [Digestion](Digestion#ambiguity-codes) has the codes.
- `initiator_met` also starts a peptide after the first residue of a protein, when that residue is M: `MSGK` also gives `SGK`. An M elsewhere in a protein has no effect. Under `trypsin`, that bond is not a cleavage site, and the peptide it starts counts no missed cleavage. A rule that cuts after M already cuts that bond, so the flag adds nothing there.
- `strict_sites` refuses a Unimod modification on a residue or terminus that Unimod does not list for it, such as `[Acetyl]@W`. [Modifications and masses](Modifications-and-Masses) explains the sites.
- `fixed` puts each modification on every position it matches. `variable` makes it optional at each position, and each choice is a separate [peptidoform](Modifications-and-Masses). `max_variable` is the most variable modifications one peptidoform carries, from 0 to 5.
- Modifications are written as on the command line. A variable one can end in `^N`, a cap: `"[Phospho]@S,T,Y^2"` allows at most two phosphates in one peptidoform ([Modifications and masses](Modifications-and-Masses)).
- An omitted field takes the default of its command-line option, so the same settings given as options and in a file write the same table line ([below](#the-tables-record-their-definition)). Each field is the option of the same meaning: `specificity`, `missed`, `length`, `initiator_met`, `ambiguity`, `mass`, `fixed`, `variable`, `max_variable`, and `strict_sites` take `--specificity`, `--missed`, `--length MIN:MAX`, `--initiator-met`, `--ambiguity`, `--mass MIN:MAX`, `--fixed`, `--variable`, `--max-variable`, and `--strict-sites`; `rule` takes `--digest`, `--cut-after` with `--restrict`, `--cut-before` with `--restrict`, or `--rule-file`.
- `decoys` and `identity` belong to the [search space](Search-Space). `decoys.method` is `"enzyme-reverse"`, `"both-ends-reverse"`, or `"none"`, and an empty object `{}` takes both defaults. `collisions` takes only `"flag"`: a decoy whose residues equal a target's is kept and flagged. `identity` `"il"` reads I as L when a decoy is compared with the targets, and `"exact"` compares residues as written ([Decoys and collisions](Search-Space#decoys-and-collisions)).
- If the file leaves `decoys` or `identity` out, `zpx space` takes the value from `--decoys` and `--identity`, or uses `enzyme-reverse` and `il`.
- A stated `decoys` or `identity` is checked when the file is read, by `digest`, `space`, `check`, `decoy --overlap`, and `rules --explain`: `enzyme-reverse` needs a rule that cuts on one side of its residues, and `il` needs I and L to weigh the same after fixed modifications. I and L have the same mass, so a fixed modification on only one of them makes them differ. `zpx space` also checks the value it fills in. With the default `il`, a fixed modification on I but not on L is refused, and `digest` and `check` do not check that default.

A variable modification needs `max_variable`, and `max_variable` needs a variable modification:

<!-- file: vnomax.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "variable": ["[Oxidation]@M"]}
```

```console
$ zpx digest example.fasta --definition vnomax.json --format count
zpx: vnomax.json: settings error: "max_variable": required with variable modifications [settings.definition-file]
```

<!-- file: maxalone.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "max_variable": 2}
```

```console
$ zpx digest example.fasta --definition maxalone.json --format count
zpx: maxalone.json:1:52: settings error: "max_variable": requires variable modifications [settings.definition-file]
```

## Strict reading

Unknown fields are refused, not ignored. A misspelled field is named in the error, at its key's line and column:

<!-- file: bad.json -->
```json
{
  "schema": "zpx.definition.v3",
  "rule": "trypsin",
  "missed": 2,
  "lenght": { "min": 7 }
}
```

```console
$ zpx digest example.fasta --definition bad.json
zpx: bad.json:5:3: settings error: "lenght": unknown field [settings.definition-file]
```

An unknown field inside an object is named by its path, such as `length.lenght`.

A repeated key is refused too. The error gives the line and column just after the repeated key's value, and `invalid JSON: duplicate field`, but it does not name the field:

<!-- file: dup.json -->
```json
{
  "schema": "zpx.definition.v3",
  "rule": "trypsin",
  "missed": 2,
  "missed": 1
}
```

```console
$ zpx digest example.fasta --definition dup.json
zpx: dup.json:5:14: settings error: invalid JSON: duplicate field [settings.definition-file]
```

Every command checks the whole file, also the fields it does not use, so a file one command accepts, every command accepts. `digest` never reads `decoys`, but a wrong method there still stops it:

<!-- file: unused.json -->
```json
{
  "schema": "zpx.definition.v3",
  "rule": "trypsin",
  "decoys": { "method": "shuffle", "collisions": "flag" }
}
```

```console
$ zpx digest example.fasta --definition unused.json --format count
zpx: unused.json:4:15: settings error: "decoys.method": expected enzyme-reverse, both-ends-reverse, or none [settings.definition-file]
```

A file may be up to 1 MiB, which is 1,048,576 bytes. A larger file is refused:

```console
$ { printf '{"schema":"zpx.definition.v3","rule":"trypsin"}'; head -c 1048576 /dev/zero | tr '\0' ' '; } > big.json
$ zpx digest example.fasta --definition big.json --format count
zpx: big.json: limit error: a definition file holds at most 1 MiB [limit.file-size]
```

With `--definition`, `digest` accepts only `--format` beside it. The settings belong to the file:

```console
$ zpx digest example.fasta --definition peptides.json --missed 1 --format count
zpx: usage error: --missed given with --definition; the file states the settings [usage.conflict]
```

`space` also takes its input roles (`--contaminants`, `--entrapment`, `--decoy-input`), `--format`, and `--in-memory`. The INPUT is the `target` role; each `--contaminants`, `--entrapment`, and `--decoy-input` file has the role of its option: `contaminant`, `entrapment`, or `decoy`. It takes `--decoys` and `--identity` only for a field the file leaves unstated. For a field the file states, the option is refused, and the error names the option.

## See what a definition means

`zpx rules --explain --definition` prints the rule first, then the settings zpx read. For `peptides.json`, the settings are the last lines:

```console
$ zpx rules --explain --definition peptides.json | tail -n 10
settings:
  specificity: full
  missed: 2
  length: 7:50
  initiator_met: false
  ambiguity: skip
  fixed: [Carbamidomethyl]@C
  variable: [Oxidation]@M
  max_variable: 2
  strict_sites: false
```

`specificity`, `missed`, `length`, `initiator_met`, and `ambiguity` always have a line. Some lines appear only when the setting is set: `mass` when the file gives a mass window, `fixed` and `variable` when it declares them, `max_variable` with `variable`, `strict_sites` with any modification, and `decoys` and `identity` when the file states them.

## The tables record their definition

The `tsv` and `forms` tables of `zpx digest`, and the table of `zpx space`, start with one line above the column header: `#`, then the whole definition on one line, every default written out, except that `missed` is `null` for `specificity` `none`. A setting with no value is written as `null`: `mass` and `max_variable` when unset, `decoys` and `identity` when no file or command sets them, and `length` with no maximum. The examples below show the first 60 characters of that line.

`forms` writes one row per [peptidoform](Modifications-and-Masses), the peptide with each modification written in, and its mass. `tsv` writes one row per peptide. It takes fixed modifications on residues only with a `mass` window, and refuses variable and terminal ones. A `tsv` row shows the peptide's letters and no modification, even when a fixed modification shifts the mass the window tests. A file that declares a variable modification needs `forms` or `count`:

```console
$ zpx digest example.fasta --definition peptides.json; echo $?
zpx: settings error: variable and terminal modifications need --format forms or count [settings.needs-forms]
2
$ zpx digest example.fasta --definition peptides.json --format forms > forms.tsv; echo $?
0
$ head -n 1 forms.tsv | cut -c 1-60
#{"schema":"zpx.definition.v3","rule":"trypsin","specificity
```

A file with a fixed modification on residues and no `mass` window is refused by `tsv`:

<!-- file: cam.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "fixed": ["[Carbamidomethyl]@C"]}
```

```console
$ zpx digest example.fasta --definition cam.json; echo $?
zpx: settings error: a fixed modification changes span output only with --mass [settings.needs-mass]
2
```

Without the `#`, the line is a definition file, and it gives the same peptides:

```console
$ head -n 1 forms.tsv | cut -c2- > same.json
$ zpx digest example.fasta --definition same.json --format forms > again.tsv; echo $?
0
$ cmp again.tsv forms.tsv; echo $?
0
```

The same settings given as options write the same bytes:

```console
$ zpx digest example.fasta --digest trypsin --missed 2 --length 7:50 --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 2 --format forms > options.tsv; echo $?
0
$ cmp options.tsv forms.tsv; echo $?
0
```

A catalog profile is written as its name, `"rule":"trypsin"`. A rule from `--rule-file`, `--cut-after`, or `--cut-before` is written whole, as a [`zpx.rule.v1`](Enzyme-Rules#rule-files) object, so the line needs no other file. A rule from `--cut-after` or `--cut-before` takes its name from its residues:

```console
$ zpx digest example.fasta --cut-after KR --restrict P --format forms > custom.tsv; echo $?
0
$ head -n 1 custom.tsv | cut -c2- | jq -r .rule.name
custom-after-KR-restrict-P
```

A `digest` table with no rows prints nothing, not even the `#` line:

```console
$ zpx digest example.fasta --digest trypsin --length 500: --format forms; echo $?
0
```

`--format count` still writes its line:

```console
$ zpx digest example.fasta --digest trypsin --length 500: --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=0
```

`space` writes its `#` line and its column header even with no rows:

```console
$ zpx space example.fasta --digest trypsin --length 500: | wc -l
2
```

`zpx space` writes the decoys and the identity policy it used. `zpx digest` writes `null` for both unless the file states them. `--format fasta` and `--format count` have no `#` line.

`zpx check --definition` writes the definition under a `definition` field of its JSON report, and so does `zpx decoy --overlap`, in the report that `--report PATH` writes. Without `--report`, `--overlap` is refused:

```console
$ zpx decoy example.fasta --overlap peptides.json; echo $?
zpx: usage error: --overlap needs --report [usage.needs]
2
$ zpx decoy example.fasta --overlap peptides.json --report report.json > target-decoy.fasta; echo $?
0
$ jq -c .definition report.json | cmp - same.json; echo $?
0
$ zpx check example.fasta --definition peptides.json > check.json; echo $?
0
$ jq -c .definition check.json | cmp - same.json; echo $?
0
```

Both reports also add a peptide section: the peptides each [role](Command-Cheat-Sheet#shared-options) holds, and the collisions between target and decoy peptides, exact and with I read as L ([peptide section](Output-Reference#the-peptide-section)). `check` writes `null` in that field without `--definition`. `decoy` sets the field from `--overlap`, and writes `null` without it.

## Versions

The schema name carries its version. zpx writes and documents `zpx.definition.v3`, and also reads `zpx.definition.v2`, which has every field but `decoys` and `identity`. A `zpx.definition.v1` document is refused, and the error names the version to write instead:

<!-- file: v1.json -->
```json
{"schema": "zpx.definition.v1", "rule": "trypsin"}
```

```console
$ zpx digest example.fasta --definition v1.json
zpx: v1.json:1:2: settings error: "schema": zpx.definition.v1 is not read; write zpx.definition.v3 [settings.definition-file]
```
