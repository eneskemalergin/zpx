# Enzyme rules

A rule says which bonds of a protein an enzyme cuts. The rule decides the cuts. The digestion settings (specificity, missed cleavages, length, and mass) decide which peptides are written from them; their defaults are on [Digestion](Digestion), and with `--specificity none` a peptide need not start or end at a cut. Tools disagree about the rule: "trypsin" names several different rules, depending on whose trypsin you mean. zpx gives each built-in rule its own profile name ([The catalog](#the-catalog)). A `tsv` or `forms` table ([Output reference](Output-Reference)) records its digestion settings, rule included, on the `#` line above the header. Saved without the `#`, that line is a [definition file](Definition-Files) that gives the same peptides. `fasta` and `count` output do not record the rule.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/trypsin-variants-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/trypsin-variants-light.png">
    <img alt="Five trypsin profiles against six bonds. All five cut K before A. Only trypsin-no-proline cuts R before P. trypsin, trypsin-with-exceptions, and trypsin-no-proline cut K before P after W, and R before P after M; trypsin-low and trypsin-with-x do not. trypsin-with-exceptions alone leaves K before D after C whole. Only trypsin-with-x cuts after X." src="assets/trypsin-variants-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Five profiles called trypsin, on six bonds. The bar marks the bond; the letters are the residues around it. Every profile cuts after K before A. They part ways before proline, in the two contexts where trypsin cuts before proline after all, in one of Expasy's exception patterns, and on the ambiguity code X.</sub></p>

[The catalog](#the-catalog) | [Which trypsin is whose](#which-trypsin-is-whose) | [Compare two rules](#compare-two-rules) | [Rules of your own](#rules-of-your-own) | [Rule files](#rule-files)

## The catalog

Each catalog entry is a profile: a name, a one-line summary, and the sources it was checked against. Its rule is the compiled form that digestion runs. Every rule has a kind: `pockets` cuts next to listed residues, with optional blocking residues; `context` cuts at bonds where a pattern of residues around the bond matches; and `no_cleavage` cuts nowhere.

`zpx rules --list` writes the catalog as a tab-separated table: each profile's name, its kind, a one-line summary, and the sources it was checked against. There are 73 profiles: trypsin and its variants, Lys-C, Lys-N, Arg-C, Asp-N, glutamyl endopeptidase (Glu-C), chymotrypsin at high and low specificity, pepsin, thermolysin, proteinase K, CNBr, the caspases, and more.

```console
$ zpx rules --list | cut -f 1-3 | head -n 4 | column -t -s $'\t'
name                     kind     summary
trypsin                  context  after KR; block P; allow WKP and MRP
trypsin-with-exceptions  context  after KR; block P; allow WKP and MRP; reject four exception patterns
trypsin-no-proline       pockets  after KR; no next-residue restriction
$ zpx rules --list | tail -n +2 | wc -l
73
```

A few of them:

| Profile                   | Cuts                                               |
| ------------------------- | -------------------------------------------------- |
| `trypsin`                 | after K or R; not before P; but yes in WKP and MRP |
| `trypsin-with-exceptions` | as `trypsin`, minus four exception patterns        |
| `trypsin-low`             | after K or R; not before P                         |
| `trypsin-no-proline`      | after K or R, even before P                        |
| `trypsin-with-x`          | after K, R, or X; not before P                     |
| `lys-c`                   | after K, even before P                             |
| `asp-n`                   | before D, B, or X                                  |
| `no-cleavage`             | nowhere; one peptide per non-empty protein at the [defaults](Digestion) |

B, J, X, and Z are ambiguity codes; [Digestion](Digestion#ambiguity-codes) explains how they are handled.

`trypsin-with-exceptions` does not cut where `trypsin` does in four exception patterns: C/D-K-D, C-K-H/Y, C-R-K, and R-R-H/R. Written left to right, with the bond after the middle letter, these are seven contexts, and the file below holds one protein for each. The `first_only` count is the bonds that only `trypsin` cuts:

<!-- file: exceptions.fasta -->
```text
>ckd
AACKDAA
>dkd
AADKDAA
>ckh
AACKHAA
>cky
AACKYAA
>crk
AACRKAA
>rrh
AARRHAA
>rrr
AARRRAA
```

```console
$ zpx rules --compare trypsin trypsin-with-exceptions exceptions.fasta --format count | tr '\t' '\n'
records=7
residues=49
first_sites=11
second_sites=4
first_only=7
second_only=0
```

`zpx rules --explain NAME` prints one profile: its summary, its compiled rule, and an evidence record for each comparison with a source. Each record gives the source's expression and a `relation` (`exact`, `equivalent`, or `variant`) saying how the profile agrees with that source. For `trypsin`, the Sage record is a `variant`, and its `note` says where the two rules differ.

```console
$ zpx rules --explain trypsin
profile: trypsin
summary: after KR; block P; allow WKP and MRP
rule:
  kind: context
  accept[0]: before=[[KR]] after=[] anchor=none
  accept[0].reject[0]: before=[[KR]] after=[[P]] anchor=none
  accept[1]: before=[[K],[W]] after=[[P]] anchor=none
  accept[2]: before=[[R],[M]] after=[[P]] anchor=none
  context order: nearest to the bond first on each side
  example: MQD|A uses before=[[D],[Q],[M]] after=[[A]]
  anchor=start requires before to reach the protein start
  rejection: local reject blocks its accept alternative; global reject blocks every alternative
  example: a second accept for WK|P permits that cut despite a local reject for K|P, but a global reject for K|P blocks it
evidence:
  [0]
    class: implementation_exact
    relation: equivalent
    source: Pyteomics expasy_rules
    selector: pyteomics:trypsin
    revision: 5.0.2
    expression: ([KR](?=[^P]))|((?<=W)K(?=P))|((?<=M)R(?=P))
    note: zpx's terminal policy is separate from Pyteomics wrapper behavior
  [1]
    class: peer_comparator
    relation: variant
    source: Sage adapter
    selector: sage:trypsin
    revision: v0.15.0-beta.2@df921995
    expression: cut after KR; restrict next residue P
    note: Sage has no WKP or MRP positive branches
```

In that output, `accept[0]` is the first accept pattern, counting from zero, and `accept[0].reject[0]` is the veto that belongs to it. `before=[[KR]]` lists the positions before the bond, nearest first: each bracketed set is one position, so `[KR]` is a position holding K or R. `after` lists the positions after the bond in the same way. A top-level veto would print as `reject[0]`, as it does for the context example below. `anchor=none` is the `anchor` field at its default. The `example:` lines are fixed text that the explanation prints for every context rule; they are not part of the rule.

Profile names are case-sensitive, so `Trypsin` is refused:

```console
$ zpx rules --explain Trypsin
zpx: --explain Trypsin: settings error: no profile has this name; did you mean trypsin? [settings.profile]
```

> [!NOTE]
> Built-in profile names are unique, so two built-in profiles that cut different bonds have different names, even when every tool calls both trypsin. Two rule files may use the same name (not a built-in one, and not `custom`), and `--compare` refuses two rules that share one.

## Which trypsin is whose

When you compare zpx with another tool, or reproduce a published search, pick the profile that tool's setting means. Sage is a search engine. Its adapter in `tools/adapters/sage` offers two trypsin settings: `sage:trypsin` makes no cut before P, and `sage:trypsin_p` cuts after K or R with no restriction on the next residue, so it cuts before P. The Sage row below is `trypsin_p`.

| Tool and setting                     | zpx profile                 |
| ------------------------------------ | --------------------------- |
| Pyteomics `expasy_rules`             | `trypsin`                   |
| Expasy PeptideCutter, trypsin        | `trypsin-with-exceptions`   |
| Pyteomics `psims_rules`, `Trypsin/P` | `trypsin-no-proline`        |
| Sage `trypsin_p`                     | `trypsin-no-proline`        |
| OpenMS `Trypsin`                     | `trypsin-with-x`            |
| OpenMS `Trypsin/P`                   | `trypsin-with-x-no-proline` |

Pyteomics and pyOpenMS are Python libraries (`tools/requirements.txt`). OpenMS's rules are the expressions in its own `Enzymes.xml`, and PeptideCutter's answer is saved in `validation/peptidecutter.txt`.

The two OpenMS trypsin profiles cut after X: OpenMS's expression for them lists X beside K and R, as the `expression` line of the explanation shows.

```console
$ zpx rules --explain trypsin-with-x | grep expression
    expression: (?<=[KRX])(?!P)
```

The Pyteomics `expasy_rules`, Sage `trypsin_p`, and OpenMS `Trypsin` rows are compared on the human and mouse reference proteomes and on Swiss-Prot, each tool's peptides against zpx's under that profile ([Comparing with other tools](Comparing-with-Other-Tools)). The Pyteomics `psims_rules` and OpenMS rows are compared rule against rule by `validation/rules.sh`, on 21,615 sequences: the empty sequence, every sequence of one to three letters, 30 contexts the rules single out with each of their 127 positions replaced by each letter from A to Z (the residue already there included), and four more (a run of 96 A, `GPRGA`, `HKPPA`, and `AKPAXPA`). The PeptideCutter row is compared with the saved answer in `validation/peptidecutter.txt`, which gives PeptideCutter's cut sites for trypsin on one sequence of 5,602 residues; that check needs no peer and never skips. The Python and OpenMS checks need their peers installed (`tools/install.sh python` and `tools/install.sh openms`); without a peer, the script reports a skip.

## Compare two rules

`zpx rules --compare` runs two rules over a database and reports only the bonds where exactly one of them cuts. The example protein is `example.fasta`:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

On it, `trypsin` and `trypsin-no-proline` differ at one bond. The `bond` column counts from zero, so bond 9 lies between the residues at indices 8 and 9, the R and the P of `DECR|PAEY` (the 9th and 10th letters when counted from 1). The output is shown aligned with `column`:

```console
$ zpx rules --compare trypsin trypsin-no-proline example.fasta | column -t -s $'\t'
record  identifier  bond  cut_by              context
0       P1          9     trypsin-no-proline  DECR|PAEY
```

The `context` column shows up to four residues on each side of the bond. `--format count` gives the totals alone:

```console
$ zpx rules --compare trypsin trypsin-no-proline example.fasta --format count | tr '\t' '\n'
records=1
residues=31
first_sites=4
second_sites=5
first_only=0
second_only=1
```

The counts are of bonds, not peptides. The two rules differ at one bond, but at `--missed 2` they write 12 and 15 occurrences. An occurrence is one span written (one row of `--format tsv`), so the same peptide sequence can count more than once:

```console
$ zpx digest example.fasta --digest trypsin --missed 2 --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=12
$ zpx digest example.fasta --digest trypsin-no-proline --missed 2 --format count | tr '\t' '\n'
records=1
residues=31
sites=5
occurrences=15
```

## Rules of your own

Three options describe a rule on the command line. `digest`, `space`, and `rules --explain` take all three. `decoy` takes them with `--method reverse-switch` or `pseudo-reverse`. With `reverse` (the default) or `shuffle`, it takes a rule only with `--entrapment-copies`, which writes N shuffled-peptide entrapment proteins after each target; without it, the rule is refused ([Decoys](Decoys)).

- `--cut-after RESIDUES`: cut after any of these residues.
- `--cut-before RESIDUES`: cut before any of them.
- `--restrict RESIDUES`: with `--cut-after`, make no cut when the next residue is one of these; with `--cut-before`, make no cut before one of these.

The examples below use the default digestion settings ([Digestion](Digestion)).

```console
$ zpx digest example.fasta --cut-after KR --restrict P --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=5
```

Without a restriction, `--cut-before DE` cuts before the four D and E residues. `--restrict E` drops the two cuts before the E residues and keeps the two before the D residues:

```console
$ zpx digest example.fasta --cut-before DE --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=5
$ zpx digest example.fasta --cut-before DE --restrict E --format count | tr '\t' '\n'
records=1
residues=31
sites=2
occurrences=3
```

## Rule files

A rule that matches patterns of residues around the cut, which the options above cannot write, goes in a `zpx.rule.v1` JSON file, given as `--rule-file PATH`. The `pockets` kind lists residues the way the options do. This file cuts the same bonds as `--cut-after KR --restrict P`:

<!-- file: example-pockets.json -->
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

```console
$ zpx rules --explain --rule-file example-pockets.json | head -n 6
profile: example-pockets
rule:
  kind: pockets
  direction: after
  cut: [KR]
  restrict: [P]
$ zpx digest example.fasta --rule-file example-pockets.json --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=5
```

A `context` rule lists patterns of the residues before and after the bond, nearest first, each with optional exceptions:

<!-- file: example-context.json -->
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

Read it as: cut after K or R, unless P follows; cut after K when W is the residue before that K and P follows the bond; and cut nowhere between K and D when C is the residue before that K.

The fields of a rule file:

- Every rule has `schema` (`"zpx.rule.v1"`), `alphabet`, `boundary` (`"internal"`, the only value accepted), `name`, and `kind`. `alphabet` must be exactly `"ABCDEFGHIJKLMNOPQRSTUVWXYZ"`: the residues are the letters A to Z, and any other value, such as a subset or lowercase letters, is refused. The `boundary` value means that a cut lies between two residues of the protein: none is made before the first residue or after the last.
- `name` is the rule's own label. A catalog profile's name, or `custom`, is refused.
- `kind` is one of the three kinds in [The catalog](#the-catalog): `pockets`, `context`, or `no_cleavage`. A `no_cleavage` rule has no further fields. It cuts nowhere, so at the [default settings](Digestion) each protein that holds residues is one peptide.
- A `pockets` rule has `direction`, `cut`, and `restrict`. `direction` is `after` (the bond follows a `cut` residue) or `before` (the bond precedes one). `cut` is required and lists the residues the rule cuts at. `restrict` is optional: with `after`, no cut is made when the residue after the bond is one of its residues; with `before`, no cut is made before one of its residues.
- A `context` rule has `accept`, one or more patterns, and an optional top-level `reject`. A pattern has `before` and `after`, lists of positions nearest the bond first; either list may be left out, and a pattern with neither matches every internal bond. A position is a residue string such as `"KR"`, or `{"include": "...", "exclude": "..."}`. A pattern's own `reject` vetoes only that pattern; the top-level `reject` vetoes every cut.
- `anchor` is optional in a context pattern. With `"start"`, the pattern matches only where its `before` positions reach the first residue of the protein. Use it for a cut that should apply only at the N-terminus: `pepsin-ph2-start-anchored` uses it in two of its patterns, `accept[1]` and `accept[3]`.
- Regular expressions are not accepted: a `regex` key is an unknown field.

The repository holds one rule file of each kind, the files `tests/data/digest-rule-pockets.json`, `tests/data/digest-rule-context.json`, and `tests/data/digest-rule-no-cleavage.json`, to copy as a start.

The `anchor` field has no example in the list above, so here it is on one protein. With `"before": ["K"]` and `"anchor": "start"`, the pattern can match only where its single before position is residue 1, so the rule cuts after the first K and nowhere else:

<!-- file: start-only.json -->
```json
{
  "schema": "zpx.rule.v1",
  "name": "start-only",
  "kind": "context",
  "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
  "boundary": "internal",
  "accept": [{ "before": ["K"], "anchor": "start" }]
}
```

<!-- file: kakakar.fasta -->
```text
>kakakar
KAKAKAR
```

```console
$ zpx digest kakakar.fasta --rule-file start-only.json --format tsv | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       kakakar     0      1    0       K
0       kakakar     1      7    0       AKAKAR
```

An unknown field is refused, and the error names it. A key given twice is refused too, with its line, column, and `duplicate field`, but the error does not name the field:

<!-- file: repeated-key.json -->
```json
{"schema": "zpx.rule.v1", "name": "example-pockets", "kind": "pockets", "alphabet": "ABCDEFGHIJKLMNOPQRSTUVWXYZ", "boundary": "internal", "direction": "after", "cut": "KR", "cut": "K"}
```

```console
$ zpx rules --explain --rule-file repeated-key.json
zpx: repeated-key.json:1:184: settings error: invalid JSON: duplicate field [settings.rule-file]
```

The column is the byte just after the duplicate key's value. In this one-line file the duplicate `"cut"` key starts at column 174, and column 184 is the closing `}` that follows its value `"K"`. In a file with line breaks, the column is the newline after the value.

The `context` example above runs on a protein of its own:

<!-- file: context-example.fasta -->
```text
>context-example
WKPAACKDAAKPAARAAKDAAR
```

The `#` line of a `tsv` table is the definition it was made under. It is cut to 60 characters here:

```console
$ zpx digest example.fasta --digest trypsin --format tsv | head -n 1 | cut -c 1-60
#{"schema":"zpx.definition.v3","rule":"trypsin","specificity
```

The `#` line is left out of the next table with `sed 1d`:

```console
$ zpx digest context-example.fasta --rule-file example-context.json --format tsv | sed 1d | column -t -s $'\t'
record  identifier       start  end  missed  peptide
0       context-example  0      2    0       WK
0       context-example  2      15   0       PAACKDAAKPAAR
0       context-example  15     18   0       AAK
0       context-example  18     22   0       DAAR
```

Cuts fall after the K that is the 2nd letter, the R that is the 15th, and the K that is the 18th (counting letters from 1). The K at letter 7 stays whole: C is before it and D after, so the top-level `reject` vetoes that cut. The K at letter 11 stays whole: P follows it, and the letter before it is not W.

`zpx rules --explain --rule-file PATH` prints a rule file as zpx compiled it. Use it to check a file before a long run.
