# Decoys

`zpx decoy` writes a target-decoy protein FASTA: each target record, and a decoy made from it. A search uses the matches to decoys to estimate how many of its matches to targets are false. zpx writes the decoys; the estimate belongs to the search engine ([Limits](Limits)).

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/decoy-methods-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/decoy-methods-light.png">
    <img alt="The example protein and its four decoys, with every K and R highlighted, including R9, which trypsin does not cut after. Reverse reads the protein backwards. Reverse-switch reverses it, then moves each K and R back, except those at the start of the reversed protein. Pseudo-reverse keeps the residues at the four cleavage sites in place and reverses the stretches between them. Shuffle permutes the residues, and some keep their column." src="assets/decoy-methods-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> One protein and the decoy each method makes of it. Every K and R is highlighted, including R9, which trypsin does not cut after because P follows it. Pseudo-reverse keeps the residues at the four cleavage sites (K4, K15, R21, and K26) in their columns. R31 ends the protein, so it is reversed with the stretch after the last cleavage site, K26. In the decoys drawn here, no highlighted residue stays in its column in the other three methods.</sub></p>

[The four methods](#the-four-methods) | [Which to use](#which-to-use) | [Tags and order](#tags-and-order) | [More inputs](#more-inputs) | [Entrapment](#entrapment) | [The report](#the-report)

## The four methods

The examples on this page use one protein, saved as `example.fasta`:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

With no options, `zpx decoy` writes each target followed by its reverse decoy, whose identifier starts with `rev_`:

```console
$ zpx decoy example.fasta > target-decoy.fasta
$ cat target-decoy.fasta
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 example protein
RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM
```

Records are written as `>IDENTIFIER`, then a space and the description when there is one, then the uppercase sequence on one line.

`--method` chooses how the decoy is made. `reverse` is the default.

| Method           | What it does                                                 | Needs a rule |
| ---------------- | ------------------------------------------------------------ | ------------ |
| `reverse`        | reads the protein backwards                                  | no           |
| `reverse-switch` | reverses, then moves cleavage residues back                  | yes          |
| `pseudo-reverse` | reverses each stretch between cleavage sites, keeping the site residues | yes |
| `shuffle`        | permutes the residues with a seeded generator                | no           |

- A rule says where the protease cuts. `--digest NAME` takes a rule from the catalog, such as `trypsin`; `--rule-file PATH` reads a rule file ([Enzyme rules](Enzyme-Rules)). `--cut-after RESIDUES` cuts after the listed residues, and `--cut-before RESIDUES` cuts before them. The cleavage residues are the listed ones: K and R for `--cut-after KR`. `--restrict RESIDUES` blocks a cut, and what it compares depends on the side: after `--cut-after`, a listed residue that follows the bond blocks it; after `--cut-before`, the listed residue is compared with the cut residue itself.
- `reverse-switch` and `pseudo-reverse` need a rule. `reverse` and `shuffle` take one only with `--entrapment-copies`, and refuse one without it ([Entrapment](#entrapment)). The rule must cut only after its residues or only before them.
- `--keep-initiator` keeps a leading M first. It applies to `reverse` and `shuffle`.
- `--seed N` seeds `shuffle` and the entrapment shuffles; the default is 0. For a given seed, a record's shuffle depends on its identifier and sequence, not on the order of the input or on its description.

```console
$ zpx decoy example.fasta --method reverse-switch --digest trypsin --order decoys-only
>rev_P1 example protein
RTLDKAFSWRGLNMTKQVYEARPCEDKLGSM
```

`reverse-switch` moves cleavage residues back, except a run of them at the start of the reversed protein. That run is the target's last residues, read backwards, so reversal already puts it there, and it does not move. `AAAARK` gives `KRAAAA`:

<!-- file: edge.fasta -->
```text
>X example protein
AAAARK
```

```console
$ zpx decoy edge.fasta --method reverse-switch --cut-after KR --order decoys-only
>rev_X example protein
KRAAAA
```

`--restrict` changes nothing for `reverse-switch`: the same residues move with or without it. For `pseudo-reverse` it changes the sites, so without `--restrict P` the R before P is a site and stays in place.

```console
$ zpx decoy example.fasta --method reverse-switch --digest trypsin --order decoys-only
>rev_P1 example protein
RTLDKAFSWRGLNMTKQVYEARPCEDKLGSM
$ zpx decoy example.fasta --method reverse-switch --cut-after KR --order decoys-only
>rev_P1 example protein
RTLDKAFSWRGLNMTKQVYEARPCEDKLGSM
$ zpx decoy example.fasta --method reverse-switch --cut-after KR --restrict P --order decoys-only
>rev_P1 example protein
RTLDKAFSWRGLNMTKQVYEARPCEDKLGSM
```

With `--cut-before`, the cut residue itself is compared, so the P beside a D does not block the cut. `sites` in the count output is the number of cut sites, and `occurrences` the number of peptides:

<!-- file: cuts.fasta -->
```text
>CB1 cut before test
AAPDAAPDAAKDAAPDAA
```

```console
$ zpx digest cuts.fasta --cut-before D --format count | tr '\t' '\n'
records=1
residues=18
sites=4
occurrences=5
$ zpx digest cuts.fasta --cut-before D --restrict P --format count | tr '\t' '\n'
records=1
residues=18
sites=4
occurrences=5
$ zpx digest cuts.fasta --cut-before D --restrict D --format count | tr '\t' '\n'
records=1
residues=18
sites=0
occurrences=1
```

A shuffle can keep a K or R in its column. With `--seed 4`, the K at column 4 stays:

```console
$ zpx decoy example.fasta --method shuffle --seed 4 --order decoys-only
>rev_P1 example protein
CSKKRMYDLRALRWMKNESEQFVTLTADGGP
```

These refusals each exit with status 2. The first two are options the method does not use; the third is a rule that cuts both after and before residues:

```console
$ zpx decoy example.fasta --seed 3 > out.txt; echo $?
zpx: usage error: --seed applies only to --method shuffle and entrapment [usage.not-applicable]
2
$ zpx decoy example.fasta --method pseudo-reverse --digest trypsin --keep-initiator > out.txt; echo $?
zpx: usage error: --keep-initiator applies only to reverse and shuffle; got pseudo-reverse [usage.not-applicable]
2
$ zpx decoy example.fasta --method reverse-switch --digest formic-acid > out.txt; echo $?
zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]
2
```

## Which to use

The example protein shows what the methods change. Reversal turns each neighbour around: the residue that followed a K or R in the target now precedes it in the decoy. So a tryptic digest of the reversed protein cuts in different places than the target's.

The peptide section of the report ([The report](#the-report)) compares the target side with the decoys under a definition file. The target side is the targets, contaminants, and entrapment proteins together. [Definition files](Definition-Files#fields) lists the fields of the file. Here the definition is trypsin with 1 missed cleavage ([Digestion](Digestion)) and peptides of 5 residues or more:

<!-- file: peptides.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "missed": 1, "length": {"min": 5, "max": null}}
```

```console
$ zpx decoy example.fasta --overlap peptides.json --report reverse.json > /dev/null
$ zpx decoy example.fasta --method reverse-switch --digest trypsin --overlap peptides.json --report reverse-switch.json > /dev/null
$ jq -c '{method: .settings.method, target_side: .peptides.target_side, decoys: .peptides.decoys}' reverse.json reverse-switch.json
{"method":"reverse","target_side":8,"decoys":11}
{"method":"reverse-switch","target_side":8,"decoys":8}
```

The target side has 8 peptides. The reverse decoy has 11, and the reverse-switch decoy has 8.

On the UniProt human reference proteome (UP000005640, release 2026_03, as [References](References) names it), with trypsin, 2 missed cleavages, and lengths of 7 to 50 residues, the target side has 2,407,698 distinct peptides:

| Method           | Decoy peptides | Also a target | Length distance |
| ---------------- | -------------- | ------------- | --------------- |
| `reverse`        | 2,410,634      | 1,220         | 0.0041          |
| `reverse-switch` | 2,411,140      | 1,058         | 0.0006          |
| `pseudo-reverse` | 2,415,562      | 4,205         | 0.0036          |

- **Decoy peptides** are the distinct peptides of all the decoys.
- **Also a target** counts distinct peptides that are both a target-side peptide and a decoy peptide, letter for letter.
- **Length distance** is the total variation distance between the length distributions of the distinct decoy peptides and of the distinct target-side peptides: 0 when they are the same, and 1 when they share no length.

On this proteome, `reverse-switch` gave decoys closest to the targets of the three, on both counts. It needs a rule, `--digest NAME` or `--rule-file PATH`; give the one the search digests with. `reverse` needs no rule, and it is the default. `shuffle` is meant for entrapment and comparisons, not for searches.

> [!NOTE]
> These counts describe a decoy database. They do not prove that a search's false discovery rate is right.

The table is the report of these three commands on that proteome. zpx does not ship it, so the commands are not run here:

<!-- file: human.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "missed": 2, "length": {"min": 7, "max": 50}}
```

<!-- run: skip needs the UniProt human reference proteome (UP000005640, release 2026_03), which zpx does not ship -->
```console
$ zpx decoy human.fasta --overlap human.json --report reverse.json > target-decoy.fasta
$ zpx decoy human.fasta --method reverse-switch --digest trypsin --overlap human.json --report reverse-switch.json > target-decoy.fasta
$ zpx decoy human.fasta --method pseudo-reverse --digest trypsin --overlap human.json --report pseudo-reverse.json > target-decoy.fasta
```

The same report fields are written for your own database and settings ([The report](#the-report)).

## Tags and order

- `--tag TEXT` sets what a decoy's identifier starts with. The default is `rev_`.
- `--order` sets how records are written: `interleaved` (each target, then its decoy; the default), `targets-first` (every target-side record, then every decoy), or `decoys-only`.
- `--tagged` decides what happens to a target-side record (a target, a contaminant, or an entrapment protein) whose identifier already carries a decoy tag: the `--tag` text, or one of the common tags `check` knows ([Decoy tags](Checking-a-Database#decoy-tags)). The default, `fail`, stops the job, so a database that already holds decoys is not decoyed a second time:

<!-- file: earlier.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P2 an earlier decoy
ACDEFGHIKLMNPQRSTVWY
```

```console
$ zpx decoy earlier.fasta > out.fasta; echo $?
zpx: earlier.fasta: input error: record 2 (rev_P2) already carries the decoy tag rev_ [input.decoy-tag]
  hint: pass --tagged pass, or give its decoys with --decoy-input
1
```

The record number in a message counts from 1, so `record 2` is the second record of the file. A failed run can leave partial output in the file it wrote, so discard that file.

The guard also knows the common tags, so a record named `DECOY_P1` or `P9_decoy` stops the job under the default tag too, and the message names the tag it found:

<!-- file: td.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>DECOY_P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```console
$ zpx decoy td.fasta > out.txt; echo $?
zpx: td.fasta: input error: record 2 (DECOY_P1) already carries the decoy tag DECOY_ [input.decoy-tag]
  hint: pass --tagged pass, or give its decoys with --decoy-input
1
```

`pass` writes such a record where the target-side records go, never makes a decoy of it, and counts it under `tagged_records` in the report. With `--overlap`, its peptides count among the decoys:

```console
$ zpx decoy earlier.fasta --tagged pass --order targets-first
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P2 an earlier decoy
ACDEFGHIKLMNPQRSTVWY
>rev_P1 example protein
RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM
```

## More inputs

A search database is rarely one file. Each input has a role:

- **`INPUT...`**: targets, read in the order given. Each gets a decoy.
- **`--contaminants PATH`**: contaminants, such as keratins and trypsin. Each gets a decoy, unless `--contaminant-decoys no`.
- **`--entrapment PATH`**: a proteome that is not in the sample. Each gets a decoy. [Entrapment](#entrapment) explains what the role is for.
- **`--decoy-input PATH`**: decoys made elsewhere. They are written as they are, with the tag in front when they lack it, and they come last in every order.

<!-- file: contaminants.fasta -->
```text
>CONT1 keratin fragment
MSRQFSSR
```

```console
$ zpx decoy example.fasta --contaminants contaminants.fasta --order targets-first
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>CONT1 keratin fragment
MSRQFSSR
>rev_P1 example protein
RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM
>rev_CONT1 keratin fragment
RSSFQRSM
```

## Entrapment

An entrapment protein is absent from the sample but goes on the target side. A search that matches one of its peptides has made a false match, unless that peptide is also a target or contaminant peptide, reading I as L: isoleucine and leucine have the same mass, so the comparison treats them as one letter, while the decoys keep both. The peptide section counts those matches as `entrapment_known_il`.

`zpx decoy` can make entrapment proteins from the targets. `--entrapment-copies N`, from 1 to 255, writes N of them after each target, each with its own decoy. It needs the rule the search digests with, and `--digest no-cleavage` for a search without an enzyme ([why](HLA-Spaces#entrapment)):

```console
$ zpx decoy example.fasta --entrapment-copies 1 > out.txt; echo $?
zpx: usage error: --entrapment-copies needs the rule of the search, such as --digest trypsin; for a search without an enzyme, use --digest no-cleavage [usage.missing-rule]
2
$ zpx decoy example.fasta --digest trypsin --entrapment-copies 1
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 example protein
RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM
>entrap_1_P1 example protein
MSGKYLADRPEVECKQLMNTRGWFSKLATDR
>rev_entrap_1_P1 example protein
RDTALKSFWGRTNMLQKCEVEPRDALYKGSM
```

The entrapment protein is named with `--entrapment-tag` (default `entrap_`), its copy number, and the target's identifier. In the default interleaved order, it follows its target's decoy. With `--order targets-first`, it comes with the target-side records, before every decoy.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/entrapment-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/entrapment-light.png">
    <img alt="The example protein above the entrapment protein made from it. Both are cut at the same four sites into pieces of 4, 11, 6, 5, and 5 residues. Within each piece, letters that the rule treats alike are rearranged; the sites stay in place." src="assets/entrapment-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> An entrapment protein, with the target it was made from above. The dashed lines mark the cleavage sites, which stay where they are. Each piece is shuffled within itself, among the letters the rule treats alike. Under trypsin, K, R, M, P, and W never move. Bold letters have moved. The alternating shading only separates the pieces.</sub></p>

- Each piece between cleavage sites is shuffled within the piece, and letters move only within their group. Two letters are in one group when the rule gives them the same roles, such as cutting after them, blocking a cut before them, or allowing one. Letters with no role share one group. Under trypsin, K and R cut, P blocks, and W and M allow the cuts in WKP and MRP, which [Digestion](Digestion) lists. So K, R, M, P, and W are each in a group of their own, and they stay in place. The piece lengths and the composition stay those of the target. The grouping is exact however many residue sets a rule file names.
- A piece under 5 residues is shuffled but never compared, so it can equal a target-side piece by chance. A piece of 5 or more residues is compared exactly, reading I as L.
- A shuffled piece of 5 or more residues that equals a target-side piece, reading I as L, is drawn again, up to 20 draws in all. The target side includes the piece's own target. A piece that still equals one after the 20th draw keeps the target's residues.
- `--seed` seeds the shuffles.

A piece with only one arrangement, such as `AAAAAK`, equals its own target whatever the draw, so it keeps the target's residues. The report counts such pieces as `pieces_kept`:

<!-- file: poly.fasta -->
```text
>P1 poly
AAAAAKGGGGGK
```

```console
$ zpx decoy poly.fasta --digest trypsin --entrapment-copies 1 --report poly.json > /dev/null
$ jq -c .entrapment poly.json
{"pieces":2,"pieces_reshuffled":2,"pieces_kept":2}
```

With `--overlap`, the peptide section counts entrapment peptides that are also target or contaminant peptides, reading I as L, as `entrapment_known_il`. The first entrapment piece of the example is `MSGK`, 4 residues. It is never compared, and it equals the target's first peptide, so a definition without a length limit counts it:

<!-- file: no-limits.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin"}
```

```console
$ zpx decoy example.fasta --digest trypsin --entrapment-copies 1 --report entrapment.json --overlap no-limits.json > /dev/null
$ jq '.peptides | {entrapment_known_il, entrapment_ratio}' entrapment.json
{
  "entrapment_known_il": 1,
  "entrapment_ratio": 0.800000
}
```

`entrapment_ratio` is the entrapment peptides that are not also target or contaminant peptides, over the distinct target and contaminant peptides with I read as L: here 4 over 5. Turning these counts into an error estimate is the search engine's job ([Limits](Limits)).

## The report

`--report PATH` writes a JSON document to PATH: the settings, and for each role the records and residues read and the decoys written. [Output reference](Output-Reference#the-decoy-report) defines its fields.

`--overlap DEFINITION` adds a peptide section to the report. Every record read and every decoy written is digested under the definition file, and the peptides are compared. It needs `--report`:

```console
$ zpx decoy example.fasta --overlap peptides.json > out.txt; echo $?
zpx: usage error: --overlap needs --report [usage.needs]
2
```

```console
$ zpx decoy example.fasta --report report.json --overlap peptides.json > target-decoy.fasta
$ jq '.peptides | {target_side, decoys, collisions_exact, collisions_il, distinct_ratio, length_distance}' report.json
{
  "target_side": 8,
  "decoys": 11,
  "collisions_exact": 0,
  "collisions_il": 0,
  "distinct_ratio": 1.375000,
  "length_distance": 0.352273
}
```

- `target_side`: distinct target-side peptides: targets, contaminants, and entrapment proteins together, the generated entrapment proteins included.
- `decoys`: distinct decoy peptides.
- `collisions_exact`: target-side peptides that are also decoy peptides. `collisions_il` counts them reading I as L, so peptides that differ only in I and L count once.
- `distinct_ratio`: `decoys` over `target_side`: 11 over 8 here, written 1.375000.
- `length_distance`: the total variation distance between the two length distributions, as in [Which to use](#which-to-use).

The peptide section holds peptides in a table of 16 MiB, and duplicate names and sequences in tables of 2 MiB each. Past those tables, the data goes to scratch disk. The command's help gives under 40 MiB for `--overlap` and 55 MiB for `--entrapment-copies` on a typical proteome; a single protein of 10 million residues peaks above that. [Memory and disk](Memory-and-Disk) gives the measured peaks and where scratch goes.
