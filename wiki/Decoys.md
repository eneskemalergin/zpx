# Decoys

A search engine matches spectra to peptides, and some matches are wrong. To estimate how many, the search is given proteins that cannot be in the sample: decoys. A match to a decoy is known to be false, so decoy matches measure the false ones among the targets. `zpx decoy` writes a target-decoy database: every protein, and a decoy made from it.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/decoy-methods-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/decoy-methods-light.png">
    <img alt="The example protein and its four decoys, with every K and R highlighted. Reverse reads the protein backwards, which moves each K and R to the other side of its neighbor. Reverse-switch reverses and then moves each K and R back one place. Pseudo-reverse keeps the K and R at the four cleavage sites in their columns and reverses the residues between them. Shuffle scatters all residues." src="assets/decoy-methods-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> One protein and the decoy each method makes of it, with K and R highlighted. Follow the highlighted columns: <code>pseudo-reverse</code> keeps the residue at each cleavage site where it was, and the other methods move them.</sub></p>

[The four methods](#the-four-methods) | [Which to use](#which-to-use) | [Tags and order](#tags-and-order) | [More inputs](#more-inputs) | [Entrapment](#entrapment) | [The report](#the-report)

## The four methods

```bash
zpx decoy example.fasta > target-decoy.fasta
```

```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 example protein
RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM
```

`--method` chooses how the decoy is made:

| Method           | What it does                                         | Needs a rule |
| ---------------- | ---------------------------------------------------- | ------------ |
| `reverse`        | reads the protein backwards                          | no           |
| `reverse-switch` | reverses, then moves each cleavage residue back to its side of the bond | yes |
| `pseudo-reverse` | reverses between cleavage sites; the sites stay      | yes          |
| `shuffle`        | permutes the residues with a seeded generator        | no           |

- `reverse` is the default.
- The two methods that need a rule take it as `digest` does: `--digest NAME`, `--cut-after`, `--cut-before`, or `--rule-file`. The rule's cleavage residues must sit on one side of the bond.
- `--keep-initiator` keeps a leading M first; it applies to `reverse` and `shuffle`.
- `--seed N` seeds `shuffle`. The same seed always gives the same decoys, whatever the order of the input.

```bash
zpx decoy example.fasta --method reverse-switch --digest trypsin --order decoys-only
```

```text
>rev_P1 example protein
RTLDKAFSWRGLNMTKQVYEARPCEDKLGSM
```

## Which to use

A decoy database should look like the target database to the search: as many peptides, of the same lengths. Reversing a protein moves each K and R from the end of its peptide to the start of the next, so a tryptic digest of the reversed protein cuts in different places than the target's.

The example protein shows it in miniature. Digested with trypsin, 1 missed cleavage, 5 residues or more, it has 8 peptides; its `reverse` decoy has 11, and its `reverse-switch` decoy has 8.

On the human proteome (trypsin, 2 missed cleavages, 7 to 50 residues, 2,407,698 distinct target peptides):

| Method           | Decoy peptides | Also a target | Length distance |
| ---------------- | -------------- | ------------- | --------------- |
| `reverse`        | 2,410,634      | 1,220         | 0.0041          |
| `reverse-switch` | 2,411,140      | 1,058         | 0.0006          |
| `pseudo-reverse` | 2,415,562      | 4,205         | 0.0036          |

- **Also a target** counts distinct decoy peptides that are, letter for letter, target peptides. Such a decoy cannot tell a false match from a true one.
- **Length distance** is the total variation distance between the decoys' and the targets' peptide length distributions: 0 means identical.
- `reverse-switch` gives decoys closest to the targets on both counts. `shuffle` is meant for entrapment and comparisons, not for searches.

> [!NOTE]
> These counts describe a decoy database. They do not prove that a search's false discovery rate is right.

The table comes from the report of `zpx decoy --overlap`, so you can make it for your own database and settings ([The report](#the-report)).

## Tags and order

- `--tag TEXT` sets what a decoy's identifier starts with. The default is `rev_`.
- `--order` sets how records are written: `interleaved` (each target, then its decoy; the default), `targets-first`, or `decoys-only`.
- `--tagged` decides what happens when an input record already starts with the tag. `fail`, the default, stops, so decoys are never made of decoys by accident:

```text
error: input record already carries the decoy tag: "rev_"
  source: "td.fasta"
  record: 1
```

`pass` writes such a record as it is, never makes a decoy of it, and counts it as a decoy in the report.

Records are written as `>IDENTIFIER`, then a space and the description when there is one, then the uppercase sequence on one line.

## More inputs

A search database is rarely one file. Each input has a role:

- **`INPUT...`**: targets, read in the order given. Each gets a decoy.
- **`--contaminants PATH`**: contaminants, such as keratins and trypsin. Each gets a decoy, unless `--contaminant-decoys no`.
- **`--entrapment PATH`**: a proteome that is not in the sample. Each gets a decoy.
- **`--decoy-input PATH`**: decoys made elsewhere. They are written as they are, with the tag in front when they lack it.

```bash
zpx decoy example.fasta --contaminants contaminants.fasta --order targets-first
```

```text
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

Entrapment tests the error estimate itself. Proteins that are known to be absent are added to the target side; every match to one is a false match that the search reported as a target, so they give an independent count of the false ones.

You can add a foreign proteome with `--entrapment`, or have zpx make entrapment proteins from the targets:

```bash
zpx decoy example.fasta --digest trypsin --entrapment-copies 1
```

```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 example protein
RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM
>entrap_1_P1 example protein
MSGKYLADRPEVECKQLMNTRGWFSKLATDR
>rev_entrap_1_P1 example protein
RDTALKSFWGRTNMLQKCEVEPRDALYKGSM
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/entrapment-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/entrapment-light.png">
    <img alt="The example protein above the entrapment protein made from it. Both are cut into the same five pieces of 4, 11, 6, 5, and 5 residues at the same four cleavage sites. Within each piece the residues are rearranged; the residue at each site stays." src="assets/entrapment-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> An entrapment protein. Each piece between cleavage sites is shuffled within itself, so the sites, the piece lengths, and the composition stay those of the target. Bold letters have moved.</sub></p>

- `--entrapment-copies N`, from 1 to 16, writes N entrapment proteins after each target, each with its own decoy. It needs a rule.
- Each is named with `--entrapment-tag` (default `entrap_`), the copy number, and the target's identifier.
- A shuffled piece of 5 or more residues that equals a target piece, reading I as L, is shuffled again, up to 20 times; if it still matches, it is left as the target's.
- `--seed` seeds the shuffles.

## The report

`--report PATH` writes a JSON document beside the database: the settings, and per role the records and residues read and the decoys written. `--overlap DEFINITION` adds a peptide section: every record read and every decoy written is digested under a [definition file](Definition-Files), and the peptides are compared.

```bash
zpx decoy example.fasta --report report.json --overlap peptides.json > target-decoy.fasta
```

```json
  "peptides": {
    "target_side": 8,
    "decoys": 11,
    "collisions_exact": 0,
    "collisions_il": 0,
    "distinct_ratio": 1.375000,
    "length_distance": 0.352273
  }
```

Those are six of the section's fields, each defined in the [Output reference](Output-Reference#the-peptide-section).

Comparing peptides across a whole database is done on scratch disk, in about 40 MiB of memory whatever the input ([Memory and disk](Memory-and-Disk)).
