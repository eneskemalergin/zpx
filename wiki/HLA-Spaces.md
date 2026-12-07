# HLA search spaces

The peptides an HLA molecule presents are cut and trimmed by the cell's own proteases, not by the enzyme of a digest, and no enzyme rule describes where they begin and end. A search for them considers every stretch of every protein within a range of lengths. Influenza A matrix protein 1 holds a well-studied one: `GILGFVFTL`, which HLA-A\*02:01 presents ([IEDB epitope 20354](https://www.iedb.org/epitope/20354); [References](References)). These are the first 81 residues of that protein ([UniProt P03485](https://www.uniprot.org/uniprotkb/P03485)):

<!-- file: m1.fasta -->
```text
>M1 influenza A matrix protein 1, residues 1 to 81
MSLLTEVETYVLSIIPSGPLKAEIAQRLEDVFAGKNTDLEVLMEWLKTRPILSPLTKGILGFVFTLTVPSERGLQRRRFVQ
```

Trypsin frees the start of this peptide, but the next bond it cuts is six residues past the end. With `--specificity none` every window of the protein is a peptide, and this one is among them:

```console
$ zpx digest m1.fasta --digest trypsin --length 8: | sed 1d
record	identifier	start	end	missed	peptide
0	M1	0	21	0	MSLLTEVETYVLSIIPSGPLK
0	M1	27	35	0	LEDVFAGK
0	M1	35	47	0	NTDLEVLMEWLK
0	M1	47	57	0	TRPILSPLTK
0	M1	57	72	0	GILGFVFTLTVPSER
$ zpx digest m1.fasta --specificity none --length 9:9 | grep GILGFVFTL
0	M1	57	66	0	GILGFVFTL
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/hla-windows-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/hla-windows-light.png">
    <img alt="Residues 48 to 75 of matrix protein 1. Trypsin gives two peptides here, which meet after a K and end after an R. Below them, fifteen windows of nine residues step one residue at a time. The window that starts at the K's bond is GILGFVFTL; it ends six residues before trypsin's next cut." src="assets/hla-windows-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Trypsin's two peptides around the epitope, and fifteen of the protein's windows of nine residues, one residue apart. The dashed lines are the bonds trypsin cuts: the epitope begins at one of them and ends at none. Every K and R is highlighted, including R49, which trypsin does not cut after because P follows it.</sub></p>

[Build the space](#build-the-space) | [How large it gets](#how-large-it-gets) | [Entrapment](#entrapment) | [A non-canonical catalog](#a-non-canonical-catalog)

## Build the space

Class I molecules mostly present peptides of 8 to 12 residues, and class II molecules longer ones, about 12 to 25. That range is the setting that defines the space, so zpx asks for it: `--specificity none` needs no enzyme rule, but it needs a longest peptide ([Digestion](Digestion#specificity)).

```console
$ zpx space m1.fasta --specificity none --length 8:12 --mass 500:5000 --decoys both-ends-reverse --format count | tr '\t' '\n'
records=1
residues=81
occurrences=360
skipped=0
peptidoforms=360
targets=360
decoys=360
collisions=0
$ zpx space m1.fasta --specificity none --length 12:25 --mass 500:5000 --decoys both-ends-reverse --format count | tr '\t' '\n' | grep targets
targets=889
```

- **Decoys.** Without an enzyme, the default `enzyme-reverse` keeps only a peptide's last residue in place, so `GILGFVFTL` gives `TFVFGLIGL`. `both-ends-reverse` keeps the first as well and gives `GTFVFGLIL` ([Decoys and collisions](Search-Space#decoys-and-collisions)).
- **Modifications** work as in any space. A variable one adds forms to a space that is already large, and `--format plan` counts them without building it ([Count before you build](Search-Space#count-before-you-build)).
- **For an engine,** `--format mzpithos --output PATH` writes the space [as one file](Search-Space#save-it-as-a-file).

## How large it gets

A protein of n residues has n - L + 1 windows of length L, so for proteins much longer than a peptide the space is close to the number of residues times the number of lengths. Windows that hold B, J, X, or Z have no mass and are left out. The UniProt human reference proteome (UP000005640, release 2026_03; [References](References)) is not shipped with the wiki, so these two commands are not run here:

<!-- run: skip needs the UniProt human reference proteome UP000005640 (release 2026_03), which the wiki does not ship -->
```console
$ zpx space human.fasta --specificity none --length 8:12 --decoys both-ends-reverse --variable "[Oxidation]@M" --max-variable 1 --format count
records=20652	residues=11456418	occurrences=56352478	skipped=405	peptidoforms=67464291	targets=62646685	decoys=62646685	collisions=144257
$ zpx space human.fasta --specificity none --length 12:25 --decoys both-ends-reverse --variable "[Oxidation]@M" --max-variable 1 --format count
records=20652	residues=11456418	occurrences=155333149	skipped=924	peptidoforms=211784406	targets=202449619	decoys=202449619	collisions=10902
```

The same two commands with `--format mzpithos --output PATH` in place of `--format count` write:

| Lengths  |     Targets | File (GB) | Bytes a target |
| -------- | ----------: | --------: | -------------: |
| 8 to 12  |  62,646,685 |      0.78 |           12.4 |
| 12 to 25 | 202,449,619 |      2.15 |           10.6 |

- The file stores neither decoys nor modified forms, so it stays this small with a decoy for every target ([Save it as a file](Search-Space#save-it-as-a-file)).
- A short peptide reversed is more often another real peptide: at 8 to 12 residues 1 decoy in 434 collides, at 12 to 25 1 in 18,570.
- Both builds stay under the 40 MiB of memory that `space --help` gives. The scratch disk they need follows the number of windows ([Memory and disk](Memory-and-Disk#how-much-scratch)).

## Entrapment

`zpx decoy --entrapment-copies` shuffles each protein between the cleavage sites of a rule ([Decoys](Decoys#entrapment)). For a search without an enzyme, give it `--digest no-cleavage`, so that each protein is shuffled as one piece:

```console
$ zpx decoy m1.fasta --digest no-cleavage --entrapment-copies 1 --order targets-first | grep -A 1 '^>entrap_' > entrapment.fasta
$ zpx space m1.fasta --entrapment entrapment.fasta --specificity none --length 8:12 --format count | grep '^role'
role=target	peptides=360	only=360
role=entrapment	peptides=360	only=360
```

On the `role=entrapment` line, `only` is the number of entrapment peptides that no target or contaminant holds, with I read as L ([What each input holds](Search-Space#what-each-input-holds)). Here that is all of them. On a whole proteome some are shared, and the rule decides how many. A shuffle under `trypsin` keeps every cleavage site in place, which a search without an enzyme does not need, and it leaves more entrapment peptides equal to a real one. The human proteome, with one entrapment copy, no modifications, and the default seed:

| `--digest`    | Lengths  | Entrapment peptides | Shared with a target |   Share |
| ------------- | -------- | ------------------: | -------------------: | ------: |
| `trypsin`     | 8 to 12  |          56,180,183 |              451,395 |   0.80% |
| `no-cleavage` | 8 to 12  |          56,314,931 |               69,771 |   0.12% |
| `trypsin`     | 12 to 25 |         155,289,952 |              151,650 |   0.10% |
| `no-cleavage` | 12 to 25 |         155,330,359 |                   28 | < 0.01% |

A match to a shared peptide may be correct, so it is not evidence of a false one. Leave those peptides out when you count false matches, and out of the entrapment ratio, as the ratio in the `zpx decoy --overlap` report does ([Decoys](Decoys#entrapment)). An engine that reads the space file gets the roles that hold a peptide from `FileReader.peptideSources`, under the same identity policy ([Zig library](Zig-Library)).

## A non-canonical catalog

Peptides from variants and unannotated reading frames are searched beside the canonical proteome, and the first question about such a catalog is how much of it is new. Give it as another input, and its `only` is the answer. Here are two made-up variants of the protein, each with one residue changed: F62Y and I59L.

<!-- file: f62y.fasta -->
```text
>M1_F62Y one residue changed
MSLLTEVETYVLSIIPSGPLKAEIAQRLEDVFAGKNTDLEVLMEWLKTRPILSPLTKGILGYVFTLTVPSERGLQRRRFVQ
```

<!-- file: i59l.fasta -->
```text
>M1_I59L one residue changed
MSLLTEVETYVLSIIPSGPLKAEIAQRLEDVFAGKNTDLEVLMEWLKTRPILSPLTKGLLGFVFTLTVPSERGLQRRRFVQ
```

```console
$ zpx space m1.fasta f62y.fasta --specificity none --length 9:9 --format count | grep ^input=1
input=1	role=target	peptides=73	only=9	path=f62y.fasta
$ zpx space m1.fasta i59l.fasta --specificity none --length 9:9 --format count | grep ^input=1
input=1	role=target	peptides=73	only=0	path=i59l.fasta
```

Nine windows of nine residues cover a changed position, so F62Y brings nine peptides of its own. I59L brings none, because I and L have the same mass and `--identity il`, the default, counts the two spellings as one peptide. `--identity exact` keeps them apart and counts nine:

```console
$ zpx space m1.fasta i59l.fasta --specificity none --length 9:9 --identity exact --format count | grep ^input=1
input=1	role=target	peptides=73	only=9	path=i59l.fasta
```

Under `il`, `only=0` settles that a catalog adds nothing at these lengths but I/L spellings. More than 0 settles less: a new peptide can still have nearly the mass of a modified canonical one, and telling those two apart takes the spectra.

## Where to go next

- [The search space](Search-Space): what a row holds, how decoys pair with targets, and the file for an engine.
- [Decoys](Decoys#entrapment): how the shuffles are drawn, and entrapment for a digest with an enzyme.
