# The search space

A search engine does not search proteins. It searches a list: every distinct peptide the settings allow, each with its mass, the proteins it could have come from, and a decoy to measure errors with. Engines build that list themselves, each a little differently. `zpx space` builds it as a job of its own, so two engines can start from the same list.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/search-space-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/search-space-light.png">
    <img alt="Two proteins of twelve residues, each cut by trypsin into three peptides. Both hold the peptide TLDER. Their search space has ten entries in order of mass: five distinct targets, each joined by a bracket to its own decoy. The decoys of AGK and GAK are GAK and AGK, each of which equals a target and is flagged. TLDER appears once and is marked as held by two proteins." src="assets/search-space-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Two proteins and their search space. Six peptide occurrences become five distinct targets, because both proteins hold <code>TLDER</code>. Each target gets one decoy, joined to it by a bracket. Two decoys happen to equal a target: they are kept and flagged, so every target still has its decoy.</sub></p>

[Build one](#build-one) | [What a row holds](#what-a-row-holds) | [Decoys and collisions](#decoys-and-collisions) | [Count before you build](#count-before-you-build) | [More inputs](#more-inputs) | [Memory](#memory)

## Build one

Save the two proteins of Figure 1 as `two.fasta`:

```text
>P1 first protein
AGKTLDERSIEK
>P2 second protein
GAKTLDERSLEK
```

```bash
zpx space two.fasta --digest trypsin --length 3:
```

| `entry` | `role` | `peptidoform` |        `mass` | `pair` | `collision` | `records` | `occurrences` | `sources` |
| ------: | ------ | ------------- | ------------: | -----: | ----------: | --------: | ------------: | --------- |
|       0 | target | `AGK`         | 274.164105196 |      3 |             |         1 |             1 | target    |
|       1 | target | `GAK`         | 274.164105196 |      2 |             |         1 |             1 | target    |
|       2 | decoy  | `AGK`         | 274.164105196 |      1 |           1 |         1 |             1 | target    |
|       3 | decoy  | `GAK`         | 274.164105196 |      0 |           1 |         1 |             1 | target    |
|       4 | target | `SIEK`        | 475.264213155 |      6 |             |         1 |             1 | target    |
|       5 | target | `SLEK`        | 475.264213155 |      7 |             |         1 |             1 | target    |
|       6 | decoy  | `EISK`        | 475.264213155 |      4 |           0 |         1 |             1 | target    |
|       7 | decoy  | `ELSK`        | 475.264213155 |      5 |           0 |         1 |             1 | target    |
|       8 | target | `TLDER`       | 632.312954249 |      9 |             |         2 |             2 | target    |
|       9 | decoy  | `EDLTR`       | 632.312954249 |      8 |           0 |         2 |             2 | target    |

Each row ends with five more columns, the entry's first occurrence:

| `entry` | `input` | `record` | `identifier` | `start` | `end` |
| ------: | ------: | -------: | ------------ | ------: | ----: |
|       0 |       0 |        0 | P1           |       0 |     3 |
|       1 |       0 |        1 | P2           |       0 |     3 |
|       2 |       0 |        1 | P2           |       0 |     3 |
|       3 |       0 |        0 | P1           |       0 |     3 |
|       4 |       0 |        0 | P1           |       8 |    12 |
|       5 |       0 |        1 | P2           |       8 |    12 |
|       6 |       0 |        0 | P1           |       8 |    12 |
|       7 |       0 |        1 | P2           |       8 |    12 |
|       8 |       0 |        0 | P1           |       3 |     8 |
|       9 |       0 |        0 | P1           |       3 |     8 |

<sub>Shown as two tables for width. zpx writes one row per entry, all fourteen columns separated by tabs, under a first line that records the [definition](Definition-Files#every-table-records-its-definition) with the decoys and the identity policy the space used.</sub>

The rule and every digestion and modification option are those of [`zpx digest`](Digestion): `--missed`, `--length`, `--specificity`, `--mass`, `--fixed`, `--variable`. A [definition file](Definition-Files) gives them all at once: `zpx space two.fasta --definition peptides.json`.

## What a row holds

Each column is defined in the [Output reference](Output-Reference#space). Three properties matter most:

- **Distinct.** A peptidoform appears once however many proteins hold it: `TLDER` is one row with `records` 2. Two peptides that differ only in I and L, like `SIEK` and `SLEK`, stay two rows.
- **Ordered by mass.** Rows come by peptide mass, then targets before decoys, then residues, then modifications. An engine looking for a precursor mass reads a contiguous stretch.
- **A decoy carries its target's occurrences**, so a decoy match can be traced to the proteins it stands for.

With modifications, each form is its own entry with its own decoy:

```bash
zpx space example.fasta --digest trypsin --length 5: \
    --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 1
```

| `entry` | `role` | `peptidoform`       |        `mass` | `pair` | `collision` | `records` | `occurrences` | `sources` |
| ------: | ------ | ------------------- | ------------: | -----: | ----------: | --------: | ------------: | --------- |
|       4 | target | `QTMNLR`            | 761.385408166 |      6 |             |         1 |             1 | target    |
|       5 | target | `QTM[Oxidation]NLR` | 777.380322785 |      7 |             |         1 |             1 | target    |
|       6 | decoy  | `LNMTQR`            | 761.385408166 |      4 |           0 |         1 |             1 | target    |
|       7 | decoy  | `LNM[Oxidation]TQR` | 777.380322785 |      5 |           0 |         1 |             1 | target    |

Those are four of the ten rows, without their last five columns. The oxidation moves with its methionine into the decoy.

## Decoys and collisions

`--decoys enzyme-reverse`, the default, gives each distinct target one decoy: its residues reversed, with the residue on the enzyme's side of the bond kept in place. For trypsin that is the last residue, so `TLDER` becomes `EDLTR` and still ends in R, as every tryptic peptide does. A modification moves with its residue; one on a terminus stays on the terminus.

- It needs a rule whose cleavage residues sit on one side of the bond.
- `--decoys none` makes no decoys, for an engine that makes its own.

A reversed peptide is sometimes another real peptide: the decoy of `AGK` is `GAK`, which the second protein holds. zpx keeps such a decoy and sets `collision` to 1. Dropping it would leave a target without a decoy; flagging it lets the engine decide what to do.

`--identity` says what "equal" means in that comparison:

- `il`, the default, reads I as L, since the two have the same mass and a spectrometer cannot tell them apart.
- `exact` compares the residues as written.

Either way, entries themselves stay distinct by their residues as written.

## Count before you build

A search space can be very large, so `space` counts before it commits.

```bash
zpx space two.fasta --digest trypsin --length 3: --format plan
```

```text
records=2  residues=24  occurrences=6  skipped=0  peptidoforms=6
```

`plan` makes one counting pass and builds nothing. `count` does the whole build and adds what only the build knows: the distinct targets, their decoys, and the collisions.

```bash
zpx space two.fasta --digest trypsin --length 3: --format count
```

```text
records=2  residues=24  occurrences=6  skipped=0  peptidoforms=6  targets=5  decoys=5  collisions=2
```


## More inputs

As in [`zpx decoy`](Decoys#more-inputs), inputs have roles: targets, `--contaminants`, `--entrapment`, and `--decoy-input` for a database that already holds decoys, which needs `--decoys none`. The `sources` column says which roles hold each peptide, so a peptide found in both a target and a contaminant says so.

## Memory

The space is built in slices of peptide mass on scratch disk, in about 40 MB for a database of any size, with one stated exception ([Memory and disk](Memory-and-Disk#where-memory-can-exceed-the-constant)). A peptide longer than 65,534 residues fails the build; bound `--length` to avoid one.
