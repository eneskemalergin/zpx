# Modifications and masses

A mass spectrometer does not see a peptide's letters; it sees its mass. Chemistry changes that mass: sample preparation puts a group on every cysteine, methionine picks up oxygen, a kinase adds a phosphate. Each distinct way of placing modifications on one peptide is a **peptidoform**, and a search has to consider every one it allows. zpx enumerates them exactly and gives each its exact mass.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/peptidoforms-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/peptidoforms-light.png">
    <img alt="The peptide QTMNLR as eight slots: an N-terminal group, six residues, and a C-terminal group. Four variable modifications each fit one slot: Acetyl the N-terminus, Gln to pyro-Glu the Q, Phospho the T, Oxidation the M. With at most two per form there are eleven peptidoforms, from the unmodified peptide at 761.385408166 Da to forms with two modifications, each with its own mass." src="assets/peptidoforms-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> One peptide, four variable modifications, at most two per form: eleven peptidoforms. The peptide has a slot for each residue and one for each terminus, and a slot takes at most one modification. The rows are in the order zpx writes them.</sub></p>

[Declare a modification](#declare-a-modification) | [Fixed and variable](#fixed-and-variable) | [How many forms](#how-many-forms) | [Masses](#masses) | [Look modifications up](#look-modifications-up)

## Declare a modification

A modification is written as in ProForma 2.1: a term in brackets, `@`, and the positions it may take.

```text
[Oxidation]@M
[Phospho]@S,T,Y
[Acetyl]@Protein-N-term
```

**The term** names the change, in one of four ways:

| Term                   | Example          |
| ---------------------- | ---------------- |
| a Unimod name          | `Oxidation`      |
| a Unimod accession     | `UNIMOD:35`      |
| an elemental formula   | `Formula:C2H3NO` |
| a signed mass, daltons | `+57.021464`     |

**The positions** are residues and termini, separated by commas:

| Position           | Meaning                                           |
| ------------------ | ------------------------------------------------- |
| `M`                | every M                                           |
| `S,T,Y`            | every S, T, or Y                                  |
| `N-term`, `C-term` | the peptide's terminus                            |
| `N-term:Q`         | a Q at the peptide's start                        |
| `Protein-N-term`   | the terminus of a peptide that starts its protein |
| `Protein-N-term:M` | an M at the start of the protein                  |

Quote the whole declaration in a shell, since brackets and `>` mean something there: `'[Gln->pyro-Glu]@N-term:Q'`.

## Fixed and variable

- `--fixed MOD` puts the modification on every position it matches. It adds no forms, only mass.
- `--variable MOD` makes it optional at each position. Each choice is a separate form.
- `--max-variable N`, from 0 to 5, is the most variable modifications one form carries. It is required with `--variable`.

Each option repeats. This is the command behind Figure 1, on a file `peptide.fasta` whose one protein is `QTMNLR`, so that the peptide starts its protein:

```bash
zpx digest peptide.fasta --digest trypsin \
    --variable '[Oxidation]@M' --variable '[Phospho]@S,T,Y' \
    --variable '[Gln->pyro-Glu]@N-term:Q' --variable '[Acetyl]@Protein-N-term' \
    --max-variable 2 --format forms
```

| `record` | `identifier` | `start` | `end` | `missed` | `peptidoform`                      |        `mass` |
| -------: | ------------ | ------: | ----: | -------: | ---------------------------------- | ------------: |
|        0 | P1           |       0 |     6 |        0 | `QTMNLR`                           | 761.385408166 |
|        0 | P1           |       0 |     6 |        0 | `[Acetyl]-QTMNLR`                  | 803.395972849 |
|        0 | P1           |       0 |     6 |        0 | `[Acetyl]-Q[Gln->pyro-Glu]TMNLR`   | 786.369423749 |
|        0 | P1           |       0 |     6 |        0 | `[Acetyl]-QT[Phospho]MNLR`         | 883.362303736 |
|        0 | P1           |       0 |     6 |        0 | `[Acetyl]-QTM[Oxidation]NLR`       | 819.390887468 |
|        0 | P1           |       0 |     6 |        0 | `Q[Gln->pyro-Glu]TMNLR`            | 744.358859066 |
|        0 | P1           |       0 |     6 |        0 | `Q[Gln->pyro-Glu]T[Phospho]MNLR`   | 824.325189953 |
|        0 | P1           |       0 |     6 |        0 | `Q[Gln->pyro-Glu]TM[Oxidation]NLR` | 760.353773685 |
|        0 | P1           |       0 |     6 |        0 | `QT[Phospho]MNLR`                  | 841.351739053 |
|        0 | P1           |       0 |     6 |        0 | `QT[Phospho]M[Oxidation]NLR`       | 857.346653672 |
|        0 | P1           |       0 |     6 |        0 | `QTM[Oxidation]NLR`                | 777.380322785 |

Two rules decide what happens when modifications meet:

- **One per slot.** A residue or terminus takes at most one modification.
- **Variable replaces fixed.** A variable modification placed on a position a fixed one holds takes its place there. That is how a labeled sample is written: TMT fixed on every peptide N-terminus and K, with acetylation of the protein N-terminus as the alternative.

```bash
zpx digest example.fasta --digest trypsin --fixed '[TMT6plex]@K,N-term' \
    --variable '[Acetyl]@Protein-N-term' --max-variable 1 --format forms
```

| `record` | `identifier` | `start` | `end` | `missed` | `peptidoform`               |        `mass` |
| -------: | ------------ | ------: | ----: | -------: | --------------------------- | ------------: |
|        0 | P1           |       0 |     4 |        0 | `[TMT6plex]-MSGK[TMT6plex]` | 879.525369139 |
|        0 | P1           |       0 |     4 |        0 | `[Acetyl]-MSGK[TMT6plex]`   | 692.373001702 |

Those are the first two rows: the protein's first peptide, with TMT on its N-terminus or with acetyl in its place.

**A cap on one modification.** A variable declaration may end in `^N`, from 1 to 5, the most of that modification one form carries: `'[Phospho]@S,T,Y^1'` allows one phosphate per form however large `--max-variable` is.

**Strict sites.** Unimod records where each modification is known to occur. `--strict-sites` refuses a Unimod modification on a position none of its recorded sites covers, which catches a mistyped residue before a long run.

## How many forms

Variable modifications multiply forms, so count before you write. `--format count` reports the forms without building any of them:

```bash
zpx digest example.fasta --digest trypsin --variable '[Phospho]@S,T,Y' --max-variable 3 --format count
```

```text
records=1  residues=31  sites=4  occurrences=5  skipped=0  peptidoforms=10  modifiable=5  most_forms=2
```

- `peptidoforms`: every form of every occurrence.
- `modifiable`: the occurrences a variable modification can take at all.
- `most_forms`: the most forms any one occurrence has.

On the human proteome, tryptic with 2 missed cleavages and lengths 7 to 50, oxidation of M and phosphorylation of S, T, and Y give 11.7 million forms at one modification per form, 83 million at three, and 346 million at five.

> [!NOTE]
> A peptide holding B, J, X, or Z has no mass, so it has no peptidoforms. It is left out and counted as `skipped`; with `--ambiguity reject`, its whole record is left out and counted as `rejected`.

## Masses

Masses are neutral and monoisotopic, in daltons, written with nine decimals.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/mass-sum-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/mass-sum-light.png">
    <img alt="The mass of QTM[Oxidation]NLR as a sum: the residues Q, T, M, N, L, and R, one water of 18.010564683, and Oxidation of 15.994914619 on the M, giving 777.380322785 daltons." src="assets/mass-sum-light.png" width="720">
  </picture>
</p>
<p align="center"><sub><b>Figure 2.</b> A mass is a sum: each residue, one water for the peptide's two ends, and each modification. Each term is a whole number of nanodaltons, so the total does not depend on the order it is added in.</sub></p>

- Every mass is a whole number of nanodaltons inside zpx, so equal peptides always have equal masses, and a peptide at the edge of a mass window is always on the same side of it.
- Residue and modification masses are summed from elemental compositions, using the AME2020 atomic masses. A peptide's mass is its residues, its modifications, and one water.
- `--mass MIN:MAX` bounds the peptidoform's mass, modifications included, when the output is `forms`.

The plain `tsv` and `fasta` formats write peptides, not peptidoforms. They accept fixed modifications on residues, and only together with `--mass`, whose masses those modifications shift. Anything else needs `forms` or `count`.

## Look modifications up

`zpx mods` reads the Unimod table compiled into zpx, the snapshot of 2026-02-17.

**Explain one.** A bare term, or a whole declaration:

```bash
zpx mods --explain '[Phospho]@S,T,Y^2'
```

```text
term: Phospho
accession: 21
name: Phospho
delta: 79.966330887
unimod_delta: 79.966331
formula: HO3P
unimod_sites: E,R,K,H,C,D,Y,T,S
positions: S,T,Y
cap: 2
within_unimod_sites: true
```

`delta` is the mass zpx uses, summed from the formula; `unimod_delta` is the value Unimod prints.

**Find one by mass.** An open search reports a mass shift; `--mass` lists the records that explain it, closest first:

```bash
zpx mods --mass 79.966 --tolerance 0.01
```

|      `error` |      `delta` | `accessions` | `names` |
| -----------: | -----------: | -----------: | ------- |
|  0.000330887 | 79.966330887 |           21 | Phospho |
| -0.009184969 | 79.956815031 |           40 | Sulfo   |

`--combinations 2` also tries every pair of records whose masses sum to the shift.

**List them all.** `zpx mods --list` writes every record: accession, name, delta, Unimod's own delta, formula, and sites.
