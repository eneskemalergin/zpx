# Modifications and masses

A mass spectrometer does not see a peptide's letters; it sees its mass. Chemistry changes that mass: sample preparation often puts a group on cysteine, methionine can pick up oxygen, and a kinase adds a phosphate. Each distinct way of placing modifications on one peptide is a **peptidoform**. zpx lists the peptidoforms the declarations allow, each with its mass to nine decimals; a peptide holding B, J, X, or Z has no mass, so it gets none ([Digestion](Digestion#ambiguity-codes)).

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

A modification is written as a ProForma 2.1 global modification without its angle brackets: a term in brackets, `@`, and the positions where it may go in every peptide. `[Oxidation]@M` names every M; whether a given M carries it is set by `--fixed` or `--variable`, below. ProForma is the peptidoform notation that [References](References) names.

```text
[Oxidation]@M
[Phospho]@S,T,Y
[Acetyl]@Protein-N-term
```

zpx refuses the brackets that ProForma puts around a global modification. The examples cut with `--digest trypsin`, a profile from [Enzyme rules](Enzyme-Rules); `zpx rules --list` lists the profiles. Here the input is the protein `QTMNLR`, so the peptide both starts and ends its protein:

<!-- file: peptide.fasta -->
```text
>P1
QTMNLR
```

```console
$ zpx digest peptide.fasta --digest trypsin --variable '<[Oxidation]@M>' --max-variable 1 --format forms; echo $?
zpx: --variable <[Oxidation]@M>: settings error: expected [TERM]@POSITIONS, such as [Oxidation]@M [settings.modification]
2
```

**The term** names the change, in one of four ways. The first two use Unimod, a public table of protein modifications that zpx compiles in ([References](References)):

| Term                   | Example          |
| ---------------------- | ---------------- |
| a Unimod name          | `Oxidation`      |
| a Unimod accession     | `UNIMOD:35`      |
| an elemental formula   | `Formula:C2H3NO` |
| a signed mass, daltons | `+57.021464`     |

A signed mass is taken as written, not summed from a composition. `--explain` gives its delta, the mass change the modification adds in daltons, exactly as typed, with no formula and no Unimod record:

```console
$ zpx mods --explain '[+57.021464]@K'
term: +57.021464
delta: 57.021464000
positions: K
```

Every term's delta, whatever its kind, is within 288,230,376 Da of zero, so no sum of a peptidoform's modifications overflows.

**The positions** are residues and termini, separated by commas:

| Position           | Meaning                                           |
| ------------------ | ------------------------------------------------- |
| `M`                | every M                                           |
| `S,T,Y`            | every S, T, or Y                                  |
| `N-term`, `C-term` | the peptide's terminus                            |
| `N-term:Q`         | a Q at the peptide's start                        |
| `Protein-N-term`   | the terminus of a peptide that starts its protein |
| `Protein-N-term:M` | an M at the start of the protein                  |
| `Protein-C-term`   | the terminus of a peptide that ends its protein   |

`Protein-N-term` and `Protein-C-term` are zpx's own: ProForma 2.1 global modifications take only `N-term` and `C-term`. `Protein-C-term` reaches only the peptides that end the protein, not the ones cut inside it. With no missed cleavages, `example.fasta` has one such peptide, `ADLTR`:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```console
$ zpx digest example.fasta --digest trypsin --variable '[Amidated]@Protein-C-term' --max-variable 1 --format forms | sed 1d | column -t -s $'\t' | tail -n 2
0       P1          26     31   0       ADLTR             574.307474947
0       P1          26     31   0       ADLTR-[Amidated]  573.323459364
```

`N-term:Q` finds a Q at the start of any peptide, and `Protein-N-term:Q` reaches only a Q at the start of the protein. The Q that starts `QTMNLR` is at the start of a peptide but not of the protein:

```console
$ zpx digest example.fasta --digest trypsin --variable '[Oxidation]@N-term:Q' --max-variable 1 --format count | tr '\t' '\n' | grep modifiable
modifiable=1
$ zpx digest example.fasta --digest trypsin --variable '[Oxidation]@Protein-N-term:Q' --max-variable 1 --format count | tr '\t' '\n' | grep modifiable
modifiable=0
```

Quote the whole declaration in a shell, since brackets and `>` mean something there: `'[Gln->pyro-Glu]@N-term:Q'`. `Gln->pyro-Glu` is a Unimod change, its listed site is `N-term:Q`, and its delta is -17.026549 daltons.

## Fixed and variable

- `--fixed MOD` puts the modification on every position it matches. It adds no forms, only mass.
- `--variable MOD` makes it optional at each position. Each choice is a separate form.
- `--max-variable N`, from 0 to 12, is the most variable modifications one form carries. It is required with `--variable` and refused without one.

`--fixed` and `--variable` can repeat; the other options are refused when given twice. The command behind Figure 1 is below, on `peptide.fasta`. The `forms` table starts with a `#` line: the whole digestion settings as a zpx.definition.v3 document. `sed 1d` leaves that line out, and `column` aligns the columns. Saved without the `#`, that line is a definition file that gives the same peptides ([Definition files](Definition-Files#the-tables-record-their-definition)).

```console
$ zpx digest peptide.fasta --digest trypsin \
    --variable '[Oxidation]@M' --variable '[Phospho]@S,T,Y' \
    --variable '[Gln->pyro-Glu]@N-term:Q' --variable '[Acetyl]@Protein-N-term' \
    --max-variable 2 --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform                       mass
0       P1          0      6    0       QTMNLR                            761.385408166
0       P1          0      6    0       [Acetyl]-QTMNLR                   803.395972849
0       P1          0      6    0       [Acetyl]-Q[Gln->pyro-Glu]TMNLR    786.369423749
0       P1          0      6    0       [Acetyl]-QT[Phospho]MNLR          883.362303736
0       P1          0      6    0       [Acetyl]-QTM[Oxidation]NLR        819.390887468
0       P1          0      6    0       Q[Gln->pyro-Glu]TMNLR             744.358859066
0       P1          0      6    0       Q[Gln->pyro-Glu]T[Phospho]MNLR    824.325189953
0       P1          0      6    0       Q[Gln->pyro-Glu]TM[Oxidation]NLR  760.353773685
0       P1          0      6    0       QT[Phospho]MNLR                   841.351739053
0       P1          0      6    0       QT[Phospho]M[Oxidation]NLR        857.346653672
0       P1          0      6    0       QTM[Oxidation]NLR                 777.380322785
```

The rows are sorted by the positions of their modifications: a form comes before any form whose modifications start later, and before the forms that extend it. Forms that place different modifications on one position follow the order those modifications were declared in. Moving declarations that place modifications on different positions does not change the rows.

On a peptide with a mass, zpx places every combination that the declarations and `--max-variable` allow, and it applies no chemistry check. `[Acetyl]-Q[Gln->pyro-Glu]TMNLR` is in the list because Acetyl takes the N-terminal group and `Gln->pyro-Glu` takes the Q, two different positions. Two declarations that both take the N-terminal group never combine: Acetyl at `Protein-N-term` and Oxidation at `N-term` give no form with both.

Two rules decide what happens when modifications meet:

- **One per slot.** A residue or terminus takes at most one modification. Two variable modifications on one M never combine: the forms are `QTMNLR`, `QTM[Oxidation]NLR`, and `QTM[Phospho]NLR`. Two fixed modifications on one position are refused.
- **Variable replaces fixed.** A variable modification placed on a position a fixed one holds takes its place there. With TMT fixed on every peptide N-terminus and on K, a variable acetyl on the protein N-terminus takes the place of the TMT there:

```console
$ zpx digest example.fasta --digest trypsin --fixed '[TMT6plex]@K,N-term' \
    --variable '[Acetyl]@Protein-N-term' --max-variable 1 --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform                       mass
0       P1          0      4    0       [TMT6plex]-MSGK[TMT6plex]         879.525369139
0       P1          0      4    0       [Acetyl]-MSGK[TMT6plex]           692.373001702
0       P1          4      15   0       [TMT6plex]-LDECRPAEYVK[TMT6plex]  1779.959501147
0       P1          15     21   0       [TMT6plex]-QTMNLR                 990.548340286
0       P1          21     26   0       [TMT6plex]-GWSFK[TMT6plex]        1081.632610913
0       P1          26     31   0       [TMT6plex]-ADLTR                  803.470407067
```

The protein's first peptide, `MSGK`, appears twice: with TMT on both ends, and with acetyl in place of its N-terminal TMT.

**A cap on one modification.** A variable declaration may end in `^N`, from 1 to 12, the most of that modification one form carries. zpx's cap is not ProForma's: in ProForma 2.1, a `^N` before a `?` says how many times an unlocalised modification, one whose position is not known, occurs, as in `[Phospho]^2?` ([References](References)); zpx refuses that form. `sty.fasta` holds one peptide, `STSYK`, with four residues a phosphate can take:

<!-- file: sty.fasta -->
```text
>P3 four sites
STSYK
```

```console
$ zpx digest sty.fasta --digest trypsin --variable '[Phospho]@S,T,Y^1' --max-variable 5 --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform     mass
0       P3          0      5    0       STSYK           584.280591494
0       P3          0      5    0       S[Phospho]TSYK  664.246922381
0       P3          0      5    0       ST[Phospho]SYK  664.246922381
0       P3          0      5    0       STS[Phospho]YK  664.246922381
0       P3          0      5    0       STSY[Phospho]K  664.246922381
```

Without the cap, the same declaration with `--max-variable 3` gives 15 forms:

```console
$ zpx digest sty.fasta --digest trypsin --variable '[Phospho]@S,T,Y' --max-variable 3 --format count | tr '\t' '\n' | grep peptidoforms
peptidoforms=15
```

**Strict sites.** Unimod lists the residues and termini each modification is known to occur on. `--strict-sites` refuses a Unimod modification when any of its declared positions is one none of its listed sites covers, even if another declared position is listed: `[Oxidation]@M,A` is refused because A is not a listed site, although M is. A formula or a signed mass has no Unimod record, so it is not checked.

```console
$ zpx digest peptide.fasta --digest trypsin --variable '[Oxidation]@M,A' --max-variable 1 --strict-sites --format forms; echo $?
zpx: --variable [Oxidation]@M,A: settings error: Unimod lists no such site for it, and --strict-sites is on [settings.outside-sites]
2
```

```console
$ zpx digest peptide.fasta --digest trypsin --variable '[Oxidation]@A' --max-variable 1 --strict-sites --format forms; echo $?
zpx: --variable [Oxidation]@A: settings error: Unimod lists no such site for it, and --strict-sites is on [settings.outside-sites]
2
```

## How many forms

Variable modifications multiply forms, so count before you write. `--format count` reports the forms without building any of them:

```console
$ zpx digest example.fasta --digest trypsin --variable '[Phospho]@S,T,Y' --max-variable 3 --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=5
skipped=0
peptidoforms=10
modifiable=5
most_forms=2
```

`sites` counts the cleavage sites inside the proteins, the bonds the rule cuts that are not at a protein end. `occurrences` counts the spans, except those counted in `skipped`, each a peptide's place in its protein, `[start, end)` ([Digestion](Digestion#coordinates)). `skipped` appears with `--mass`, with a variable modification, or with a fixed modification that is not on residues anywhere, such as one on a terminus. `rejected` appears with `--ambiguity reject`, as 0 when nothing is rejected. A variable modification, or a fixed one on a terminus, also adds the three form fields:

- `peptidoforms`: every form of every occurrence.
- `modifiable`: the occurrences a variable modification can take at all.
- `most_forms`: the most forms any one occurrence has.

On the human reference proteome, UniProt UP000005640 in release 2026_03 ([References](References)), tryptic with [2 missed cleavages](Digestion#missed-cleavages-and-length) and lengths 7 to 50, oxidation of M and phosphorylation of S, T, and Y give 11.7 million forms at one modification per form, 83 million at three, and 346 million at five. The input is `human.fasta`, the whole proteome, which the repository does not hold:

<!-- run: skip needs the whole human reference proteome, which is not in the repository -->
```console
$ zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 --variable '[Oxidation]@M' --variable '[Phospho]@S,T,Y' --max-variable 1 --format count | tr '\t' '\n' | grep peptidoforms
peptidoforms=11707426
$ zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 --variable '[Oxidation]@M' --variable '[Phospho]@S,T,Y' --max-variable 3 --format count | tr '\t' '\n' | grep peptidoforms
peptidoforms=83078596
$ zpx digest human.fasta --digest trypsin --missed 2 --length 7:50 --variable '[Oxidation]@M' --variable '[Phospho]@S,T,Y' --max-variable 5 --format count | tr '\t' '\n' | grep peptidoforms
peptidoforms=346227297
```

> [!NOTE]
> A peptide holding B, J, X, or Z has no mass. With a variable modification or `--mass`, it has no peptidoforms, and `count` counts it as `skipped`. With no variable modification and no `--mass`, `count` counts it as an occurrence and writes no `skipped` field, while `--format forms` leaves it out; [Digestion](Digestion#ambiguity-codes) explains the codes. With `--ambiguity reject`, the whole record is left out and counted as `rejected`.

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

- Residue and modification masses are summed from elemental compositions, in picodaltons, with the element masses of the AME2020 atomic mass evaluation ([References](References)), and rounded once to nanodaltons. A peptide's mass is its residues, its modifications, and one water. A signed mass is the exception: its delta is taken as written.
- A mass bound is compared exactly, because each mass is a whole number of nanodaltons. `--mass` with the same value on both sides keeps the one peptidoform of that mass:

```console
$ zpx digest peptide.fasta --digest trypsin --variable '[Oxidation]@M' --max-variable 1 --mass 777.380322785:777.380322785 --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform        mass
0       P1          0      6    0       QTM[Oxidation]NLR  777.380322785
```

- `digest --mass MIN:MAX` keeps the rows whose mass is in the range, bounds included. In `forms` the mass is the peptidoform's, modifications included. In `tsv` and `fasta` it is the peptide's, with its fixed modifications.

The plain `tsv` and `fasta` formats write peptides, not peptidoforms. They take fixed modifications on residues, and only with `--mass`, which then compares the shifted masses. A fixed modification without `--mass` is refused, and so is a variable or terminal modification, which needs `forms` or `count`:

```console
$ zpx digest peptide.fasta --digest trypsin --fixed '[Oxidation]@M' --mass 770:780 --format tsv | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          0      6    0       QTMNLR
$ zpx digest peptide.fasta --digest trypsin --fixed '[Oxidation]@M' --format tsv; echo $?
zpx: settings error: a fixed modification changes span output only with --mass [settings.needs-mass]
2
```

## Look modifications up

`zpx mods` reads the Unimod table compiled into zpx, the snapshot of 2026-02-17.

**Explain one.** A bare term, or a whole declaration:

```console
$ zpx mods --explain '[Phospho]@S,T,Y^2'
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

`delta` is the mass zpx uses, summed from the formula; `unimod_delta` is the value Unimod prints. `within_unimod_sites` says whether Unimod's sites cover every position the declaration names.

**Find one by mass.** An open search reports a mass shift; `--mass` lists the records within `--tolerance` of it, closest first. `error` is the record's delta minus the mass given, so a positive error means the record is heavier:

```console
$ zpx mods --mass 79.966 --tolerance 0.01 | column -t -s $'\t'
error         delta         accessions  names
0.000330887   79.966330887  21          Phospho
-0.009184969  79.956815031  40          Sulfo
```

`--combinations 2` also adds every pair of records whose summed deltas lie within the tolerance of the mass. A pair's accessions and names are joined with `+`, and a pair may hold one record twice:

```console
$ zpx mods --mass 79.966 --tolerance 0.01 --combinations 2 | head -n 4 | column -t -s $'\t'
error        delta         accessions  names
0.000294186  79.966294186  30+1140     Cation:Na+Lys->Trp
0.000330887  79.966330887  10+1989     Met->Hse+monomethylphosphothione
0.000330887  79.966330887  21          Phospho
```

A search for 31.989829 with a tolerance of 0.00001 finds the oxidation doubled, `Oxidation+Oxidation`, at 31.989829238 daltons:

```console
$ zpx mods --mass 31.989829 --tolerance 0.00001 --combinations 2 | grep -F Oxidation+Oxidation | column -t -s $'\t'
0.000000238  31.989829238  35+35  Oxidation+Oxidation
```

**List them all.** `zpx mods --list` writes a header line, then one row for every record compiled in, with the columns accession, name, delta, unimod_delta, formula, and unimod_sites. Its first rows:

```console
$ zpx mods --list | head -n 3 | column -t -s $'\t'
accession  name      delta         unimod_delta  formula  unimod_sites
1          Acetyl    42.010564683  42.010565     H2C2O    T,Protein-N-term,S,C,N-term,K,Y,H,R
2          Amidated  -0.984015583  -0.984016     HNO-1    C-term,Protein-C-term
```

`unimod_sites` writes Unimod's sites in declaration form, so `C-term:G` is a G at the peptide's C-terminus, as `N-term:Q` is a Q at its N-terminus. `[Oxidation]@C-term:G` is accepted, and it places the modification on a peptide that ends in G.
