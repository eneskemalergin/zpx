# The search space

`zpx space` builds the target-decoy search space an engine indexes: the distinct peptides the settings allow, each with its mass, the proteins it could have come from, and, by default, a decoy to measure errors with. It writes that list as a table of its own, or as a file, built from one set definition; [Definition files](Definition-Files) explains the settings a set definition holds.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/search-space-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/search-space-light.png">
    <img alt="Two proteins of twelve residues, each cut by trypsin into three peptides. Both hold the peptide TLDER. Their search space has ten entries in order of mass: five distinct targets, each joined by a bracket to its own decoy. The decoys of AGK and GAK are GAK and AGK, each of which equals a target and is flagged. TLDER appears once and is marked as held by two proteins." src="assets/search-space-light.png" width="760">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> Two proteins and their search space. Across both proteins, six peptide occurrences become five distinct targets, because both hold <code>TLDER</code>. Each target gets one decoy, joined to it by a bracket. Two decoys happen to equal a target: they are kept and flagged, so every target still has its decoy.</sub></p>

[Build one](#build-one) | [What a row holds](#what-a-row-holds) | [Decoys and collisions](#decoys-and-collisions) | [Count before you build](#count-before-you-build) | [More inputs](#more-inputs) | [Save it as a file](#save-it-as-a-file) | [Memory](#memory)

## Build one

Save the two proteins of Figure 1 as `two.fasta`:

<!-- file: two.fasta -->
```text
>P1 first protein
AGKTLDERSIEK
>P2 second protein
GAKTLDERSLEK
```

`--length 3:` keeps peptides of at least three residues, and an empty maximum is no bound. Without `--length` the peptides are those of `--length 1:`, as for [`digest`](Digestion). The table has fourteen columns separated by tabs, one row per entry. It is shown in two parts for width. `sed 1d` drops the definition line that comes first, and `column` aligns the columns. `pair` is the entry of the row's partner, a target's decoy or a decoy's target, and `collision` is 1 for a decoy whose residues match a target's under `--identity` ([Decoys and collisions](#decoys-and-collisions)); [Output reference](Output-Reference#space) defines every column. The first part is the first nine columns:

```console
$ zpx space two.fasta --digest trypsin --length 3: | cut -f 1-9 | sed 1d | column -t -s $'\t'
entry  role    peptidoform  mass           pair  collision  records  occurrences  sources
0      target  AGK          274.164105196  3                1        1            target
1      target  GAK          274.164105196  2                1        1            target
2      decoy   AGK          274.164105196  1     1          1        1            target
3      decoy   GAK          274.164105196  0     1          1        1            target
4      target  SIEK         475.264213155  6                1        1            target
5      target  SLEK         475.264213155  7                1        1            target
6      decoy   EISK         475.264213155  4     0          1        1            target
7      decoy   ELSK         475.264213155  5     0          1        1            target
8      target  TLDER        632.312954249  9                2        2            target
9      decoy   EDLTR        632.312954249  8     0          2        2            target
```

The second part is the entry number and the five columns of its first occurrence:

```console
$ zpx space two.fasta --digest trypsin --length 3: | cut -f 1,10-14 | sed 1d | column -t -s $'\t'
entry  input  record  identifier  start  end
0      0      0       P1          0      3
1      0      1       P2          0      3
2      0      1       P2          0      3
3      0      0       P1          0      3
4      0      0       P1          8      12
5      0      1       P2          8      12
6      0      0       P1          8      12
7      0      1       P2          8      12
8      0      0       P1          3      8
9      0      0       P1          3      8
```

The first line is a `#` followed by the set definition as JSON. Its last fields give the decoy method and the identity policy the space used:

```console
$ zpx space two.fasta --digest trypsin --length 3: | head -n 1 | grep -o '"decoys".*'
"decoys":{"method":"enzyme-reverse","collisions":"flag"},"identity":"il"}
```

[Definition files](Definition-Files#the-tables-record-their-definition) explains that line. The rule and the digestion and modification options are those of `zpx digest`: [Digestion](Digestion) explains them, and the [cheat sheet](Command-Cheat-Sheet#space) gives the command line. A [definition file](Definition-Files) holds the rule and the modifications in one file, and the command takes it in place of them:

<!-- file: peptides.json -->
```json
{
  "schema": "zpx.definition.v3",
  "rule": "trypsin",
  "missed": 0,
  "length": { "min": 3, "max": null }
}
```

```console
$ zpx space two.fasta --definition peptides.json --format count | tr '\t' '\n'
records=2
residues=24
occurrences=6
skipped=0
peptidoforms=6
targets=5
decoys=5
collisions=2
```

## What a row holds

Each column is defined in the [Output reference](Output-Reference#space). Three properties matter most:

- **Distinct.** A [peptidoform](Modifications-and-Masses), a peptide with its modifications, appears once however many proteins hold it: `TLDER` is one row, with `records` 2, the number of proteins that hold it. `SIEK` and `SLEK`, which differ only in I and L, stay two rows.
- **Ordered by a mass key.** Rows come by a key: the residue masses, the fixed modifications placed on residues, and water. The key leaves out the variable modifications and any fixed modification placed on a terminus, such as `N-term`, `C-term`, `Protein-N-term`, or `N-term:A`. Then targets come before decoys. Then residues compare letter by letter, with I read as L under either `--identity` (`GGK` before `NK`, which have the same mass, and `KIAK` before `IKAK`; a pair that still ties, such as `SIEK` and `SLEK`, comes I first), and variable modifications decide by position: `MAMK`, then `M[Oxidation]AMK`, then `MAM[Oxidation]K`. The `mass` column includes every modification, so it can fall down the table: in the example below, entries 4 to 7 read 761.385, 777.380, 761.385, 777.380.
- **A decoy carries its target's occurrences,** so a decoy match can be traced to the proteins it stands for.

A fixed modification on a terminus is in the `mass` column but not in the key. With `[Acetyl]@N-term:A`, `A[Acetyl]AAK` (401.227) comes before `GGGGK` (374.191), though `AAAK` is the lighter base peptide. `terminal.fasta` holds `AAAK` and `GGGGK`:

<!-- file: terminal.fasta -->
```text
>P1
AAAK
>P2
GGGGK
```

```console
$ zpx space terminal.fasta --digest trypsin --length 3: --fixed '[Acetyl]@N-term:A' --decoys none | sed 1d | cut -f 3,4 | column -t -s $'\t'
peptidoform   mass
A[Acetyl]AAK  401.227433726
GGGGK         374.191382570
```

With modifications, each form is its own entry with its own decoy. `example.fasta` holds one protein:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```console
$ zpx space example.fasta --digest trypsin --length 5: --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 1 | cut -f 1-9 | sed 1d | column -t -s $'\t'
entry  role    peptidoform                   mass            pair  collision  records  occurrences  sources
0      target  ADLTR                         574.307474947   1                1        1            target
1      decoy   TLDAR                         574.307474947   0     0          1        1            target
2      target  GWSFK                         623.306746673   3                1        1            target
3      decoy   FSWGK                         623.306746673   2     0          1        1            target
4      target  QTMNLR                        761.385408166   6                1        1            target
5      target  QTM[Oxidation]NLR             777.380322785   7                1        1            target
6      decoy   LNMTQR                        761.385408166   4     0          1        1            target
7      decoy   LNM[Oxidation]TQR             777.380322785   5     0          1        1            target
8      target  LDEC[Carbamidomethyl]RPAEYVK  1378.655100626  9                1        1            target
9      decoy   VYEAPRC[Carbamidomethyl]EDLK  1378.655100626  8     0          1        1            target
```

`QTMNLR` (entry 4) and its oxidized form `QTM[Oxidation]NLR` (entry 5) each have a decoy. The oxidation moves with its methionine into the decoy, `LNM[Oxidation]TQR`, and the `mass` of each form includes its modification.

## Decoys and collisions

`--decoys enzyme-reverse`, the default, gives each distinct target peptidoform one decoy: its residues reversed, with the cleavage-side residue kept in place. For trypsin that is the C-terminal residue, so `TLDER` becomes `EDLTR`, which keeps its R at the end. A modification moves with its residue, and one on a terminus stays on the terminus.

The default needs a rule with one cleavage side: each of its patterns reaches further on the same side of the bond, where its cut residue lies. Trypsin's cut residues all lie before the bond. `formic-acid`, which cuts both after and before D, B, and X, is refused, and so is `hydroxylamine`, whose N\|G pattern reaches one residue each way (rules are listed on [Enzyme rules](Enzyme-Rules)):

```console
$ zpx space two.fasta --digest formic-acid --format count; echo $?
zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]
2
```

`--decoys none` makes no decoys: the table has no decoy rows, and `pair` and `collision` are empty.

A reversed peptide is sometimes another real peptide. The decoy of `AGK` is `GAK`, which the second protein holds. zpx keeps that decoy and sets its `collision` to 1, so every target still has its own decoy.

`--identity` says what "equal" means when a decoy is compared with the targets. A collision compares residues only, never modifications.

- `il`, the default, reads I as L.
- `exact` compares the residues as written.

Either policy keeps two targets with different residues as two entries, as `SIEK` and `SLEK` are above. Take the targets `LIK` and `LLK`, whose decoys are `ILK` and `LLK`:

<!-- file: il.fasta -->
```text
>P1
LIK
>P2
LLK
```

```console
$ zpx space il.fasta --cut-after K | sed 1d | cut -f 1-9 | column -t -s $'\t'
entry  role    peptidoform  mass           pair  collision  records  occurrences  sources
0      target  LIK          372.273655642  2                1        1            target
1      target  LLK          372.273655642  3                1        1            target
2      decoy   ILK          372.273655642  0     1          1        1            target
3      decoy   LLK          372.273655642  1     1          1        1            target
```

Under `il` the comparison reads `I` as `L`, so `ILK`, `LIK`, and `LLK` all read as `LLK`. The decoys `ILK` and `LLK` are both flagged, though `LIK` and `LLK` stay two entries. Under `exact` only the decoy `LLK` is flagged:

```console
$ zpx space il.fasta --cut-after K --identity exact --format count | tr '\t' '\n'
records=2
residues=6
occurrences=2
skipped=0
peptidoforms=2
targets=2
decoys=2
collisions=1
```

Under `il` a fixed modification has to leave I and L weighing the same. One on L alone is refused, and one on both is accepted:

```console
$ zpx space two.fasta --digest trypsin --length 3: --fixed '[Methyl]@L' --format count; echo $?
zpx: settings error: I and L weigh differently after the fixed modifications [settings.il-mass]
2
$ zpx space two.fasta --digest trypsin --length 3: --fixed '[Methyl]@I,L' --format count > /dev/null; echo $?
0
```

## Count before you build

A search space can be large. `plan` counts it in one pass before any entry is built; for a larger database it still stages the proteins on scratch disk:

```console
$ zpx space two.fasta --digest trypsin --length 3: --format plan | tr '\t' '\n'
records=2
residues=24
occurrences=6
skipped=0
peptidoforms=6
```

`plan` counts within the build's limit too: a peptide longer than 65,534 residues is left out of it, as it is of the build ([Limits](Limits)). `occurrences` counts the places where a peptide occurs in the proteins, with a form in the `--mass` bounds when one is given, and `peptidoforms` counts their forms before distinct ones are merged ([Output reference](Output-Reference#space)). With `--mass 0:400`, the same two proteins give `occurrences=2`: AGK and GAK, since the other peptides weigh more. `count` runs the whole build and adds the targets, the decoys, and the collisions:

```console
$ zpx space two.fasta --digest trypsin --length 3: --format count | tr '\t' '\n'
records=2
residues=24
occurrences=6
skipped=0
peptidoforms=6
targets=5
decoys=5
collisions=2
```

In these count lines `records` counts the proteins read, not the entries. Six peptidoforms make five targets, because `TLDER` is in both proteins.

## More inputs

As in [`zpx decoy`](Decoys#more-inputs), inputs have roles: targets, `--contaminants`, `--entrapment`, and `--decoy-input`, a database that already holds decoys. `--decoy-input` needs `--decoys none`:

```console
$ zpx space two.fasta --decoy-input contaminants.fasta --digest trypsin --length 3: --format count; echo $?
zpx: usage error: --decoy-input needs --decoys none [usage.not-applicable]
2
```

The `sources` column lists the roles that hold each peptide, separated by commas. Here is a contaminant that holds two of the peptides:

<!-- file: contaminants.fasta -->
```text
>CONT1 keratin fragment
SIEKTLDER
```

```console
$ zpx space two.fasta --contaminants contaminants.fasta --digest trypsin --length 3: | cut -f 3,7,9 | sed 1d | column -t -s $'\t'
peptidoform  records  sources
AGK          1        target
GAK          1        target
AGK          1        target
GAK          1        target
SIEK         2        target,contaminant
SLEK         1        target
EISK         2        target,contaminant
ELSK         1        target
TLDER        3        target,contaminant
EDLTR        3        target,contaminant
```

### What each input holds

With two inputs or more, `--format count` and `--format mzpithos` also say how many distinct peptides each input holds, and how many it alone holds:

```console
$ zpx space two.fasta --contaminants contaminants.fasta --digest trypsin --length 3: --format count | sed 1d
input=0	role=target	peptides=4	only=2	path=two.fasta
input=1	role=contaminant	peptides=2	only=0	path=contaminants.fasta
role=target	peptides=4	only=2
role=contaminant	peptides=2	only=0
```

The contaminant holds two peptides, `SIEK` and `TLDER`, and neither is its own: both proteins hold `TLDER`, and `SIEK` is in the first. `two.fasta` holds five peptides as written and four here, because `SIEK` and `SLEK` differ only in I and L, which weigh the same. `--identity il`, the default, counts such spellings as one peptide, and `--identity exact` keeps them apart.

- **Entrapment:** a peptide that entrapment shares with a target or a contaminant can be a correct match, so it is no false discovery. `only` on the `role=entrapment` line is the number that can be counted.
- **A non-canonical catalog** beside the canonical proteome: `only` on its line is how many of its peptides no canonical protein holds ([an example](HLA-Spaces#a-non-canonical-catalog)).
- An input holds a peptide when the peptide is in the space and occurs in it. Peptides, not peptidoforms, are counted, so a peptide with many modified forms counts once.
- Decoy inputs are compared with each other, and the target side with itself.
- The counts are of all lengths together. For one length, build it alone, as with `--length 9:9`.

## Save it as a file

A search that runs many times on one space should not build it each time. `--format mzpithos` writes the space into one file of kind `zpx.space`, in the [mzPithos](https://github.com/Zenteomics/mzPithos) format, and `--output` names it. Standard output gets the `--format count` line with the file's identity added:

```console
$ zpx space two.fasta --digest trypsin --length 3: --format mzpithos --output two.mzpithos; echo $?
records=2	residues=24	occurrences=6	skipped=0	peptidoforms=6	targets=5	decoys=5	collisions=2	identity=40d2886315fe91fe
0
$ wc -c < two.mzpithos
175824
```

The file holds peptides, not peptidoforms: each distinct peptide with its mass, the protein ends its occurrences take, whether its decoy collides, the roles that hold it, its missed cleavages, how many of its residues each variable modification may take, and every occurrence; the proteins with their identifiers and descriptions; each input's role, size, and XXH3-64 hash; the counts of `--format count`; and the set definition. Decoys and modified forms are worked out from the definition when the file is read, so its rows do not grow with the forms. What the forms add is their count by mass in at most 16,384 bins, which lets a reader split the space into parts of equal work without reading the rows; the bins are most of this small file, 170,816 of its bytes. With `--variable '[Phospho]@S,T' --max-variable 2`, the same two proteins give 8 targets instead of 5, and 215,376 bytes: the phosphorylated forms span more mass, 13,058 bins against 10,675, and each peptide takes one more byte, which counts its S and T. The zpx library maps the file read-only, so processes that read one file share one copy of it. [Output reference](Output-Reference#space) lists its sections.

Inputs are named by their bytes, not their paths, so the same proteins and settings give the same file from a path or from standard input:

```console
$ zpx space - --digest trypsin --length 3: --format mzpithos --output again.mzpithos < two.fasta
records=2	residues=24	occurrences=6	skipped=0	peptidoforms=6	targets=5	decoys=5	collisions=2	identity=40d2886315fe91fe
$ cmp two.mzpithos again.mzpithos; echo $?
0
```

The file is written under a temporary name in the directory of `--output` and replaces the path only when the build succeeds, so a failed build leaves the path as it was. Its header is written last, so `--output` must name a regular file or nothing yet; standard output, a device, a pipe, a directory, or a symbolic link is refused before the build ([`usage.output`](Errors-and-Exit-Codes#usageoutput)):

```console
$ zpx space two.fasta --digest trypsin --length 3: --format mzpithos --output -; echo $?
zpx: usage error: --output needs a regular file or a path that names nothing yet; got - [usage.output]
2
```

## Memory

A slice is a range of peptide masses. `space` builds its table one slice at a time, in turn, and each slice is held in memory. `space --help` gives the slices under 40 MiB of memory, and [Memory and disk](Memory-and-Disk#peak-memory-by-job) gives the measured peaks of `space` on the human proteome and on Swiss-Prot. A small input makes no scratch directory; a larger database has its proteins spooled to scratch disk ([Memory and disk](Memory-and-Disk#two-kinds-of-job)).

In the default mode, which spools to scratch disk, three cases take more memory, as `space --help` lists them:

- A peptide mass whose occurrences need more than a slice's 16 MiB takes a slice of its own. The help's example is the residue K on Swiss-Prot at default lengths, and [Memory and disk](Memory-and-Disk#where-memory-can-exceed-the-constant) gives the same case.
- A mass that occurs more than 1,572,864 times takes a slice of its own, and that slice is sorted on scratch.
- A mass with more than 131,072 modified forms is built again on scratch, one peptide at a time, when the table is written. `--format count` does not write the table, so it does not take this path.

The last two also take more memory while their entries are written, as the help says. A long protein also raises the peak ([Memory and disk](Memory-and-Disk#where-memory-can-exceed-the-constant)). [`--in-memory`](Memory-and-Disk#keeping-it-in-memory) holds the proteins in memory instead and writes nothing to disk; it uses another layout for the slices, so the cases above are stated for the default mode.

`--format count` and `--format mzpithos` need no slices for most spaces. They keep the proteins' residues in memory at 5 bits each and write 8 bytes to scratch for each occurrence of a peptide, which takes less time and less scratch and stays under the same 40 MiB. `space` chooses this by itself, and the counts and the file are the same either way. The slices still build:

- the table, and every format under `--in-memory`;
- a space whose `--length` maximum is above 63 or left open;
- a space with supplied decoys (`--decoy-input`);
- variable modifications that split the residues into more than four groups: `[Oxidation]@M` makes one, `[Phospho]@S,T,Y` another;
- a database of more than about 30 million residues, or fewer when it gives many peptides or its proteins are very short: about 24 million with no enzyme at lengths 12 to 25;
- a space whose occurrences crowd a few masses, as low-complexity sequence can.

The space holds peptides of at most 65,534 residues ([Limits](Limits)). With an open `--length` maximum, a longer peptide is left out, as if `--length` ended there, so a protein of 70,000 residues with no cleavage site builds, with no peptide in range:

```console
$ printf '>P1 long\n%s\n' "$(head -c 70000 /dev/zero | tr '\0' A)" > long.fasta
$ zpx space long.fasta --digest trypsin --format count | tr '\t' '\n'
records=1
residues=70000
occurrences=0
skipped=0
peptidoforms=0
targets=0
decoys=0
collisions=0
```

A `--length` maximum above 65,534 is refused before the build:

```console
$ zpx space long.fasta --digest trypsin --length 1:70000 --format count; echo $?
zpx: settings error: peptidoforms and the search space hold peptides of at most 65,534 residues [settings.length]
2
```
