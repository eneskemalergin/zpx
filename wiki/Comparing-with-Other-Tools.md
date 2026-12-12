# Comparing with other tools

The bench suites in the repository's `bench/` folder compare zpx with other tools for four jobs: digestion (`bench/digest`), decoys (`bench/decoy`), search spaces (`bench/space`), and database checks (`bench/check`). In each suite, a tool's output is compared with zpx's under the zpx settings that reproduce it. The differences that remain are declared with a cause in the suite's `run.sh`. Each suite's `README.md` reports the settings, the row counts, and the malformed-input rows. Those files are in the repository, not on this wiki.

The comparisons were made with zpx 0.3.0 at e370321, one CPU per run, and the transcripts on this page run on the same version. This page gives the settings that match each tool, and where the outputs still differ, the declared reason.

```mermaid
flowchart TD
    T[another tool<br/>its own settings] --> A[the same facts<br/>as rows]
    Z[zpx<br/>the matching profile] --> B[the same facts<br/>as rows]
    A --> C{every row equal,<br/>or its difference<br/>has a named cause}
    B --> C
    C -->|yes| OK[agreement recorded,<br/>then timed]
    C -->|no| NO[not timed,<br/>reported]
```

<p align="center"><sub><b>Figure 1.</b> How a comparison is made. A tool is timed only where its output matched zpx's in the suite's comparison, or differed only by a cause the suite declares. A descriptive tool, which does the job another way or does less of it, is timed too, but its time is never ranked.</sub></p>

## What agrees

A `--digest NAME` option picks a named cleavage rule, called a profile ([Enzyme rules](Enzyme-Rules)). `trypsin-with-x` cuts after X as well as after K and R, and `KRX` in a `--cut-after` list means those three residues. [The four methods](Decoys#the-four-methods) explains the decoy methods.

| Job              | Tool                 | zpx setting that reproduces it                                     |
| ---------------- | -------------------- | ------------------------------------------------------------------ |
| Digestion        | Sage                 | `--digest trypsin-no-proline`                                      |
| Digestion        | OpenMS Digestor      | `--digest trypsin-with-x`                                          |
| Digestion        | Pyteomics            | `--digest trypsin`                                                 |
| Digestion        | pyOpenMS             | `--digest trypsin-with-x`                                          |
| Reversed decoys  | OpenMS DecoyDatabase | `decoy --method reverse --order decoys-only`                       |
| Reversed decoys  | Pyteomics, pyOpenMS  | `decoy --method reverse`                                           |
| Peptide reversal | pyOpenMS             | `decoy --method pseudo-reverse --cut-after KRX`                    |
| Reverse-switch   | DecoyPyrat           | `decoy --method reverse-switch --cut-after KR --order decoys-only` |
| Database facts   | OpenMS FileInfo      | `check`: records, residues, letters, duplicate sequences           |
| Database facts   | Pyteomics            | `check`: the same, and duplicate identifiers                       |
| Search space     | Sage                 | `space --digest trypsin-low`                                       |
| Without enzyme   | Sage                 | `space --specificity none --decoys both-ends-reverse`              |

- `--order decoys-only` writes the decoys alone. The default, `interleaved`, writes each target followed by its decoy ([Decoys](Decoys#tags-and-order)). The OpenMS row compares the decoys alone, as its suite does.
- The `-no-proline` profiles cut before a P that follows K or R, and `trypsin-low` does not ([Enzyme rules](Enzyme-Rules#which-trypsin-is-whose)). The difference shows on one protein, in a file named `proline.fasta`:

  <!-- file: proline.fasta -->
  ```text
  >P1 ends in K
  AAAKPAAAAR
  ```

  ```console
  $ zpx digest proline.fasta --digest trypsin-no-proline | sed 1d | column -t -s $'\t'
  record  identifier  start  end  missed  peptide
  0       P1          0      4    0       AAAK
  0       P1          4      10   0       PAAAAR
  $ zpx digest proline.fasta --digest trypsin-low | sed 1d | column -t -s $'\t'
  record  identifier  start  end  missed  peptide
  0       P1          0      10   0       AAAKPAAAAR
  ```

- The search-space row is `zpx space` with Sage's defaults: `--length 7:50 --mass 500:5000`, C +57.0216 fixed, and M +15.9949 variable. The space suite's `run.sh` sets the missed cleavages to 2 wherever an enzyme cuts. The variable limit varies in one family, and one family is semi-specific. Sage's defaults cut after K or R and not before P, the rule of `trypsin-low` ([Enzyme rules](Enzyme-Rules#the-catalog)). The search-space suite turns zpx's targets into each tool's decoys before comparing, since each tool makes its decoys by its own convention.
- Without an enzyme, both tools take every span of 8 to 12 residues within the same mass window and modifications, with at most one oxidation, on 1 MiB of Swiss-Prot. All 8,997,654 targets and decoys agree, but for the masses declared below.
- DecoyPyrat runs with `-x`, which turns off its shuffling of decoy peptides found in the targets, and with `-i`, which turns off its isobaric step. That step replaces each I in a decoy with L, which has the same mass. The row therefore covers only the reverse-and-switch step.
- OpenMS Digestor writes its peptides to a FASTA file and has no semi-specific mode, where a peptide needs only one end at a cleavage site ([Digestion](Digestion#specificity)).
- pyOpenMS's peptidoforms, which are peptides with their modifications placed ([Modifications and masses](Modifications-and-Masses)), match zpx's `--digest trypsin` on the human proteome, except for the mass differences declared below.

Under those settings, each tool's peptides, decoys, or counts equal zpx's on the reference proteomes and on Swiss-Prot, except for the differences in the next section. The digestion comparison counts each protein's distinct peptides; the largest covers 49.8 million rows.

## Where they differ, and why

Each tool's differences listed below are declared with their causes in the suite's `run.sh`; the three choices of definition after them are not. The suite README counts the rows of the tools in its comparison tables, but not the screening rows of AlphaBase, RPG, Crux, and DecoyPyrat.

- **Sage**
  - The search-space suite declares the cause as `f32-mass`: its masses are single-precision (32-bit float) sums, accepted as this cause only within 1 ppm of zpx's mass, plus 0.0011 Da of rounding (`bench/space/run.sh`). zpx adds integer nanodaltons, so its sums are exact.
- **pyOpenMS and Pyteomics**
  - The digest suite declares the cause as `mass-constants`: each weighs residues and modifications with its own constants, accepted as this cause only within 1 ppm, plus 0.0011 Da (`bench/digest/run.sh`). The declared rows are peptidoform masses.
- **OpenMS DecoyDatabase**
  - In peptide reversal (`pseudo-reverse`), keeps the protein's last residue last. zpx reverses the final stretch whole, last residue included.
  - In shuffling, a decoy's residues can differ from its target's, which the decoy suite declares as `mutated`. The tool retries a shuffle while the decoy is still too like its target: up to 30 tries (`shuffle_max_attempts`), and only while the sequence identity is above `shuffle_sequence_identity_threshold`, which is 0.5 (both are the tool's defaults).
- **DecoyPyrat**
  - When a protein ends in K or R, the decoy can differ from zpx's at its first residue (`KAAAK` gives `KAAKA` from both). The decoy suite declares this as `switch-wrap`.
- **AlphaBase**
  - Applies the length bound to the peptide that starts with the initial M before it drops that M, so the peptide after the M can be lost. The digest suite's note gives a 51-residue case. In a protein of M, 49 alanines, and K, zpx writes the 50-residue peptide after the M with `--initiator-met` ([Digestion](Digestion#missed-cleavages-and-length)), and AlphaBase writes none.
- **Crux**, in the search space of 10 MiB of Swiss-Prot
  - Applies the 500 to 5,000 Da window to the unmodified peptide, so oxidized forms past 5,000 Da stay in.
  - Weighs selenocysteine (U) 18.011 Da heavier than zpx's residue mass.
  - Rounds masses to four decimals.

AlphaBase and RPG, both Python digestion packages pinned in `tools/requirements.txt`, are timed only in the digest suite's screening, and Crux only in the search-space screening. A screening is a first run on 10 MiB of Swiss-Prot that decides which tools the rest of the suite times. AlphaBase's and RPG's time and memory exceeded those of Pyteomics and pyOpenMS, the slowest tools kept, and Crux's exceeded those of Sage, the one tool kept in the search-space suite. So none of the three is in the timed comparison. Their differing rows are not counted in the READMEs.

And three that are choices of definition, not of arithmetic:

- **Occurrences or distinct peptides.** zpx writes every occurrence of a peptide ([Digestion](Digestion#missed-cleavages-and-length)). Sage keeps each peptide once per protein (the digest suite compares its output as each protein's distinct peptides), and Crux lists the distinct peptides of the database.
- **Ambiguity codes.** OpenMS cuts after X, an ambiguity code ([Digestion](Digestion#ambiguity-codes)), as it does after K and R. zpx's `-with-x` profiles do the same; the trypsin profiles without `-with-x` do not cut after X ([Enzyme rules](Enzyme-Rules#which-trypsin-is-whose)).
- **Proline.** Whether trypsin cuts before proline, a P after K or R, is where the compared tools part ways: Sage's `trypsin_p` cuts before it, and Pyteomics's `expasy_rules` does not. zpx has a profile for each answer ([Enzyme rules](Enzyme-Rules#which-trypsin-is-whose)).

## When your counts differ

When zpx and another tool report different numbers of peptides for what looks like the same digest, follow Figure 2 from the top.

```mermaid
flowchart TD
    Q[the counts differ] --> A{does the other tool<br/>count distinct peptides}
    A -->|yes| A1[compare distinct with distinct,<br/>per protein or per database]
    A -->|no| B{same rule before proline,<br/>and on X}
    B -->|no| B1[pick the matching profile:<br/>Enzyme rules]
    B -->|yes| C{same length bounds, missed<br/>cleavages, and ambiguity policy}
    C -->|no| C1[match the settings]
    C -->|yes| D[a real difference:<br/>report it with its settings]
```

<p align="center"><sub><b>Figure 2.</b> Start at the top. The first branch that does not match leads to the step that settles the count.</sub></p>

1. **Occurrences against distinct peptides.** zpx writes one row per occurrence, so a peptide that two proteins share is two rows, and so is a peptide that one protein holds twice. Count the scope the other tool uses. Two proteins, one sharing a peptide with the other, in a file named `example.fasta`:

   <!-- file: example.fasta -->
   ```text
   >P1 first protein
   MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
   >P2 second protein
   MAKQTMNLRVSTWAQK
   ```

   The first line of a tsv table starts with `#` and holds the whole digest setting as a [definition file](Definition-Files). `sed 1d` drops that line below, and `tail -n +3` drops it and the column header.

   ```console
   $ zpx digest example.fasta --digest trypsin | sed 1d | column -t -s $'\t'
   record  identifier  start  end  missed  peptide
   0       P1          0      4    0       MSGK
   0       P1          4      15   0       LDECRPAEYVK
   0       P1          15     21   0       QTMNLR
   0       P1          21     26   0       GWSFK
   0       P1          26     31   0       ADLTR
   1       P2          0      3    0       MAK
   1       P2          3      9    0       QTMNLR
   1       P2          9      16   0       VSTWAQK
   ```

   Per protein, and for the whole database:

   ```console
   $ zpx digest example.fasta --digest trypsin | tail -n +3 | cut -f1,6 | sort -u | wc -l
   8
   $ zpx digest example.fasta --digest trypsin | tail -n +3 | cut -f6 | sort -u | wc -l
   7
   ```

   The first count keeps the record and the peptide, so QTMNLR counts once for each protein that holds it. The second keeps the peptide alone, so QTMNLR counts once in all.

2. **A different trypsin.** [Enzyme rules](Enzyme-Rules#which-trypsin-is-whose) gives the profile for each tool, and `zpx rules --compare A B FILE` lists every bond that two rules treat differently.
3. **Different limits.** Check the length bounds, the missed cleavages, the initiator methionine (`--initiator-met`), and the ambiguity policy ([Digestion](Digestion#ambiguity-codes)).

## Malformed input

The digest, decoy, space, and check suites each run their peers on the same 34 small edge files, where FASTA readers disagree. Eleven are malformed: a line before the first header, an empty identifier, a control byte, a digit in a sequence, and so on. Seventeen are valid. The other six have no single right answer, because FASTA leaves them to the tool: a stop `*` ending a sequence, one inside it, a gap `-`, a `;` comment line inside a record, a space between `>` and the identifier, and a record already named `rev_`. On these files the space suite's peer is Sage alone.

zpx refuses the 11 malformed files and accepts the 17 valid ones, in every suite. On the six, zpx's answers are checked against the verdict its suite sets for it, and a peer's answers are counted as its choice. In the digest, space, and check suites, zpx accepts four of the six (both [stops](Digestion#stop-codons), the space before the identifier, and the `rev_` record) and refuses the gap and the comment line. The decoy suite refuses the `rev_` record too, because `decoy` stops at a record that already carries its tag (`--tagged fail`). The peers of the digest, decoy, space, and check suites all accept both stops.

| Tool                 | Digest | Decoy | Space | Check |
| -------------------- | -----: | ----: | ----: | ----: |
| seqkit               | -      | -     | -     | 11    |
| Pyteomics            | 10     | 10    | -     | 10    |
| OpenMS FileInfo      | -      | -     | -     | 6     |
| OpenMS Digestor      | 3      | -     | -     | -     |
| OpenMS DecoyDatabase | -      | 6     | -     | -     |
| pyOpenMS             | 3      | 7     | -     | -     |
| Sage                 | 7      | -     | 6     | -     |

- Each cell counts the malformed files that the tool accepted with exit status 0, out of 11. `-` means the suite did not run that tool.
- Sage also crashed (signal 6) on 4 of the digest edge files and on 6 of the space edge files. No other tool crashed on these files.
- A peer that exits 0 on a malformed file passes it on, so a pipeline that reads only the exit status takes its output as good. zpx exits 1 on each malformed file it refuses, and 3 in `check` ([Errors and exit codes](Errors-and-Exit-Codes#exit-status)).

## When another tool fits better

- You need a **search**, not a peptide set. Use a search engine; Sage is one, and the search-space suite compares it with zpx. zpx can prepare the database or the search space for it ([Decoys](Decoys), [Search space](Search-Space)).
- You need **spectra, fragment ions, or m/z**. zpx stops at the neutral peptide and its mass ([Limits](Limits#what-zpx-does-not-do)).
- You work **in Python** and want peptides as objects in memory. Pyteomics and pyOpenMS are Python libraries, and the suites call them through `tools/adapters/python/`.
- You need a **platform** other than x86-64 Linux. zpx is tested only there ([Installation](Installation)).

## Where the evidence is

The four suite READMEs (`bench/digest/README.md`, `bench/decoy/README.md`, `bench/space/README.md`, and `bench/check/README.md`) hold each suite's settings, row counts, the declared differences of the tools in its comparison tables, and malformed-input rows. The causes of every difference are in the suite's `run.sh`. The counts left out of the READMEs are named under the differences above.
