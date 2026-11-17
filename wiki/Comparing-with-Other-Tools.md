# Comparing with other tools

Several good tools digest proteins, make decoys, or build peptide databases. They do not give the same answers, and mostly that is not a bug in any of them: each made reasonable choices and did not always write them down. This page says where zpx agrees with each, where it differs, and why.


```mermaid
flowchart LR
    T[another tool<br/>its own settings] --> A[the same facts<br/>as rows]
    Z[zpx<br/>the matching profile] --> B[the same facts<br/>as rows]
    A --> C{every row equal,<br/>or its difference<br/>has a named cause}
    B --> C
    C -->|yes| OK[agreement recorded,<br/>then timed]
    C -->|no| NO[not timed,<br/>reported]
```

<p align="center"><sub><b>Figure 1.</b> How a comparison is made. A tool is timed only where its output passed the check, so no timing compares two different jobs.</sub></p>

## What agrees

| Job              | Tool                 | zpx setting that reproduces it                           |
| ---------------- | -------------------- | -------------------------------------------------------- |
| Digestion        | Sage                 | `--digest trypsin-no-proline`                            |
| Digestion        | OpenMS Digestor      | `--digest trypsin-with-x`, full specificity only         |
| Digestion        | Pyteomics            | `--digest trypsin`                                       |
| Digestion        | pyOpenMS             | `--digest trypsin-with-x`                                |
| Reversed decoys  | OpenMS DecoyDatabase | `decoy --method reverse`                                 |
| Reversed decoys  | Pyteomics, pyOpenMS  | `decoy --method reverse`                                 |
| Peptide reversal | OpenMS, pyOpenMS     | `decoy --method pseudo-reverse --cut-after KRX`          |
| Reverse-switch   | DecoyPyrat           | `decoy --method reverse-switch --cut-after KR`           |
| Database facts   | OpenMS FileInfo      | `check`: records, residues, letters, duplicate sequences |
| Database facts   | Pyteomics            | `check`: the same, and duplicate identifiers             |
| Search space     | Sage                 | `space`, with Sage's decoy convention                    |

Under those settings, each tool's peptides, decoys, or counts equal zpx's on the human and mouse reference proteomes and on Swiss-Prot. The digestion comparison is each protein's distinct peptides; the largest covers 49.8 million rows.

## Where they differ, and why

Each difference below is declared in a benchmark suite with the rows it accounts for. AlphaBase and Crux were screened on one smaller input, not compared on whole proteomes.

- **Sage**
  - Stores masses as 32-bit floats. zpx's are exact to the nanodalton.
- **pyOpenMS and Pyteomics**
  - Weigh residues and modifications with their own constants, within 1 ppm of zpx's.
- **OpenMS DecoyDatabase**
  - In peptide reversal, keeps the protein's last residue last. zpx reverses the final stretch whole, since a protein's end is not a cleavage site.
  - When a shuffled peptide is still too like its target after 30 tries, changes its residues, so the decoy no longer has its target's composition.
- **DecoyPyrat**
  - Switches a protein's first and last residue when the protein ends in K or R.
  - Switches a run of K and R left to right, so the run's order differs.
- **AlphaBase**
  - Applies the length bound before removing an initial methionine, so some peptides at the bound are missing.
- **Crux**
  - Applies the mass window to the unmodified peptide, so modified forms past the bound stay in.

And three that are choices of definition, not of arithmetic:

- **Occurrences or distinct peptides.** zpx writes every occurrence of a peptide ([Digestion](Digestion#missed-cleavages-and-length)). Sage keeps each peptide once per protein, and Crux once per database.
- **Ambiguity codes.** OpenMS cuts after X as after K and R. zpx's `-with-x` profiles reproduce that; its other profiles treat X as a letter that matches only itself.
- **Proline.** Whether trypsin cuts before proline is the oldest disagreement of all. zpx has a profile for each answer ([Enzyme rules](Enzyme-Rules#which-trypsin-is-whose)).

## When your counts differ

zpx and another tool report different numbers of peptides for what looks like the same digest. Work down this list:

```mermaid
flowchart TD
    Q[the counts differ] --> A{does the other tool<br/>count distinct peptides}
    A -->|yes| A1[compare distinct with distinct:<br/>sort -u zpx's peptides]
    A -->|no| B{same rule before proline,<br/>and on X}
    B -->|no| B1[pick the matching profile:<br/>Enzyme rules]
    B -->|yes| C{same length bounds, missed<br/>cleavages, and ambiguity policy}
    C -->|no| C1[match the settings]
    C -->|yes| D[a real difference:<br/>zpx rules --compare,<br/>then report it]
```

1. **Occurrences against distinct peptides.** This is the usual cause. `zpx digest ... | tail -n +2 | cut -f6 | sort -u | wc -l` counts distinct peptides.
2. **A different trypsin.** [Enzyme rules](Enzyme-Rules#which-trypsin-is-whose) has the profile for each tool, and `zpx rules --compare A B FILE` lists every bond two rules treat differently.
3. **Different limits.** Check the length bounds, the missed cleavages, and whether the tool drops peptides holding B, J, X, or Z ([Digestion](Digestion#ambiguity-codes)).

## Malformed input

The comparison also runs every tool on 33 small files where FASTA readers disagree: a line before the first header, an empty identifier, a control byte, a digit in a sequence, and so on. For each file there is a right answer: accept a valid one, refuse a malformed one.

zpx is right on all 33. Each other tool accepts some malformed files and exits 0, so a pipeline cannot tell that its output came from a broken file:

| Tool                 | Accepts, exit 0 | Crashes on any of the 33 |
| -------------------- | --------------- | ------- |
| seqkit               | 12              | 0       |
| Pyteomics            | 11              | 0       |
| Sage, digest         | 8               | 4       |
| pyOpenMS, decoys     | 8               | 0       |
| Sage, search space   | 7               | 6       |
| OpenMS DecoyDatabase | 7               | 0       |
| OpenMS FileInfo      | 7               | 0       |
| OpenMS Digestor      | 4               | 0       |

## When another tool fits better

- You need a **search**, not a peptide set. Use Sage, Comet, MSFragger, or another engine; zpx can prepare the database or the search space for it.
- You need **spectra, fragment ions, or m/z**. zpx stops at the neutral peptide and its mass.
- You work **inside Python** on small sets and want peptides as objects. Pyteomics and pyOpenMS are made for that.
- You need **macOS, Windows, or ARM**. zpx runs on x86-64 Linux only, today.

## Where the evidence is

Each benchmark suite in the repository has a report with the full comparison: the settings, the row counts, every named difference with its count, and the table of malformed inputs. They are `bench/digest/README.md`, `bench/decoy/README.md`, `bench/check/README.md`, and `bench/space/README.md`.
