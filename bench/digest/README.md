<!-- markdownlint-disable MD013 MD033 MD041 -->

# Digestion
> <sub>`zpx digest` against other tools that digest protein FASTA: 4 of 6 candidates, kept after a screening run. A tool is timed only where its output passes the check: each protein's distinct peptides, the same as zpx's under the zpx definition that matches the tool's rule. Time and memory come from the same run, on one CPU.</sub>

- `zpx`: *0.3.0, source at e370321*
- `machine`: *AMD Ryzen 9 3950X 16-Core Processor, Linux 7.3.10-300.fc45.x86_64; one CPU per run*
- `runner`: *zebrac 0.6.2 with zexec*
- `level`: *routine: every family runs on every version; the suite has no heavy families*
- `data`:
  - **Reference proteomes**
    - `human`: *Human reference proteome, one protein per gene (UniProt UP000005640); 20,652 proteins, 13 MiB*
    - `mouse`: *Mouse reference proteome, every ambiguity code (UniProt UP000000589); 21,860 proteins, 14 MiB*
  - **Swiss-Prot**
    - `swissprot`: *All of UniProtKB/Swiss-Prot, release 2026_03; nested tiers of 1 MiB, 10 MiB, 100 MiB and 275 MiB, 575,748 proteins in all*
- `date`: *2026-12-27*

## Findings

- **Right answers:** every compared tool writes the peptides zpx writes under the matching settings, on all 41 checks ([Right answers](#right-answers)).
- **Speed:** zpx digests the human proteome in 83.2 ms and the mouse proteome in 106 ms, writing every peptide. The fastest other tool, Sage, takes 5.9x as long ([Speed and memory](#speed-and-memory)).
- **Memory:** zpx peaks at 1.6 MiB; the other tools peak at 21x to 86x as much.
- **Missed cleavages:** from 0 to 3, zpx's time grows 2.4x for 6.2x as many peptides, and its memory stays at 1.6 MiB ([Missed cleavages](#missed-cleavages)).
- **Database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 1.6 MiB at every size; Sage grows from 4.8 MiB to 620 MiB ([Database size](#database-size)).
- **Semi-specific digestion:** zpx takes 1.28 s and 1.6 MiB on the Human proteome; the fastest other tool, Sage, takes 10x as long ([Semi-specific digestion](#semi-specific-digestion)).
- **Peptidoforms:** zpx takes 452 ms and 2.1 MiB on the Human proteome; the fastest other tool, pyOpenMS, takes 44x as long ([Peptidoforms](#peptidoforms)).
- **Malformed input:** zpx is right on 33 of 33 edge inputs. Other tools accept malformed inputs and exit 0: Pyteomics 11, Sage 8, pyOpenMS 4, OpenMS Digestor 4. Sage crashes on 4.
- **Where zpx is not fastest or smallest:** nowhere. On every timed input, every other tool takes longer and peaks higher.

## Screening
> <sub>Every candidate on one small input before the comparison proper: 10 MiB of Swiss-Prot. The rest of the page keeps the tools close enough to be worth timing on large inputs. Screening is timed again only when a candidate changes, so zpx's row may come from an earlier zpx build than the rest of the page.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/screening-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/screening-light.png">
  <img src="results/figures/screening-light.png" alt="Each candidate's time and memory as multiples of zpx's" width="100%">
</picture>

| Tool | Time | Memory | Kept |
| --- | ---: | ---: | --- |
| zpx | 55.9 ms | 1.6 MiB | yes |
| Sage | 6.3x | 16x | yes |
| OpenMS Digestor | 28x | 26x | yes |
| pyOpenMS | 33x | 73x | yes |
| Pyteomics | 41x | 81x | yes |
| AlphaBase | 102x | 200x | **no** |
| RPG | 1,302x | 757x | **no** |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's peptides were checked against zpx's on this input first, and all 6 match.

> [!NOTE]
> RPG and AlphaBase are screened but left out of the rest of this page: in the screening table their time and memory pass those of Pyteomics and pyOpenMS, the slowest tools kept. Crux lists a database's distinct peptides rather than each protein's occurrences, a different job; the space suite screens its search-space builder.

## Compared tools
> <sub>Trypsin is not one rule: tools differ on cleaving before proline, after a terminal residue, and at ambiguity codes. zpx names each variant as a definition, and each tool is compared with the one that reproduces it.</sub>

- `zpx 0.3.0` **(subject)**; *writes each protein's peptides as rows*
- `Sage 0.15.0-beta.2` **(same output)**; *compared with `zpx --digest trypsin-no-proline`*
- `OpenMS Digestor 3.6.0` **(descriptive)**; *compared with `zpx --digest trypsin-with-x`*; *writes its peptides to a FASTA file rather than rows; no semi-specific mode*
- `Pyteomics 5.0.2` **(same output)**; *compared with `zpx --digest trypsin`*
- `pyOpenMS 3.6.0` **(same output)**; *compared with `zpx --digest trypsin-with-x`, `zpx --digest trypsin`*

> [!IMPORTANT]
> A *descriptive* tool does the job its own way, as its note says: it writes another format that is turned into the same rows, or it does less of the work. Its time is shown, with hollow marks in the figures, and never ranked.

## Right answers
> <sub>Each tool's peptides, protein by protein, compared with zpx's under the matching definition before any of it is timed. The edge inputs are small files where FASTA readers disagree: each cell is what the tool did, its tint whether that was right.</sub>

Every compared tool wrote zpx's peptides on all 41 checks, up to 49,768,286 rows on the largest input.

Rows that differ by a declared cause, which the check accepts, summed over each section's inputs:

| Tool | Section | Cause | Rows |
| --- | --- | --- | ---: |
| pyOpenMS | Peptidoforms | `mass-constants` | 97,934 |
| Pyteomics | Peptidoforms, Pyteomics | `mass-constants` | 96 |

> [!CAUTION]
> On the edge inputs below, Sage, OpenMS Digestor, Pyteomics and pyOpenMS accept malformed FASTA and exit 0, so a pipeline cannot tell its output came from a broken file. Sage crashes on some inputs.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small edge-case inputs" width="100%">
</picture>

| Tool | Right | Refused valid | Passed malformed | Crashed | Tool's choice |
| --- | ---: | ---: | ---: | ---: | ---: |
| zpx | 33 | 0 | 0 | 0 | 0 |
| Sage | 16 | 0 | 8 | 4 | 5 |
| OpenMS Digestor | 19 | 5 | 4 | 0 | 5 |
| Pyteomics | 17 | 0 | 11 | 0 | 5 |
| pyOpenMS | 20 | 4 | 4 | 0 | 5 |

> [!NOTE]
> A cell is `accept` or `reject` (the exit status), `wrong: accept` (a malformed input passed with exit 0), or `crash (signal N)`. The last rows have no single right answer: FASTA leaves them to the tool, and zpx's choice is shown beside the others'.

<details><summary>Every check</summary>

Each tool is compared with zpx under the settings that match its own, so the row counts differ between tools.

| Tool | Input | Compared with | Rows | Differing | Check |
| --- | --- | --- | ---: | ---: | --- |
| Sage | Human proteome | `zpx --digest trypsin-no-proline` | 2,665,230 | 0 | pass |
| OpenMS Digestor | Human proteome | `zpx --digest trypsin-with-x` | 2,515,646 | 0 | pass |
| Pyteomics | Human proteome | `zpx --digest trypsin` | 2,518,234 | 0 | pass |
| pyOpenMS | Human proteome | `zpx --digest trypsin-with-x` | 2,515,646 | 0 | pass |
| Sage | Mouse proteome | `zpx --digest trypsin-no-proline` | 2,696,857 | 0 | pass |
| OpenMS Digestor | Mouse proteome | `zpx --digest trypsin-with-x` | 2,546,826 | 0 | pass |
| Pyteomics | Mouse proteome | `zpx --digest trypsin` | 2,549,586 | 0 | pass |
| pyOpenMS | Mouse proteome | `zpx --digest trypsin-with-x` | 2,546,826 | 0 | pass |
| Sage | Human proteome, 0 missed | `zpx --digest trypsin-no-proline` | 568,248 | 0 | pass |
| OpenMS Digestor | Human proteome, 0 missed | `zpx --digest trypsin-with-x` | 556,098 | 0 | pass |
| Pyteomics | Human proteome, 0 missed | `zpx --digest trypsin` | 556,406 | 0 | pass |
| pyOpenMS | Human proteome, 0 missed | `zpx --digest trypsin-with-x` | 556,098 | 0 | pass |
| Sage | Human proteome, 1 missed | `zpx --digest trypsin-no-proline` | 1,566,206 | 0 | pass |
| OpenMS Digestor | Human proteome, 1 missed | `zpx --digest trypsin-with-x` | 1,498,874 | 0 | pass |
| Pyteomics | Human proteome, 1 missed | `zpx --digest trypsin` | 1,500,170 | 0 | pass |
| pyOpenMS | Human proteome, 1 missed | `zpx --digest trypsin-with-x` | 1,498,874 | 0 | pass |
| Sage | Human proteome, 2 missed | `zpx --digest trypsin-no-proline` | 2,665,230 | 0 | pass |
| OpenMS Digestor | Human proteome, 2 missed | `zpx --digest trypsin-with-x` | 2,515,646 | 0 | pass |
| Pyteomics | Human proteome, 2 missed | `zpx --digest trypsin` | 2,518,234 | 0 | pass |
| pyOpenMS | Human proteome, 2 missed | `zpx --digest trypsin-with-x` | 2,515,646 | 0 | pass |
| Sage | Human proteome, 3 missed | `zpx --digest trypsin-no-proline` | 3,686,005 | 0 | pass |
| OpenMS Digestor | Human proteome, 3 missed | `zpx --digest trypsin-with-x` | 3,442,377 | 0 | pass |
| Pyteomics | Human proteome, 3 missed | `zpx --digest trypsin` | 3,446,359 | 0 | pass |
| pyOpenMS | Human proteome, 3 missed | `zpx --digest trypsin-with-x` | 3,442,377 | 0 | pass |
| Sage | Swiss-Prot, 1 MiB | `zpx --digest trypsin-no-proline` | 180,556 | 0 | pass |
| OpenMS Digestor | Swiss-Prot, 1 MiB | `zpx --digest trypsin-with-x` | 172,722 | 0 | pass |
| Sage | Swiss-Prot, 10 MiB | `zpx --digest trypsin-no-proline` | 1,813,306 | 0 | pass |
| OpenMS Digestor | Swiss-Prot, 10 MiB | `zpx --digest trypsin-with-x` | 1,733,692 | 0 | pass |
| Sage | Swiss-Prot, 100 MiB | `zpx --digest trypsin-no-proline` | 18,107,974 | 0 | pass |
| OpenMS Digestor | Swiss-Prot, 100 MiB | `zpx --digest trypsin-with-x` | 17,311,077 | 0 | pass |
| Sage | Swiss-Prot, all | `zpx --digest trypsin-no-proline` | 49,768,286 | 0 | pass |
| OpenMS Digestor | Swiss-Prot, all | `zpx --digest trypsin-with-x` | 47,577,033 | 0 | pass |
| Sage | Human proteome, semi-specific | `zpx --digest trypsin-no-proline` | 44,646,963 | 0 | pass |
| Pyteomics | Human proteome, semi-specific | `zpx --digest trypsin` | 44,688,852 | 0 | pass |
| pyOpenMS | Human proteome, semi-specific | `zpx --digest trypsin-with-x` | 44,683,196 | 0 | pass |
| pyOpenMS | Human proteome, forms | `zpx --digest trypsin` | 3,886,214 | 97,934 | pass |
| Pyteomics | Swiss-Prot, 1 MiB, forms | `zpx --digest trypsin` | 277,291 | 96 | pass |

</details>

## Speed and memory
> <sub>Tryptic peptides of each protein, 2 missed cleavages, length 7 to 50, on the reference proteomes, every peptide written to a file. Every tool runs on one CPU with the input in the page cache. The overview pools every timed input of this job; the sections after it that do other work have their own tables.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/overview-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/overview-light.png">
  <img src="results/figures/overview-light.png" alt="Time and memory relative to zpx" width="100%">
</picture>

zpx itself takes 83.2 ms and 1.6 MiB on human, 106 ms and 1.6 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 81.5 ms on human, 103.7 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 83.2 ms | 1.6 MiB | 106 ms | 1.6 MiB |
| Sage | 6.9x | 21x | 5.1x | 22x |
| OpenMS Digestor | 36x | 26x | 23x | 26x |
| Pyteomics | 39x | 86x | 35x | 86x |
| pyOpenMS | 37x | 74x | 26x | 74x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 83.2 ms | 82.0 ms to 105 ms | 1x | 1.6 MiB | 1x | 5 |
| Sage | Human proteome | 570 ms | 566 ms to 574 ms | 6.9x | 33.2 MiB | 21x | 5 |
| OpenMS Digestor | Human proteome | 2.97 s | 2.87 s to 3.08 s | 36x | 39.8 MiB | 26x | 5 |
| Pyteomics | Human proteome | 3.27 s | 3.24 s to 4.63 s | 39x | 133 MiB | 86x | 5 |
| pyOpenMS | Human proteome | 3.04 s | 2.81 s to 3.14 s | 37x | 115 MiB | 74x | 5 |
| zpx | Mouse proteome | 106 ms | 74.7 ms to 109 ms | 1x | 1.6 MiB | 1x | 5 |
| Sage | Mouse proteome | 542 ms | 538 ms to 656 ms | 5.1x | 34.2 MiB | 22x | 5 |
| OpenMS Digestor | Mouse proteome | 2.48 s | 2.42 s to 2.82 s | 23x | 39.8 MiB | 26x | 5 |
| Pyteomics | Mouse proteome | 3.74 s | 3.57 s to 3.91 s | 35x | 134 MiB | 86x | 5 |
| pyOpenMS | Mouse proteome | 2.72 s | 2.68 s to 3.43 s | 26x | 115 MiB | 74x | 5 |

</details>

## Missed cleavages
> <sub>The human proteome with 0 to 3 missed cleavages allowed. Each one adds peptides, so the work grows with it; the question is whether time follows the work and whether memory stays put.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/missed-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/missed-light.png">
  <img src="results/figures/missed-light.png" alt="Time and memory by missed cleavages" width="100%">
</picture>

zpx writes 556,098 peptides at 0 missed cleavages and 3,442,377 at 3, 6.2x as many. Each tool's time and memory at both ends:

| Tool | Time, fewest | Time, most | Growth | Memory, fewest | Memory, most | Growth |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | 38.1 ms | 92.6 ms | 2.4x | 1.6 MiB | 1.6 MiB | 1x |
| Sage | 148 ms | 735 ms | 5x | 33.2 MiB | 33.2 MiB | 1x |
| OpenMS Digestor | 1.15 s | 2.98 s | 2.6x | 39.7 MiB | 39.9 MiB | 1x |
| Pyteomics | 2.08 s | 4.02 s | 1.9x | 118 MiB | 141 MiB | 1.2x |
| pyOpenMS | 1.33 s | 3.24 s | 2.4x | 114 MiB | 116 MiB | 1x |

<details><summary>Every timed tool and value</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome, 0 missed | 38.1 ms | 38.0 ms to 52.2 ms | 1x | 1.6 MiB | 1x | 5 |
| Sage | Human proteome, 0 missed | 148 ms | 147 ms to 173 ms | 3.9x | 33.2 MiB | 21x | 5 |
| OpenMS Digestor | Human proteome, 0 missed | 1.15 s | 1.15 s to 1.33 s | 30x | 39.7 MiB | 26x | 5 |
| Pyteomics | Human proteome, 0 missed | 2.08 s | 2.03 s to 2.51 s | 55x | 118 MiB | 76x | 5 |
| pyOpenMS | Human proteome, 0 missed | 1.33 s | 1.32 s to 1.61 s | 35x | 114 MiB | 73x | 5 |
| zpx | Human proteome, 1 missed | 53.7 ms | 52.7 ms to 55.4 ms | 1x | 1.6 MiB | 1x | 5 |
| Sage | Human proteome, 1 missed | 453 ms | 349 ms to 473 ms | 8.4x | 33.2 MiB | 21x | 5 |
| OpenMS Digestor | Human proteome, 1 missed | 1.69 s | 1.68 s to 1.71 s | 32x | 40.0 MiB | 26x | 5 |
| Pyteomics | Human proteome, 1 missed | 2.58 s | 2.56 s to 3.65 s | 48x | 126 MiB | 81x | 5 |
| pyOpenMS | Human proteome, 1 missed | 1.94 s | 1.91 s to 1.99 s | 36x | 116 MiB | 75x | 5 |
| zpx | Human proteome, 2 missed | 83.2 ms | 82.0 ms to 105 ms | 1x | 1.6 MiB | 1x | 5 |
| Sage | Human proteome, 2 missed | 570 ms | 566 ms to 574 ms | 6.9x | 33.2 MiB | 21x | 5 |
| OpenMS Digestor | Human proteome, 2 missed | 2.97 s | 2.87 s to 3.08 s | 36x | 39.8 MiB | 26x | 5 |
| Pyteomics | Human proteome, 2 missed | 3.27 s | 3.24 s to 4.63 s | 39x | 133 MiB | 86x | 5 |
| pyOpenMS | Human proteome, 2 missed | 3.04 s | 2.81 s to 3.14 s | 37x | 115 MiB | 74x | 5 |
| zpx | Human proteome, 3 missed | 92.6 ms | 92.4 ms to 102 ms | 1x | 1.6 MiB | 1x | 5 |
| Sage | Human proteome, 3 missed | 735 ms | 722 ms to 824 ms | 7.9x | 33.2 MiB | 21x | 5 |
| OpenMS Digestor | Human proteome, 3 missed | 2.98 s | 2.96 s to 4.08 s | 32x | 39.9 MiB | 26x | 5 |
| Pyteomics | Human proteome, 3 missed | 4.02 s | 3.91 s to 4.47 s | 43x | 141 MiB | 91x | 5 |
| pyOpenMS | Human proteome, 3 missed | 3.24 s | 3.23 s to 3.46 s | 35x | 116 MiB | 75x | 5 |

</details>

## Database size
> <sub>Swiss-Prot in nested tiers, each holding the one below it, up to the whole database. Level throughput means time grows in step with the input; level memory means the tool streams it.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/scaling-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/scaling-light.png">
  <img src="results/figures/scaling-light.png" alt="Throughput and memory by input size" width="100%">
</picture>

| Tool | Throughput, smallest | Throughput, largest | Memory, smallest | Memory, largest |
| --- | ---: | ---: | ---: | ---: |
| zpx | 144 MiB/s | 142 MiB/s | 1.6 MiB | 1.6 MiB |
| Sage | 26 MiB/s | 21 MiB/s | 4.8 MiB | 620 MiB |
| OpenMS Digestor | 5 MiB/s | 5 MiB/s | 39.8 MiB | 40.1 MiB |

> [!NOTE]
> Only the fastest tools are swept through every size. Pyteomics and pyOpenMS would spend most of the run on the largest tier, so they are timed on the other inputs only.

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 6.9 ms | 6.4 ms to 7.2 ms | 1x | 1.6 MiB | 1x | 3 |
| Sage | Swiss-Prot, 1 MiB | 38.7 ms | 38.0 ms to 43.6 ms | 5.6x | 4.8 MiB | 3.1x | 3 |
| OpenMS Digestor | Swiss-Prot, 1 MiB | 205 ms | 199 ms to 209 ms | 30x | 39.8 MiB | 26x | 3 |
| zpx | Swiss-Prot, 10 MiB | 57.4 ms | 52.0 ms to 72.1 ms | 1x | 1.6 MiB | 1x | 3 |
| Sage | Swiss-Prot, 10 MiB | 414 ms | 413 ms to 417 ms | 7.2x | 24.7 MiB | 16x | 3 |
| OpenMS Digestor | Swiss-Prot, 10 MiB | 1.82 s | 1.81 s to 2.31 s | 32x | 39.7 MiB | 26x | 3 |
| zpx | Swiss-Prot, 100 MiB | 572 ms | 556 ms to 743 ms | 1x | 1.6 MiB | 1x | 3 |
| Sage | Swiss-Prot, 100 MiB | 3.86 s | 3.76 s to 3.96 s | 6.7x | 227 MiB | 146x | 3 |
| OpenMS Digestor | Swiss-Prot, 100 MiB | 19.49 s | 18.36 s to 19.77 s | 34x | 40.0 MiB | 26x | 3 |
| zpx | Swiss-Prot, all | 1.93 s | 1.85 s to 2.00 s | 1x | 1.6 MiB | 1x | 3 |
| Sage | Swiss-Prot, all | 12.96 s | 11.32 s to 12.99 s | 6.7x | 620 MiB | 400x | 3 |
| OpenMS Digestor | Swiss-Prot, all | 58.12 s | 46.44 s to 58.38 s | 30x | 40.1 MiB | 26x | 3 |

</details>

## Semi-specific digestion
> <sub>The human proteome with one end of each peptide free, within the same length bounds: far more peptides from the same proteins.</sub>

zpx writes 44,646,963 peptides here, 17x as many as the tryptic run of the same input under the same settings. The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 1.28 s | 1.6 MiB |
| Sage | 10x | 44x |
| Pyteomics | 39x | 316x |
| pyOpenMS | 40x | 120x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 1.28 s | 848 ms to 1.49 s | 1x | 1.6 MiB | 1x | 3 |
| Sage | Human proteome | 13.07 s | 9.66 s to 14.64 s | 10x | 68.2 MiB | 44x | 3 |
| Pyteomics | Human proteome | 49.65 s | 45.88 s to 51.95 s | 39x | 491 MiB | 316x | 3 |
| pyOpenMS | Human proteome | 51.61 s | 43.34 s to 56.97 s | 40x | 186 MiB | 120x | 3 |

</details>

## Peptidoforms
> <sub>Every form of every tryptic peptide occurrence of the human proteome, 2 missed cleavages, length 7 to 50, Carbamidomethyl fixed on C and Oxidation variable on M, at most 2 per form, each written with its mass.</sub>

The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 452 ms | 2.1 MiB |
| pyOpenMS | 44x | 83x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 452 ms | 371 ms to 454 ms | 1x | 2.1 MiB | 1x | 3 |
| pyOpenMS | Human proteome | 20.00 s | 17.73 s to 21.74 s | 44x | 170 MiB | 83x | 3 |

</details>

## What this does not show

- Every tool runs on one CPU core. Tools that can use more threads are compared at one.
- OpenMS Digestor writes its peptides to a FASTA file rather than rows; no semi-specific mode.
- Times are of one machine at the load recorded below. Each multiple comes from one batch, where every tool of the case saw the same load.

## Reproducibility

<details><summary>How it was measured</summary>

Every tool runs through `zexec` inside one zebrac batch per case, in rotating order after one warmup, pinned to one CPU and held by a systemd scope with a CPU quota and a memory cap. The input is read once before the batch, so every run reads it from the page cache, and every tool writes its output to a file on disk. zebrac gives wall time; zexec records each run's peak memory, CPU time, and page faults for the tool alone. Every lane of a case runs in one zebrac batch, in rotating order, after one warmup, for 5 measured runs, or fewer where a family of long runs declares it; the Runs column gives each batch's count.

</details>

<details><summary>Identity</summary>

- `zpx`: *0.3.0, source at e370321*
- `zig`: *0.16.0*
- `zebrac`: *0.6.2*
- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `kernel`: *Linux 7.3.10-300.fc45.x86_64*
- `load at batch start`: *11.63 to 18.81*
- `Sage`: *0.15.0-beta.2*
- `OpenMS Digestor`: *3.6.0*
- `Pyteomics`: *5.0.2*
- `pyOpenMS`: *3.6.0*
- `RPG`: *2.0.5*
- `AlphaBase`: *1.10.2*

</details>

<details><summary>Commands</summary>

`{in}` is the input FASTA and `{run}` the run's output path; the other fields are the case's settings.

- `zpx`: `zig-out/bin/zpx digest {in} --digest {profile} --missed {missed} --length 7:50 --specificity {spec}`
- `Sage`: `tools/bin/sage-digest {in} sage:trypsin_p {missed} 7 50 tsv {semi}`
- `OpenMS Digestor`: `tools/bin/Digestor -in {in} -out {run}.fasta -enzyme Trypsin -missed_cleavages {missed} -min_length 7 -max_length 50 -threads 1 -no_progress`
- `Pyteomics`: `tools/venv/bin/python -I -B -W ignore tools/adapters/python/digest.py pyteomics {in} {missed} 7 50 {spec}`
- `pyOpenMS`: `tools/venv/bin/python -I -B -W ignore tools/adapters/python/digest.py pyopenms {in} {missed} 7 50 {spec}`
- `RPG`: `tools/bin/rpg -i {in} -e Trypsin -t {missed} -f tsv -n -o {run}.tsv`
- `AlphaBase`: `tools/venv/bin/python -I -B -W ignore tools/adapters/python/digest.py alphabase {in} {missed} 7 50 full`

</details>

<details><summary>Inputs</summary>

| Input | Size | Proteins | Residues | Bytes |
| --- | --- | ---: | ---: | ---: |
| Human | whole | 20,652 | 11,456,418 | 13,735,313 |
| Mouse | whole | 21,860 | 11,801,797 | 14,222,792 |
| Swiss-Prot | 1 MiB | 2,068 | 764,467 | 1,048,532 |
| Swiss-Prot | 10 MiB | 20,940 | 7,609,402 | 10,485,742 |
| Swiss-Prot | 100 MiB | 209,481 | 76,051,964 | 104,856,709 |
| Swiss-Prot | whole | 575,748 | 209,017,843 | 288,201,213 |

</details>

<details><summary>Hardware counters (user space, the inputs of the first speed table, geometric means)</summary>

| Tool | Instructions per residue | Instructions per cycle | Cache misses per MiB | Branch misses per MiB |
| --- | ---: | ---: | ---: | ---: |
| zpx | 77.5 | 2.47 | 11,335 | 199,524 |
| Sage | 372.9 | 2.03 | 140,225 | 1,793,971 |
| OpenMS Digestor | 1444.6 | 1.74 | 1,133,620 | 708,176 |
| Pyteomics | 2583.9 | 2.17 | 8,095,045 | 4,034,427 |
| pyOpenMS | 1847.9 | 1.88 | 6,384,766 | 3,261,651 |

</details>
