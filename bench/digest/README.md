<!-- markdownlint-disable MD013 MD033 MD041 -->

# Digestion
> <sub>`zpx digest` against other tools that digest protein FASTA: 4 of 6 candidates, kept after a screening run. A tool is timed only where its output passes the check: each protein's distinct peptides, the same as zpx's under the zpx definition that matches the tool's rule. Time and memory come from the same run, on one CPU.</sub>

- `zpx`: *0.0.1-dev, source at 3451d86*
- `machine`: *AMD Ryzen 9 3950X 16-Core Processor, Linux 7.3.3-200.fc44.x86_64; one CPU per run*
- `runner`: *zebrac 0.6.2 with zexec*
- `level`: *routine: the families run on every version; the large inputs run with BENCH_LEVEL=heavy*
- `data`:
  - **Reference proteomes**
    - `human`: *Human reference proteome, one protein per gene (UniProt UP000005640); 20,652 proteins, 13 MiB*
    - `mouse`: *Mouse reference proteome, every ambiguity code (UniProt UP000000589); 21,860 proteins, 14 MiB*
  - **Swiss-Prot**
    - `swissprot`: *All of UniProtKB/Swiss-Prot, release 2026_03; nested tiers of 1 MiB, 10 MiB, 100 MiB and 275 MiB, 575,748 proteins in all*
- `date`: *2026-11-16*

## Findings

- **Right answers:** every compared tool writes the peptides zpx writes under the matching settings, on all 41 checks ([Right answers](#right-answers)).
- **Speed:** zpx digests the human proteome in 81.2 ms and the mouse proteome in 82.5 ms, writing every peptide. The fastest other tool, Sage, takes 7x as long ([Speed and memory](#speed-and-memory)).
- **Memory:** zpx peaks at 1.2 MiB; the other tools peak at 27x to 106x as much.
- **Missed cleavages:** from 0 to 3, zpx's time grows 2.5x with the peptides it writes and its memory stays at 1.2 MiB ([Missed cleavages](#missed-cleavages)).
- **Database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 1.3 MiB at every size; Sage grows from 4.7 MiB to 619 MiB ([Database size](#database-size)).
- **Semi-specific digestion:** zpx takes 900 ms and 1.2 MiB on the Human proteome; the fastest other tool, Sage, takes 11x as long ([Semi-specific digestion](#semi-specific-digestion)).
- **Peptidoforms:** zpx takes 461 ms and 1.8 MiB on the Human proteome; the fastest other tool, pyOpenMS, takes 38x as long ([Peptidoforms](#peptidoforms)).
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
| zpx | 56.8 ms | 1.2 MiB | yes |
| Sage | 6.9x | 20x | yes |
| OpenMS Digestor | 30x | 30x | yes |
| pyOpenMS | 35x | 90x | yes |
| Pyteomics | 47x | 99x | yes |
| AlphaBase | 106x | 248x | **no** |
| RPG | 1,509x | 939x | **no** |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's peptides were checked against zpx's on this input first, and all 6 match.

> [!NOTE]
> RPG and AlphaBase are screened but left out of the rest of this page: in the screening table their time and memory pass those of Pyteomics and pyOpenMS, the slowest tools kept. Crux lists a database's distinct peptides rather than each protein's occurrences, a different job; the space suite screens its search-space builder.

## Compared tools
> <sub>Trypsin is not one rule: tools differ on cleaving before proline, after a terminal residue, and at ambiguity codes. zpx names each variant as a definition, and each tool is compared with the one that reproduces it.</sub>

- `zpx 0.0.1-dev` **(subject)**; *writes each protein's peptides as rows*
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

zpx itself takes 81.2 ms and 1.2 MiB on human, 82.5 ms and 1.2 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 79.1 ms on human, 81.1 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 81.2 ms | 1.2 MiB | 82.5 ms | 1.2 MiB |
| Sage | 7x | 27x | 7x | 27x |
| OpenMS Digestor | 31x | 31x | 31x | 31x |
| Pyteomics | 45x | 105x | 46x | 106x |
| pyOpenMS | 35x | 91x | 35x | 91x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 81.2 ms | 81.0 ms to 82.1 ms | 1x | 1.2 MiB | 1x | 5 |
| Sage | Human proteome | 566 ms | 562 ms to 566 ms | 7x | 33.2 MiB | 27x | 5 |
| OpenMS Digestor | Human proteome | 2.55 s | 2.55 s to 2.63 s | 31x | 38.2 MiB | 31x | 5 |
| Pyteomics | Human proteome | 3.68 s | 3.65 s to 3.74 s | 45x | 131 MiB | 105x | 5 |
| pyOpenMS | Human proteome | 2.85 s | 2.83 s to 2.89 s | 35x | 113 MiB | 91x | 5 |
| zpx | Mouse proteome | 82.5 ms | 82.3 ms to 84.3 ms | 1x | 1.2 MiB | 1x | 5 |
| Sage | Mouse proteome | 579 ms | 575 ms to 586 ms | 7x | 34.2 MiB | 27x | 5 |
| OpenMS Digestor | Mouse proteome | 2.59 s | 2.58 s to 2.60 s | 31x | 38.2 MiB | 31x | 5 |
| Pyteomics | Mouse proteome | 3.77 s | 3.74 s to 3.78 s | 46x | 133 MiB | 106x | 5 |
| pyOpenMS | Mouse proteome | 2.88 s | 2.87 s to 2.90 s | 35x | 113 MiB | 91x | 5 |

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
| zpx | 41.9 ms | 104 ms | 2.5x | 1.2 MiB | 1.2 MiB | 1x |
| Sage | 160 ms | 757 ms | 4.7x | 33.2 MiB | 33.2 MiB | 1x |
| OpenMS Digestor | 1.23 s | 3.21 s | 2.6x | 38.0 MiB | 38.0 MiB | 1x |
| Pyteomics | 2.31 s | 4.33 s | 1.9x | 117 MiB | 139 MiB | 1.2x |
| pyOpenMS | 1.45 s | 3.55 s | 2.4x | 113 MiB | 115 MiB | 1x |

<details><summary>Every timed tool and value</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome, 0 missed | 41.9 ms | 41.8 ms to 41.9 ms | 1x | 1.2 MiB | 1x | 5 |
| Sage | Human proteome, 0 missed | 160 ms | 159 ms to 161 ms | 3.8x | 33.2 MiB | 27x | 5 |
| OpenMS Digestor | Human proteome, 0 missed | 1.23 s | 1.23 s to 1.23 s | 29x | 38.0 MiB | 30x | 5 |
| Pyteomics | Human proteome, 0 missed | 2.31 s | 2.30 s to 2.33 s | 55x | 117 MiB | 93x | 5 |
| pyOpenMS | Human proteome, 0 missed | 1.45 s | 1.45 s to 1.46 s | 35x | 113 MiB | 90x | 5 |
| zpx | Human proteome, 1 missed | 61.3 ms | 60.5 ms to 61.9 ms | 1x | 1.2 MiB | 1x | 5 |
| Sage | Human proteome, 1 missed | 378 ms | 375 ms to 381 ms | 6.2x | 33.2 MiB | 27x | 5 |
| OpenMS Digestor | Human proteome, 1 missed | 1.87 s | 1.87 s to 1.99 s | 31x | 38.2 MiB | 31x | 5 |
| Pyteomics | Human proteome, 1 missed | 3.03 s | 3.02 s to 3.11 s | 49x | 124 MiB | 99x | 5 |
| pyOpenMS | Human proteome, 1 missed | 2.16 s | 2.12 s to 2.22 s | 35x | 115 MiB | 92x | 5 |
| zpx | Human proteome, 2 missed | 81.2 ms | 81.0 ms to 82.1 ms | 1x | 1.2 MiB | 1x | 5 |
| Sage | Human proteome, 2 missed | 566 ms | 562 ms to 566 ms | 7x | 33.2 MiB | 27x | 5 |
| OpenMS Digestor | Human proteome, 2 missed | 2.55 s | 2.55 s to 2.63 s | 31x | 38.2 MiB | 31x | 5 |
| Pyteomics | Human proteome, 2 missed | 3.68 s | 3.65 s to 3.74 s | 45x | 131 MiB | 105x | 5 |
| pyOpenMS | Human proteome, 2 missed | 2.85 s | 2.83 s to 2.89 s | 35x | 113 MiB | 91x | 5 |
| zpx | Human proteome, 3 missed | 104 ms | 102 ms to 123 ms | 1x | 1.2 MiB | 1x | 5 |
| Sage | Human proteome, 3 missed | 757 ms | 757 ms to 762 ms | 7.3x | 33.2 MiB | 27x | 5 |
| OpenMS Digestor | Human proteome, 3 missed | 3.21 s | 3.20 s to 3.24 s | 31x | 38.0 MiB | 30x | 5 |
| Pyteomics | Human proteome, 3 missed | 4.33 s | 4.32 s to 4.35 s | 42x | 139 MiB | 112x | 5 |
| pyOpenMS | Human proteome, 3 missed | 3.55 s | 3.52 s to 3.59 s | 34x | 115 MiB | 92x | 5 |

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
| zpx | 144 MiB/s | 190 MiB/s | 1.3 MiB | 1.3 MiB |
| Sage | 25 MiB/s | 27 MiB/s | 4.7 MiB | 619 MiB |
| OpenMS Digestor | 5 MiB/s | 6 MiB/s | 37.9 MiB | 38.2 MiB |

> [!NOTE]
> Only the fastest tools are swept through every size. Pyteomics and pyOpenMS would spend most of the run on the largest tier, so they are timed on the other inputs only.

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 6.9 ms | 6.8 ms to 7.0 ms | 1x | 1.3 MiB | 1x | 3 |
| Sage | Swiss-Prot, 1 MiB | 40.2 ms | 40.1 ms to 40.4 ms | 5.8x | 4.7 MiB | 3.6x | 3 |
| OpenMS Digestor | Swiss-Prot, 1 MiB | 204 ms | 204 ms to 206 ms | 29x | 37.9 MiB | 29x | 3 |
| zpx | Swiss-Prot, 10 MiB | 57.2 ms | 57.1 ms to 61.6 ms | 1x | 1.3 MiB | 1x | 3 |
| Sage | Swiss-Prot, 10 MiB | 409 ms | 390 ms to 415 ms | 7.2x | 24.7 MiB | 19x | 3 |
| OpenMS Digestor | Swiss-Prot, 10 MiB | 1.76 s | 1.73 s to 1.80 s | 31x | 38.0 MiB | 29x | 3 |
| zpx | Swiss-Prot, 100 MiB | 560 ms | 559 ms to 562 ms | 1x | 1.3 MiB | 1x | 3 |
| Sage | Swiss-Prot, 100 MiB | 3.88 s | 3.86 s to 3.88 s | 6.9x | 227 MiB | 173x | 3 |
| OpenMS Digestor | Swiss-Prot, 100 MiB | 17.07 s | 16.93 s to 17.09 s | 30x | 38.0 MiB | 29x | 3 |
| zpx | Swiss-Prot, all | 1.44 s | 1.43 s to 1.45 s | 1x | 1.3 MiB | 1x | 3 |
| Sage | Swiss-Prot, all | 10.28 s | 10.27 s to 10.29 s | 7.1x | 619 MiB | 473x | 3 |
| OpenMS Digestor | Swiss-Prot, all | 46.89 s | 45.97 s to 47.21 s | 32x | 38.2 MiB | 29x | 3 |

</details>

## Semi-specific digestion
> <sub>The human proteome with one end of each peptide free, within the same length bounds: far more peptides from the same proteins.</sub>

zpx writes 44,646,963 peptides here, 17x as many as the tryptic run of the same input under the same settings. The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 900 ms | 1.2 MiB |
| Sage | 11x | 54x |
| Pyteomics | 47x | 391x |
| pyOpenMS | 40x | 148x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 900 ms | 874 ms to 905 ms | 1x | 1.2 MiB | 1x | 3 |
| Sage | Human proteome | 9.99 s | 9.84 s to 10.02 s | 11x | 68.0 MiB | 54x | 3 |
| Pyteomics | Human proteome | 41.95 s | 40.46 s to 42.40 s | 47x | 489 MiB | 391x | 3 |
| pyOpenMS | Human proteome | 36.29 s | 35.19 s to 36.44 s | 40x | 184 MiB | 148x | 3 |

</details>

## Peptidoforms
> <sub>Every form of every tryptic peptide occurrence of the human proteome, 2 missed cleavages, length 7 to 50, Carbamidomethyl fixed on C and Oxidation variable on M, at most 2 per form, each written with its mass.</sub>

The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 461 ms | 1.8 MiB |
| pyOpenMS | 38x | 96x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 461 ms | 458 ms to 462 ms | 1x | 1.8 MiB | 1x | 3 |
| pyOpenMS | Human proteome | 17.58 s | 17.55 s to 17.97 s | 38x | 168 MiB | 96x | 3 |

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

- `zpx`: *0.0.1-dev, source at 3451d86*
- `zig`: *0.16.0*
- `zebrac`: *0.6.2*
- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `kernel`: *Linux 7.3.3-200.fc44.x86_64*
- `load at batch start`: *1.48 to 7.97*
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
| zpx | 80.5 | 3.27 | 2,073 | 196,172 |
| Sage | 380.4 | 2.24 | 50,561 | 1,787,244 |
| OpenMS Digestor | 1445.3 | 2.00 | 387,917 | 630,024 |
| Pyteomics | 2691.7 | 2.37 | 7,681,036 | 4,097,824 |
| pyOpenMS | 1907.9 | 2.18 | 5,576,153 | 3,091,113 |

</details>
