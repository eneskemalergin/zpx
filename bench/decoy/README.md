<!-- markdownlint-disable MD013 MD033 MD041 -->

# Decoys
> <sub>`zpx decoy` against other tools that write decoy protein databases: 5 of 5 candidates, kept after a screening run. A tool is timed only where its output passes the check: each protein's decoy, the same as zpx's under the zpx settings that reproduce the tool's method, and each target unchanged. Time and memory come from the same run, on one CPU.</sub>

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

- **Right answers:** every compared tool writes the decoys zpx writes under the matching settings, on all 41 checks ([Right answers](#right-answers)).
- **Speed:** zpx writes the target-decoy database of the human proteome in 7.9 ms and the mouse proteome in 8.0 ms, every target followed by its decoy. The fastest other tool, OpenMS DecoyDatabase, takes 33x as long ([Reversed proteins](#reversed-proteins)); over every decoy method, the closest any other tool comes is 33x.
- **Memory:** zpx peaks at 1.3 MiB; the other tools peak at 44x to 188x as much.
- **Database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 1.3 MiB at every size; OpenMS DecoyDatabase grows from 38.9 MiB to 513 MiB ([Database size](#database-size)).
- **Peptide overlap by database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 9.8 MiB to 18.9 MiB; DecoyPyrat grows from 25.1 MiB to 1,457 MiB ([Peptide overlap by database size](#peptide-overlap-by-database-size)).
- **Peptide overlap:** zpx takes 1.07 s and 15.5 MiB on the Human proteome; the fastest other tool, Pyteomics, takes 9.2x as long ([Peptide overlap](#peptide-overlap)).
- **Entrapment proteins:** zpx takes 338 ms and 23.3 MiB on the Human proteome; pyOpenMS shufflePeptides, descriptive, takes 14x as long ([Entrapment proteins](#entrapment-proteins)).
- **Malformed input:** zpx is right on 33 of 33 edge inputs. Other tools accept malformed inputs and exit 0: Pyteomics 11, pyOpenMS 8, OpenMS DecoyDatabase 7.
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
| zpx | 7.3 ms | 1.3 MiB | yes |
| OpenMS DecoyDatabase | 29x | 41x | yes |
| Pyteomics | 66x | 86x | yes |
| pyOpenMS | 103x | 124x | yes |
| DecoyPyrat | 228x | 80x | yes |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's decoys were checked against zpx's on this input first, and all 4 match.

> [!NOTE]
> Every candidate here writes a decoy protein database and is kept. AlphaBase and Crux also make decoys, but of peptides inside their own search setup rather than as a protein database, so they are not candidates for this job.

## Compared tools
> <sub>A decoy method is a family of rules: tools differ on terminal residues, on where a cleavage residue goes, and on how they shuffle. Each tool is compared with the zpx settings that reproduce its method.</sub>

- `zpx 0.0.1-dev` **(subject)**; *writes each target and its decoy as FASTA*
- `OpenMS DecoyDatabase 3.6.0` **(same output)**; *compared with `zpx decoy --method reverse --order decoys-only`, `zpx decoy --method pseudo-reverse --cut-after KRX --order decoys-only`, `zpx decoy --method shuffle --order decoys-only`*
- `Pyteomics 5.0.2` **(same output)**; *compared with `zpx decoy --method reverse`, `zpx decoy --method shuffle`, `zpx decoy after-kr-missed-2`*
- `pyOpenMS 3.6.0` **(same output)**; *compared with `zpx decoy --method reverse`, `zpx decoy --method pseudo-reverse --cut-after KRX`, `zpx decoy --method shuffle`, `zpx decoy after-krx-missed-2`*
- `pyOpenMS shufflePeptides 3.6.0` **(descriptive)**; *compared with `zpx decoy --entrapment-copies 1 --digest trypsin`*; *retries a shuffle that is too like its own peptide, never checking it against the other target peptides as zpx does, so it does less work*
- `DecoyPyrat 1.0.1` **(same output)**; *compared with `zpx decoy --method reverse-switch --cut-after KR --order decoys-only`, `zpx decoy after-kr-full`*

> [!IMPORTANT]
> A *descriptive* tool does the job its own way, as its note says: it writes another format that is turned into the same rows, or it does less of the work. Its time is shown, with hollow marks in the figures, and never ranked.

## Right answers
> <sub>Each tool's decoys, protein by protein, compared with zpx's under the matching settings before any of it is timed; shuffled decoys, which no two tools draw alike, are compared by residue composition. The edge inputs are small files where FASTA readers disagree: each cell is what the tool did, its tint whether that was right.</sub>

Every compared tool wrote zpx's decoys on all 41 checks, up to 1,151,496 rows on the largest input.

Rows that differ by a declared cause, which the check accepts, summed over each section's inputs:

| Tool | Section | Cause | Rows |
| --- | --- | --- | ---: |
| OpenMS DecoyDatabase | Peptide-level reversal | `terminal-kept` | 72,026 |
| OpenMS DecoyDatabase | Shuffled proteins | `mutated` | 17,332 |
| DecoyPyrat | Reverse and switch | `switch-wrap` | 11,152 |

> [!CAUTION]
> On the edge inputs below, OpenMS DecoyDatabase, Pyteomics and pyOpenMS accept malformed FASTA and exit 0, so a pipeline cannot tell its output came from a broken file.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small edge-case inputs" width="100%">
</picture>

| Tool | Right | Refused valid | Passed malformed | Crashed | Tool's choice |
| --- | ---: | ---: | ---: | ---: | ---: |
| zpx | 33 | 0 | 0 | 0 | 0 |
| OpenMS DecoyDatabase | 18 | 3 | 7 | 0 | 5 |
| Pyteomics | 17 | 0 | 11 | 0 | 5 |
| pyOpenMS | 20 | 0 | 8 | 0 | 5 |

> [!NOTE]
> A cell is `accept` or `reject` (the exit status), `wrong: accept` (a malformed input passed with exit 0), or `crash (signal N)`. The last rows have no single right answer: FASTA leaves them to the tool, and zpx's choice is shown beside the others'.

<details><summary>Every check</summary>

Each tool is compared with zpx under the settings that match its own, so the row counts differ between tools.

| Tool | Input | Compared with | Rows | Differing | Check |
| --- | --- | --- | ---: | ---: | --- |
| OpenMS DecoyDatabase | Human proteome, reverse | `zpx decoy --method reverse --order decoys-only` | 20,652 | 0 | pass |
| Pyteomics | Human proteome, reverse | `zpx decoy --method reverse` | 41,304 | 0 | pass |
| pyOpenMS | Human proteome, reverse | `zpx decoy --method reverse` | 41,304 | 0 | pass |
| OpenMS DecoyDatabase | Mouse proteome, reverse | `zpx decoy --method reverse --order decoys-only` | 21,860 | 0 | pass |
| Pyteomics | Mouse proteome, reverse | `zpx decoy --method reverse` | 43,720 | 0 | pass |
| pyOpenMS | Mouse proteome, reverse | `zpx decoy --method reverse` | 43,720 | 0 | pass |
| OpenMS DecoyDatabase | Human proteome, pseudo-reverse | `zpx decoy --method pseudo-reverse --cut-after KRX --order decoys-only` | 20,652 | 35,126 | pass |
| pyOpenMS | Human proteome, pseudo-reverse | `zpx decoy --method pseudo-reverse --cut-after KRX` | 41,304 | 0 | pass |
| OpenMS DecoyDatabase | Mouse proteome, pseudo-reverse | `zpx decoy --method pseudo-reverse --cut-after KRX --order decoys-only` | 21,860 | 36,900 | pass |
| pyOpenMS | Mouse proteome, pseudo-reverse | `zpx decoy --method pseudo-reverse --cut-after KRX` | 43,720 | 0 | pass |
| OpenMS DecoyDatabase | Human proteome, shuffle | `zpx decoy --method shuffle --order decoys-only` | 20,652 | 17,332 | pass |
| Pyteomics | Human proteome, shuffle | `zpx decoy --method shuffle` | 41,304 | 0 | pass |
| pyOpenMS | Human proteome, shuffle | `zpx decoy --method shuffle` | 41,304 | 0 | pass |
| DecoyPyrat | Human proteome, reverse-switch | `zpx decoy --method reverse-switch --cut-after KR --order decoys-only` | 20,652 | 5,292 | pass |
| DecoyPyrat | Mouse proteome, reverse-switch | `zpx decoy --method reverse-switch --cut-after KR --order decoys-only` | 21,860 | 5,860 | pass |
| OpenMS DecoyDatabase | Swiss-Prot, 1 MiB | `zpx decoy --method reverse --order decoys-only` | 2,068 | 0 | pass |
| Pyteomics | Swiss-Prot, 1 MiB | `zpx decoy --method reverse` | 4,136 | 0 | pass |
| pyOpenMS | Swiss-Prot, 1 MiB | `zpx decoy --method reverse` | 4,136 | 0 | pass |
| OpenMS DecoyDatabase | Swiss-Prot, 10 MiB | `zpx decoy --method reverse --order decoys-only` | 20,940 | 0 | pass |
| Pyteomics | Swiss-Prot, 10 MiB | `zpx decoy --method reverse` | 41,880 | 0 | pass |
| pyOpenMS | Swiss-Prot, 10 MiB | `zpx decoy --method reverse` | 41,880 | 0 | pass |
| OpenMS DecoyDatabase | Swiss-Prot, 100 MiB | `zpx decoy --method reverse --order decoys-only` | 209,481 | 0 | pass |
| Pyteomics | Swiss-Prot, 100 MiB | `zpx decoy --method reverse` | 418,962 | 0 | pass |
| pyOpenMS | Swiss-Prot, 100 MiB | `zpx decoy --method reverse` | 418,962 | 0 | pass |
| OpenMS DecoyDatabase | Swiss-Prot, all | `zpx decoy --method reverse --order decoys-only` | 575,748 | 0 | pass |
| Pyteomics | Swiss-Prot, all | `zpx decoy --method reverse` | 1,151,496 | 0 | pass |
| pyOpenMS | Swiss-Prot, all | `zpx decoy --method reverse` | 1,151,496 | 0 | pass |
| Pyteomics | Human proteome, overlap | `zpx decoy after-kr-missed-2` | 6 | 0 | pass |
| pyOpenMS | Human proteome, overlap | `zpx decoy after-krx-missed-2` | 6 | 0 | pass |
| Pyteomics | Mouse proteome, overlap | `zpx decoy after-kr-missed-2` | 6 | 0 | pass |
| pyOpenMS | Mouse proteome, overlap | `zpx decoy after-krx-missed-2` | 6 | 0 | pass |
| DecoyPyrat | Swiss-Prot, 1 MiB | `zpx decoy after-kr-full` | 1 | 0 | pass |
| DecoyPyrat | Swiss-Prot, 10 MiB | `zpx decoy after-kr-full` | 1 | 0 | pass |
| DecoyPyrat | Swiss-Prot, 100 MiB | `zpx decoy after-kr-full` | 1 | 0 | pass |
| DecoyPyrat | Swiss-Prot, all | `zpx decoy after-kr-full` | 1 | 0 | pass |
| pyOpenMS shufflePeptides | Human proteome, entrapment | `zpx decoy --entrapment-copies 1 --digest trypsin` | 82,608 | 0 | pass |
| pyOpenMS shufflePeptides | Swiss-Prot, 10 MiB, entrapment | `zpx decoy --entrapment-copies 1 --digest trypsin` | 83,760 | 0 | pass |

</details>

## Speed and memory
> <sub>Every tool runs on one CPU with the input in the page cache. The overview pools every timed input of this job; each section below is one decoy method, and the sections after them that do other work have their own tables.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/overview-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/overview-light.png">
  <img src="results/figures/overview-light.png" alt="Time and memory relative to zpx" width="100%">
</picture>

### Reversed proteins
> <sub>Each protein read backwards, the decoy method most search engines default to.</sub>

zpx itself takes 7.9 ms and 1.3 MiB on human, 8.0 ms and 1.3 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 7.2 ms on human, 7.4 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 7.9 ms | 1.3 MiB | 8.0 ms | 1.3 MiB |
| OpenMS DecoyDatabase | 33x | 44x | 34x | 45x |
| Pyteomics | 63x | 86x | 61x | 86x |
| pyOpenMS | 97x | 125x | 98x | 125x |

### Peptide-level reversal
> <sub>Each segment between Trypsin/P sites read backwards, its cleavage residue kept in place, so a decoy peptide keeps its target's mass and terminal residue.</sub>

zpx itself takes 20.6 ms and 1.3 MiB on human, 21.2 ms and 1.3 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 19.9 ms on human, 20.5 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 20.6 ms | 1.3 MiB | 21.2 ms | 1.3 MiB |
| OpenMS DecoyDatabase | 97x | 45x | 96x | 45x |
| pyOpenMS | 81x | 126x | 79x | 125x |

### Shuffled proteins
> <sub>Each protein's residues permuted; every tool draws its own permutation, so the check holds each decoy to its target's residues.</sub>

zpx itself takes 31.4 ms and 1.3 MiB on human; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 30.5 ms on human; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 31.4 ms | 1.3 MiB |
| OpenMS DecoyDatabase | 187x | 45x |
| Pyteomics | 85x | 86x |
| pyOpenMS | 166x | 188x |

### Reverse and switch
> <sub>Each protein reversed, then each K and R moved past its neighbor back to the C-terminal side of its bond: DecoyPyrat's method, made without its shuffling or isobaric changes.</sub>

zpx itself takes 12.3 ms and 1.4 MiB on human, 12.7 ms and 1.4 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 11.8 ms on human, 12.1 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 12.3 ms | 1.4 MiB | 12.7 ms | 1.4 MiB |
| DecoyPyrat | 195x | 126x | 195x | 126x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 7.9 ms | 7.8 ms to 8.1 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 258 ms | 257 ms to 260 ms | 33x | 57.6 MiB | 44x | 5 |
| Pyteomics | Human proteome | 494 ms | 493 ms to 495 ms | 63x | 112 MiB | 86x | 5 |
| pyOpenMS | Human proteome | 762 ms | 755 ms to 773 ms | 97x | 162 MiB | 125x | 5 |
| zpx | Mouse proteome | 8.0 ms | 7.8 ms to 8.2 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Mouse proteome | 270 ms | 265 ms to 335 ms | 34x | 58.5 MiB | 45x | 5 |
| Pyteomics | Mouse proteome | 492 ms | 488 ms to 536 ms | 61x | 112 MiB | 86x | 5 |
| pyOpenMS | Mouse proteome | 789 ms | 760 ms to 842 ms | 98x | 162 MiB | 125x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 20.6 ms | 20.6 ms to 20.8 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 2.00 s | 2.00 s to 2.05 s | 97x | 57.9 MiB | 45x | 5 |
| pyOpenMS | Human proteome | 1.67 s | 1.66 s to 1.69 s | 81x | 163 MiB | 126x | 5 |
| zpx | Mouse proteome | 21.2 ms | 21.1 ms to 21.3 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Mouse proteome | 2.05 s | 2.04 s to 2.07 s | 96x | 58.6 MiB | 45x | 5 |
| pyOpenMS | Mouse proteome | 1.69 s | 1.68 s to 1.73 s | 79x | 163 MiB | 125x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 31.4 ms | 31.3 ms to 32.9 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 5.87 s | 5.83 s to 6.08 s | 187x | 58.0 MiB | 45x | 5 |
| Pyteomics | Human proteome | 2.67 s | 2.65 s to 2.72 s | 85x | 112 MiB | 86x | 5 |
| pyOpenMS | Human proteome | 5.21 s | 5.21 s to 5.34 s | 166x | 244 MiB | 188x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 12.3 ms | 12.3 ms to 12.6 ms | 1x | 1.4 MiB | 1x | 5 |
| DecoyPyrat | Human proteome | 2.41 s | 2.40 s to 2.42 s | 195x | 171 MiB | 126x | 5 |
| zpx | Mouse proteome | 12.7 ms | 12.7 ms to 13.0 ms | 1x | 1.4 MiB | 1x | 5 |
| DecoyPyrat | Mouse proteome | 2.48 s | 2.48 s to 2.48 s | 195x | 171 MiB | 126x | 5 |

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
| zpx | 504 MiB/s | 1870 MiB/s | 1.3 MiB | 1.3 MiB |
| OpenMS DecoyDatabase | 20 MiB/s | 52 MiB/s | 38.9 MiB | 513 MiB |
| Pyteomics | 3 MiB/s | 95 MiB/s | 111 MiB | 112 MiB |
| pyOpenMS | 2 MiB/s | 48 MiB/s | 161 MiB | 162 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 2.0 ms | 1.7 ms to 2.2 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 1 MiB | 49.4 ms | 49.0 ms to 51.4 ms | 25x | 38.9 MiB | 30x | 3 |
| Pyteomics | Swiss-Prot, 1 MiB | 375 ms | 373 ms to 376 ms | 189x | 111 MiB | 86x | 3 |
| pyOpenMS | Swiss-Prot, 1 MiB | 496 ms | 495 ms to 515 ms | 250x | 161 MiB | 124x | 3 |
| zpx | Swiss-Prot, 10 MiB | 7.0 ms | 6.7 ms to 7.3 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 10 MiB | 213 ms | 212 ms to 213 ms | 30x | 53.1 MiB | 41x | 3 |
| Pyteomics | Swiss-Prot, 10 MiB | 464 ms | 464 ms to 490 ms | 67x | 111 MiB | 86x | 3 |
| pyOpenMS | Swiss-Prot, 10 MiB | 679 ms | 678 ms to 699 ms | 97x | 161 MiB | 124x | 3 |
| zpx | Swiss-Prot, 100 MiB | 57.8 ms | 57.8 ms to 60.1 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 100 MiB | 1.99 s | 1.96 s to 1.99 s | 34x | 208 MiB | 161x | 3 |
| Pyteomics | Swiss-Prot, 100 MiB | 1.37 s | 1.36 s to 1.38 s | 24x | 112 MiB | 86x | 3 |
| pyOpenMS | Swiss-Prot, 100 MiB | 2.50 s | 2.46 s to 2.53 s | 43x | 162 MiB | 125x | 3 |
| zpx | Swiss-Prot, all | 147 ms | 146 ms to 151 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, all | 5.29 s | 5.26 s to 5.30 s | 36x | 513 MiB | 396x | 3 |
| Pyteomics | Swiss-Prot, all | 2.89 s | 2.88 s to 2.91 s | 20x | 112 MiB | 86x | 3 |
| pyOpenMS | Swiss-Prot, all | 5.76 s | 5.75 s to 5.78 s | 39x | 162 MiB | 125x | 3 |

</details>

## Peptide overlap
> <sub>Each tool writes every protein reversed and counts distinct target and decoy peptides, those held by two or more proteins, and the target peptides also among the decoys, exactly and I read as L: up to 2 missed cleavages, 7 to 50 residues, cut after K and R (pyOpenMS's Trypsin/P also cuts after X, so it is compared under that rule).</sub>

The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 1.07 s | 15.5 MiB | 1.04 s | 15.5 MiB |
| Pyteomics | 9.2x | 71x | 9x | 71x |
| pyOpenMS | 9.3x | 74x | 9.3x | 74x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 1.07 s | 1.06 s to 1.07 s | 1x | 15.5 MiB | 1x | 3 |
| Pyteomics | Human proteome | 9.79 s | 9.73 s to 9.88 s | 9.2x | 1,103 MiB | 71x | 3 |
| pyOpenMS | Human proteome | 9.96 s | 9.94 s to 10.02 s | 9.3x | 1,144 MiB | 74x | 3 |
| zpx | Mouse proteome | 1.04 s | 1.04 s to 1.06 s | 1x | 15.5 MiB | 1x | 3 |
| Pyteomics | Mouse proteome | 9.42 s | 9.32 s to 9.46 s | 9x | 1,110 MiB | 71x | 3 |
| pyOpenMS | Mouse proteome | 9.70 s | 9.66 s to 9.80 s | 9.3x | 1,152 MiB | 74x | 3 |

</details>

## Peptide overlap by database size
> <sub>Swiss-Prot in nested tiers under the one definition DecoyPyrat digests with: fully cleaved after K and R, 5 residues or more; the count compared is the target peptides also among the decoys, I read as L, the one DecoyPyrat reports. DecoyPyrat holds every target and decoy peptide in memory; zpx groups them in fixed memory, past which they go to scratch disk.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/overlap-scaling-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/overlap-scaling-light.png">
  <img src="results/figures/overlap-scaling-light.png" alt="Throughput and memory by input size" width="100%">
</picture>

| Tool | Throughput, smallest | Throughput, largest | Memory, smallest | Memory, largest |
| --- | ---: | ---: | ---: | ---: |
| zpx | 39 MiB/s | 40 MiB/s | 9.8 MiB | 18.8 MiB |
| DecoyPyrat | 9 MiB/s | 14 MiB/s | 25.1 MiB | 1,457 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 26.0 ms | 25.8 ms to 26.9 ms | 1x | 9.8 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 1 MiB | 112 ms | 112 ms to 113 ms | 4.3x | 25.1 MiB | 2.6x | 3 |
| zpx | Swiss-Prot, 10 MiB | 251 ms | 250 ms to 252 ms | 1x | 18.9 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 10 MiB | 805 ms | 804 ms to 827 ms | 3.2x | 102 MiB | 5.4x | 3 |
| zpx | Swiss-Prot, 100 MiB | 2.46 s | 2.46 s to 2.53 s | 1x | 18.9 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 100 MiB | 7.87 s | 7.86 s to 7.88 s | 3.2x | 698 MiB | 37x | 3 |
| zpx | Swiss-Prot, all | 6.79 s | 6.66 s to 6.80 s | 1x | 18.8 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, all | 19.09 s | 19.07 s to 19.10 s | 2.8x | 1,457 MiB | 77x | 3 |

</details>

## Entrapment proteins
> <sub>Each tool writes every target, its reversed decoy, one entrapment protein of shuffled tryptic peptides, and that protein's decoy. zpx shuffles each piece again while it equals any target piece of 5 or more residues, I read as L; pyOpenMS shufflePeptides retries against the piece's own sequence only.</sub>

The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory | Swiss-Prot time | Swiss-Prot memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 338 ms | 23.3 MiB | 234 ms | 23.0 MiB |
| pyOpenMS shufflePeptides | 14x | 10x | 15x | 9.5x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 338 ms | 338 ms to 346 ms | 1x | 23.3 MiB | 1x | 5 |
| pyOpenMS shufflePeptides | Human proteome | 4.75 s | 4.74 s to 4.81 s | 14x | 243 MiB | 10x | 5 |
| zpx | Swiss-Prot, 10 MiB | 234 ms | 234 ms to 235 ms | 1x | 23.0 MiB | 1x | 5 |
| pyOpenMS shufflePeptides | Swiss-Prot, 10 MiB | 3.41 s | 3.40 s to 3.43 s | 15x | 218 MiB | 9.5x | 5 |

</details>

## Decoy quality
> <sub>Untimed. Each tool's database for each method, on the human proteome, counted by zpx check under one definition: trypsin, 2 missed cleavages, length 7 to 50. Each share is of the distinct decoy peptides. A decoy peptide that is also a target peptide can only ever match as a target, and fewer distinct decoys than targets thins the decoy side; neither number is an FDR claim.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/extra-quality-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/extra-quality-light.png">
  <img src="results/figures/extra-quality-light.png" alt="Decoy quality" width="100%">
</picture>

| Method | Tool | Input | Target peptides | Decoy peptides | Also targets | Share | Also targets, I = L | Share, I = L | Decoys over targets |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Reversed proteins | zpx | Human proteome | 2,407,698 | 2,410,634 | 1,220 | 0.05% | 2,047 | 0.08% | 1.001 |
| Reversed proteins | OpenMS DecoyDatabase | Human proteome | 2,407,698 | 2,410,634 | 1,220 | 0.05% | 2,047 | 0.08% | 1.001 |
| Reversed proteins | Pyteomics | Human proteome | 2,407,698 | 2,410,634 | 1,220 | 0.05% | 2,047 | 0.08% | 1.001 |
| Reversed proteins | pyOpenMS | Human proteome | 2,407,698 | 2,410,634 | 1,220 | 0.05% | 2,047 | 0.08% | 1.001 |
| Peptide-level reversal | zpx | Human proteome | 2,407,698 | 2,414,365 | 4,920 | 0.20% | 6,091 | 0.25% | 1.003 |
| Peptide-level reversal | OpenMS DecoyDatabase | Human proteome | 2,407,698 | 2,412,557 | 4,939 | 0.20% | 6,113 | 0.25% | 1.002 |
| Peptide-level reversal | pyOpenMS | Human proteome | 2,407,698 | 2,414,365 | 4,920 | 0.20% | 6,091 | 0.25% | 1.003 |
| Shuffled proteins | zpx | Human proteome | 2,407,698 | 2,650,133 | 554 | 0.02% | 1,191 | 0.04% | 1.101 |
| Shuffled proteins | OpenMS DecoyDatabase | Human proteome | 2,407,698 | 2,408,503 | 1,036 | 0.04% | 2,001 | 0.08% | 1.000 |
| Shuffled proteins | Pyteomics | Human proteome | 2,407,698 | 2,650,828 | 628 | 0.02% | 1,217 | 0.05% | 1.101 |
| Shuffled proteins | pyOpenMS | Human proteome | 2,407,698 | 2,408,515 | 2,166 | 0.09% | 3,043 | 0.13% | 1.000 |
| Reverse and switch | zpx | Human proteome | 2,407,698 | 2,411,140 | 1,058 | 0.04% | 1,827 | 0.08% | 1.001 |
| Reverse and switch | DecoyPyrat | Human proteome | 2,407,698 | 2,412,018 | 1,059 | 0.04% | 1,829 | 0.08% | 1.002 |

## What this does not show

- Every tool runs on one CPU core. Tools that can use more threads are compared at one.
- pyOpenMS shufflePeptides retries a shuffle that is too like its own peptide, never checking it against the other target peptides as zpx does, so it does less work.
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
- `load at batch start`: *1.69 to 5.72*
- `OpenMS DecoyDatabase`: *3.6.0*
- `Pyteomics`: *5.0.2*
- `pyOpenMS`: *3.6.0*
- `pyOpenMS shufflePeptides`: *3.6.0*
- `DecoyPyrat`: *1.0.1*

</details>

<details><summary>Commands</summary>

`{in}` is the input FASTA and `{run}` the run's output path; the other fields are the case's settings.

- `zpx`: `zig-out/bin/zpx decoy {in} {profile}`
- `OpenMS DecoyDatabase`: `tools/bin/DecoyDatabase -in {in} -out {run}.fasta -decoy_string rev_ -Decoy:keepPeptideNTerm false -threads 1 -no_progress`
- `Pyteomics`: `tools/venv/bin/python -I -B -W ignore tools/adapters/python/decoy.py pyteomics reverse {in}`
- `pyOpenMS`: `tools/venv/bin/python -I -B -W ignore tools/adapters/python/decoy.py pyopenms reverse {in}`
- `pyOpenMS shufflePeptides`: `tools/venv/bin/python -I -B -W ignore tools/adapters/python/overlap.py pyopenms entrapment {in}`
- `DecoyPyrat`: `tools/bin/decoypyrat {in} -c KR -x -i -k -d rev -o {run}.fasta -t {run}.tmp`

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
| zpx | 4.4 | 2.62 | 924 | 10,242 |
| OpenMS DecoyDatabase | 109.4 | 2.16 | 156,931 | 160,747 |
| Pyteomics | 199.0 | 1.51 | 2,448,540 | 815,915 |
| pyOpenMS | 364.9 | 1.70 | 3,253,444 | 1,052,191 |

</details>
