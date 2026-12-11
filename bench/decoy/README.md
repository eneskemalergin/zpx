<!-- markdownlint-disable MD013 MD033 MD041 -->

# Decoys
> <sub>`zpx decoy` against other tools that write decoy protein databases: 5 of 5 candidates, kept after a screening run. A tool is timed only where its output passes the check: each protein's decoy, the same as zpx's under the zpx settings that reproduce the tool's method, and each target unchanged. Time and memory come from the same run, on one CPU.</sub>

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

- **Right answers:** every compared tool writes the decoys zpx writes under the matching settings, on all 41 checks ([Right answers](#right-answers)).
- **Speed:** zpx writes the target-decoy database of the human proteome in 7.5 ms and the mouse proteome in 7.3 ms, every target followed by its decoy. The fastest other tool, OpenMS DecoyDatabase, takes 33x as long ([Reversed proteins](#reversed-proteins)); over every decoy method, the closest any other tool comes is 32x.
- **Memory:** zpx peaks at 1.3 MiB; the other tools peak at 38x to 188x as much.
- **Database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 1.3 MiB at every size; OpenMS DecoyDatabase grows from 40.5 MiB to 515 MiB ([Database size](#database-size)).
- **Peptide overlap by database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 10.3 MiB to 19.1 MiB; DecoyPyrat grows from 26.9 MiB to 1,458 MiB ([Peptide overlap by database size](#peptide-overlap-by-database-size)).
- **Peptide overlap:** zpx takes 818 ms and 15.8 MiB on the Human proteome; the fastest other tool, Pyteomics, takes 13x as long ([Peptide overlap](#peptide-overlap)).
- **Entrapment proteins:** zpx takes 317 ms and 15.6 MiB on the Human proteome; pyOpenMS shufflePeptides, descriptive, takes 16x as long ([Entrapment proteins](#entrapment-proteins)).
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
| zpx | 6.4 ms | 1.3 MiB | yes |
| OpenMS DecoyDatabase | 31x | 42x | yes |
| Pyteomics | 70x | 87x | yes |
| pyOpenMS | 101x | 125x | yes |
| DecoyPyrat | 221x | 81x | yes |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's decoys were checked against zpx's on this input first, and all 4 match.

> [!NOTE]
> Every candidate here writes a decoy protein database and is kept. AlphaBase and Crux also make decoys, but of peptides inside their own search setup rather than as a protein database, so they are not candidates for this job.

## Compared tools
> <sub>A decoy method is a family of rules: tools differ on terminal residues, on where a cleavage residue goes, and on how they shuffle. Each tool is compared with the zpx settings that reproduce its method.</sub>

- `zpx 0.3.0` **(subject)**; *writes each target and its decoy as FASTA*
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

zpx itself takes 7.5 ms and 1.3 MiB on human, 7.3 ms and 1.3 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 6.9 ms on human, 6.6 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 7.5 ms | 1.3 MiB | 7.3 ms | 1.3 MiB |
| OpenMS DecoyDatabase | 32x | 46x | 34x | 46x |
| Pyteomics | 63x | 87x | 66x | 87x |
| pyOpenMS | 99x | 125x | 102x | 125x |

### Peptide-level reversal
> <sub>Each segment between Trypsin/P sites read backwards, its cleavage residue kept in place, so a decoy peptide keeps its target's mass and terminal residue.</sub>

zpx itself takes 18.5 ms and 1.6 MiB on human, 18.8 ms and 1.6 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 17.8 ms on human, 18.1 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 18.5 ms | 1.6 MiB | 18.8 ms | 1.6 MiB |
| OpenMS DecoyDatabase | 103x | 38x | 99x | 39x |
| pyOpenMS | 82x | 106x | 79x | 106x |

### Shuffled proteins
> <sub>Each protein's residues permuted; every tool draws its own permutation, so the check holds each decoy to its target's residues.</sub>

zpx itself takes 39.3 ms and 1.3 MiB on human; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 27.6 ms on human; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 39.3 ms | 1.3 MiB |
| OpenMS DecoyDatabase | 216x | 46x |
| Pyteomics | 83x | 87x |
| pyOpenMS | 197x | 188x |

### Reverse and switch
> <sub>Each protein reversed, then each K and R moved past its neighbor back to the C-terminal side of its bond: DecoyPyrat's method, made without its shuffling or isobaric changes.</sub>

zpx itself takes 12.1 ms and 1.6 MiB on human, 12.0 ms and 1.6 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 11.3 ms on human, 11.2 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 12.1 ms | 1.6 MiB | 12.0 ms | 1.6 MiB |
| DecoyPyrat | 191x | 111x | 188x | 111x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 7.5 ms | 7.3 ms to 8.1 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 236 ms | 233 ms to 251 ms | 32x | 59.3 MiB | 46x | 5 |
| Pyteomics | Human proteome | 472 ms | 471 ms to 485 ms | 63x | 113 MiB | 87x | 5 |
| pyOpenMS | Human proteome | 744 ms | 706 ms to 761 ms | 99x | 163 MiB | 125x | 5 |
| zpx | Mouse proteome | 7.3 ms | 7.1 ms to 7.3 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Mouse proteome | 248 ms | 247 ms to 272 ms | 34x | 60.0 MiB | 46x | 5 |
| Pyteomics | Mouse proteome | 481 ms | 478 ms to 580 ms | 66x | 113 MiB | 87x | 5 |
| pyOpenMS | Mouse proteome | 742 ms | 727 ms to 791 ms | 102x | 163 MiB | 125x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 18.5 ms | 18.5 ms to 20.4 ms | 1x | 1.6 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 1.90 s | 1.88 s to 2.49 s | 103x | 59.6 MiB | 38x | 5 |
| pyOpenMS | Human proteome | 1.53 s | 1.52 s to 1.58 s | 82x | 164 MiB | 106x | 5 |
| zpx | Mouse proteome | 18.8 ms | 18.6 ms to 20.4 ms | 1x | 1.6 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Mouse proteome | 1.85 s | 1.83 s to 2.32 s | 99x | 60.3 MiB | 39x | 5 |
| pyOpenMS | Mouse proteome | 1.48 s | 1.48 s to 1.49 s | 79x | 164 MiB | 106x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 39.3 ms | 32.9 ms to 49.0 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 8.48 s | 5.43 s to 8.84 s | 216x | 59.6 MiB | 46x | 5 |
| Pyteomics | Human proteome | 3.26 s | 2.04 s to 3.56 s | 83x | 113 MiB | 87x | 5 |
| pyOpenMS | Human proteome | 7.72 s | 4.90 s to 8.69 s | 197x | 245 MiB | 188x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 12.1 ms | 11.9 ms to 13.5 ms | 1x | 1.6 MiB | 1x | 5 |
| DecoyPyrat | Human proteome | 2.30 s | 2.23 s to 2.38 s | 191x | 172 MiB | 111x | 5 |
| zpx | Mouse proteome | 12.0 ms | 11.8 ms to 14.3 ms | 1x | 1.6 MiB | 1x | 5 |
| DecoyPyrat | Mouse proteome | 2.26 s | 2.24 s to 2.44 s | 188x | 173 MiB | 111x | 5 |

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
| zpx | 565 MiB/s | 1854 MiB/s | 1.3 MiB | 1.3 MiB |
| OpenMS DecoyDatabase | 19 MiB/s | 42 MiB/s | 40.5 MiB | 515 MiB |
| Pyteomics | 3 MiB/s | 90 MiB/s | 113 MiB | 113 MiB |
| pyOpenMS | 2 MiB/s | 48 MiB/s | 162 MiB | 164 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 1.8 ms | 1.7 ms to 2.5 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 1 MiB | 51.6 ms | 47.0 ms to 58.9 ms | 29x | 40.5 MiB | 31x | 3 |
| Pyteomics | Swiss-Prot, 1 MiB | 380 ms | 340 ms to 387 ms | 215x | 113 MiB | 87x | 3 |
| pyOpenMS | Swiss-Prot, 1 MiB | 529 ms | 486 ms to 571 ms | 299x | 162 MiB | 125x | 3 |
| zpx | Swiss-Prot, 10 MiB | 6.2 ms | 6.0 ms to 6.2 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 10 MiB | 194 ms | 192 ms to 207 ms | 31x | 54.8 MiB | 42x | 3 |
| Pyteomics | Swiss-Prot, 10 MiB | 427 ms | 421 ms to 498 ms | 69x | 113 MiB | 87x | 3 |
| pyOpenMS | Swiss-Prot, 10 MiB | 709 ms | 697 ms to 727 ms | 115x | 162 MiB | 125x | 3 |
| zpx | Swiss-Prot, 100 MiB | 57.9 ms | 52.4 ms to 70.5 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 100 MiB | 2.46 s | 2.37 s to 2.98 s | 43x | 210 MiB | 161x | 3 |
| Pyteomics | Swiss-Prot, 100 MiB | 1.42 s | 1.35 s to 1.77 s | 24x | 113 MiB | 87x | 3 |
| pyOpenMS | Swiss-Prot, 100 MiB | 3.03 s | 2.81 s to 3.28 s | 52x | 163 MiB | 125x | 3 |
| zpx | Swiss-Prot, all | 148 ms | 127 ms to 199 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, all | 6.50 s | 6.18 s to 7.05 s | 44x | 515 MiB | 396x | 3 |
| Pyteomics | Swiss-Prot, all | 3.04 s | 2.64 s to 3.12 s | 21x | 113 MiB | 87x | 3 |
| pyOpenMS | Swiss-Prot, all | 5.68 s | 5.39 s to 6.05 s | 38x | 164 MiB | 126x | 3 |

</details>

## Peptide overlap
> <sub>Each tool writes every protein reversed and counts distinct target and decoy peptides, those held by two or more proteins, and the target peptides also among the decoys, exactly and I read as L: up to 2 missed cleavages, 7 to 50 residues, cut after K and R (pyOpenMS's Trypsin/P also cuts after X, so it is compared under that rule).</sub>

The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 818 ms | 15.8 MiB | 1.10 s | 15.8 MiB |
| Pyteomics | 13x | 70x | 10x | 70x |
| pyOpenMS | 15x | 73x | 13x | 73x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 818 ms | 801 ms to 927 ms | 1x | 15.8 MiB | 1x | 3 |
| Pyteomics | Human proteome | 10.44 s | 10.31 s to 11.07 s | 13x | 1,104 MiB | 70x | 3 |
| pyOpenMS | Human proteome | 11.98 s | 9.77 s to 11.99 s | 15x | 1,146 MiB | 73x | 3 |
| zpx | Mouse proteome | 1.10 s | 967 ms to 1.40 s | 1x | 15.8 MiB | 1x | 3 |
| Pyteomics | Mouse proteome | 11.00 s | 9.72 s to 12.92 s | 10x | 1,112 MiB | 70x | 3 |
| pyOpenMS | Mouse proteome | 14.77 s | 12.15 s to 17.81 s | 13x | 1,153 MiB | 73x | 3 |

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
| zpx | 30 MiB/s | 40 MiB/s | 10.3 MiB | 19.1 MiB |
| DecoyPyrat | 9 MiB/s | 13 MiB/s | 26.9 MiB | 1,458 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 33.5 ms | 30.1 ms to 35.5 ms | 1x | 10.3 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 1 MiB | 112 ms | 111 ms to 158 ms | 3.4x | 26.9 MiB | 2.6x | 3 |
| zpx | Swiss-Prot, 10 MiB | 286 ms | 268 ms to 286 ms | 1x | 19.1 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 10 MiB | 950 ms | 901 ms to 1.01 s | 3.3x | 104 MiB | 5.4x | 3 |
| zpx | Swiss-Prot, 100 MiB | 2.52 s | 2.37 s to 2.66 s | 1x | 19.1 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 100 MiB | 8.70 s | 8.07 s to 8.86 s | 3.5x | 700 MiB | 37x | 3 |
| zpx | Swiss-Prot, all | 6.85 s | 6.43 s to 6.94 s | 1x | 19.1 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, all | 20.66 s | 20.57 s to 22.21 s | 3x | 1,458 MiB | 76x | 3 |

</details>

## Entrapment proteins
> <sub>Each tool writes every target, its reversed decoy, one entrapment protein of shuffled tryptic peptides, and that protein's decoy. zpx shuffles each piece again while it equals any target piece of 5 or more residues, I read as L; pyOpenMS shufflePeptides retries against the piece's own sequence only.</sub>

The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory | Swiss-Prot time | Swiss-Prot memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 317 ms | 15.6 MiB | 230 ms | 15.3 MiB |
| pyOpenMS shufflePeptides | 16x | 16x | 15x | 14x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 317 ms | 316 ms to 333 ms | 1x | 15.6 MiB | 1x | 5 |
| pyOpenMS shufflePeptides | Human proteome | 5.05 s | 4.71 s to 5.39 s | 16x | 245 MiB | 16x | 5 |
| zpx | Swiss-Prot, 10 MiB | 230 ms | 216 ms to 274 ms | 1x | 15.3 MiB | 1x | 5 |
| pyOpenMS shufflePeptides | Swiss-Prot, 10 MiB | 3.43 s | 3.34 s to 3.45 s | 15x | 220 MiB | 14x | 5 |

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
| Shuffled proteins | Pyteomics | Human proteome | 2,407,698 | 2,651,857 | 585 | 0.02% | 1,221 | 0.05% | 1.101 |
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

- `zpx`: *0.3.0, source at e370321*
- `zig`: *0.16.0*
- `zebrac`: *0.6.2*
- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `kernel`: *Linux 7.3.10-300.fc45.x86_64*
- `load at batch start`: *11.43 to 30.56*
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
| zpx | 4.3 | 2.54 | 1,712 | 11,311 |
| OpenMS DecoyDatabase | 109.5 | 2.07 | 167,921 | 162,583 |
| Pyteomics | 192.8 | 1.35 | 2,189,539 | 773,038 |
| pyOpenMS | 358.9 | 1.56 | 2,801,987 | 1,010,506 |

</details>
