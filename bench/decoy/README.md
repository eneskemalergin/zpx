<!-- markdownlint-disable MD013 MD033 MD041 -->

# Decoys
> <sub>`zpx decoy` against other tools that write decoy protein databases: 5 of 5 candidates, kept after a screening run. A tool is timed only where its output passes the check: each protein's decoy, the same as zpx's under the zpx settings that reproduce the tool's method, and each target unchanged. Time and memory come from the same run, on one CPU.</sub>

- `zpx`: *0.3.1, source at 7a68723*
- `machine`: *AMD Ryzen 9 3950X 16-Core Processor, Linux 7.3.10-300.fc45.x86_64; one CPU per run*
- `runner`: *zebrac 0.7.0 with zexec*
- `level`: *routine: every family runs on every version; the suite has no heavy families*
- `data`:
  - **Reference proteomes**
    - `human`: *Human reference proteome, one protein per gene (UniProt UP000005640); 20,652 proteins, 13 MiB*
    - `mouse`: *Mouse reference proteome, every ambiguity code (UniProt UP000000589); 21,860 proteins, 14 MiB*
  - **Swiss-Prot**
    - `swissprot`: *All of UniProtKB/Swiss-Prot, release 2026_03; nested tiers of 1 MiB, 10 MiB, 100 MiB and 275 MiB, 575,748 proteins in all*
- `date`: *2027-01-01*

## Findings

- **Right answers:** every compared tool writes the decoys zpx writes under the matching settings, on all 41 checks ([Right answers](#right-answers)).
- **Speed:** zpx writes the target-decoy database of the human proteome in 7.5 ms and the mouse proteome in 8.0 ms, every target followed by its decoy. The fastest other tool, OpenMS DecoyDatabase, takes 31x as long ([Reversed proteins](#reversed-proteins)); over every decoy method, the closest any other tool comes is 30x.
- **Memory:** zpx peaks at 1.3 MiB; the other tools peak at 39x to 192x as much.
- **Database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 1.3 MiB at every size; OpenMS DecoyDatabase grows from 40.8 MiB to 515 MiB ([Database size](#database-size)).
- **Peptide overlap by database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 10.1 MiB to 19.1 MiB; DecoyPyrat grows from 26.9 MiB to 1,459 MiB ([Peptide overlap by database size](#peptide-overlap-by-database-size)).
- **Peptide overlap:** zpx takes 979 ms and 15.7 MiB on the Human proteome; the fastest other tool, Pyteomics, takes 11x as long ([Peptide overlap](#peptide-overlap)).
- **Entrapment proteins:** zpx takes 378 ms and 15.5 MiB on the Human proteome; pyOpenMS shufflePeptides, descriptive, takes 13x as long ([Entrapment proteins](#entrapment-proteins)).
- **Malformed input:** zpx is right on 34 of 34 edge inputs. Other tools accept malformed inputs and exit 0: Pyteomics 10, pyOpenMS 7, OpenMS DecoyDatabase 6.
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
| zpx | 7.5 ms | 1.3 MiB | yes |
| OpenMS DecoyDatabase | 28x | 43x | yes |
| Pyteomics | 66x | 88x | yes |
| pyOpenMS | 97x | 127x | yes |
| DecoyPyrat | 223x | 82x | yes |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's decoys were checked against zpx's on this input first, and all 4 match.

> [!NOTE]
> Every candidate here writes a decoy protein database and is kept. AlphaBase and Crux also make decoys, but of peptides inside their own search setup rather than as a protein database, so they are not candidates for this job.

## Compared tools
> <sub>A decoy method is a family of rules: tools differ on terminal residues, on where a cleavage residue goes, and on how they shuffle. Each tool is compared with the zpx settings that reproduce its method.</sub>

- `zpx 0.3.1` **(subject)**; *writes each target and its decoy as FASTA*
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
| zpx | 34 | 0 | 0 | 0 | 0 |
| OpenMS DecoyDatabase | 19 | 3 | 6 | 0 | 6 |
| Pyteomics | 18 | 0 | 10 | 0 | 6 |
| pyOpenMS | 21 | 0 | 7 | 0 | 6 |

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

zpx itself takes 7.5 ms and 1.3 MiB on human, 8.0 ms and 1.3 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 7.0 ms on human, 7.5 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 7.5 ms | 1.3 MiB | 8.0 ms | 1.3 MiB |
| OpenMS DecoyDatabase | 33x | 46x | 30x | 47x |
| Pyteomics | 68x | 88x | 60x | 88x |
| pyOpenMS | 103x | 127x | 90x | 127x |

### Peptide-level reversal
> <sub>Each segment between Trypsin/P sites read backwards, its cleavage residue kept in place, so a decoy peptide keeps its target's mass and terminal residue.</sub>

zpx itself takes 18.5 ms and 1.5 MiB on human, 19.0 ms and 1.5 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 17.7 ms on human, 18.3 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 18.5 ms | 1.5 MiB | 19.0 ms | 1.5 MiB |
| OpenMS DecoyDatabase | 96x | 39x | 95x | 39x |
| pyOpenMS | 81x | 108x | 80x | 107x |

### Shuffled proteins
> <sub>Each protein's residues permuted; every tool draws its own permutation, so the check holds each decoy to its target's residues.</sub>

zpx itself takes 36.2 ms and 1.3 MiB on human; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 28.5 ms on human; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 36.2 ms | 1.3 MiB |
| OpenMS DecoyDatabase | 168x | 46x |
| Pyteomics | 68x | 89x |
| pyOpenMS | 161x | 192x |

### Reverse and switch
> <sub>Each protein reversed, then each K and R moved past its neighbor back to the C-terminal side of its bond: DecoyPyrat's method, made without its shuffling or isobaric changes.</sub>

zpx itself takes 14.0 ms and 1.5 MiB on human, 12.7 ms and 1.5 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 13.2 ms on human, 12.0 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 14.0 ms | 1.5 MiB | 12.7 ms | 1.5 MiB |
| DecoyPyrat | 214x | 113x | 197x | 113x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 7.5 ms | 7.4 ms to 7.8 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 248 ms | 240 ms to 255 ms | 33x | 59.0 MiB | 46x | 5 |
| Pyteomics | Human proteome | 512 ms | 498 ms to 514 ms | 68x | 113 MiB | 88x | 5 |
| pyOpenMS | Human proteome | 773 ms | 770 ms to 781 ms | 103x | 163 MiB | 127x | 5 |
| zpx | Mouse proteome | 8.0 ms | 7.9 ms to 8.3 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Mouse proteome | 239 ms | 238 ms to 245 ms | 30x | 59.7 MiB | 47x | 5 |
| Pyteomics | Mouse proteome | 484 ms | 480 ms to 498 ms | 60x | 113 MiB | 88x | 5 |
| pyOpenMS | Mouse proteome | 722 ms | 720 ms to 763 ms | 90x | 163 MiB | 127x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 18.5 ms | 18.4 ms to 18.6 ms | 1x | 1.5 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 1.77 s | 1.76 s to 1.78 s | 96x | 59.3 MiB | 39x | 5 |
| pyOpenMS | Human proteome | 1.50 s | 1.48 s to 1.50 s | 81x | 164 MiB | 108x | 5 |
| zpx | Mouse proteome | 19.0 ms | 18.8 ms to 19.0 ms | 1x | 1.5 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Mouse proteome | 1.80 s | 1.79 s to 1.81 s | 95x | 60.1 MiB | 39x | 5 |
| pyOpenMS | Mouse proteome | 1.51 s | 1.49 s to 1.51 s | 80x | 164 MiB | 107x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 36.2 ms | 33.7 ms to 36.9 ms | 1x | 1.3 MiB | 1x | 5 |
| OpenMS DecoyDatabase | Human proteome | 6.08 s | 6.01 s to 6.13 s | 168x | 59.3 MiB | 46x | 5 |
| Pyteomics | Human proteome | 2.44 s | 2.40 s to 2.53 s | 68x | 113 MiB | 89x | 5 |
| pyOpenMS | Human proteome | 5.80 s | 5.57 s to 6.06 s | 161x | 245 MiB | 192x | 5 |

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 14.0 ms | 12.6 ms to 15.3 ms | 1x | 1.5 MiB | 1x | 5 |
| DecoyPyrat | Human proteome | 2.99 s | 2.95 s to 3.23 s | 214x | 172 MiB | 113x | 5 |
| zpx | Mouse proteome | 12.7 ms | 12.6 ms to 12.8 ms | 1x | 1.5 MiB | 1x | 5 |
| DecoyPyrat | Mouse proteome | 2.50 s | 2.45 s to 2.54 s | 197x | 173 MiB | 113x | 5 |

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
| zpx | 466 MiB/s | 1890 MiB/s | 1.3 MiB | 1.3 MiB |
| OpenMS DecoyDatabase | 20 MiB/s | 46 MiB/s | 40.8 MiB | 515 MiB |
| Pyteomics | 2 MiB/s | 105 MiB/s | 113 MiB | 113 MiB |
| pyOpenMS | 2 MiB/s | 51 MiB/s | 162 MiB | 163 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 2.1 ms | 1.8 ms to 2.3 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 1 MiB | 50.1 ms | 50.0 ms to 62.1 ms | 23x | 40.8 MiB | 32x | 3 |
| Pyteomics | Swiss-Prot, 1 MiB | 439 ms | 433 ms to 456 ms | 204x | 113 MiB | 88x | 3 |
| pyOpenMS | Swiss-Prot, 1 MiB | 574 ms | 572 ms to 700 ms | 267x | 162 MiB | 127x | 3 |
| zpx | Swiss-Prot, 10 MiB | 9.2 ms | 8.5 ms to 10.4 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 10 MiB | 233 ms | 215 ms to 282 ms | 25x | 54.6 MiB | 43x | 3 |
| Pyteomics | Swiss-Prot, 10 MiB | 649 ms | 565 ms to 727 ms | 71x | 113 MiB | 88x | 3 |
| pyOpenMS | Swiss-Prot, 10 MiB | 1.01 s | 953 ms to 1.03 s | 110x | 162 MiB | 127x | 3 |
| zpx | Swiss-Prot, 100 MiB | 82.0 ms | 72.0 ms to 91.2 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, 100 MiB | 2.38 s | 2.22 s to 2.53 s | 29x | 210 MiB | 164x | 3 |
| Pyteomics | Swiss-Prot, 100 MiB | 1.39 s | 1.38 s to 1.40 s | 17x | 113 MiB | 88x | 3 |
| pyOpenMS | Swiss-Prot, 100 MiB | 2.88 s | 2.78 s to 3.00 s | 35x | 163 MiB | 127x | 3 |
| zpx | Swiss-Prot, all | 145 ms | 140 ms to 181 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS DecoyDatabase | Swiss-Prot, all | 5.97 s | 5.16 s to 6.60 s | 41x | 515 MiB | 403x | 3 |
| Pyteomics | Swiss-Prot, all | 2.61 s | 2.53 s to 2.62 s | 18x | 113 MiB | 88x | 3 |
| pyOpenMS | Swiss-Prot, all | 5.41 s | 5.13 s to 5.71 s | 37x | 163 MiB | 128x | 3 |

</details>

## Peptide overlap
> <sub>Each tool writes every protein reversed and counts distinct target and decoy peptides, those held by two or more proteins, and the target peptides also among the decoys, exactly and I read as L: up to 2 missed cleavages, 7 to 50 residues, cut after K and R (pyOpenMS's Trypsin/P also cuts after X, so it is compared under that rule).</sub>

The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 979 ms | 15.7 MiB | 997 ms | 15.8 MiB |
| Pyteomics | 11x | 70x | 10x | 71x |
| pyOpenMS | 12x | 73x | 12x | 73x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 979 ms | 913 ms to 3.86 s | 1x | 15.7 MiB | 1x | 3 |
| Pyteomics | Human proteome | 10.29 s | 9.99 s to 11.17 s | 11x | 1,104 MiB | 70x | 3 |
| pyOpenMS | Human proteome | 11.34 s | 10.03 s to 14.69 s | 12x | 1,146 MiB | 73x | 3 |
| zpx | Mouse proteome | 997 ms | 824 ms to 1.08 s | 1x | 15.8 MiB | 1x | 3 |
| Pyteomics | Mouse proteome | 10.17 s | 9.62 s to 12.45 s | 10x | 1,112 MiB | 71x | 3 |
| pyOpenMS | Mouse proteome | 11.61 s | 10.11 s to 12.95 s | 12x | 1,153 MiB | 73x | 3 |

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
| zpx | 28 MiB/s | 39 MiB/s | 10.1 MiB | 19.0 MiB |
| DecoyPyrat | 9 MiB/s | 12 MiB/s | 26.9 MiB | 1,459 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 35.9 ms | 32.5 ms to 41.0 ms | 1x | 10.1 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 1 MiB | 107 ms | 105 ms to 125 ms | 3x | 26.9 MiB | 2.7x | 3 |
| zpx | Swiss-Prot, 10 MiB | 238 ms | 231 ms to 251 ms | 1x | 19.1 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 10 MiB | 826 ms | 782 ms to 1.01 s | 3.5x | 104 MiB | 5.4x | 3 |
| zpx | Swiss-Prot, 100 MiB | 3.38 s | 2.65 s to 3.99 s | 1x | 19.1 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, 100 MiB | 11.96 s | 9.85 s to 12.08 s | 3.5x | 700 MiB | 37x | 3 |
| zpx | Swiss-Prot, all | 7.04 s | 7.03 s to 7.36 s | 1x | 19.0 MiB | 1x | 3 |
| DecoyPyrat | Swiss-Prot, all | 22.72 s | 22.46 s to 23.86 s | 3.2x | 1,459 MiB | 77x | 3 |

</details>

## Entrapment proteins
> <sub>Each tool writes every target, its reversed decoy, one entrapment protein of shuffled tryptic peptides, and that protein's decoy. zpx shuffles each piece again while it equals any target piece of 5 or more residues, I read as L; pyOpenMS shufflePeptides retries against the piece's own sequence only.</sub>

The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Human time | Human memory | Swiss-Prot time | Swiss-Prot memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 378 ms | 15.5 MiB | 275 ms | 15.3 MiB |
| pyOpenMS shufflePeptides | 13x | 16x | 14x | 14x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 378 ms | 372 ms to 598 ms | 1x | 15.5 MiB | 1x | 5 |
| pyOpenMS shufflePeptides | Human proteome | 5.05 s | 4.99 s to 5.26 s | 13x | 245 MiB | 16x | 5 |
| zpx | Swiss-Prot, 10 MiB | 275 ms | 274 ms to 295 ms | 1x | 15.3 MiB | 1x | 5 |
| pyOpenMS shufflePeptides | Swiss-Prot, 10 MiB | 3.88 s | 3.83 s to 3.92 s | 14x | 220 MiB | 14x | 5 |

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

- `zpx`: *0.3.1, source at 7a68723*
- `zig`: *0.16.0*
- `zebrac`: *0.7.0*
- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `kernel`: *Linux 7.3.10-300.fc45.x86_64*
- `load at batch start`: *5.46 to 15.39*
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
| zpx | 4.3 | 2.36 | 1,602 | 11,337 |
| OpenMS DecoyDatabase | 109.5 | 2.02 | 161,093 | 163,094 |
| Pyteomics | 192.9 | 1.25 | 2,071,288 | 765,372 |
| pyOpenMS | 359.0 | 1.51 | 2,726,341 | 1,007,411 |

</details>
