<!-- markdownlint-disable MD013 MD033 MD041 -->

# Search spaces
> <sub>`zpx space` against other tools that build a target-decoy peptide database: 1 of 2 candidates, kept after a screening run. A tool is timed only where its output passes the check: every target peptidoform, the proteins holding it, and its mass, the same as zpx's, and the decoys zpx's targets give in the tool's convention. Time and memory come from the same run, on one CPU.</sub>

- `zpx`: *0.0.1-dev, source at 3451d86*
- `machine`: *AMD Ryzen 9 3950X 16-Core Processor, Linux 7.3.3-200.fc44.x86_64; one CPU per run*
- `runner`: *zebrac 0.6.2 with zexec*
- `level`: *routine: the families run on every version; the large inputs run with BENCH_LEVEL=heavy*
- `data`:
  - **Reference proteomes**
    - `human`: *Human reference proteome, one protein per gene (UniProt UP000005640); 20,652 proteins, 13 MiB*
    - `mouse`: *Mouse reference proteome, every ambiguity code (UniProt UP000000589); 21,860 proteins, 14 MiB*
  - **Swiss-Prot**
    - `swissprot`: *All of UniProtKB/Swiss-Prot, release 2026_03; nested tiers of 1 MiB and 10 MiB, 20,940 proteins in all*
- `date`: *2026-11-16*

## Findings

- **Right answers:** every compared tool writes the peptidoforms zpx writes under the matching settings, on all 9 checks ([Right answers](#right-answers)).
- **Speed:** zpx builds the search space of the human proteome in 1.68 s and the mouse proteome in 1.71 s, every target peptidoform and its decoy written. The fastest other tool, Sage, takes 11x as long ([Speed and memory](#speed-and-memory)).
- **Memory:** zpx peaks at 22.1 MiB; the other tools peak at 96x to 99x as much.
- **Variable modifications:** from 0 to 3, zpx's time grows 1.3x with the peptidoforms it writes and its memory stays at 22.2 MiB ([Variable modifications](#variable-modifications)).
- **Database size:** from 1 MiB to 10 MiB of Swiss-Prot, zpx peaks at 11.8 MiB to 21.8 MiB; Sage grows from 176 MiB to 1,530 MiB ([Database size](#database-size)).
- **Malformed input:** zpx is right on 33 of 33 edge inputs. Other tools accept malformed inputs and exit 0: Sage 7. Sage crashes on 6.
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
| zpx | 1.19 s | 21.8 MiB | yes |
| Sage | 11x | 70x | yes |
| Crux | 30x | 165x | **no** |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's peptidoforms were checked against zpx's on this input first, and all 2 match.

> [!NOTE]
> Crux is screened but left out of the rest of this page: in the screening table its time and memory pass Sage's, the tool kept. Pyteomics and pyOpenMS have no search-space builder, and AlphaBase's library builder has no adapter here yet, so none of them is a candidate.

## Compared tools
> <sub>A search space is one definition applied to a whole database: the rule, missed cleavages, lengths, the mass window, and the modifications give every target peptidoform, each with its exact mass and the proteins holding it, then one decoy per target. zpx builds it in peptide-mass slices in fixed memory and writes it in mass order; Sage, the search engine it is compared with, holds the whole space in memory first. Every tool is given Sage's defaults; decoy conventions differ, so zpx's targets are turned into each tool's decoys before comparing.</sub>

- `zpx 0.0.1-dev` **(subject)**; *writes every distinct target peptidoform with its exact mass, the proteins holding it, its decoy, and a collision flag, as a table*
- `Sage 0.15.0-beta.2` **(same output)**; *compared with `zpx space, then space_facts.py sage`*

## Right answers
> <sub>Each tool's targets, with the proteins holding each and its mass, and its decoys, compared with zpx's before any of it is timed. The edge inputs are small files where FASTA readers disagree: each cell is what the tool did, its tint whether that was right.</sub>

Every compared tool wrote zpx's peptidoforms on all 9 checks, up to 7,167,214 rows on the largest input.

Rows that differ by a declared cause, which the check accepts, summed over each section's inputs:

| Tool | Section | Cause | Rows |
| --- | --- | --- | ---: |
| Sage | Variable modifications | `f32-mass` | 5,929,988 |
| Sage | Speed and memory | `f32-mass` | 3,457,436 |
| Sage | Database size | `f32-mass` | 1,367,188 |

> [!CAUTION]
> On the edge inputs below, Sage accepts malformed FASTA and exits 0, so a pipeline cannot tell its output came from a broken file. Sage crashes on some inputs.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small edge-case inputs" width="100%">
</picture>

| Tool | Right | Refused valid | Passed malformed | Crashed | Tool's choice |
| --- | ---: | ---: | ---: | ---: | ---: |
| zpx | 33 | 0 | 0 | 0 | 0 |
| Sage | 15 | 0 | 7 | 6 | 5 |

> [!NOTE]
> A cell is `accept` or `reject` (the exit status), `wrong: accept` (a malformed input passed with exit 0), or `crash (signal N)`. The last rows have no single right answer: FASTA leaves them to the tool, and zpx's choice is shown beside the others'.

<details><summary>Every check</summary>

Each tool is compared with zpx under the settings that match its own, so the row counts differ between tools.

| Tool | Input | Compared with | Rows | Differing | Check |
| --- | --- | --- | ---: | ---: | --- |
| Sage | Human proteome | `zpx space, then space_facts.py sage` | 7,021,010 | 1,688,962 | pass |
| Sage | Mouse proteome | `zpx space, then space_facts.py sage` | 7,167,214 | 1,768,474 | pass |
| Sage | Human proteome, 0 maxvar | `zpx space, then space_facts.py sage` | 4,664,589 | 1,003,204 | pass |
| Sage | Human proteome, 1 maxvar | `zpx space, then space_facts.py sage` | 6,510,379 | 1,500,204 | pass |
| Sage | Human proteome, 2 maxvar | `zpx space, then space_facts.py sage` | 7,021,010 | 1,688,962 | pass |
| Sage | Human proteome, 3 maxvar | `zpx space, then space_facts.py sage` | 7,145,818 | 1,737,618 | pass |
| Sage | Swiss-Prot, 1 MiB | `zpx space, then space_facts.py sage` | 526,433 | 126,362 | pass |
| Sage | Swiss-Prot, 10 MiB | `zpx space, then space_facts.py sage` | 5,094,873 | 1,240,826 | pass |

</details>

## Speed and memory
> <sub>Every distinct target peptidoform and its decoy, on the reference proteomes, under Sage's default definition. Every tool runs on one CPU with the input in the page cache. The overview pools every timed input of this job; the sections after it that do other work have their own tables.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/overview-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/overview-light.png">
  <img src="results/figures/overview-light.png" alt="Time and memory relative to zpx" width="100%">
</picture>

zpx itself takes 1.68 s and 22.2 MiB on human, 1.71 s and 22.1 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 1667.8 ms on human, 1700.1 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 1.68 s | 22.2 MiB | 1.71 s | 22.1 MiB |
| Sage | 11x | 96x | 11x | 99x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 1.68 s | 1.67 s to 1.71 s | 1x | 22.2 MiB | 1x | 5 |
| Sage | Human proteome | 18.39 s | 18.11 s to 19.89 s | 11x | 2,142 MiB | 96x | 5 |
| zpx | Mouse proteome | 1.71 s | 1.70 s to 1.73 s | 1x | 22.1 MiB | 1x | 5 |
| Sage | Mouse proteome | 18.70 s | 18.62 s to 20.56 s | 11x | 2,189 MiB | 99x | 5 |

</details>

## Variable modifications
> <sub>The human proteome with 0 to 3 oxidized methionines allowed per peptidoform. Each adds forms, so the work grows with it; the question is whether time follows the work and whether memory stays put.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/mods-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/mods-light.png">
  <img src="results/figures/mods-light.png" alt="Time and memory by variable modifications" width="100%">
</picture>

zpx writes 4,664,589 peptidoforms at 0 variable modifications and 7,145,818 at 3, 1.5x as many. Each tool's time and memory at both ends:

| Tool | Time, fewest | Time, most | Growth | Memory, fewest | Memory, most | Growth |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | 1.31 s | 1.71 s | 1.3x | 22.2 MiB | 22.2 MiB | 1x |
| Sage | 13.51 s | 18.95 s | 1.4x | 1,550 MiB | 2,177 MiB | 1.4x |

<details><summary>Every timed tool and value</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome, 0 maxvar | 1.31 s | 1.30 s to 1.34 s | 1x | 22.2 MiB | 1x | 5 |
| Sage | Human proteome, 0 maxvar | 13.51 s | 13.33 s to 13.64 s | 10x | 1,550 MiB | 70x | 5 |
| zpx | Human proteome, 1 maxvar | 1.57 s | 1.56 s to 1.69 s | 1x | 22.2 MiB | 1x | 5 |
| Sage | Human proteome, 1 maxvar | 17.24 s | 17.20 s to 17.66 s | 11x | 2,006 MiB | 90x | 5 |
| zpx | Human proteome, 2 maxvar | 1.68 s | 1.67 s to 1.71 s | 1x | 22.2 MiB | 1x | 5 |
| Sage | Human proteome, 2 maxvar | 18.39 s | 18.11 s to 19.89 s | 11x | 2,142 MiB | 96x | 5 |
| zpx | Human proteome, 3 maxvar | 1.71 s | 1.70 s to 1.75 s | 1x | 22.2 MiB | 1x | 5 |
| Sage | Human proteome, 3 maxvar | 18.95 s | 18.74 s to 21.05 s | 11x | 2,177 MiB | 98x | 5 |

</details>

## Database size
> <sub>Swiss-Prot in nested tiers, each holding the one below it: 1 and 10 MiB on every version, to all of it at the heavy level. zpx builds in peptide-mass slices in fixed memory, so its memory stays put as the space grows; Sage holds every peptide in memory before it writes.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/scaling-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/scaling-light.png">
  <img src="results/figures/scaling-light.png" alt="Throughput and memory by input size" width="100%">
</picture>

| Tool | Throughput, smallest | Throughput, largest | Memory, smallest | Memory, largest |
| --- | ---: | ---: | ---: | ---: |
| zpx | 9 MiB/s | 9 MiB/s | 11.8 MiB | 21.8 MiB |
| Sage | 1 MiB/s | 1 MiB/s | 176 MiB | 1,530 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 113 ms | 113 ms to 114 ms | 1x | 11.8 MiB | 1x | 3 |
| Sage | Swiss-Prot, 1 MiB | 1.00 s | 994 ms to 1.01 s | 8.8x | 176 MiB | 15x | 3 |
| zpx | Swiss-Prot, 10 MiB | 1.15 s | 1.15 s to 1.16 s | 1x | 21.8 MiB | 1x | 3 |
| Sage | Swiss-Prot, 10 MiB | 12.43 s | 12.33 s to 12.45 s | 11x | 1,530 MiB | 70x | 3 |

</details>

## What each space holds
> <sub>Untimed, under Sage's defaults. zpx counts its space twice: before building it (plan: the spans in the mass window and their forms, one per occurrence) and after (count: the same, then the distinct targets). The forms of both must agree, or the row is not written. zpx keeps one decoy for every target and flags each decoy whose residues equal a target's (collisions); Sage drops such a decoy, so its decoys fall short of its targets by about the collisions.</sub>

| Input | Proteins | Spans | Skipped | Forms | Targets | Decoys | Collisions | Sage targets | Sage decoys |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Human proteome | 20,652 | 2,455,131 | 135 | 3,680,964 | 3,511,571 | 3,511,571 | 2,293 | 3,511,571 | 3,509,439 |
| Mouse proteome | 21,860 | 2,477,852 | 360 | 3,777,337 | 3,584,655 | 3,584,655 | 2,200 | 3,584,655 | 3,582,559 |

## What this does not show

- Every tool runs on one CPU core. Tools that can use more threads are compared at one.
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
- `load at batch start`: *3.30 to 7.84*
- `Sage`: *0.15.0-beta.2*
- `Crux`: *4.3.2*

</details>

<details><summary>Commands</summary>

`{in}` is the input FASTA and `{run}` the run's output path; the other fields are the case's settings.

- `zpx`: `zig-out/bin/zpx space {in} --digest trypsin-low --missed {missed} --length 7:50 --mass 500:5000 --fixed [+57.0216]@C --variable [+15.9949]@M --max-variable {maxvar} --specificity {spec}`
- `Sage`: `tools/adapters/sage/space.sh tools/bin/sage-space {in} {run} tsv {missed} 7 50 500.0 5000.0 {maxvar} {spec}`
- `Crux`: `tools/bin/crux tide-index --overwrite T --missed-cleavages {missed} --min-length 7 --max-length 50 --min-mass 500 --max-mass 5000 --mods-spec C+57.0216,{maxvar}M+15.9949 --max-mods {maxvar} --decoy-format peptide-reverse --peptide-list T --output-dir {run}.d {in} {run}.d`

</details>

<details><summary>Inputs</summary>

| Input | Size | Proteins | Residues | Bytes |
| --- | --- | ---: | ---: | ---: |
| Human | whole | 20,652 | 11,456,418 | 13,735,313 |
| Mouse | whole | 21,860 | 11,801,797 | 14,222,792 |
| Swiss-Prot | 1 MiB | 2,068 | 764,467 | 1,048,532 |
| Swiss-Prot | 10 MiB | 20,940 | 7,609,402 | 10,485,742 |

</details>

<details><summary>Hardware counters (user space, the inputs of the first speed table, geometric means)</summary>

| Tool | Instructions per residue | Instructions per cycle | Cache misses per MiB | Branch misses per MiB |
| --- | ---: | ---: | ---: | ---: |
| zpx | 1162.9 | 2.31 | 1,040,528 | 2,722,861 |
| Sage | 6310.3 | 1.22 | 30,550,215 | 11,436,889 |

</details>
