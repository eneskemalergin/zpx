<!-- markdownlint-disable MD013 MD033 MD041 -->

# Search spaces
> <sub>`zpx space` against other tools that build a target-decoy peptide database: 1 of 2 candidates, kept after a screening run. A tool is timed only where its output passes the check: every target peptidoform, the proteins holding it, and its mass, the same as zpx's, and the decoys zpx's targets give in the tool's convention. Time and memory come from the same run, on one CPU.</sub>

- `zpx`: *0.3.0, source at e370321*
- `machine`: *AMD Ryzen 9 3950X 16-Core Processor, Linux 7.3.10-300.fc45.x86_64; one CPU per run*
- `runner`: *zebrac 0.6.2 with zexec*
- `level`: *routine: the families run on every version; the large inputs run with BENCH_LEVEL=heavy*
- `data`:
  - **Reference proteomes**
    - `human`: *Human reference proteome, one protein per gene (UniProt UP000005640); 20,652 proteins, 13 MiB*
    - `mouse`: *Mouse reference proteome, every ambiguity code (UniProt UP000000589); 21,860 proteins, 14 MiB*
  - **Swiss-Prot**
    - `swissprot`: *All of UniProtKB/Swiss-Prot, release 2026_03; nested tiers of 1 MiB and 10 MiB, 20,940 proteins in all*
- `date`: *2026-12-27*

## Findings

- **Right answers:** every compared tool writes the peptidoforms zpx writes under the matching settings, on all 10 checks ([Right answers](#right-answers)).
- **Speed:** zpx builds the search space of the human proteome in 1.39 s and the mouse proteome in 1.30 s, every target peptidoform and its decoy written. The fastest other tool, Sage, takes 14x as long ([Speed and memory](#speed-and-memory)).
- **Memory:** zpx peaks at 17.9 MiB; the other tools peak at 121x to 122x as much.
- **Variable modifications:** from 0 to 3, zpx's time grows 1.3x for 1.5x as many peptidoforms, and its memory stays at 17.7 MiB ([Variable modifications](#variable-modifications)).
- **Database size:** from 1 MiB to 10 MiB of Swiss-Prot, zpx peaks at 12.1 MiB to 17.7 MiB; Sage grows from 176 MiB to 1,530 MiB ([Database size](#database-size)).
- **Without an enzyme, class I:** zpx takes 1.87 s and 15.3 MiB on the Swiss-Prot, 1 MiB; the fastest other tool, Sage, takes 12x as long ([Without an enzyme, class I](#without-an-enzyme-class-i)).
- **Without an enzyme, whole proteome:** zpx takes 25.78 s and 18.8 MiB on the Human proteome; no other tool is timed there ([Without an enzyme, whole proteome](#without-an-enzyme-whole-proteome)).
- **The space file:** zpx takes 532 ms and 19.2 MiB on the Human proteome; no other tool is timed there ([The space file](#the-space-file)).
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
| zpx | 836 ms | 17.7 MiB | yes |
| Sage | 15x | 86x | yes |
| Crux | 40x | 203x | **no** |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's peptidoforms were checked against zpx's on this input first, and all 2 match.

> [!NOTE]
> Crux is screened but left out of the rest of this page: in the screening table its time and memory pass Sage's, the tool kept. Pyteomics and pyOpenMS have no search-space builder, and AlphaBase's library builder has no adapter here yet, so none of them is a candidate.

## Compared tools
> <sub>A search space is one definition applied to a whole database: the rule, missed cleavages, lengths, the mass window, and the modifications give every target peptidoform, each with its exact mass and the proteins holding it, then one decoy per target. zpx builds it in peptide-mass slices in fixed memory and writes it in mass order; Sage, the search engine it is compared with, holds the whole space in memory first. Every tool is given Sage's defaults, but for the spaces without an enzyme, whose settings are given with them; decoy conventions differ, so zpx's targets are turned into each tool's decoys before comparing.</sub>

- `zpx 0.3.0` **(subject)**; *writes every distinct target peptidoform with its exact mass, the proteins holding it, its decoy, and a collision flag, as a table*
- `Sage 0.15.0-beta.2` **(same output)**; *compared with `zpx space, then space_facts.py sage`*

## Right answers
> <sub>Each tool's targets, with the proteins holding each and its mass, and its decoys, compared with zpx's before any of it is timed. The edge inputs are small files where FASTA readers disagree: each cell is what the tool did, its tint whether that was right.</sub>

Every compared tool wrote zpx's peptidoforms on all 10 checks, up to 8,997,654 rows on the largest input.

Rows that differ by a declared cause, which the check accepts, summed over each section's inputs:

| Tool | Section | Cause | Rows |
| --- | --- | --- | ---: |
| Sage | Without an enzyme, class I | `f32-mass` | 577,190 |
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
| Sage | Swiss-Prot, 1 MiB, class-I | `zpx space, then space_facts.py sage` | 8,997,654 | 577,190 | pass |

</details>

## Speed and memory
> <sub>Every distinct target peptidoform and its decoy, on the reference proteomes, under Sage's default definition. Every tool runs on one CPU with the input in the page cache. The overview pools every timed input of this job; the sections after it that do other work have their own tables.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/overview-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/overview-light.png">
  <img src="results/figures/overview-light.png" alt="Time and memory relative to zpx" width="100%">
</picture>

zpx itself takes 1.39 s and 17.7 MiB on human, 1.30 s and 17.9 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 1344.0 ms on human, 1289.8 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 1.39 s | 17.7 MiB | 1.30 s | 17.9 MiB |
| Sage | 14x | 121x | 14x | 122x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 1.39 s | 1.31 s to 1.41 s | 1x | 17.7 MiB | 1x | 5 |
| Sage | Human proteome | 18.93 s | 18.36 s to 19.76 s | 14x | 2,142 MiB | 121x | 5 |
| zpx | Mouse proteome | 1.30 s | 1.26 s to 1.33 s | 1x | 17.9 MiB | 1x | 5 |
| Sage | Mouse proteome | 17.70 s | 17.15 s to 20.28 s | 14x | 2,189 MiB | 122x | 5 |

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
| zpx | 983 ms | 1.28 s | 1.3x | 17.7 MiB | 17.7 MiB | 1x |
| Sage | 12.14 s | 17.40 s | 1.4x | 1,550 MiB | 2,177 MiB | 1.4x |

<details><summary>Every timed tool and value</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome, 0 maxvar | 983 ms | 948 ms to 1.01 s | 1x | 17.7 MiB | 1x | 5 |
| Sage | Human proteome, 0 maxvar | 12.14 s | 11.64 s to 12.43 s | 12x | 1,550 MiB | 88x | 5 |
| zpx | Human proteome, 1 maxvar | 1.18 s | 1.17 s to 1.51 s | 1x | 17.7 MiB | 1x | 5 |
| Sage | Human proteome, 1 maxvar | 15.76 s | 15.39 s to 16.63 s | 13x | 2,006 MiB | 113x | 5 |
| zpx | Human proteome, 2 maxvar | 1.39 s | 1.31 s to 1.41 s | 1x | 17.7 MiB | 1x | 5 |
| Sage | Human proteome, 2 maxvar | 18.93 s | 18.36 s to 19.76 s | 14x | 2,142 MiB | 121x | 5 |
| zpx | Human proteome, 3 maxvar | 1.28 s | 1.27 s to 1.37 s | 1x | 17.7 MiB | 1x | 5 |
| Sage | Human proteome, 3 maxvar | 17.40 s | 17.11 s to 18.08 s | 14x | 2,177 MiB | 123x | 5 |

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
| zpx | 12 MiB/s | 10 MiB/s | 12.1 MiB | 17.7 MiB |
| Sage | 1 MiB/s | 1 MiB/s | 176 MiB | 1,530 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 83.4 ms | 82.6 ms to 90.5 ms | 1x | 12.1 MiB | 1x | 3 |
| Sage | Swiss-Prot, 1 MiB | 886 ms | 883 ms to 901 ms | 11x | 176 MiB | 15x | 3 |
| zpx | Swiss-Prot, 10 MiB | 980 ms | 835 ms to 1.51 s | 1x | 17.7 MiB | 1x | 3 |
| Sage | Swiss-Prot, 10 MiB | 15.51 s | 15.21 s to 16.35 s | 16x | 1,530 MiB | 86x | 3 |

</details>

## Without an enzyme, class I
> <sub>HLA molecules present peptides that no enzyme rule describes, so a search for them takes every span of a protein within a length window: here 8 to 12 residues, as class I holds them, with at most one oxidized methionine. That is about five spans a residue, against a fifth of one for the tryptic spaces above. The input is 1 MiB of Swiss-Prot, because Sage holds every peptide in memory.</sub>

zpx writes 8,997,654 peptidoforms here. The table gives zpx's own time and memory and every other tool as a multiple.

| Tool | Swiss-Prot time | Swiss-Prot memory |
| --- | ---: | ---: |
| zpx | 1.87 s | 15.3 MiB |
| Sage | 12x | 159x |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 1.87 s | 1.76 s to 2.00 s | 1x | 15.3 MiB | 1x | 3 |
| Sage | Swiss-Prot, 1 MiB | 23.36 s | 21.72 s to 25.40 s | 12x | 2,420 MiB | 159x | 3 |

</details>

## Without an enzyme, whole proteome
> <sub>The class I space of the whole human proteome, 8 to 12 residues under the same settings, by zpx alone: Sage is not run at this size.</sub>

The table gives zpx's own time and memory; no other tool is timed here.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 25.78 s | 18.8 MiB |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 25.78 s | 25.64 s to 41.50 s | 1x | 18.8 MiB | 1x | 3 |

</details>

## The space file
> <sub>The human proteome's space under Sage's defaults, written with `--format mzpithos`: each distinct peptide once, with its mass, its occurrences, and the set definition its modified forms and decoys are derived from. It is one file for a program to open, where the table lists every peptidoform.</sub>

The table gives zpx's own time and memory; no other tool is timed here.

| Tool | Human time | Human memory |
| --- | ---: | ---: |
| zpx | 532 ms | 19.2 MiB |

<details><summary>Every timed tool</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 532 ms | 530 ms to 577 ms | 1x | 19.2 MiB | 1x | 5 |

</details>

## What each space holds
> <sub>Untimed, under Sage's defaults. zpx counts its space twice: before building it (plan: the spans in the mass window and their forms, one per occurrence) and after (count: the same, then the distinct targets). The forms of both must agree, or the row is not written. zpx keeps one decoy for every target and flags each decoy whose residues equal a target's (collisions); Sage drops such a decoy, so its decoys fall short of its targets by about the collisions.</sub>

| Input | Proteins | Spans | Skipped | Forms | Targets | Decoys | Collisions | Sage targets | Sage decoys |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Human proteome | 20,652 | 2,455,131 | 135 | 3,680,964 | 3,511,571 | 3,511,571 | 2,293 | 3,511,571 | 3,509,439 |
| Mouse proteome | 21,860 | 2,477,852 | 360 | 3,777,337 | 3,584,655 | 3,584,655 | 2,200 | 3,584,655 | 3,582,559 |

## What entrapment shares with the targets
> <sub>Untimed, one entrapment copy of the human proteome by `zpx decoy --entrapment-copies 1`, seed 0, and no modifications: the distinct entrapment peptides of each search, those a human protein holds too, with I read as L, and their share. Without an enzyme, shuffling between trypsin's sites leaves more of them than shuffling each protein whole (`no-cleavage`).</sub>

| Search | Lengths | Shuffled under | Entrapment peptides | Shared | Share |
| --- | --- | --- | ---: | ---: | ---: |
| trypsin | 7:50 | trypsin | 2,520,329 | 36,150 | 1.43% |
| none | 8:12 | trypsin | 56,180,183 | 451,395 | 0.80% |
| none | 8:12 | no-cleavage | 56,314,931 | 69,771 | 0.12% |

## What the space file takes on disk
> <sub>Untimed: the same space as the table and as the space file. The table holds a line for every target peptidoform and every decoy; the file holds each distinct peptide once and the definition that gives its forms and decoys, so the two hold the same space, not the same rows.</sub>

| Input | Space | Table rows | Table, MiB | File, MiB |
| --- | --- | ---: | ---: | ---: |
| Swiss-Prot, 1 MiB | no enzyme, 8 to 12 | 8,999,802 | 848 | 51 |
| Human proteome | trypsin, 7 to 50 | 7,023,142 | 788 | 46 |

## What this does not show

- Every tool runs on one CPU core. Tools that can use more threads are compared at one.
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
- `load at batch start`: *8.88 to 27.36*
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
| zpx | 898.5 | 2.03 | 1,040,533 | 2,720,926 |
| Sage | 6251.6 | 1.07 | 31,060,052 | 11,500,557 |

</details>
