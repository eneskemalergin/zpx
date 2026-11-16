<!-- markdownlint-disable MD013 MD033 MD041 -->

# Database checks
> <sub>`zpx check` against other tools that report the facts of a protein FASTA: 4 of 4 candidates, kept after a screening run. A tool is timed only where its output passes the check: every fact the tool reports, the same as zpx's: records, residues, each letter's count, duplicates, and the shortest and longest sequence. Time and memory come from the same run, on one CPU.</sub>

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
  - **Target-decoy databases**
    - `human-decoys`: *Human with each protein followed by its reverse, tagged rev_; 41,304 proteins, 26 MiB*
    - `decoy-mixed`: *Every second record the reversed previous one, tagged rev_; 22,597 proteins, 10 MiB*
- `date`: *2026-11-16*

## Findings

- **Right answers:** every compared tool writes the facts zpx writes under the matching settings, on all 25 checks ([Right answers](#right-answers)).
- **Speed:** zpx checks the human proteome in 13.5 ms and the mouse proteome in 13.7 ms, reading every record. The fastest other tool, OpenMS FileInfo, takes 26x as long ([Speed and memory](#speed-and-memory)).
- **Memory:** zpx peaks at 2.5 MiB; the other tools peak at 24x to 50x as much.
- **Database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 1.3 MiB to 4.1 MiB; OpenMS FileInfo grows from 39.0 MiB to 604 MiB; Pyteomics grows from 112 MiB to 380 MiB ([Database size](#database-size)).
- **Malformed input:** zpx is right on 33 of 33 edge inputs. Other tools accept malformed inputs and exit 0: seqkit 12, Pyteomics 11, OpenMS FileInfo 7.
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
| zpx | 11.7 ms | 2.5 MiB | yes |
| seqkit | 2.8x | 9.5x | yes |
| OpenMS FileInfo | 23x | 22x | yes |
| Pyteomics | 67x | 48x | yes |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's facts were checked against zpx's on this input first, and all 3 match.

> [!NOTE]
> Every candidate here reports a database's facts and is kept. seqkit reports far fewer of them, so it is shown as descriptive, the floor of reading a FASTA file, and never ranked.

## Compared tools
> <sub>Each tool reports its own subset of a database's facts: OpenMS FileInfo counts records, residues, letters, and duplicate sequences; the Pyteomics recount adds duplicate identifiers; seqkit counts records, residues, and lengths. Each is compared with zpx on the facts it reports, named after it.</sub>

- `zpx 0.0.1-dev` **(subject)**; *reports records, residues, each letter's count, duplicates, lengths, decoy tags, and every malformed record, as JSON*
- `OpenMS FileInfo 3.6.0` **(same output)**; *compared with `zpx check, on records,residues,letters,duplicate-sequences`*
- `Pyteomics 5.0.2` **(same output)**; *compared with `zpx check, on records,residues,letters,duplicate-sequences,duplicate-identifiers`, `zpx check, on after-kr-missed-2`*
- `pyOpenMS 3.6.0` **(same output)**; *compared with `zpx check, on after-krx-missed-2`*
- `seqkit 2.14.0` **(descriptive)**; *compared with `zpx check, on records,residues,lengths`*; *reports records, residues, and lengths only, so it does less work than the others*

> [!IMPORTANT]
> A *descriptive* tool does the job its own way, as its note says: it writes another format that is turned into the same rows, or it does less of the work. Its time is shown, with hollow marks in the figures, and never ranked.

## Right answers
> <sub>Each tool's facts on each input compared with zpx's, fact by fact, before any of it is timed. The edge inputs are small files where FASTA readers disagree: each cell is what the tool did, its tint whether that was right.</sub>

Every compared tool wrote zpx's facts on all 25 checks, up to 29 rows on the largest input.

> [!CAUTION]
> On the edge inputs below, OpenMS FileInfo, Pyteomics and seqkit accept malformed FASTA and exit 0, so a pipeline cannot tell its output came from a broken file.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/edges-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/edges-light.png">
  <img src="results/figures/edges-light.png" alt="What each tool does on small edge-case inputs" width="100%">
</picture>

| Tool | Right | Refused valid | Passed malformed | Crashed | Tool's choice |
| --- | ---: | ---: | ---: | ---: | ---: |
| zpx | 33 | 0 | 0 | 0 | 0 |
| OpenMS FileInfo | 18 | 3 | 7 | 0 | 5 |
| Pyteomics | 17 | 0 | 11 | 0 | 5 |
| seqkit | 16 | 0 | 12 | 0 | 5 |

> [!NOTE]
> A cell is `accept` or `reject` (the exit status), `wrong: accept` (a malformed input passed with exit 0), or `crash (signal N)`. The last rows have no single right answer: FASTA leaves them to the tool, and zpx's choice is shown beside the others'.

<details><summary>Every check</summary>

Each tool is compared with zpx under the settings that match its own, so the row counts differ between tools.

| Tool | Input | Compared with | Rows | Differing | Check |
| --- | --- | --- | ---: | ---: | --- |
| OpenMS FileInfo | Human proteome | `zpx check, on records,residues,letters,duplicate-sequences` | 25 | 0 | pass |
| Pyteomics | Human proteome | `zpx check, on records,residues,letters,duplicate-sequences,duplicate-identifiers` | 26 | 0 | pass |
| seqkit | Human proteome | `zpx check, on records,residues,lengths` | 4 | 0 | pass |
| OpenMS FileInfo | Mouse proteome | `zpx check, on records,residues,letters,duplicate-sequences` | 27 | 0 | pass |
| Pyteomics | Mouse proteome | `zpx check, on records,residues,letters,duplicate-sequences,duplicate-identifiers` | 28 | 0 | pass |
| seqkit | Mouse proteome | `zpx check, on records,residues,lengths` | 4 | 0 | pass |
| OpenMS FileInfo | Swiss-Prot, 1 MiB | `zpx check, on records,residues,letters,duplicate-sequences` | 25 | 0 | pass |
| Pyteomics | Swiss-Prot, 1 MiB | `zpx check, on records,residues,letters,duplicate-sequences,duplicate-identifiers` | 26 | 0 | pass |
| seqkit | Swiss-Prot, 1 MiB | `zpx check, on records,residues,lengths` | 4 | 0 | pass |
| OpenMS FileInfo | Swiss-Prot, 10 MiB | `zpx check, on records,residues,letters,duplicate-sequences` | 28 | 0 | pass |
| Pyteomics | Swiss-Prot, 10 MiB | `zpx check, on records,residues,letters,duplicate-sequences,duplicate-identifiers` | 29 | 0 | pass |
| seqkit | Swiss-Prot, 10 MiB | `zpx check, on records,residues,lengths` | 4 | 0 | pass |
| OpenMS FileInfo | Swiss-Prot, 100 MiB | `zpx check, on records,residues,letters,duplicate-sequences` | 28 | 0 | pass |
| Pyteomics | Swiss-Prot, 100 MiB | `zpx check, on records,residues,letters,duplicate-sequences,duplicate-identifiers` | 29 | 0 | pass |
| seqkit | Swiss-Prot, 100 MiB | `zpx check, on records,residues,lengths` | 4 | 0 | pass |
| OpenMS FileInfo | Swiss-Prot, all | `zpx check, on records,residues,letters,duplicate-sequences` | 28 | 0 | pass |
| Pyteomics | Swiss-Prot, all | `zpx check, on records,residues,letters,duplicate-sequences,duplicate-identifiers` | 29 | 0 | pass |
| seqkit | Swiss-Prot, all | `zpx check, on records,residues,lengths` | 4 | 0 | pass |
| Pyteomics | Human decoys, definition | `zpx check, on after-kr-missed-2` | 6 | 0 | pass |
| pyOpenMS | Human decoys, definition | `zpx check, on after-krx-missed-2` | 6 | 0 | pass |
| Pyteomics | Decoy mixed, 10 MiB, definition | `zpx check, on after-kr-missed-2` | 6 | 0 | pass |
| pyOpenMS | Decoy mixed, 10 MiB, definition | `zpx check, on after-krx-missed-2` | 6 | 0 | pass |

</details>

## Speed and memory
> <sub>Every record read and every fact reported, on the reference proteomes. Every tool runs on one CPU with the input in the page cache. The overview pools every timed input of this job; the sections after it that do other work have their own tables.</sub>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/overview-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/overview-light.png">
  <img src="results/figures/overview-light.png" alt="Time and memory relative to zpx" width="100%">
</picture>

zpx itself takes 13.5 ms and 2.5 MiB on human, 13.7 ms and 2.5 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 12.7 ms on human, 13.0 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 13.5 ms | 2.5 MiB | 13.7 ms | 2.5 MiB |
| OpenMS FileInfo | 26x | 24x | 26x | 24x |
| Pyteomics | 76x | 50x | 72x | 50x |
| seqkit | 3.4x | 13x | 2.9x | 9.4x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 13.5 ms | 13.2 ms to 13.9 ms | 1x | 2.5 MiB | 1x | 5 |
| OpenMS FileInfo | Human proteome | 346 ms | 344 ms to 393 ms | 26x | 60.5 MiB | 24x | 5 |
| Pyteomics | Human proteome | 1.03 s | 1.01 s to 1.10 s | 76x | 127 MiB | 50x | 5 |
| seqkit | Human proteome | 46.0 ms | 45.9 ms to 49.5 ms | 3.4x | 32.9 MiB | 13x | 5 |
| zpx | Mouse proteome | 13.7 ms | 13.7 ms to 13.7 ms | 1x | 2.5 MiB | 1x | 5 |
| OpenMS FileInfo | Mouse proteome | 362 ms | 360 ms to 365 ms | 26x | 62.0 MiB | 24x | 5 |
| Pyteomics | Mouse proteome | 991 ms | 975 ms to 1.01 s | 72x | 127 MiB | 50x | 5 |
| seqkit | Mouse proteome | 39.7 ms | 39.6 ms to 41.4 ms | 2.9x | 24.1 MiB | 9.4x | 5 |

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
| zpx | 423 MiB/s | 745 MiB/s | 1.3 MiB | 4.1 MiB |
| OpenMS FileInfo | 19 MiB/s | 46 MiB/s | 39.0 MiB | 604 MiB |
| Pyteomics | 2 MiB/s | 24 MiB/s | 112 MiB | 380 MiB |
| seqkit | 51 MiB/s | 634 MiB/s | 24.1 MiB | 24.3 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 2.4 ms | 2.2 ms to 2.4 ms | 1x | 1.3 MiB | 1x | 3 |
| OpenMS FileInfo | Swiss-Prot, 1 MiB | 53.4 ms | 52.9 ms to 57.7 ms | 23x | 39.0 MiB | 30x | 3 |
| Pyteomics | Swiss-Prot, 1 MiB | 425 ms | 424 ms to 438 ms | 180x | 112 MiB | 87x | 3 |
| seqkit | Swiss-Prot, 1 MiB | 19.7 ms | 18.5 ms to 25.0 ms | 8.3x | 24.1 MiB | 19x | 3 |
| zpx | Swiss-Prot, 10 MiB | 11.2 ms | 11.0 ms to 11.7 ms | 1x | 2.5 MiB | 1x | 3 |
| OpenMS FileInfo | Swiss-Prot, 10 MiB | 262 ms | 257 ms to 263 ms | 23x | 56.6 MiB | 22x | 3 |
| Pyteomics | Swiss-Prot, 10 MiB | 799 ms | 789 ms to 804 ms | 71x | 123 MiB | 48x | 3 |
| seqkit | Swiss-Prot, 10 MiB | 38.5 ms | 35.2 ms to 39.2 ms | 3.4x | 31.9 MiB | 13x | 3 |
| zpx | Swiss-Prot, 100 MiB | 127 ms | 126 ms to 128 ms | 1x | 4.1 MiB | 1x | 3 |
| OpenMS FileInfo | Swiss-Prot, 100 MiB | 2.53 s | 2.51 s to 2.54 s | 20x | 243 MiB | 60x | 3 |
| Pyteomics | Swiss-Prot, 100 MiB | 4.52 s | 4.45 s to 4.71 s | 36x | 218 MiB | 53x | 3 |
| seqkit | Swiss-Prot, 100 MiB | 177 ms | 170 ms to 179 ms | 1.4x | 34.0 MiB | 8.4x | 3 |
| zpx | Swiss-Prot, all | 369 ms | 369 ms to 387 ms | 1x | 4.1 MiB | 1x | 3 |
| OpenMS FileInfo | Swiss-Prot, all | 5.95 s | 5.90 s to 5.97 s | 16x | 604 MiB | 147x | 3 |
| Pyteomics | Swiss-Prot, all | 11.47 s | 11.38 s to 11.56 s | 31x | 380 MiB | 93x | 3 |
| seqkit | Swiss-Prot, all | 434 ms | 432 ms to 439 ms | 1.2x | 24.3 MiB | 5.9x | 3 |

</details>

## What this does not show

- Every tool runs on one CPU core. Tools that can use more threads are compared at one.
- seqkit reports records, residues, and lengths only, so it does less work than the others.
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
- `load at batch start`: *5.88 to 8.10*
- `OpenMS FileInfo`: *3.6.0*
- `Pyteomics`: *5.0.2*
- `pyOpenMS`: *3.6.0*
- `seqkit`: *2.14.0*

</details>

<details><summary>Commands</summary>

`{in}` is the input FASTA and `{run}` the run's output path; the other fields are the case's settings.

- `zpx`: `zig-out/bin/zpx check {in}`
- `OpenMS FileInfo`: `tools/bin/FileInfo -threads 1 -no_progress -in {in}`
- `Pyteomics`: `tools/venv/bin/python -I -B tools/adapters/python/check.py {in}`
- `pyOpenMS`: `tools/venv/bin/python -I -B -W ignore tools/adapters/python/overlap.py pyopenms definition Trypsin/P 2 7 50 rev_ {in}`
- `seqkit`: `tools/bin/seqkit stats -T -a {in}`

</details>

<details><summary>Inputs</summary>

| Input | Size | Proteins | Residues | Bytes |
| --- | --- | ---: | ---: | ---: |
| Decoy-mixed | 10 MiB | 22,597 | 9,038,800 | 10,485,387 |
| Human | whole | 20,652 | 11,456,418 | 13,735,313 |
| Human-decoys | whole | 41,304 | 22,912,836 | 27,372,828 |
| Mouse | whole | 21,860 | 11,801,797 | 14,222,792 |
| Swiss-Prot | 1 MiB | 2,068 | 764,467 | 1,048,532 |
| Swiss-Prot | 10 MiB | 20,940 | 7,609,402 | 10,485,742 |
| Swiss-Prot | 100 MiB | 209,481 | 76,051,964 | 104,856,709 |
| Swiss-Prot | whole | 575,748 | 209,017,843 | 288,201,213 |

</details>

<details><summary>Hardware counters (user space, the inputs of the first speed table, geometric means)</summary>

| Tool | Instructions per residue | Instructions per cycle | Cache misses per MiB | Branch misses per MiB |
| --- | ---: | ---: | ---: | ---: |
| zpx | 9.3 | 2.96 | 5,906 | 9,037 |
| OpenMS FileInfo | 107.3 | 1.06 | 99,289 | 1,620,443 |
| Pyteomics | 691.8 | 2.39 | 2,555,573 | 1,085,658 |
| seqkit | 30.5 | 3.08 | 25,251 | 23,575 |

</details>
