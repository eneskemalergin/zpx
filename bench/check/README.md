<!-- markdownlint-disable MD013 MD033 MD041 -->

# Database checks
> <sub>`zpx check` against other tools that report the facts of a protein FASTA: 4 of 4 candidates, kept after a screening run. A tool is timed only where its output passes the check: every fact the tool reports, the same as zpx's: records, residues, each letter's count, duplicates, and the shortest and longest sequence. Time and memory come from the same run, on one CPU.</sub>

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
  - **Target-decoy databases**
    - `human-decoys`: *Human with each protein followed by its reverse, tagged rev_; 41,304 proteins, 26 MiB*
    - `decoy-mixed`: *Every second record the reversed previous one, tagged rev_; 22,597 proteins, 10 MiB*
- `date`: *2027-01-01*

## Findings

- **Right answers:** every compared tool writes the facts zpx writes under the matching settings, on all 25 checks ([Right answers](#right-answers)).
- **Speed:** zpx checks the human proteome in 12.4 ms and the mouse proteome in 13.4 ms, reading every record. The fastest other tool, OpenMS FileInfo, takes 24x as long ([Speed and memory](#speed-and-memory)).
- **Memory:** zpx peaks at 2.8 MiB; the other tools peak at 22x to 46x as much.
- **Database size:** from 1 MiB to 275 MiB of Swiss-Prot, zpx peaks at 1.5 MiB to 4.2 MiB; OpenMS FileInfo grows from 40.6 MiB to 605 MiB; Pyteomics grows from 114 MiB to 381 MiB ([Database size](#database-size)).
- **Malformed input:** zpx is right on 34 of 34 edge inputs. Other tools accept malformed inputs and exit 0: seqkit 11, Pyteomics 10, OpenMS FileInfo 6.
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
| zpx | 10.4 ms | 2.8 MiB | yes |
| seqkit | 3.4x | 12x | yes |
| OpenMS FileInfo | 22x | 21x | yes |
| Pyteomics | 59x | 45x | yes |

zpx's row is its own time and peak memory; every other row is a multiple of it, from the same batch. Every candidate's facts were checked against zpx's on this input first, and all 3 match.

> [!NOTE]
> Every candidate here reports a database's facts and is kept. seqkit reports far fewer of them, so it is shown as descriptive, the floor of reading a FASTA file, and never ranked.

## Compared tools
> <sub>Each tool reports its own subset of a database's facts: OpenMS FileInfo counts records, residues, letters, and duplicate sequences; the Pyteomics recount adds duplicate identifiers; seqkit counts records, residues, and lengths. Each is compared with zpx on the facts it reports, named after it.</sub>

- `zpx 0.3.1` **(subject)**; *reports records, residues, each letter's count, duplicates, lengths, decoy tags, and every malformed record, as JSON*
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
| zpx | 34 | 0 | 0 | 0 | 0 |
| OpenMS FileInfo | 19 | 3 | 6 | 0 | 6 |
| Pyteomics | 18 | 0 | 10 | 0 | 6 |
| seqkit | 17 | 0 | 11 | 0 | 6 |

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

zpx itself takes 12.4 ms and 2.8 MiB on human, 13.4 ms and 2.8 MiB on mouse; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is 11.9 ms on human, 12.5 ms on mouse; wall time also holds starting the process and writing the output.

| Tool | Human time | Human memory | Mouse time | Mouse memory |
| --- | ---: | ---: | ---: | ---: |
| zpx | 12.4 ms | 2.8 MiB | 13.4 ms | 2.8 MiB |
| OpenMS FileInfo | 25x | 22x | 24x | 23x |
| Pyteomics | 62x | 46x | 56x | 46x |
| seqkit | 2.8x | 8.7x | 3x | 11x |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="results/figures/ratios-dark.png">
  <source media="(prefers-color-scheme: light)" srcset="results/figures/ratios-light.png">
  <img src="results/figures/ratios-light.png" alt="Time and memory multiples of zpx on every input" width="100%">
</picture>

<details><summary>Every timed tool and input</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Human proteome | 12.4 ms | 12.4 ms to 12.5 ms | 1x | 2.8 MiB | 1x | 5 |
| OpenMS FileInfo | Human proteome | 308 ms | 307 ms to 308 ms | 25x | 62.1 MiB | 22x | 5 |
| Pyteomics | Human proteome | 770 ms | 755 ms to 789 ms | 62x | 129 MiB | 46x | 5 |
| seqkit | Human proteome | 34.5 ms | 33.8 ms to 34.5 ms | 2.8x | 24.1 MiB | 8.7x | 5 |
| zpx | Mouse proteome | 13.4 ms | 13.1 ms to 13.6 ms | 1x | 2.8 MiB | 1x | 5 |
| OpenMS FileInfo | Mouse proteome | 325 ms | 323 ms to 326 ms | 24x | 63.6 MiB | 23x | 5 |
| Pyteomics | Mouse proteome | 751 ms | 751 ms to 778 ms | 56x | 128 MiB | 46x | 5 |
| seqkit | Mouse proteome | 40.9 ms | 35.2 ms to 43.9 ms | 3x | 31.7 MiB | 11x | 5 |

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
| zpx | 493 MiB/s | 597 MiB/s | 1.5 MiB | 4.0 MiB |
| OpenMS FileInfo | 20 MiB/s | 43 MiB/s | 40.6 MiB | 605 MiB |
| Pyteomics | 3 MiB/s | 26 MiB/s | 114 MiB | 381 MiB |
| seqkit | 56 MiB/s | 587 MiB/s | 23.7 MiB | 24.0 MiB |

<details><summary>Every timed tool and size</summary>

| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| zpx | Swiss-Prot, 1 MiB | 2.0 ms | 2.0 ms to 2.2 ms | 1x | 1.5 MiB | 1x | 3 |
| OpenMS FileInfo | Swiss-Prot, 1 MiB | 49.4 ms | 49.1 ms to 49.6 ms | 24x | 40.6 MiB | 27x | 3 |
| Pyteomics | Swiss-Prot, 1 MiB | 368 ms | 367 ms to 390 ms | 181x | 114 MiB | 74x | 3 |
| seqkit | Swiss-Prot, 1 MiB | 17.7 ms | 17.4 ms to 23.1 ms | 8.7x | 23.7 MiB | 16x | 3 |
| zpx | Swiss-Prot, 10 MiB | 10.7 ms | 10.7 ms to 11.5 ms | 1x | 2.8 MiB | 1x | 3 |
| OpenMS FileInfo | Swiss-Prot, 10 MiB | 236 ms | 235 ms to 238 ms | 22x | 58.1 MiB | 21x | 3 |
| Pyteomics | Swiss-Prot, 10 MiB | 619 ms | 611 ms to 640 ms | 58x | 125 MiB | 45x | 3 |
| seqkit | Swiss-Prot, 10 MiB | 30.0 ms | 29.8 ms to 36.8 ms | 2.8x | 23.7 MiB | 8.5x | 3 |
| zpx | Swiss-Prot, 100 MiB | 178 ms | 137 ms to 191 ms | 1x | 4.2 MiB | 1x | 3 |
| OpenMS FileInfo | Swiss-Prot, 100 MiB | 2.99 s | 2.43 s to 3.59 s | 17x | 245 MiB | 58x | 3 |
| Pyteomics | Swiss-Prot, 100 MiB | 4.21 s | 3.64 s to 4.24 s | 24x | 219 MiB | 52x | 3 |
| seqkit | Swiss-Prot, 100 MiB | 177 ms | 170 ms to 198 ms | 1x | 23.7 MiB | 5.7x | 3 |
| zpx | Swiss-Prot, all | 461 ms | 428 ms to 549 ms | 1x | 4.0 MiB | 1x | 3 |
| OpenMS FileInfo | Swiss-Prot, all | 6.39 s | 5.69 s to 7.26 s | 14x | 605 MiB | 150x | 3 |
| Pyteomics | Swiss-Prot, all | 10.38 s | 9.36 s to 11.06 s | 23x | 381 MiB | 94x | 3 |
| seqkit | Swiss-Prot, all | 468 ms | 445 ms to 484 ms | 1x | 24.0 MiB | 5.9x | 3 |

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

- `zpx`: *0.3.1, source at 7a68723*
- `zig`: *0.16.0*
- `zebrac`: *0.7.0*
- `cpu`: *AMD Ryzen 9 3950X 16-Core Processor*
- `kernel`: *Linux 7.3.10-300.fc45.x86_64*
- `load at batch start`: *10.20 to 12.68*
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
| zpx | 9.3 | 2.74 | 6,403 | 9,119 |
| OpenMS FileInfo | 107.4 | 1.06 | 106,597 | 1,616,674 |
| Pyteomics | 606.4 | 2.47 | 2,163,440 | 963,190 |
| seqkit | 30.5 | 3.13 | 25,326 | 23,624 |

</details>
