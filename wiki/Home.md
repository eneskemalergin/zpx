# zpx

zpx turns a protein database into the peptides a proteomics search will look for, and says exactly which ones. It digests proteins with named or custom enzyme rules, places modifications and gives each form of a peptide, a peptidoform, its exact mass, writes target-decoy databases, checks a database before a search, and builds the target-decoy search space an engine indexes. It is one executable, and the same jobs are a Zig library.

Two tools can both say "trypsin, 2 missed cleavages" and still disagree on which peptides exist: one cuts before proline, and Crux skips a peptide that holds an X. zpx names every such choice: each table of peptides that has rows starts with the whole definition that made it, and each report records its settings. The same command on the same input gives the same bytes.

```mermaid
flowchart LR
    F[protein FASTA] --> K[check<br/>is the database sound]
    F --> D[digest<br/>peptides and peptidoforms]
    F --> Y[decoy<br/>target-decoy FASTA]
    F --> S[space<br/>the search space<br/>an engine indexes]
    K -. "with --definition" .- T
    D -.- T
    Y -. "a rule, some methods" .- T
    S -.- T
    T[settings<br/>rule: zpx rules<br/>mods: zpx mods]
```

<p align="center"><sub><b>Figure 1.</b> The six commands. Solid arrows carry the database, dashed lines the settings each command takes; <code>rules</code> lists and explains the enzyme rules and <code>mods</code> the modifications, and <code>rules</code> also reads a database to compare two rules.</sub></p>

## Where to start

New here? [Install zpx](Installation), then follow [Getting started](Getting-Started), which runs five of the six commands on one small protein.

**Make peptide sets**

- [Digestion](Digestion): cleavage sites, missed cleavages, specificity, and what each output format writes.
- [Enzyme rules](Enzyme-Rules): the named profiles, how tools' "trypsin" differ, and rules of your own.
- [Modifications and masses](Modifications-and-Masses): fixed and variable modifications, peptidoforms, and exact masses.

**Prepare a database for a search**

- [Checking a database](Checking-a-Database): malformed records, duplicates, decoy tags, and the report.
- [Decoys](Decoys): four decoy methods, contaminants, and entrapment proteins.
- [The search space](Search-Space): distinct peptidoforms, their proteins, their decoys, and collisions, as a table or one file.
- [HLA search spaces](HLA-Spaces): spaces without an enzyme, their entrapment, and what a non-canonical catalog adds.
- [Definition files](Definition-Files): one file that makes the commands that take it agree on a peptide set.

**Look things up**

- [Command cheat sheet](Command-Cheat-Sheet): every command and option.
- [Output reference](Output-Reference): every column and every report field.
- [Recipes](Recipes): command lines for common jobs.
- [Errors and exit codes](Errors-and-Exit-Codes): exit statuses, messages, and what to do about them.
- [Memory and disk](Memory-and-Disk) and [Limits](Limits).

**Compare**

- [Comparing with other tools](Comparing-with-Other-Tools): where zpx agrees with Sage, OpenMS, and Pyteomics, why it differs where it does, and what to check when your counts differ.
- [Performance](Performance): time and memory beside other tools, and how it is measured.
- [References](References): the sources of the rules, masses, and modifications.

**Develop**

- [Zig library](Zig-Library) and [For contributors](For-Contributors).

## At a glance

- One executable, tested on x86-64 Linux, written in Zig 0.16.0, with no dependencies. Early development: the commands, their output, and the API may change until a release promises them.
- Single-threaded; a streaming job holds one protein at a time, and jobs that need the whole database sort what does not fit in memory on scratch disk. Peak memory grows with the longest protein and, much more slowly, with the database: the search space of all of Swiss-Prot, 575,748 proteins, peaks at 35 MiB writing its table and at 26 MiB counting it, under the settings [Memory and disk](Memory-and-Disk) gives.
- Masses are exact to the nanodalton ([Modifications and masses](Modifications-and-Masses#masses)).
- Checked against Sage, OpenMS, Pyteomics, pyOpenMS, and other tools on whole proteomes ([Comparing with other tools](Comparing-with-Other-Tools)).

> [!NOTE]
> zpx stops at the neutral peptide and its mass. It is not a search engine ([Limits](Limits#what-zpx-does-not-do)).
