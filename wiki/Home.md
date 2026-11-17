# zpx

zpx turns a protein database into the peptides a proteomics search will look for, and says exactly which ones. It digests proteins with named or custom enzyme rules, places modifications and gives each form its exact mass, writes target-decoy databases, checks a database before a search, and builds the target-decoy search space an engine indexes. It is one executable, and the same jobs are a Zig library.

I am building it because the peptide set is where a search goes wrong without saying so. Two tools both say "trypsin, 2 missed cleavages" and still disagree on which peptides exist: one cuts before proline, another skips a peptide with an X, a third counts a missed cleavage differently. zpx names every such choice, writes it down with the output, and gives the same bytes for the same input and settings.

```mermaid
flowchart LR
    F[protein FASTA] --> K[check<br/>is the database sound]
    F --> D[digest<br/>peptides and peptidoforms]
    F --> Y[decoy<br/>target-decoy FASTA]
    F --> S[space<br/>the search space<br/>an engine indexes]
    R[rules<br/>which enzyme cuts where] -.-> D
    M[mods<br/>modifications and masses] -.-> D
    R -.-> Y
    R -.-> S
    M -.-> S
```

<p align="center"><sub><b>Figure 1.</b> The six commands. Four read a protein database; <code>rules</code> and <code>mods</code> explain the settings the others take.</sub></p>

## Where to start

New here? [Install zpx](Installation), then follow [Getting started](Getting-Started), which runs the six commands on one small protein.

**Make peptide sets**

- [Digestion](Digestion): cleavage sites, missed cleavages, specificity, and what each output format writes.
- [Enzyme rules](Enzyme-Rules): the named profiles, how tools' "trypsin" differ, and rules of your own.
- [Modifications and masses](Modifications-and-Masses): fixed and variable modifications, peptidoforms, and exact masses.

**Prepare a database for a search**

- [Checking a database](Checking-a-Database): malformed records, duplicates, decoy tags, and the report.
- [Decoys](Decoys): four decoy methods, contaminants, and entrapment proteins.
- [The search space](Search-Space): distinct peptidoforms, their proteins, their decoys, and collisions.
- [Definition files](Definition-Files): one file that makes every command agree on a peptide set.

**Look things up**

- [Command cheat sheet](Command-Cheat-Sheet): every command and option.
- [Output reference](Output-Reference): every column and every report field.
- [Recipes](Recipes): command lines for common jobs.
- [Errors and exit codes](Errors-and-Exit-Codes): each message, and what to do about it.
- [Memory and disk](Memory-and-Disk) and [Limits](Limits).

**Compare**

- [Comparing with other tools](Comparing-with-Other-Tools): where zpx agrees with Sage, OpenMS, and Pyteomics, why it differs where it does, and what to check when your counts differ.
- [Performance](Performance): time and memory beside other tools, and how it is measured.
- [References](References): the sources of the rules, masses, and modifications.

**Develop**

- [Zig library](Zig-Library) and [For contributors](For-Contributors).

## At a glance

- One executable for x86-64 Linux, written in Zig 0.16.0, with no dependencies. Early development: the commands, their output, and the API may change before 1.0.
- Single-threaded and streaming. Memory is set by constants, not by the database: the search space of all of Swiss-Prot is built in 34 MiB ([Memory and disk](Memory-and-Disk)).
- Masses are exact to the nanodalton ([Modifications and masses](Modifications-and-Masses#masses)).
- Checked against Sage, OpenMS, Pyteomics, and pyOpenMS on whole proteomes ([Comparing with other tools](Comparing-with-Other-Tools)).

> [!NOTE]
> zpx stops at the neutral peptide and its mass. It is not a search engine ([Limits](Limits#what-zpx-does-not-do)).
