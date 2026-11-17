# Command cheat sheet

Every command and option on one page. `zpx COMMAND --help` prints the same facts with more detail.

```text
zpx COMMAND [OPTIONS]
zpx --help | --version
```

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/command-options-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/command-options-light.png">
    <img alt="A grid of the six commands against six things a command can take. digest takes a database, a rule, modifications, and a definition file. rules takes a database, a rule, and a definition file. mods takes modifications only. decoy takes a database, a rule, a definition file, input roles, and --in-memory. check takes a database, a definition file, input roles, and --in-memory. space takes all six." src="assets/command-options-light.png" width="720">
  </picture>
</p>
<p align="center"><sub><b>Figure 1.</b> What each command takes. A filled dot means the command accepts it; <code>space</code> accepts everything, since it is the whole job in one.</sub></p>

[digest](#digest) | [rules](#rules) | [mods](#mods) | [decoy](#decoy) | [check](#check) | [space](#space) | [Shared options](#shared-options)

## digest

Cuts every protein at a rule's sites and writes the peptides the options admit. [Digestion](Digestion)

```text
zpx digest INPUT RULE [options]
zpx digest INPUT --definition PATH [--format tsv|fasta|count|forms]
```

| Option                              | Meaning                                            | Default                    |
| ----------------------------------- | -------------------------------------------------- | -------------------------- |
| `--specificity full\|semi\|none`    | how many ends must sit at a site                   | `full`                     |
| `--missed N`                        | peptides with 0 through N sites inside             | 0                          |
| `--length MIN:MAX`                  | residues, both included; empty MAX is unbounded    | `1:`                       |
| `--initiator-met`                   | also start after a protein's first M               | off                        |
| `--mass MIN:MAX`                    | neutral mass window, daltons                       | none                       |
| `--fixed MOD`                       | a modification on every matching position; repeats | none                       |
| `--variable MOD`                    | an optional modification; repeats                  | none                       |
| `--max-variable N`                  | most variable modifications per form, 0 to 5       | required with `--variable` |
| `--strict-sites`                    | refuse a Unimod modification off its known sites   | off                        |
| `--ambiguity skip\|reject`          | what to do with B, J, X, and Z                     | `skip`                     |
| `--format tsv\|fasta\|count\|forms` | what to write                                      | `tsv`                      |

## rules

Lists the enzyme rules, explains one, or compares two on a database. [Enzyme rules](Enzyme-Rules)

```text
zpx rules --list
zpx rules --explain NAME
zpx rules --explain --digest NAME | --rule-file PATH | --definition PATH
zpx rules --explain --cut-after RESIDUES | --cut-before RESIDUES [--restrict RESIDUES]
zpx rules --compare RULE RULE INPUT [--format tsv|count]
```

| Option                | Meaning                                         |
| --------------------- | ----------------------------------------------- |
| `--list`              | the profile catalog as a table                  |
| `--explain`           | one rule in full, with its sources              |
| `--compare`           | the bonds where exactly one of two rules cuts   |
| `--format tsv\|count` | for `--compare`: the bonds, or the totals       |

`--explain --definition PATH` also prints every digestion setting. In `--compare`, each RULE is a profile name, or a rule file's path when it contains a slash or ends in `.json`.

## mods

Looks up Unimod modifications. [Modifications and masses](Modifications-and-Masses#look-modifications-up)

```text
zpx mods --list
zpx mods --explain MOD
zpx mods --mass DELTA [--tolerance DA] [--combinations 1|2]
```

| Option                | Meaning                              | Default |
| --------------------- | ------------------------------------ | ------- |
| `--list`              | every Unimod record                  |         |
| `--explain MOD`       | one term, or one whole declaration   |         |
| `--mass DELTA`        | the records whose mass is near DELTA |         |
| `--tolerance DA`      | how near, in daltons                 | 0.01    |
| `--combinations 1\|2` | 2 also tries every pair of records   | 1       |

## decoy

Writes a target-decoy protein database. [Decoys](Decoys)

```text
zpx decoy INPUT... [RULE] [options]
```

| Option                                                      | Meaning                                        | Default       |
| ----------------------------------------------------------- | ---------------------------------------------- | ------------- |
| `--method reverse\|reverse-switch\|pseudo-reverse\|shuffle` | how a decoy is made                            | `reverse`     |
| `--keep-initiator`                                          | keep a leading M first (`reverse`, `shuffle`)  | off           |
| `--seed N`                                                  | seed for `shuffle` and entrapment              | 0             |
| `--tag TEXT`                                                | what a decoy's identifier starts with          | `rev_`        |
| `--tagged fail\|pass`                                       | a record that already carries the tag          | `fail`        |
| `--order interleaved\|targets-first\|decoys-only`           | how records are written                        | `interleaved` |
| `--contaminants PATH`                                       | a contaminant input; repeats                   | none          |
| `--contaminant-decoys yes\|no`                              | whether contaminants get decoys                | `yes`         |
| `--entrapment PATH`                                         | an entrapment input; repeats                   | none          |
| `--decoy-input PATH`                                        | decoys made elsewhere; repeats                 | none          |
| `--entrapment-copies N`                                     | make N entrapment proteins per target, 1 to 16 | none          |
| `--entrapment-tag TEXT`                                     | what their identifiers start with              | `entrap_`     |
| `--report PATH`                                             | write the JSON report                          | none          |
| `--overlap DEFINITION`                                      | add the peptide section; needs `--report`      | none          |

`reverse-switch`, `pseudo-reverse`, and `--entrapment-copies` need a RULE.

## check

Reads a database to the end and reports what it holds and what is wrong with it. [Checking a database](Checking-a-Database)

```text
zpx check INPUT... [options]
```

| Option                 | Meaning                                     |
| ---------------------- | ------------------------------------------- |
| `--contaminants PATH`  | a contaminant input; repeats                |
| `--entrapment PATH`    | an entrapment input; repeats                |
| `--decoy-input PATH`   | a decoy input; repeats                      |
| `--tag TEXT`           | another decoy prefix to look for; up to 16  |
| `--definition PATH`    | add the peptide section                     |
| `--decoy-tag TEXT`     | records starting with TEXT are decoys       |

`--decoy-tag` needs `--definition`.

## space

Builds the target-decoy search space of one set definition. [The search space](Search-Space)

```text
zpx space INPUT... RULE [options]
zpx space INPUT --definition PATH [options]
```

Takes every digestion and modification option of [`digest`](#digest), and:

| Option                          | Meaning                                                 | Default          |
| ------------------------------- | ------------------------------------------------------- | ---------------- |
| `--decoys enzyme-reverse\|none` | each target's decoy                                     | `enzyme-reverse` |
| `--identity il\|exact`          | whether I equals L when decoys meet targets             | `il`             |
| `--contaminants PATH`           | a contaminant input; repeats                            | none             |
| `--entrapment PATH`             | an entrapment input; repeats                            | none             |
| `--decoy-input PATH`            | ready decoys; needs `--decoys none`                     | none             |
| `--format tsv\|count\|plan`     | the entries, the counts, or the counts before the build | `tsv`            |

## Shared options

**INPUT** is a FASTA path, or `-` for standard input.

**RULE** is one of:

| Form                    | Meaning                                  |
| ----------------------- | ---------------------------------------- |
| `--digest NAME`         | a profile from the catalog               |
| `--cut-after RESIDUES`  | cut after any of these                   |
| `--cut-before RESIDUES` | cut before any of these                  |
| `--restrict RESIDUES`   | with either: residues that block the cut |
| `--rule-file PATH`      | a `zpx.rule.v1` file                     |

**MOD** is `[TERM]@POSITIONS`, with `^N` allowed on a variable one: `'[Phospho]@S,T,Y^2'`.

**`--definition PATH`** reads the rule and every digestion setting from one [definition file](Definition-Files).

**`--in-memory`**, on `decoy`, `check`, and `space`, keeps scratch data in memory instead of on disk ([Memory and disk](Memory-and-Disk)).

**Exit status:** 0 success, 1 failure, 2 usage error, 3 when `check` finds malformed records, 141 when the reader closes the output early ([Errors and exit codes](Errors-and-Exit-Codes)).
