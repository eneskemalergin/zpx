# Command cheat sheet

Every command and option on one page. `zpx COMMAND --help` prints each command's options with more detail.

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
<p align="center"><sub><b>Figure 1.</b> What each command takes. A filled dot means the command accepts it; <code>space</code> accepts all six. For <code>decoy</code>, the definition file is the <code>--overlap</code> argument; <code>--definition</code> is refused as an unknown option.</sub></p>

[digest](#digest) | [rules](#rules) | [mods](#mods) | [decoy](#decoy) | [check](#check) | [space](#space) | [Shared options](#shared-options)

## digest

Cuts every protein at a rule's sites and writes the peptides the options admit. [Digestion](Digestion)

```text
zpx digest INPUT RULE [options]
zpx digest INPUT --specificity none --length MIN:MAX [options]
zpx digest INPUT --definition PATH [--format tsv|fasta|count|forms]
```

`RULE` is a flag form from [Shared options](#shared-options), such as `--digest trypsin`. A bare name such as `trypsin` is refused with exit 2.

| Option                              | Meaning                                            | Default                    |
| ----------------------------------- | -------------------------------------------------- | -------------------------- |
| `--specificity full\|semi\|none`    | how many ends must be sites or protein ends        | `full`                     |
| `--missed N`                        | peptides with 0 through N [internal sites](Digestion#missed-cleavages-and-length) | 0 |
| `--length MIN:MAX`                  | residues, both included; empty MAX is unbounded    | `1:`                       |
| `--initiator-met`                   | also start a peptide after a first residue M       | off                        |
| `--mass MIN:MAX`                    | neutral mass window, daltons                       | none                       |
| `--fixed MOD`                       | a modification on every matching position; repeats | none                       |
| `--variable MOD`                    | an optional modification; repeats                  | none                       |
| `--max-variable N`                  | most variable modifications per form, 0 to 5       | required with `--variable` |
| `--strict-sites`                    | refuse a [Unimod](Modifications-and-Masses) modification off its known sites | off |
| `--ambiguity skip\|reject`          | what to do with [B, J, X, and Z](Digestion#ambiguity-codes) | `skip`     |
| `--format tsv\|fasta\|count\|forms` | what to write                                      | `tsv`                      |

- A cleavage site is a bond the rule cuts. `--missed` counts the cleavage sites inside a peptide, not at its ends.
- `--specificity full` keeps a peptide whose two ends are each a cleavage site or a protein end. `semi` needs one such end. `none` keeps every substring. It needs no RULE, needs a MAX in `--length`, and refuses `--missed` (exit 2).
- `--initiator-met` also starts peptides at the protein's second residue, and only when the first residue is M. Those starts are not cleavage sites. With `--missed N` they take up to N internal sites, like other peptides.
- `--length` and `--mass` take `MIN:MAX` with the colon and need a MIN. An empty MAX is unbounded, and a MAX below MIN is refused. The MIN of `--length` is at least 1.
- A peptide holding B, J, X, or Z has no mass.
- `--ambiguity skip` keeps a peptide holding B, J, X, or Z in `tsv` and `fasta` output, unless `--mass` is given, which leaves it out. `--format forms` leaves it out either way.
- `--ambiguity reject` leaves out every record (a protein) holding one of those letters, with or without `--mass`. `--format count` reports those records as `rejected`.
- `--format count` adds `skipped` for the B, J, X, and Z occurrences only with `--mass`, or with a modification other than a fixed one on a residue. See [Digestion](Digestion) for what each format does with them.
- `--variable` needs `--max-variable`, and `--max-variable` needs `--variable`. `--max-variable` takes 0 to 5.
- `--variable` and terminal modifications need `--format forms` or `count`. A fixed modification on a residue needs `--mass` with `tsv` or `fasta`.
- `--strict-sites` refuses a modification on a residue outside its Unimod sites, such as `[Carbamidomethyl]@A`. `zpx mods --explain` lists the sites.
- `tsv` and `forms` output with at least one row starts with a `#` line that holds the whole set definition as JSON; with no rows they write nothing. A reader of the table skips lines that start with `#`.
- `start` and `end` are zero-based: a peptide spans `[start, end)` of its protein.

## rules

Lists the enzyme rules, explains one, or compares two on a database. [Enzyme rules](Enzyme-Rules)

```text
zpx rules --list
zpx rules --explain NAME
zpx rules --explain --digest NAME | --rule-file PATH | --definition PATH
zpx rules --explain --cut-after RESIDUES | --cut-before RESIDUES [--restrict RESIDUES]
zpx rules --compare RULE RULE INPUT [--format tsv|count]
```

| Option                | Meaning                                       | Default |
| --------------------- | --------------------------------------------- | ------- |
| `--list`              | the profile catalog, as TSV                   |         |
| `--explain`           | one rule in full, with its sources            |         |
| `--compare`           | the bonds where exactly one of two rules cuts |         |
| `--format tsv\|count` | for `--compare`: the bonds, or the totals     | `tsv`   |

`--explain --definition PATH` also prints the digestion settings; `mass` prints when the file sets it, `fixed` and `variable` when it declares them, `max_variable` with a variable modification, and `strict_sites` with any modification. In `--compare`, each RULE is a profile name, or a rule file's path when it ends in `.json`.

- `--explain` refuses digestion options, such as `--missed` and `--format`.
- The two rules of `--compare` need different names: `trypsin trypsin` is refused.
- The `sources` of a profile are the references it was checked against. `--list` and `--explain` name them. [Enzyme rules](Enzyme-Rules#the-catalog) covers the catalog.
- `--compare` writes the columns `record`, `identifier`, `bond`, `cut_by`, and `context` for each bond, or `records`, `residues`, `first_sites`, `second_sites`, `first_only`, and `second_only` for `--format count`.

## mods

Looks up Unimod modifications. [Modifications and masses](Modifications-and-Masses#look-modifications-up)

```text
zpx mods --list
zpx mods --explain MOD
zpx mods --mass DELTA [--tolerance DA] [--combinations 1|2]
```

| Option                | Meaning                                       | Default |
| --------------------- | --------------------------------------------- | ------- |
| `--list`              | every Unimod record, as TSV                   |         |
| `--explain MOD`       | one term, or one whole declaration            |         |
| `--mass DELTA`        | the records whose mass shift is near DELTA    |         |
| `--tolerance DA`      | how near, in daltons                          | 0.01    |
| `--combinations 1\|2` | 2 also tries every pair of records            | 1       |

- `--explain MOD` takes a declaration such as `[Oxidation]@M^2`, or a bare term: a Unimod name, `UNIMOD:35`, `Formula:C2H3NO`, or a signed mass such as `+15.994915`.
- `--list` writes the columns `accession`, `name`, `delta`, `unimod_delta`, `formula`, and `unimod_sites`.
- `--mass` writes the columns `error` (the delta minus DELTA), `delta`, `accessions`, and `names`. A pair from `--combinations 2` joins its two records with `+`.
- `--list`, `--explain`, and `--mass` are alternatives; giving two is refused.
- `--tolerance` and `--combinations` need `--mass`.
- `--combinations` takes only 1 or 2.

## decoy

Writes a target-decoy protein database. [Decoys](Decoys)

```text
zpx decoy INPUT... [RULE] [options]
```

| Option                                                      | Meaning                                        | Default       |
| ----------------------------------------------------------- | ---------------------------------------------- | ------------- |
| `--method reverse\|reverse-switch\|pseudo-reverse\|shuffle` | how a decoy is made; see below                 | `reverse`     |
| `--keep-initiator`                                          | keep a leading M first (`reverse`, `shuffle`)  | off           |
| `--seed N`                                                  | seed for `shuffle` and entrapment              | 0             |
| `--tag TEXT`                                                | what a decoy's identifier starts with          | `rev_`        |
| `--tagged fail\|pass`                                       | a record already tagged                        | `fail`        |
| `--order interleaved\|targets-first\|decoys-only`           | how records are written                        | `interleaved` |
| `--contaminants PATH`                                       | a contaminant input; repeats                   | none          |
| `--contaminant-decoys yes\|no`                              | whether contaminants get decoys                | `yes`         |
| `--entrapment PATH`                                         | an entrapment input; repeats                   | none          |
| `--decoy-input PATH`                                        | decoys made elsewhere; repeats                 | none          |
| `--entrapment-copies N`                                     | make N entrapment proteins per target, 1 to 16 | none          |
| `--entrapment-tag TEXT`                                     | what their identifiers start with              | `entrap_`     |
| `--report PATH`                                             | write the JSON report                          | none          |
| `--overlap DEFINITION`                                      | add the [peptide section](Output-Reference#the-peptide-section); needs `--report` | none |

- `reverse` reads each protein backwards.
- `reverse-switch` reverses each protein, then moves each cleavage residue past its neighbour back to its rule's side of the bond. Decoy sites are not mirrored from the target: `MSGKLDECRPAEYVKQTMNLRGWSFKADLTR` has 4 internal cleavage sites, and its reverse-switch decoy has 5.
- `pseudo-reverse` reverses each stretch between the rule's cleavage sites and keeps each site residue in place.
- `shuffle` permutes each protein using the seed, the identifier, and the residues. Running the same record with the same seed gives the same decoy; changing the seed, the identifier, or the residues usually gives a different one (a protein of one repeated letter cannot change). It is meant for entrapment and comparisons, not for searches.
- `reverse` and `shuffle` take no RULE unless `--entrapment-copies` is given. `reverse-switch`, `pseudo-reverse`, and `--entrapment-copies` need a RULE.
- `reverse-switch` and `pseudo-reverse` refuse a rule with no single cleavage side: one whose patterns do not all reach further on the same side of the bond, such as `formic-acid` (cuts after and before D, B, or X) or `hydroxylamine` (N\|G, one residue each way).
- `--seed` is refused unless the method is `shuffle` or `--entrapment-copies` is given.
- `--keep-initiator` is refused unless the method is `reverse` or `shuffle`.
- `--tagged fail` stops the run with exit 1 at the first target-side record (see [input roles](#shared-options)) whose identifier already carries a decoy tag: the `--tag` text, or one of the [common tags](Checking-a-Database#decoy-tags). Output written before it may be partial. `--tagged pass` writes that record as a target, makes no decoy of it, and counts it under `tagged_records` in the report.
- `--report` writes a JSON document with the settings, the records and residues read per role, the decoys written, and the tagged records. With `--overlap`, it adds a peptide section and a duplicates section. `--overlap` takes a definition file, and every record read and decoy written is digested under it.
- `--entrapment-tag` needs `--entrapment-copies`, and `--overlap` needs `--report`.
- With `--order targets-first` or `--entrapment-copies`, a `-` input or a named pipe such as `<(zcat db.fa.gz)` is first copied to scratch and each pass reads the copy.
- A tag (`--tag`, `--entrapment-tag`) is 1 to 64 bytes, with no space or control character.

## check

Reads a database to the end and reports what it holds and what is wrong with it. [Checking a database](Checking-a-Database)

```text
zpx check INPUT... [options]
```

| Option                 | Meaning                                    |
| ---------------------- | ------------------------------------------ |
| `--contaminants PATH`  | a contaminant input; repeats               |
| `--entrapment PATH`    | an entrapment input; repeats               |
| `--decoy-input PATH`   | a decoy input; repeats                     |
| `--tag TEXT`           | another decoy prefix to look for; up to 16 |
| `--definition PATH`    | add the [peptide section](Output-Reference#the-peptide-section) |
| `--decoy-tag TEXT`     | peptide section: TEXT marks the decoys     |

- `check` counts the built-in decoy tags, listed under [Checking a database](Checking-a-Database#decoy-tags), as well as any `--tag` prefix. A tag found is counted under `decoy_tags` in the report and changes nothing else unless `--decoy-tag` declares it.
- `--decoy-tag` needs `--definition`. With it, `--decoy-tag` changes only the peptide section: records starting with TEXT are its decoy side. The per-role record counts stay the same.
- `check` takes no digestion option. `--missed`, for one, is an unknown option.

## space

Builds the target-decoy search space of one set definition: its rule, digestion settings, and decoy and identity policy, given as one [definition file](Definition-Files) or as these options. [The search space](Search-Space)

```text
zpx space INPUT... RULE [options]
zpx space INPUT... --specificity none --length MIN:MAX [options]
zpx space INPUT --definition PATH [options]
```

Takes every digestion and modification option of [`digest`](#digest), and:

| Option                                             | Meaning                                       | Default          |
| -------------------------------------------------- | --------------------------------------------- | ---------------- |
| `--decoys enzyme-reverse\|both-ends-reverse\|none` | the decoy of each target peptide              | `enzyme-reverse` |
| `--identity il\|exact`                             | whether I and L count as equal in a collision | `il`             |
| `--contaminants PATH`                              | a contaminant input; repeats                  | none             |
| `--entrapment PATH`                                | an entrapment input; repeats                  | none             |
| `--decoy-input PATH`                               | ready decoys; needs `--decoys none`           | none             |
| `--format tsv\|count\|plan\|mzpithos`              | one row per entry, counts, or a file          | `tsv`            |
| `--output PATH`                                    | the file of `--format mzpithos`; needed by it | none             |

- `enzyme-reverse` reverses a peptide's residues and keeps the cleavage residue in place: the C-terminal one for a rule that cuts after, the N-terminal one for a rule that cuts before. `MSGK` gives `GSMK`.
- `both-ends-reverse` keeps the first and the last residue in place and reverses the rest, with any rule. A peptide of three residues or fewer is its own decoy, flagged as a collision.
- A collision is a decoy whose residues equal a target's. It is kept and flagged. Modifications are not compared. `--identity il` reads I as L in that comparison; `exact` compares the residues as written.
- `--decoys enzyme-reverse` is refused for a rule with no single cleavage side, such as `formic-acid` or `hydroxylamine`. `--decoys none` accepts that rule.
- `--identity il`, the default, refuses a fixed modification on I or L alone, such as `[Oxidation]@L`, even with `--decoys none`. `--identity exact` accepts it. See [Definition files](Definition-Files).
- `--format count` gives exact counts after the build, and with two inputs or more, how many peptides [each input holds](Search-Space#what-each-input-holds) and holds alone. `--format plan` gives the counts known before the build, from one counting pass.
- `--format mzpithos` writes the space as one file for other programs to map; `--output` must name a regular file or nothing yet ([Save it as a file](Search-Space#save-it-as-a-file)).
- The columns of the TSV output are on [The search space](Search-Space).

## Shared options

**INPUT** is a FASTA path, or `-` for standard input. Only one input may be `-`.

**Input roles** name what an input is for. The INPUT is the **target** role. `--contaminants` adds **contaminant** inputs, `--entrapment` adds **entrapment** inputs (a proteome absent from the sample; with `--overlap`, the report counts its peptides that also occur among the targets and contaminants), and `--decoy-input` adds **decoy** inputs. [Decoys](Decoys) covers how each role is used.

**RULE** for `digest`, `decoy`, and `space` is one of these flags. `rules --compare` takes profile names or rule file paths instead.

| Form                    | Meaning                                  |
| ----------------------- | ---------------------------------------- |
| `--digest NAME`         | a profile from the catalog               |
| `--cut-after RESIDUES`  | cut after any of these                   |
| `--cut-before RESIDUES` | cut before any of these                  |
| `--restrict RESIDUES`   | residues that block the cut; see below   |
| `--rule-file PATH`      | a `zpx.rule.v1` file                     |

- Give one form of RULE. `--restrict` alone is refused, and so is any mix of the forms (exit 2).
- `--restrict` blocks a cut when the residue after the bond is one of its residues. For `--cut-after K --restrict P`, that blocks a cut before a P. For `--cut-before K --restrict P`, the residue after the bond is K, so P blocks nothing.
- Profile names are case-sensitive: `trypsin`, not `Trypsin`.

**MOD** for `digest` and `space` is `[TERM]@POSITIONS`, with `^N` allowed on a variable one: `'[Phospho]@S,T,Y^2'`. A bare term is refused there; [`mods --explain`](#mods) accepts one.

**`--definition PATH`** reads the rule and every digestion setting from one [definition file](Definition-Files). With it, a RULE or any digestion option is refused (exit 2). `digest` and `space` still take `--format`, and `space` takes `--decoys` and `--identity` only where the file leaves them unstated.

**`--in-memory`**, on `decoy`, `check`, and `space`, keeps scratch data in memory instead of on disk ([Memory and disk](Memory-and-Disk)).

**Exit status:** 0 success, 1 failure, 2 usage error, 3 when `check` reports a problem (its report has `valid` false), such as a malformed record or text before the first header, and 141 when the reader closes the output early, as `head` does after it takes the first lines ([Errors and exit codes](Errors-and-Exit-Codes)).
