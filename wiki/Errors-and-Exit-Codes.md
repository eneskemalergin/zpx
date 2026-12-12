# Errors and exit codes

A zpx job either finishes or stops with a diagnostic. A diagnostic is one line on standard error that starts with `zpx:`, and the exit status says what kind of stop it was: a command line or setting that cannot run, a job that failed on its input or its system, or a `check` that finished and logged a problem.

```mermaid
flowchart TD
    S[a zpx command] --> U{are the command line, settings,<br/>and rule or definition contents valid}
    U -->|no| E2[exit 2<br/>usage error]
    U -->|yes| W{did a write to standard<br/>output fail}
    W -->|closed reader| E141[exit 141<br/>no message]
    W -->|another cause| E1
    W -->|no| R{did the job finish}
    R -->|no| E1[exit 1<br/>with a diagnostic]
    R -->|yes| C{is it check, and did<br/>it log a problem}
    C -->|yes| E3[exit 3<br/>report complete]
    C -->|no| E0[exit 0]
```

<p align="center"><sub><b>Figure 1.</b> How the exit status is decided.</sub></p>

[Exit status](#exit-status) | [Reading a message](#reading-a-message) | [Every code](#every-code) | [Usage](#usage) | [Settings](#settings) | [Input](#input) | [Limits](#limits) | [System](#system) | [Internal](#internal)

## Exit status

| Status | Meaning                                                        |
| ------ | -------------------------------------------------------------- |
| 0      | success                                                        |
| 1      | the job failed: input, a limit, scratch, output, or the system |
| 2      | usage error: the command line, a setting, or a rule file       |
| 3      | `check` only: report complete, a problem was logged            |
| 141    | the reader of the output closed it early                       |

- Status 2 covers the command line, its settings, and a rule file or definition file ([below](#settings)) whose contents are wrong. One that cannot be opened or read, or is larger than 1 MiB, is status 1, as is every other limit ([Limits](#limits)).
- Status 3 comes from `check` alone: its report is complete and logs a problem, so the report's `valid` key, its last key, is `false`. That covers malformed records and a line of text before the first header, which is not a record. A pipeline can read the report of a status-3 run and then stop on the status ([Checking a database](Checking-a-Database#exit-status)).
- Status 141 is what a shell reports for a program stopped by a closed pipe, as in `zpx digest ... | head`. A job that finishes while its reader has closed exits 141 with no message, and so does a job stopped by a write to the closed pipe. A job that fails for another reason keeps its message and its status. A flush failure that is not a closed pipe is status 1 ([`system.write`](#systemwrite)).

```console
$ awk 'BEGIN { for (i = 0; i < 50000; i++) { print ">P" i " example"; print "MSGKLDECRPAEYVKQTMNLRGWSFKADLTR" } }' > many.fasta
$ (zpx digest many.fasta --digest trypsin; echo $? > status.txt) | head -n 1 | cut -c 1-20
#{"schema":"zpx.defi
$ cat status.txt
141
$ python3 -I -c "import os, subprocess; r, w = os.pipe(); os.close(r); print(subprocess.run(['zpx', 'digest', 'example.fasta', '--digest', 'trypsin'], stdout=w, stderr=subprocess.PIPE).returncode)"
141
$ python3 -I -c "import os, subprocess; r, w = os.pipe(); os.close(r); p = subprocess.run(['zpx', 'digest', 'two-records.fasta', '--digest', 'trypsin'], stdout=w, stderr=subprocess.PIPE); print(p.returncode, p.stderr)"
1 b"zpx: two-records.fasta:4:3: input error: byte '-' is not a residue, in record 2 (P2) [input.sequence-byte]\n"
```

Both Python runs close the read end of a pipe before zpx writes to it, so zpx's first write fails. The second run is a job that fails on its input (`two-records.fasta` has a bad byte on line 4) before its output leaves the buffer: it keeps its status, 1, and its diagnostic.

> [!NOTE]
> Output from a failed command may be partial and must be discarded. zpx writes as it reads, so a file written before an error holds the rows of the records before the failing one, not the failing record's rows, and the file is not the whole answer. Check the exit status before using the output.

## Reading a message

Every failure prints one line on standard error. A fix that is known follows on a second line:

```text
zpx: [WHERE: ]FAULT error: WHAT [CODE]
  hint: HOW
```

- `WHERE` is the place, when zpx knows it. For a file it is the path, with `:LINE:COLUMN` after it when the position is known: a FASTA error, a JSON error in a rule or definition file, and a wrong field at its key. Without a file, a failure other than usage names its option and the value it was given, as in `--format maybe`. A usage error has no WHERE; its option is named in WHAT.
- `FAULT` is the kind of failure: `usage`, `settings`, `input`, `limit`, `system`, or `internal`. It sets the exit status: 2 for `usage` and `settings`, 1 for the others ([Exit status](#exit-status)).
- `WHAT` says what went wrong, with the values it names.
- `CODE`, in brackets, is `fault.reason`, such as `settings.choice`. A script should read this part and not `WHAT`.
- `hint` gives a fix. It appears only for `input.decoy-tag`, `input.changed`, `input.peptide-length`, `system.scratch`, and every `internal` code.

Paths and values print in these forms:

- A path or value prints as given. It is quoted when it is empty or holds a space, a quote, a backslash, a control byte, or bytes that are not UTF-8, and a path is also quoted when it holds a colon. Inside the quotes, `"` and `\` gain a backslash, and other unprintable bytes print as `\xNN`.
- Standard input prints as `(standard input)`.
- A record prints counted from 1, with its identifier, as `record 2 (P2)`. An identifier longer than 64 bytes prints its first 64 bytes, then `...; N bytes` with its full length.
- A visible byte prints as its character in quotes, as `'-'`. Any other byte prints in hex, as `0x7f`.
- A system cause prints in words: `no such file`, `is a directory`, `permission denied`, `no space left on device`.
- An unknown option, an unknown digest profile, and an unknown Unimod name within two edits of a known one add `did you mean X?`.

One failure stops a job, and its line describes that failure. The example reads a definition file that misspells a field as `lenght`:

```console
$ zpx rules --explain --definition bad-definition.json
zpx: bad-definition.json:1:31: settings error: "lenght": unknown field [settings.definition-file]
$ echo $?
2
```

<!-- file: bad-definition.json -->
```json
{"schema":"zpx.definition.v3","lenght":{"min":1}}
```

The place is the file and the position of the misspelled key. `settings` and status 2 say that the file's contents are wrong, and `settings.definition-file` tells a script which kind of file it is.

## Every code

The table lists every code in `src/failure.zig`, with the fault it belongs to and the status the job exits with. The fault sets the status.

| Code | Fault | Status |
| ---- | ----- | ------ |
| `usage.unknown-command` | usage | 2 |
| `usage.unknown-option` | usage | 2 |
| `usage.missing-value` | usage | 2 |
| `usage.repeated-option` | usage | 2 |
| `usage.unexpected-argument` | usage | 2 |
| `usage.missing-input` | usage | 2 |
| `usage.missing-rule` | usage | 2 |
| `usage.mode` | usage | 2 |
| `usage.needs` | usage | 2 |
| `usage.not-applicable` | usage | 2 |
| `usage.conflict` | usage | 2 |
| `usage.stdin` | usage | 2 |
| `usage.output` | usage | 2 |
| `settings.choice` | settings | 2 |
| `settings.number` | settings | 2 |
| `settings.range` | settings | 2 |
| `settings.length` | settings | 2 |
| `settings.mass-text` | settings | 2 |
| `settings.mass-range` | settings | 2 |
| `settings.profile` | settings | 2 |
| `settings.residues` | settings | 2 |
| `settings.cleavage-side` | settings | 2 |
| `settings.same-rule` | settings | 2 |
| `settings.missed` | settings | 2 |
| `settings.modification` | settings | 2 |
| `settings.formula` | settings | 2 |
| `settings.unknown-modification` | settings | 2 |
| `settings.repeated-modification` | settings | 2 |
| `settings.fixed-clash` | settings | 2 |
| `settings.fixed-cap` | settings | 2 |
| `settings.outside-sites` | settings | 2 |
| `settings.weightless` | settings | 2 |
| `settings.needs-mass` | settings | 2 |
| `settings.needs-forms` | settings | 2 |
| `settings.il-mass` | settings | 2 |
| `settings.tag` | settings | 2 |
| `settings.rule-file` | settings | 2 |
| `settings.definition-file` | settings | 2 |
| `input.sequence-before-header` | input | 1 |
| `input.empty-identifier` | input | 1 |
| `input.identifier-byte` | input | 1 |
| `input.description-byte` | input | 1 |
| `input.sequence-byte` | input | 1 |
| `input.decoy-tag` | input | 1 |
| `input.changed` | input | 1 |
| `input.protein-mass` | input | 1 |
| `input.peptide-length` | input | 1 |
| `limit.records` | limit | 1 |
| `limit.record-size` | limit | 1 |
| `limit.space-size` | limit | 1 |
| `limit.sort-record` | limit | 1 |
| `limit.offset` | limit | 1 |
| `limit.count` | limit | 1 |
| `limit.inputs` | limit | 1 |
| `limit.tags` | limit | 1 |
| `limit.modifications` | limit | 1 |
| `limit.file-size` | limit | 1 |
| `system.open` | system | 1 |
| `system.read` | system | 1 |
| `system.write` | system | 1 |
| `system.scratch` | system | 1 |
| `system.memory` | system | 1 |
| `internal.plan-mismatch` | internal | 1 |
| `internal.field` | internal | 1 |
| `internal.call-order` | internal | 1 |
| `internal.undescribed` | internal | 1 |

`usage.unknown-command`, and `usage.unknown-option` when it comes before any command, come from the program's own argument check. So does `usage.unexpected-argument` after `--help` or `--version`.

## Usage

These are usage errors: the command line as given cannot run. Each has status 2.

```console
$ zpx digest
zpx: usage error: no FASTA input given [usage.missing-input]
$ zpx digest example.fasta
zpx: usage error: no rule given; use --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES; without an enzyme, use --specificity none [usage.missing-rule]
$ zpx digest example.fasta --digest
zpx: usage error: --digest needs a value [usage.missing-value]
$ zpx digest example.fasta --digest trypsin --digest trypsin
zpx: usage error: --digest given twice [usage.repeated-option]
$ zpx digest example.fasta --digest trypsin extra
zpx: usage error: unexpected argument extra; only one INPUT is read [usage.unexpected-argument]
$ zpx digest example.fasta --digest trypsin --bogus
zpx: usage error: unknown option --bogus [usage.unknown-option]
$ zpx --bogus
zpx: usage error: unknown option --bogus [usage.unknown-option]
Usage: zpx COMMAND [OPTIONS]
...
$ zpx bogus
zpx: usage error: unknown command bogus [usage.unknown-command]
Usage: zpx COMMAND [OPTIONS]
...
$ zpx digest example.fasta --digest trypsin --cut-after K
zpx: usage error: --digest and --cut-after given together; choose one rule [usage.conflict]
$ zpx check - --decoy-input -
zpx: usage error: standard input (-) given for two inputs [usage.stdin]
$ zpx space example.fasta --digest trypsin --format mzpithos --output /dev/stdout
zpx: usage error: --output needs a regular file or a path that names nothing yet; got /dev/stdout [usage.output]
$ zpx space example.fasta --digest trypsin --decoy-input example.fasta
zpx: usage error: --decoy-input needs --decoys none [usage.not-applicable]
$ zpx decoy example.fasta --overlap overlap.tsv
zpx: usage error: --overlap needs --report [usage.needs]
$ zpx check example.fasta --decoy-tag X
zpx: usage error: --decoy-tag needs --definition [usage.needs]
$ zpx decoy example.fasta --entrapment-tag ENT
zpx: usage error: --entrapment-tag needs --entrapment-copies [usage.needs]
$ zpx decoy example.fasta --method reverse --seed 1
zpx: usage error: --seed applies only to --method shuffle and entrapment [usage.not-applicable]
$ zpx decoy example.fasta --method reverse-switch --digest trypsin --keep-initiator
zpx: usage error: --keep-initiator applies only to reverse and shuffle; got reverse-switch [usage.not-applicable]
$ zpx decoy example.fasta --method pseudo-reverse
zpx: usage error: --method pseudo-reverse needs a rule [usage.missing-rule]
$ zpx rules --explain --cut-before D --missed 1
zpx: usage error: --explain takes a rule alone, or a definition file [usage.not-applicable]
$ zpx mods --list --explain UNIMOD:21
zpx: usage error: --list and --explain given together; choose one [usage.mode]
$ zpx mods
zpx: usage error: choose one of --list, --explain, or --mass [usage.mode]
$ zpx rules
zpx: usage error: choose one of --list, --explain, or --compare [usage.mode]
$ zpx rules --compare trypsin
zpx: usage error: --compare takes two rules, then INPUT [usage.mode]
$ zpx rules --list --digest trypsin
zpx: usage error: unexpected argument --digest [usage.unexpected-argument]
$ zpx mods --list --combinations 1
zpx: usage error: --combinations needs --mass [usage.needs]
```

### `usage.unknown-command`

Status 2. The first argument is not one of the six commands, `--help`, or `--version`. zpx prints this line and the usage text. Use a command from the usage text.

### `usage.unknown-option`

Status 2. An argument that starts with a dash is not an option of the command. Check the spelling with `zpx COMMAND --help`. Before any command, as in `zpx --bogus`, the line is followed by the whole usage text, as the transcript above shows. A name within two edits of an option adds `did you mean`: `--digets` gives `did you mean --digest?`.

### `usage.missing-value`

Status 2. An option that takes a value came last. The option is named in WHAT, as in `--digest needs a value`.

### `usage.repeated-option`

Status 2. The option was given twice, and it takes one value. Remove one. `--fixed` and `--variable` may repeat.

### `usage.unexpected-argument`

Status 2. A word the command does not take: a second input, or an option that belongs to another mode, such as `--digest` after `rules --list`. The word is named in WHAT. A second input adds `only one INPUT is read`. `zpx --help extra` and `zpx --version extra` print this line with the usage text.

### `usage.missing-input`

Status 2. The command has no input. Give the FASTA file, or `-` for standard input, as the transcript above shows for `digest` without one.

### `usage.missing-rule`

Status 2. `digest` and `space` need a rule: a profile (a named rule listed by `zpx rules --list`), a rule file, or residues to cut after or before. Only `--specificity none`, which cuts nowhere, does without one. `decoy` has its own form of this message, such as `--method pseudo-reverse needs a rule`, and needs a rule only for `reverse-switch`, `pseudo-reverse`, and `--entrapment-copies`. The message then names that option, and for `--entrapment-copies` the rule to give.

### `usage.mode`

Status 2. A command with modes was given none of them, or two. `mods` takes `--list`, `--explain`, or `--mass`, and `rules` takes `--list`, `--explain`, or `--compare`. `--compare` needs two rule names, then the FASTA input: `--compare takes two rules, then INPUT`.

### `usage.needs`

Status 2. An option that depends on another was given without it. `--overlap` needs `--report`, because `decoy --overlap` writes its peptide section into the report; add `--report PATH`. `--decoy-tag` needs `--definition`, `--entrapment-tag` needs `--entrapment-copies`, and `--tolerance` and `--combinations` need `--mass` in `mods`. `--variable` needs `--max-variable`, the limit on how many variable modifications may sit on one peptidoform, from 0 to 5, and `--max-variable` needs `--variable`. `space --format mzpithos` needs `--output`, the file it writes.

### `usage.not-applicable`

Status 2. An option was given with a method or mode that does not take it. `--seed` applies to `--method shuffle` and to `--entrapment-copies`, and without either it is refused: remove it, use `shuffle`, or add `--entrapment-copies` with a rule. `--keep-initiator` applies to `reverse` and `shuffle` only. A rule given with `reverse` or `shuffle` is refused, unless `--entrapment-copies` is given: remove the rule. `--explain` takes a rule alone, a profile, a custom rule, `--rule-file`, or `--definition`, and nothing else. A further setting such as `--missed` gets this code, and a further word gets `usage.unexpected-argument`. `--decoy-input` needs `--decoys none` in `space`, which generates its own decoys unless `--decoys none` is given, and `--output` applies only to `--format mzpithos`. The decoys are described on [Decoys](Decoys), and the search space that `space` builds on [Search space](Search-Space).

### `usage.conflict`

Status 2. Two settings that cannot be given together. A profile with a custom rule, `--digest` with `--restrict`, or `--rule-file` with `--cut-after`, gives `and ... given together; choose one rule`. Give the rule one way. With `--definition`, `digest` and `space` refuse any rule or digestion setting, even one the file already states: `--missed given with --definition; the file states the settings`. Put the setting in the file instead. `space --definition` refuses `--decoys` or `--identity` only when the file states that field, and the message says the file states it. When the file leaves the field out, the option is accepted. The decoy method and entrapment name different rules or seeds: `zpx decoy` passes its one rule and one seed to both, so only a library call can reach this, and no command is shown.

### `usage.stdin`

Status 2. `-` was given for two inputs, and standard input can be read once. Give a path for all but one.

### `usage.output`

Status 2, before anything is written. The output is refused for one of two reasons:

- **It is a file the job reads:** an input, or its rule or definition file, given to `--report` or `--output`, or standard output sent into it. A job would replace its own database, or read what it writes without end. A link, or another path to the same file, is recognized too:

  ```console
  $ zpx decoy example.fasta --order decoys-only >> example.fasta
  zpx: usage error: standard output is example.fasta, a file this job reads [usage.output]
  ```

  To add decoys to a database, write a new file: `zpx decoy db.fasta > db-with-decoys.fasta` holds both the targets and their decoys.
- **It cannot hold a space file.** `space --format mzpithos` writes its file under a temporary name and renames it over `--output`, and it writes the file's header last, so `--output` must name a regular file or nothing yet. Standard output (`-`), a device such as `/dev/stdout`, a pipe, a directory, or a symbolic link is refused. Give a file path; for a link, give the path it points to ([Search space](Search-Space#save-it-as-a-file)).

## Settings

These are settings errors, status 2: the value of an option, or a rule or definition file, cannot be used as given. WHERE names the option and the value it was given, or the file and the position of a JSON error.

```console
$ zpx digest example.fasta --digest Trypsin
zpx: --digest Trypsin: settings error: no profile has this name; did you mean trypsin? [settings.profile]
$ zpx digest example.fasta --restrict P
zpx: settings error: a custom rule needs --cut-after or --cut-before [settings.residues]
$ zpx digest example.fasta --cut-after KR --cut-before K
zpx: settings error: --cut-after and --cut-before given together; a custom rule cuts on one side [settings.residues]
$ zpx digest example.fasta --cut-after k
zpx: --cut-after k: settings error: 'k' is no residue; residues are A to Z [settings.residues]
$ zpx digest example.fasta --cut-after ABCDEFGHIJKLMNOPQRSTUVWXYZA
zpx: --cut-after ABCDEFGHIJKLMNOPQRSTUVWXYZA: settings error: a residue set holds at most 26 letters [settings.residues]
$ zpx digest example.fasta --digest trypsin --format maybe
zpx: --format maybe: settings error: expected tsv, fasta, count, or forms [settings.choice]
$ zpx digest example.fasta --digest trypsin --specificity partial
zpx: --specificity partial: settings error: expected full, semi, or none [settings.choice]
$ zpx digest example.fasta --digest trypsin --ambiguity maybe
zpx: --ambiguity maybe: settings error: expected skip or reject [settings.choice]
$ zpx digest example.fasta --digest trypsin --specificity none --missed 1
zpx: --missed 1: settings error: missed cleavages do not apply to --specificity none [settings.missed]
$ zpx digest example.fasta --digest trypsin --missed x
zpx: --missed x: settings error: expected a non-negative integer [settings.number]
$ zpx digest example.fasta --digest trypsin --length 0:4
zpx: --length 0:4: settings error: expected a positive integer [settings.length]
$ zpx digest example.fasta --digest trypsin --length abc
zpx: --length abc: settings error: expected MIN:MAX, such as 7:50 or 7: [settings.length]
$ zpx digest example.fasta --digest trypsin --length 5:2
zpx: --length 5:2: settings error: the minimum is above the maximum [settings.length]
$ zpx digest example.fasta --specificity none
zpx: --specificity none: settings error: a set without an enzyme needs a longest peptide, such as --length 8:12 for HLA class I or 12:25 for class II [settings.length]
$ zpx digest example.fasta --digest trypsin --mass 1:2:3
zpx: --mass 1:2:3: settings error: expected MIN:MAX in daltons, with at most nine decimals [settings.mass-text]
$ zpx mods --mass abc
zpx: --mass abc: settings error: expected daltons, with at most nine decimals [settings.mass-text]
$ zpx digest example.fasta --digest trypsin --mass 5:2
zpx: --mass 5:2: settings error: the minimum is above the maximum [settings.mass-range]
$ zpx digest example.fasta --digest trypsin --fixed "[+1]@@" --format count
zpx: --fixed [+1]@@: settings error: expected [TERM]@POSITIONS, such as [Oxidation]@M [settings.modification]
$ zpx digest example.fasta --digest trypsin --fixed "[Formula:Q2H3O]@K" --format count
zpx: --fixed [Formula:Q2H3O]@K: settings error: expected elements with counts, such as Formula:C2H3NO [settings.formula]
$ zpx digest example.fasta --digest trypsin --fixed "[Nope]@K" --format count
zpx: --fixed [Nope]@K: settings error: no Unimod record has this name [settings.unknown-modification]
$ zpx digest example.fasta --digest trypsin --fixed "[Phosphoo]@S" --format count
zpx: --fixed [Phosphoo]@S: settings error: no Unimod record has this name; did you mean Phospho? [settings.unknown-modification]
$ zpx digest example.fasta --digest trypsin --fixed "[Oxidation]@M" --fixed "[Oxidation]@M" --format count
zpx: --fixed [Oxidation]@M: settings error: declared twice; one declaration lists every site, as in [Phospho]@S,T,Y [settings.repeated-modification]
$ zpx digest example.fasta --digest trypsin --fixed "[Carbamidomethyl]@C" --fixed "[Oxidation]@C" --format count
zpx: --fixed [Oxidation]@C: settings error: a position already carries another fixed modification [settings.fixed-clash]
$ zpx digest example.fasta --digest trypsin --fixed "[Oxidation]@M^1" --format count
zpx: --fixed [Oxidation]@M^1: settings error: a fixed modification takes no cap [settings.fixed-cap]
$ zpx digest example.fasta --digest trypsin --fixed "[-100]@G" --format count
zpx: --fixed [-100]@G: settings error: leaves a residue weighing zero or less [settings.weightless]
$ zpx digest example.fasta --digest trypsin --fixed "[Phospho]@S"
zpx: settings error: a fixed modification changes span output only with --mass [settings.needs-mass]
$ zpx digest example.fasta --digest trypsin --fixed "[Phospho]@G" --strict-sites --format count --mass 1:2
zpx: --fixed [Phospho]@G: settings error: Unimod lists no such site for it, and --strict-sites is on [settings.outside-sites]
$ zpx digest example.fasta --digest trypsin --variable "[Phospho]@S" --max-variable 2
zpx: settings error: variable and terminal modifications need --format forms or count [settings.needs-forms]
$ zpx space example.fasta --digest trypsin --fixed "[+1]@I"
zpx: settings error: I and L weigh differently after the fixed modifications [settings.il-mass]
$ zpx space example.fasta --digest trypsin --identity loose
zpx: --identity loose: settings error: expected exact or il [settings.choice]
$ zpx space example.fasta --digest trypsin --decoys reverse
zpx: --decoys reverse: settings error: expected enzyme-reverse, both-ends-reverse, or none [settings.choice]
$ zpx decoy example.fasta --method bogus
zpx: --method bogus: settings error: expected reverse, reverse-switch, pseudo-reverse, or shuffle [settings.choice]
$ zpx decoy example.fasta --method reverse-switch --digest formic-acid
zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]
$ zpx decoy example.fasta --order sideways
zpx: --order sideways: settings error: expected interleaved, targets-first, or decoys-only [settings.choice]
$ zpx decoy example.fasta --tagged maybe
zpx: --tagged maybe: settings error: expected fail or pass [settings.choice]
$ zpx check example.fasta --tag "rev "
zpx: --tag "rev ": settings error: a tag is 1 to 64 bytes, with no space or control byte [settings.tag]
$ zpx rules --compare trypsin trypsin example.fasta
zpx: settings error: both compared rules are named trypsin [settings.same-rule]
$ zpx mods --mass 1 --combinations 3
zpx: --combinations 3: settings error: expected 1 or 2 [settings.choice]
$ zpx digest example.fasta --digest trypsin --variable "[Phospho]@S" --max-variable 6 --format count
zpx: --max-variable 6: settings error: expected 0 to 5 [settings.range]
$ zpx decoy example.fasta --digest trypsin --entrapment-copies 17
zpx: --entrapment-copies 17: settings error: expected 1 to 16 [settings.range]
$ zpx rules --explain --rule-file bad-rule.json
zpx: bad-rule.json:1:100: settings error: "kind": expected pockets, context, or no_cleavage [settings.rule-file]
$ zpx rules --explain --rule-file dup-rule.json
zpx: dup-rule.json:1:71: settings error: invalid JSON: duplicate field [settings.rule-file]
$ zpx rules --explain --definition bad-definition.json
zpx: bad-definition.json:1:31: settings error: "lenght": unknown field [settings.definition-file]
```

<!-- file: bad-rule.json -->
```json
{"schema":"zpx.rule.v1","name":"bad","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","kind":"regex"}
```

<!-- file: dup-rule.json -->
```json
{"schema":"zpx.rule.v1","name":"dup","kind":"pockets","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"KR"}
```

### `settings.choice`

Status 2. An option that takes one of a list of words got another. WHERE gives the option and its value, and WHAT lists the words it takes. These options take a list: `--format`, `--specificity`, `--ambiguity`, `--method`, `--decoys`, `--order`, `--tagged`, `--identity`, `--contaminant-decoys`, and `--combinations`. `--format` takes `tsv`, `fasta`, `count`, or `forms` in `digest`, `tsv`, `count`, `plan`, or `mzpithos` in `space`, and `tsv` or `count` in `rules --compare`.

### `settings.number`

Status 2. A number option, such as `--missed`, `--max-variable`, or `--seed`, got text that is not digits, or a number too large to hold, as `--missed 99999999999999999999999999` does. WHAT says `expected a non-negative integer`.

### `settings.range`

Status 2. A number option is outside its range. `--max-variable` takes 0 to 5, the limit on variable modifications per peptidoform, and `--entrapment-copies` takes 1 to 16. WHAT gives the range, as `expected 0 to 5`.

### `settings.length`

Status 2. `--length` is `MIN:MAX`, with MIN at least 1. An empty MAX is unbounded, so `--length 1:` is valid. Text that is not `MIN:MAX` gets `expected MIN:MAX, such as 7:50 or 7:`. A MIN of 0 gets `expected a positive integer`, and a MIN above MAX gets `the minimum is above the maximum`. `--specificity none` needs a MAX, since every substring of a protein is then a peptide. For `space` and peptidoforms, a MAX above 65,534 gets `peptidoforms and the search space hold peptides of at most 65,534 residues`, and an empty MAX ends there.

### `settings.mass-text`

Status 2. `--mass` is `MIN:MAX` in daltons, with plain decimal numbers. Text that is not that form gets `expected MIN:MAX in daltons, with at most nine decimals`. A mass given to `mods --mass` or `--tolerance` that is not a decimal number of daltons with at most nine places gets `expected daltons, with at most nine decimals`.

### `settings.mass-range`

Status 2. The minimum of `--mass` is above its maximum, as in `--mass 5:2`, which gets `the minimum is above the maximum`.

### `settings.profile`

Status 2. The name is not a profile. Names are lowercase and case-sensitive, so `Trypsin` is refused. `zpx rules --list` prints every name, and WHAT suggests the nearest one within two edits.

### `settings.residues`

Status 2. A custom rule needs a non-empty `--cut-after` or `--cut-before` value. `--restrict` alone is not a rule, and `--cut-after ""` is refused the same way. `--cut-after` and `--cut-before` given together are refused, because a custom rule cuts on one side. A residue in the list is not an uppercase letter from A to Z: `k` and `0` are refused. A residue list longer than 26 bytes is refused, before its letters are checked, with `a residue set holds at most 26 letters`.

### `settings.cleavage-side`

Status 2. `reverse-switch`, `pseudo-reverse`, and the enzyme-reverse decoys of `space` need a rule with one cleavage side. The test (`src/decoy.zig`, `cleavageOf`) looks at each context of the rule. A context whose two sides hold the same number of letters is skipped. Each other context leans toward the side with fewer letters, and all of them must lean the same way. If no context is left, or they lean both ways, the rule is refused. `formic-acid` (`after DBX` and `before DBX`) and `hydroxylamine` (N before, G after) have equal sides, and the contexts of `pepsin-ph2` lean both ways. `--entrapment-copies` does not run this test, so `decoy --method reverse --entrapment-copies 1` accepts those rules.

### `settings.same-rule`

Status 2. `rules --compare` needs two rules with different names. The message names the rule both were given, as in `both compared rules are named trypsin`.

### `settings.missed`

Status 2. `--missed` was given with `--specificity none`. Remove `--missed`.

### `settings.modification`

Status 2. A declaration is not in the form `[TERM]@POSITIONS`, such as `[Oxidation]@M`. A name without brackets, as in `--fixed Oxidation`, is refused the same way. A declaration in the form is refused with what is wrong in it: a position named twice, as in `[Oxidation]@M,M`; a cap outside 1 to 5, as in `^6`; a mass delta with more than nine decimals, or one past 576,460,752 Da either way; an accession that is not a number, as in `UNIMOD:x`, gets `UNIMOD: takes an accession number, such as UNIMOD:35`. A declaration that is well formed can still fail on its term or its sites: see [`settings.formula`](#settingsformula), [`settings.unknown-modification`](#settingsunknown-modification), [`settings.repeated-modification`](#settingsrepeated-modification), [`settings.fixed-clash`](#settingsfixed-clash), and [`settings.fixed-cap`](#settingsfixed-cap).

### `settings.formula`

Status 2. A formula term in brackets, `[Formula:...]`, is not a list of elements with counts, as when it holds a symbol that is no element. `[Formula:Q2H3O]@K` is refused, and `[Formula:C2H3O]@K` is accepted.

### `settings.unknown-modification`

Status 2. The term names no record in [Unimod](Modifications-and-Masses#look-modifications-up), the modification database. Find a name with `zpx mods --list`, or give an accession such as `UNIMOD:21`, a formula with the `Formula:` prefix such as `[Formula:C2H3O]`, or a signed mass such as `[+15.994915]`. A bare formula such as `[C2H3O]` is refused. A name within two edits of a Unimod name adds `did you mean`, as `[Phosphoo]` does.

### `settings.repeated-modification`

Status 2. The same modification was declared twice as variable or twice as fixed, on any sites, or as both on a site the two share. One declaration names every site it takes, as in `[Acetyl]@K,N-term`, so put the sites into one.

### `settings.fixed-clash`

Status 2. Two fixed modifications sit on one position, as `[Carbamidomethyl]@C` and `[Oxidation]@C` do together. Give the residue one fixed modification.

### `settings.fixed-cap`

Status 2. A fixed modification takes no cap. A cap written on a fixed declaration, as in `[Oxidation]@M^1`, is refused.

### `settings.outside-sites`

Status 2. With `--strict-sites`, a declaration names a residue that its Unimod record does not list. Remove `--strict-sites`, or name a listed residue.

### `settings.weightless`

Status 2. The shift is so negative that a residue's mass is not positive, as with glycine (57.02 Da) and a shift of -100. A mass window is not needed for this message, and `--format count` shows it with no `--mass`.

### `settings.needs-mass`

Status 2. `tsv` and `fasta` write peptides, not [peptidoforms](Modifications-and-Masses), and they take fixed modifications only with `--mass`, a window on each peptide's mass in daltons, whose masses those modifications shift ([Fixed and variable](Modifications-and-Masses#fixed-and-variable)). `count` and `forms` do not need it.

### `settings.needs-forms`

Status 2. Variable and terminal modifications appear in peptidoforms, which `tsv` and `fasta` do not write. Use `--format forms` or `--format count`.

### `settings.il-mass`

Status 2. Under the identity policy `il`, which is the default, the collision check reads I as L ([Search space](Search-Space#decoys-and-collisions)), so I and L must weigh the same after the fixed modifications. Give the same modification to both, or use `--identity exact`, which compares residues as written. The message is the same with `--identity il` given explicitly, and `--identity exact` accepts the same declaration.

### `settings.tag`

Status 2. A tag is 1 to 64 bytes, with no space, control byte, or DEL. The empty string and `rev ` with a space are refused.

### `settings.rule-file`

Status 2. A rule file holds one cleavage rule, as one JSON document of at most 1 MiB ([Enzyme rules](Enzyme-Rules#rule-files)). The file is read, then parsed. A JSON error is `invalid JSON` with the cause in words, such as `syntax error`, `unexpected end of input`, or `duplicate field`, and the position of the error. A wrong field is named in WHAT, in quotes, with its detail after it. A key repeated in the same object gives a line and column and `invalid JSON: duplicate field`, and does not name the field. `zpx rules --explain --rule-file FILE` prints the rule as zpx read it. A file that cannot be opened or read is status 1 ([`system.open`](#systemopen)), and one larger than 1 MiB is status 1 ([`limit.file-size`](#limitfile-size)).

### `settings.definition-file`

Status 2. A definition file holds a rule and every digestion setting, as one JSON document of at most 1 MiB ([Definition files](Definition-Files)). Either the field named in WHAT is not one zpx reads, and unknown fields are refused, not ignored (a misspelled field is the usual cause), or a known field has a value of the wrong type or range, with its own detail. A `missed` given as text gets `"missed": expected a non-negative integer`. A refused modification is named by its entry, as `"fixed[1]"`. A key repeated in an object gives a position and `invalid JSON: duplicate field`, with no field name, as for `settings.rule-file`. `zpx rules --explain --definition FILE` prints the definition as zpx read it.

## Input

These are input errors, status 1: a FASTA input holds a record, a byte, or a peptide that the job cannot take. The first problem stops the reader, and the message names its place. `check` is the exception: it logs each problem and reads on ([Checking a database](Checking-a-Database#malformed-records)).

```console
$ zpx digest commented.fasta --digest trypsin --format count
zpx: commented.fasta:1:1: input error: sequence before the first header [input.sequence-before-header]
$ printf '>\nAK\n' > empty-identifier.fasta
$ zpx digest empty-identifier.fasta --digest trypsin --format count
zpx: empty-identifier.fasta:1:2: input error: record 1 has an empty identifier [input.empty-identifier]
$ printf '>bad\177\nA\n' > bad-identifier.fasta
$ zpx digest bad-identifier.fasta --digest trypsin --format count
zpx: bad-identifier.fasta:1:5: input error: identifier byte 0x7f, in record 1 (bad\x7f) [input.identifier-byte]
$ printf '>P1\tbad\002\nAK\n' > bad-description.fasta
$ zpx digest bad-description.fasta --digest trypsin --format count
zpx: bad-description.fasta:1:8: input error: description byte 0x02, in record 1 (P1) [input.description-byte]
$ zpx digest two-records.fasta --digest trypsin > out.tsv; echo $?
zpx: two-records.fasta:4:3: input error: byte '-' is not a residue, in record 2 (P2) [input.sequence-byte]
1
$ sed 1d out.tsv | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          0      4    0       MSGK
0       P1          4      15   0       LDECRPAEYVK
0       P1          15     21   0       QTMNLR
0       P1          21     26   0       GWSFK
0       P1          26     31   0       ADLTR
$ zpx decoy example-tagged.fasta > /dev/null; echo $?
zpx: example-tagged.fasta: input error: record 2 (rev_P1) already carries the decoy tag rev_ [input.decoy-tag]
  hint: pass --tagged pass, or give its decoys with --decoy-input
1
$ printf '>P1\nAK\n' | zpx digest - --digest trypsin --format count
records=1	residues=2	sites=0	occurrences=1
$ gzip -c example.fasta > example.fasta.gz
$ zpx digest example.fasta.gz --digest trypsin --format count
zpx: example.fasta.gz:1:1: input error: sequence before the first header [input.sequence-before-header]
$ gzip -dc example.fasta.gz | zpx digest - --digest trypsin --format count
records=1	residues=31	sites=4	occurrences=5
$ zpx check commented.fasta > report.json; echo $?
3
$ jq -c .malformed report.json
{"count":{"sequence_before_header":1,"empty_identifier":0,"invalid_identifier_byte":0,"invalid_description_byte":0,"invalid_sequence_byte":0},"first":[{"input":"commented.fasta","line":1,"column":1,"kind":"sequence_before_header","byte":null}]}
```

<!-- file: commented.fasta -->
```text
# a comment before the first header
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

<!-- file: two-records.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>P2
AK-
```

<!-- file: example-tagged.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 decoy of P1
RTLDAFKSWGRNLTMQKVYEPCRDLKGSM
```

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

### `input.sequence-before-header`

Status 1. Text came before the first `>` line. Blank lines and lines of spaces before the header are skipped, but any other text is not. `check` logs this problem in its report instead of stopping. A gzip-compressed file starts with bytes that are not `>`, so it gives this message at 1:1; decompress it into the pipe, as the transcript shows.

### `input.empty-identifier`

Status 1. Nothing but spaces and tabs follows the `>`. A word after the `>` is the identifier, so `> desc` is valid.

### `input.identifier-byte`

Status 1. The identifier, the first word after the `>` and any spaces or tabs before it, holds a control byte (0x00 to 0x1f) or DEL (0x7f). WHAT gives the byte in hex, and the identifier with its escapes, as `bad\x7f`.

### `input.description-byte`

Status 1. The description, the text after the identifier, holds a control byte (0x00 to 0x1f) other than a tab and 0x01, or DEL (0x7f). NCBI's nr puts 0x01 between the merged headers of one sequence, so it is kept as part of the description.

### `input.sequence-byte`

Status 1. A sequence line holds a byte that is not a letter, such as the gap `-` of an alignment, or a space between two letters. Spaces and tabs at the start and end of a line are skipped, and a `*` is a [stop codon](Digestion#stop-codons). The rows of the records before the bad one are written. The bad record's rows are not, and the reader stops there, as the run above shows.

### `input.decoy-tag`

Status 1. `decoy` refuses a record from a target-side input whose identifier already carries a decoy tag: the `--tag` prefix (`rev_` by default), or one of the common tags `check` knows ([Decoy tags](Checking-a-Database#decoy-tags)). The value in WHAT is the tag the record carries. Pass `--tagged pass` to carry tagged records through without making decoys of them, or remove them from the input. The record is counted from 1, as `record 2 (rev_P1)`.

### `input.changed`

Status 1. `check` reads each input a second time to confirm it, and refuses an input whose bytes differ between the two reads (`src/check.zig`). Do not write to an input while `check` runs. No command is shown: the message needs an input that another process changes during the check, and this page cannot produce that.

### `input.protein-mass`

Status 1. The residue masses of one protein sum to more than 2^64 nanodaltons (`src/digest.zig`). The heaviest residue, pyrrolysine (O), weighs 237 Da, so a protein needs at least about 78 million residues to reach it. No command is shown.

### `input.peptide-length`

Status 1. Only a library caller meets it: `mods.Placer` and `mods.Counter` hold a modification's position in 16 bits (`src/mods.zig`), so they refuse a span longer than 65,534 residues. The commands never pass them one: `space` and peptidoforms keep peptides within 65,534 residues ([`settings.length`](#settingslength)), and plain `digest` writes longer ones, since it places no modification.

## Limits

A value past a fixed limit. The limits are constants in the source.

```console
$ zpx check example.fasta $(printf -- '--contaminants example.fasta %.0s' $(seq 1 64))
zpx: limit error: more than 64 inputs given [limit.inputs]
$ zpx check example.fasta $(seq -f '--tag t%g' 1 17)
zpx: --tag: limit error: more than 16 tags given [limit.tags]
$ zpx digest example.fasta --digest trypsin $(seq -f '--variable [+1.00%g]@S' 1 33) --max-variable 2 --format count
zpx: --variable [+1.0033]@S: limit error: more than 32 fixed or 32 variable modifications declared [limit.modifications]
$ head -c 1048577 /dev/zero | tr '\0' x > big-rule.json
$ zpx rules --explain --rule-file big-rule.json
zpx: big-rule.json: limit error: a rule file holds at most 1 MiB [limit.file-size]
$ zpx rules --explain --definition big-rule.json
zpx: big-rule.json: limit error: a definition file holds at most 1 MiB [limit.file-size]
$ { echo '>s'; head -c 65534 /dev/zero | tr '\0' S; echo; } > polyS.fasta
$ zpx digest polyS.fasta --cut-after K --variable "[Phospho]@S" --max-variable 5 --format count
zpx: limit error: a count passed 2^64 - 1 [limit.count]
```

<!-- run: skip needs 4,294,967,296 records, about 13 GB of text; it takes about three minutes on one core, so the page check does not repeat it -->
```console
$ yes '>a' | head -n 4294967296 | zpx digest - --digest trypsin --format count
zpx: (standard input):4294967297:1: limit error: more than 4,294,967,295 records [limit.records]
```

### `limit.records`

Status 1. Record numbers start at 0, so the record numbered 2^32 - 1, the 4,294,967,296th record, is refused (`src/fasta.zig`). Split the input so that no file holds that many records.

### `limit.record-size`

Status 1. A record is too long for the field that holds it. The checks are the lengths plus buffer room in `src/fasta.zig`, `src/decoy.zig`, `src/rules.zig` (a protein's cleavage sites), and `src/digest.zig`, and one protein's residues or identifier in `src/space.zig`. A FASTA record of 4 GiB is not a protein. Look for a missing `>` line, since sequence lines after a missing header join the previous record. No command is shown for the 4 GiB case, since none of the inputs on this page reaches it.

### `limit.space-size`

Status 1. A total in `space` passed 2^32 - 1: the stored proteins, or the residues and identifier bytes it holds, or in `--format mzpithos` the file's peptides, repeated occurrences, or forms of one peptide (`src/space.zig`). Split the input.

### `limit.sort-record`

Status 1. A sort record is past 4 GiB. The checks are one record's key or value longer than 2^32 - 1 bytes, the sorter's buffer past that size, sort keys in one table, and a peptide tally with no partition bits left (`src/spill.zig`). The sort buffer normally holds 16 MiB ([Scratch](#system)). Split the input. No command is shown.

### `limit.offset`

Status 1. A position or number outgrew the field that stores it: a check offset past 2^48 (`src/check.zig`), or a decoy overlap record past 2^40 (`src/overlap.zig`). Split the input. No command is shown.

### `limit.count`

Status 1. A count passed 2^64 - 1. A peptide of 65,534 serines with up to five variable phosphorylations has more peptidoforms than that (`src/mods.zig`), as the example shows. The same peptide with `--max-variable 1` has 65,535 peptidoforms. A line counter of one input (`src/fasta.zig`) can also reach this limit, but no input does, since the record limit comes first.

### `limit.inputs`

Status 1. A command takes at most 64 inputs, counting targets, contaminants, entrapment, and decoy inputs together. Split the job.

### `limit.tags`

Status 1. `check` has built-in tags and takes up to 16 distinct `--tag` values in addition. A repeat of one of them is accepted; a 17th distinct value is refused.

### `limit.modifications`

Status 1. A `--variable` set holds at most 32 declarations, and the 33rd is refused with this limit. The same limit applies to `--fixed` (`src/mods.zig`). All the declarations' text together holds at most 4,096 bytes, and past it the message names that limit instead. A cap on a fixed declaration is a different error: [`settings.fixed-cap`](#settingsfixed-cap).

### `limit.file-size`

Status 1. A rule file is read up to 1 MiB, which is 1,048,576 bytes. A larger file is refused before it is parsed. A definition file has the same 1 MiB limit.

## System

These are system errors, status 1: a file could not be opened or read, the scratch directory or an output could not be written, or the system refused memory.

Scratch is a directory for sorted data that does not fit the 16 MiB sort buffer. A sort whose data fits the buffer never opens scratch, so whether a command opens it depends on the size of its sorted data, not on the size of the input. It is created under `$TMPDIR`, else `/var/tmp` ([Memory and disk](Memory-and-Disk#where-scratch-goes)). `space`, `check`, and `decoy` take `--in-memory`, which keeps that data in memory instead.

```console
$ zpx digest missing.fasta --digest trypsin
zpx: missing.fasta: system error: cannot open: no such file [system.open]
$ zpx digest . --digest trypsin
zpx: .: system error: read failed: is a directory [system.read]
$ zpx rules --explain --rule-file missing.json
zpx: missing.json: system error: cannot open: no such file [system.open]
$ TMPDIR=missing-dir zpx space many.fasta --digest trypsin --format count
zpx: missing-dir: system error: cannot make a scratch directory: no such file [system.scratch]
  hint: set TMPDIR to another disk, or pass --in-memory
$ TMPDIR=/ zpx space many.fasta --digest trypsin --format count
zpx: /: system error: cannot make a scratch directory: permission denied [system.scratch]
  hint: set TMPDIR to another disk, or pass --in-memory
$ zpx decoy example.fasta --report missing-dir/report.json > /dev/null; echo $?
zpx: missing-dir/report.json: system error: cannot write the report: no such file [system.write]
1
$ zpx digest example.fasta --digest trypsin --format count > /dev/full; echo $?
zpx: system error: cannot write the output: no space left on device [system.write]
1
```

### `system.open`

Status 1. A FASTA input, a rule file, or a definition file could not be opened. WHAT gives the reason in words after `cannot open`, such as `no such file` or `permission denied`. Check the path and its permissions.

### `system.read`

Status 1. A FASTA input, a rule file, or a definition file opened but could not be read. A directory gives `read failed: is a directory`.

### `system.write`

Status 1. Writing the output or the decoy report failed. `cannot write the output` is a failed write to standard output, for example on a full disk, so the output is partial. A reader that closed the pipe is different: that gives status 141 with no message ([Exit status](#exit-status)). `cannot write the report` is `decoy --report PATH` failing to create or write the report. The report is created before any record is read, so a path that cannot be created fails with no output. A report to a file is written under a temporary name and replaces `PATH` only when the run succeeds, so a failed run leaves `PATH` as it was; a device or pipe such as `/dev/stdout` is written as the run goes. `cannot write the output` after a path is `space --format mzpithos --output PATH` failing to create or write its file; it too is created before any record is read and replaces `PATH` only when the build succeeds. Give a path in a writable directory.

### `system.scratch`

Status 1. The scratch directory could not be made under `TMPDIR`, or a write to it failed. WHERE names the parent directory, and WHAT gives the reason: `no such file` or `permission denied` for a parent that is missing or not writable, or the write's own error. Point `TMPDIR` at an existing writable directory with room, or add `--in-memory` where the machine has the memory.

A job stopped by Ctrl-C, by `kill`, or by a closed terminal removes its scratch directory and any unfinished output, then ends by that signal. Only `kill -9` (SIGKILL) gives it no chance. It then leaves a directory named `zpx-` followed by 16 hexadecimal digits, under `TMPDIR` or `/var/tmp`, that holds `run-N` files. `pgrep -x zpx` prints the process IDs of running zpx jobs. Once it prints nothing, such a directory holds only scratch and can be deleted.

### `system.memory`

Status 1. The system refused memory zpx asked for. A job's memory is set by constants, except that it grows with the longest protein, and in the table of `space` with long identifiers ([Memory and disk](Memory-and-Disk#where-memory-can-exceed-the-constant)); `--in-memory` adds the sorted data. Free memory, or leave out `--in-memory`. No command is shown.

## Internal

These are failures inside zpx, status 1: a check the program makes on itself, or a library call made out of order. Each internal code prints a hint to report it with `zpx --version` and the command.

```console
$ zpx --version
0.3.0
```

### `internal.plan-mismatch`

Status 1. `space` checks its own plan against the data it builds (`src/space.zig`, in many places), and this message means a check failed. No input is known to reach it, so no command is shown. Report the command, the input, and the build.

### `internal.field`

Status 1. A field of a tab-separated output row holds a control byte (0x00 to 0x1f) or DEL (0x7f). The FASTA reader refuses those bytes in identifiers, so an input is not expected to produce this, and no command is shown for it. If it appears, report the command and the input.

### `internal.call-order`

Status 1. A library caller called a job's parts out of order, such as adding proteins to a search space after planning it, or making entrapment proteins before their pass began. The command line calls them in order, so no command is shown.

### `internal.undescribed`

Status 1. A job returned an error that has no row in the catalog of `src/failure.zig`. The line names the error itself, as in `zpx: internal error: NAME [internal.undescribed]`. No input is known to reach it, so no command is shown. Report the command and the input.
