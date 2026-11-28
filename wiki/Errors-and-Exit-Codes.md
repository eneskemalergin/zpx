# Errors and exit codes

A zpx job either finishes or stops with a diagnostic. Every diagnostic starts with `error:` on standard error, and the exit status says what kind of stop it was: a command line or setting that cannot run, a job that failed on its input or its system, or a `check` that finished and logged a problem.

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

[Exit status](#exit-status) | [Reading a message](#reading-a-message) | [Every message](#every-message) | [FASTA input](#fasta-input) | [Scratch, output, and the system](#scratch-output-and-the-system)

## Exit status

| Status | Meaning                                                        |
| ------ | -------------------------------------------------------------- |
| 0      | success                                                        |
| 1      | the job failed: input, a limit, scratch, output, or the system |
| 2      | usage error: the command line, a setting, or a rule file       |
| 3      | `check` only: report complete, a problem was logged            |
| 141    | the reader of the output closed it early                       |

- Status 2 covers the command line, its settings, and a rule file or definition file ([below](#rule-and-definition-files)) whose contents are wrong. One that cannot be opened or read, or is larger than 1 MiB, is status 1, as is every other limit ([Limits](#limits)).
- Status 3 comes from `check` alone: its report is complete and logs a problem, so the report's `valid` key, its last key, is `false`. That covers malformed records and a line of text before the first header, which is not a record. A pipeline can read the report of a status-3 run and then stop on the status ([Checking a database](Checking-a-Database#exit-status)).
- Status 141 is what a shell reports for a program stopped by a closed pipe, as in `zpx digest ... | head`. A job that finishes while its reader has closed exits 141 with no message, and so does a job that fails after it has written output: its diagnostic is dropped, because the program exits before the error text is flushed (`src/main.zig`). A job that fails before writing keeps its message and its status. A flush failure that is not a closed pipe is status 1 ([`output write failed`](#output-write-failed)).

```console
$ awk 'BEGIN { for (i = 0; i < 50000; i++) { print ">P" i " example"; print "MSGKLDECRPAEYVKQTMNLRGWSFKADLTR" } }' > many.fasta
$ (zpx digest many.fasta --digest trypsin; echo $? > status.txt) | head -n 1 | cut -c 1-20
#{"schema":"zpx.defi
$ cat status.txt
141
$ python3 -I -c "import os, subprocess; r, w = os.pipe(); os.close(r); print(subprocess.run(['zpx', 'digest', 'example.fasta', '--digest', 'trypsin'], stdout=w, stderr=subprocess.PIPE).returncode)"
141
$ python3 -I -c "import os, subprocess; r, w = os.pipe(); os.close(r); p = subprocess.run(['zpx', 'digest', 'two-records.fasta', '--digest', 'trypsin'], stdout=w, stderr=subprocess.PIPE); print(p.returncode, p.stderr)"
141 b''
```

Both Python runs close the read end of a pipe before zpx writes to it, so zpx's first write fails. The second run is a job that would fail on its input (`two-records.fasta` has a bad byte on line 4): it exits 141 and its error text is not in the captured standard error (`b''`).

> [!NOTE]
> Output from a failed command may be partial and must be discarded. zpx writes as it reads, so a file written before an error holds the rows of the records before the failing one, not the failing record's rows, and the file is not the whole answer. Check the exit status before using the output.

## Reading a message

The first line is the message. The headings below are that text. A quoted value after it is what zpx was given: an option's name, a profile, a modification, a tag. Indented lines say where, when zpx knows:

- `option`: the option whose value was refused.
- `source`: the file. `:LINE:COLUMN` follows it for FASTA errors, for a JSON syntax or duplicate-key error in a rule or definition file, and for a wrong field, at its key. A missing field has no position.
- `byte`: the byte at that position, in hex.
- `record`: the record number in the input, counted from zero.
- `field`: the JSON field path in a rule or definition file. `(truncated)` follows a name longer than 128 bytes.
- `detail`: what the field or value must be.
- `cause`: the system's or the parser's error name. Causes you may see:

  - `FileNotFound`: the path does not exist.
  - `AccessDenied`: the system refused the operation on that path, such as a `TMPDIR` directory that is not writable.
  - `IsDir`: the path is a directory, and zpx needs a file.
  - `SyntaxError`: the JSON does not parse at the position in `source`.
  - `UnexpectedEndOfInput`: the JSON ends before its object is closed.
  - `DuplicateField`: one object repeats a key. Keep one of them.

```console
$ zpx rules --explain --definition bad-definition.json
error: invalid definition file
  source: "bad-definition.json":1:31
  field: "lenght"
  detail: unknown field
```

<!-- file: bad-definition.json -->
```json
{"schema":"zpx.definition.v3","lenght":{"min":1}}
```

## Every message

The table lists the 80 messages of the failure catalog in `src/failure.zig`, with the status each one exits with, and `unknown command`, which the program prints itself. Three messages come from the program's argument check rather than from a command: `unknown command`, `unknown option` when no command name comes first, and `unexpected argument` after `--help` or `--version`. `output write failed` is printed when a write to standard output fails, during the run or at its final flush. Unimod, named in some messages, is the modification database that the names and accessions come from ([Modifications and masses](Modifications-and-Masses#look-modifications-up)).

| Message | Status | Group |
| ------- | ------ | ----- |
| `missing FASTA input` | 2 | command line |
| `missing rule: --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES` | 2 | command line |
| `missing option value` | 2 | command line |
| `repeated option` | 2 | command line |
| `unexpected argument` | 2 | command line |
| `unknown option` | 2 | command line |
| `standard input given for more than one input` | 2 | command line |
| `--decoy-input needs --decoys none` | 2 | command line |
| `--overlap needs --report` | 2 | command line |
| `--decoy-tag needs --definition` | 2 | command line |
| `--entrapment-tag needs --entrapment-copies` | 2 | command line |
| `--seed applies only to shuffle and entrapment generation` | 2 | command line |
| `--keep-initiator applies only to reverse and shuffle` | 2 | command line |
| `--explain takes a rule alone, or a definition file` | 2 | command line |
| `choose one of --list, --explain, and --mass` | 2 | command line |
| `missing --list, --explain, or --mass` | 2 | command line |
| `missing --list, --explain, or --compare` | 2 | command line |
| `--compare takes two rules, then INPUT` | 2 | command line |
| `--tolerance and --combinations need --mass` | 2 | command line |
| `unknown command` | 2 | command line |
| `unknown digest profile` | 2 | settings |
| `profile and custom rule are both specified` | 2 | settings |
| `definition file and digestion options are both specified` | 2 | settings |
| `the definition file gives this setting` | 2 | settings |
| `empty custom rule` | 2 | settings |
| `custom rule has conflicting directions` | 2 | settings |
| `custom rule has invalid residue set` | 2 | settings |
| `invalid value` | 2 | settings |
| `missed cleavages do not apply to non-specific digestion` | 2 | settings |
| `invalid length range` | 2 | settings |
| `invalid mass range` | 2 | settings |
| `invalid mass: expected daltons, at most nine decimals` | 2 | settings |
| `invalid modification` | 2 | settings |
| `fixed modification leaves a residue weighing zero or less` | 2 | settings |
| `unknown modification` | 2 | settings |
| `fixed modifications change span output only with a mass range` | 2 | settings |
| `variable and terminal modifications need --format forms or count` | 2 | settings |
| `variable modifications need --max-variable` | 2 | settings |
| `--max-variable needs variable modifications` | 2 | settings |
| `modification declared outside its Unimod sites` | 2 | settings |
| `invalid numeric value` | 2 | settings |
| `decoy method needs a rule` | 2 | settings |
| `decoy method takes no rule` | 2 | settings |
| `rule has no single cleavage side` | 2 | settings |
| `invalid decoy tag` | 2 | settings |
| `identity il needs I and L to weigh the same after fixed modifications` | 2 | settings |
| `the compared rules share a name` | 2 | settings |
| `the decoy method and entrapment name different rules or seeds` | 2 | settings |
| `too many inputs` | 1 | limits |
| `too many tags` | 1 | limits |
| `custom rule residue set is too long` | 2 | limits |
| `--max-variable must be 0 to 5` | 2 | limits |
| `entrapment copies must be 1 to 16` | 2 | limits |
| `rule file is too large` | 1 | limits |
| `definition file is too large` | 1 | limits |
| `input too large` | 1 | limits |
| `an input holds more than 2^32 - 1 records` | 1 | limits |
| `a count passed 2^64 - 1` | 1 | limits |
| `a peptide is longer than 65,534 residues` | 1 | limits |
| `cannot open rule file` | 1 | rule and definition files |
| `rule file read failed` | 1 | rule and definition files |
| `invalid rule file` | 2 | rule and definition files |
| `cannot open definition file` | 1 | rule and definition files |
| `definition file read failed` | 1 | rule and definition files |
| `invalid definition file` | 2 | rule and definition files |
| `cannot open FASTA input` | 1 | FASTA input |
| `FASTA read failed` | 1 | FASTA input |
| `sequence before FASTA header` | 1 | FASTA input |
| `empty FASTA identifier` | 1 | FASTA input |
| `invalid FASTA identifier byte` | 1 | FASTA input |
| `invalid FASTA description byte` | 1 | FASTA input |
| `invalid FASTA sequence byte` | 1 | FASTA input |
| `input record already carries a decoy tag` | 1 | FASTA input |
| `an input changed between the check's two reads` | 1 | FASTA input |
| `scratch directory failed` | 1 | scratch and output |
| `cannot write report` | 1 | scratch and output |
| `output write failed` | 1 | scratch and output |
| `invalid tabular output field` | 1 | scratch and output |
| `out of memory` | 1 | scratch and output |
| `internal error: the build differs from its plan` | 1 | internal |
| `internal error: a call out of order` | 1 | internal |

## Command line

These are usage errors, status 2: the command line as given cannot run.

```console
$ zpx digest
error: missing FASTA input
$ zpx digest example.fasta
error: missing rule: --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES
$ zpx digest example.fasta --digest
error: missing option value: "--digest"
$ zpx digest example.fasta --digest trypsin --digest trypsin
error: repeated option: "--digest"
$ zpx digest example.fasta --digest trypsin extra
error: unexpected argument: "extra"
$ zpx digest example.fasta --digest trypsin --bogus
error: unknown option: "--bogus"
$ zpx --bogus
error: unknown option: --bogus
Usage: zpx COMMAND [OPTIONS]
...
$ zpx bogus
error: unknown command: bogus
Usage: zpx COMMAND [OPTIONS]
...
$ zpx check - --decoy-input -
error: standard input given for more than one input
$ zpx space example.fasta --digest trypsin --decoy-input example.fasta
error: --decoy-input needs --decoys none
$ zpx decoy example.fasta --overlap overlap.tsv
error: --overlap needs --report
$ zpx check example.fasta --decoy-tag X
error: --decoy-tag needs --definition
$ zpx decoy example.fasta --entrapment-tag ENT
error: --entrapment-tag needs --entrapment-copies
$ zpx decoy example.fasta --method reverse --seed 1
error: --seed applies only to shuffle and entrapment generation
$ zpx decoy example.fasta --method reverse-switch --digest trypsin --keep-initiator
error: --keep-initiator applies only to reverse and shuffle
$ zpx rules --explain --cut-before D --missed 1
error: --explain takes a rule alone, or a definition file
$ zpx mods --list --explain UNIMOD:21
error: choose one of --list, --explain, and --mass
$ zpx mods
error: missing --list, --explain, or --mass
$ zpx rules
error: missing --list, --explain, or --compare
$ zpx rules --compare trypsin
error: --compare takes two rules, then INPUT
$ zpx mods --list --combinations 1
error: --tolerance and --combinations need --mass
```

### `missing FASTA input`

Status 2. The command has no input. Give the FASTA file, or `-` for standard input.

### `missing rule: --digest NAME, --rule-file PATH, --cut-after RESIDUES, or --cut-before RESIDUES`

Status 2. `digest` and `space` ([Search space](Search-Space)) need a rule: a profile (a named rule listed by `zpx rules --list`), a rule file, or residues to cut after or before. `decoy` has its own message, `decoy method needs a rule`, and needs a rule only for `reverse-switch`, `pseudo-reverse`, and `--entrapment-copies`.

### `missing option value`

Status 2. An option that takes a value came last. The quoted name is that option.

### `repeated option`

Status 2. The quoted option was given twice, and it takes one value. Remove one. `--fixed` and `--variable` may repeat.

### `unexpected argument`

Status 2. A word the command does not take: a second input, or an option that belongs to another mode, such as `--digest` after `rules --list`. The quoted text is the word. `zpx --help extra` and `zpx --version extra` print this line with the usage text.

### `unknown option`

Status 2. An argument that starts with a dash is not an option of the command. Check the spelling with `zpx COMMAND --help`. When the dash argument comes before any command, as in `zpx --bogus`, the line is followed by the whole usage text, as the transcript above shows.

### `unknown command`

Status 2. The first argument is not one of the six commands, `--help`, or `--version`. zpx prints this line and the usage text. Use a command from the usage text.

### `standard input given for more than one input`

Status 2. `-` was given for two inputs, and standard input can be read once. Give a path for all but one.

### `--decoy-input needs --decoys none`

Status 2. `--decoy-input` adds decoy records, and `space` generates its own decoys unless `--decoys none` is given. Add `--decoys none`. The decoys are described on [Decoys](Decoys), and the search space that `space` builds on [Search space](Search-Space).

### `--overlap needs --report`

Status 2. `decoy --overlap` writes its peptide section into the report. Add `--report PATH`.

### `--decoy-tag needs --definition`

Status 2. `check --decoy-tag` names the tag that marks decoy records, and it is used only with `--definition`.

### `--entrapment-tag needs --entrapment-copies`

Status 2. The tag names the [entrapment](Decoys#entrapment) proteins, which exist only with `--entrapment-copies`.

### `--seed applies only to shuffle and entrapment generation`

Status 2. `--seed` was given with a method that does not use it, and without `--entrapment-copies`, which uses the seed too. Remove it, use `shuffle`, or add `--entrapment-copies` with a rule.

### `--keep-initiator applies only to reverse and shuffle`

Status 2. `--keep-initiator` was given with `reverse-switch` or `pseudo-reverse`. Remove it.

### `--explain takes a rule alone, or a definition file`

Status 2. `rules --explain` with a custom rule (`--cut-after` or `--cut-before`) was given an input, or a further setting such as `--missed`. After a profile name, the same extra word is reported as `unexpected argument` instead. A rule given with `--cut-after` or `--cut-before` is accepted alone. Give a profile name, a custom rule, `--rule-file`, or `--definition`, and nothing else.

### `choose one of --list, --explain, and --mass`

Status 2. `mods` was given two of its modes. Give one.

### `missing --list, --explain, or --mass`

Status 2. `mods` was given no mode. Give one.

### `missing --list, --explain, or --compare`

Status 2. `rules` was given no mode. Give one.

### `--compare takes two rules, then INPUT`

Status 2. `rules --compare` needs two rule names, then the FASTA input.

### `--tolerance and --combinations need --mass`

Status 2. Both options apply to `mods --mass`. Add `--mass`, or remove them.

## Settings

These are usage errors, status 2, about the value of an option: a name, a number, a format, a modification, or a rule that cannot be used as given.

```console
$ zpx digest example.fasta --digest Trypsin
error: unknown digest profile: "Trypsin"
$ zpx digest example.fasta --digest trypsin --cut-after K
error: profile and custom rule are both specified
$ zpx digest example.fasta --definition bad-definition.json --missed 1
error: definition file and digestion options are both specified
$ zpx digest example.fasta --restrict P
error: empty custom rule
$ zpx digest example.fasta --cut-after KR --cut-before K
error: custom rule has conflicting directions
$ zpx digest example.fasta --cut-after k
error: custom rule has invalid residue set
$ zpx digest example.fasta --digest trypsin --format maybe
error: invalid value: "maybe"
  option: --format
  detail: expected tsv, fasta, count, or forms
$ zpx digest example.fasta --digest trypsin --specificity partial
error: invalid value: "partial"
  option: --specificity
  detail: expected full, semi, or none
$ zpx digest example.fasta --digest trypsin --ambiguity maybe
error: invalid value: "maybe"
  option: --ambiguity
  detail: expected skip or reject
$ zpx digest example.fasta --digest trypsin --specificity none --missed 1
error: missed cleavages do not apply to non-specific digestion
$ zpx digest example.fasta --digest trypsin --length 0:4
error: invalid length range
$ zpx digest example.fasta --digest trypsin --mass 1:2:3
error: invalid mass range: "1:2:3"
  option: --mass
$ zpx mods --mass abc
error: invalid mass: expected daltons, at most nine decimals: "abc"
  option: --mass
$ zpx digest example.fasta --digest trypsin --fixed "[+1]@@" --format count
error: invalid modification: "[+1]@@"
  detail: expected [TERM]@POSITIONS: a Unimod name or accession, a formula, or a signed mass, then residues or termini
$ zpx digest example.fasta --digest trypsin --fixed "[-100]@G" --format count
error: fixed modification leaves a residue weighing zero or less: "[-100]@G"
$ zpx digest example.fasta --digest trypsin --fixed "[Nope]@K" --format count
error: unknown modification: "[Nope]@K"
  detail: names no Unimod record
$ zpx digest example.fasta --digest trypsin --fixed "[Phospho]@S"
error: fixed modifications change span output only with a mass range
$ zpx digest example.fasta --digest trypsin --variable "[Phospho]@S" --max-variable 2
error: variable and terminal modifications need --format forms or count
$ zpx digest example.fasta --digest trypsin --variable "[Phospho]@S"
error: variable modifications need --max-variable
$ zpx digest example.fasta --digest trypsin --format count --max-variable 2
error: --max-variable needs variable modifications
$ zpx digest example.fasta --digest trypsin --fixed "[Phospho]@G" --strict-sites --format count --mass 1:2
error: modification declared outside its Unimod sites: "[Phospho]@G"
$ zpx digest example.fasta --digest trypsin --missed x
error: invalid numeric value: "x"
  option: --missed
$ zpx decoy example.fasta --method bogus
error: invalid value: "bogus"
  option: --method
  detail: expected reverse, reverse-switch, pseudo-reverse, or shuffle
$ zpx decoy example.fasta --method reverse-switch
error: decoy method needs a rule
$ zpx decoy example.fasta --digest trypsin
error: decoy method takes no rule
$ zpx decoy example.fasta --method reverse-switch --digest formic-acid
error: rule has no single cleavage side
$ zpx decoy example.fasta --method reverse-switch --digest hydroxylamine
error: rule has no single cleavage side
$ zpx decoy example.fasta --method reverse --digest hydroxylamine --entrapment-copies 1 > /dev/null; echo $?
0
$ zpx decoy example.fasta --order sideways
error: invalid value: "sideways"
  option: --order
  detail: expected interleaved, targets-first, or decoys-only
$ zpx decoy example.fasta --tagged maybe
error: invalid value: "maybe"
  option: --tagged
  detail: expected fail or pass
$ zpx check example.fasta --tag "rev "
error: invalid decoy tag: "rev "
$ zpx space example.fasta --digest trypsin --identity loose
error: invalid value: "loose"
  option: --identity
  detail: expected exact or il
$ zpx space example.fasta --digest trypsin --fixed "[+1]@I"
error: identity il needs I and L to weigh the same after fixed modifications
$ zpx space example.fasta --digest trypsin --decoys reverse
error: invalid value: "reverse"
  option: --decoys
  detail: expected enzyme-reverse or none
$ zpx rules --compare trypsin trypsin example.fasta
error: the compared rules share a name
```

### `unknown digest profile`

Status 2. The quoted name is not a profile. Names are lowercase and case-sensitive, so `Trypsin` is refused. `zpx rules --list` prints every name.

### `profile and custom rule are both specified`

Status 2. A profile was named together with `--cut-after`, `--cut-before`, or `--restrict`, or `--rule-file` was given with one of them. Give the rule one way.

### `definition file and digestion options are both specified`

Status 2. With `--definition`, `digest` and `space` refuse any rule or digestion setting, even one the file already states. Put the setting in the file instead.

### `the definition file gives this setting`

Status 2. `zpx space --definition` refuses `--decoys` or `--identity` when the file states that field; the message names the option. When the file leaves the field out, the option is accepted.

### `empty custom rule`

Status 2. A custom rule needs a non-empty `--cut-after` or `--cut-before` value. `--restrict` alone is not a rule, and `--cut-after ""` is refused the same way.

### `custom rule has conflicting directions`

Status 2. `--cut-after` and `--cut-before` were both given. Choose one.

### `custom rule has invalid residue set`

Status 2. A residue in the list is not an uppercase letter from A to Z. `k` and `0` are refused.

### `invalid value`

Status 2. An option that takes one of a list of words got another; `option` names it, and `detail` lists the words it takes. These options take a list: `--format`, `--specificity`, `--ambiguity`, `--method`, `--decoys`, `--order`, `--tagged`, `--identity`, `--contaminant-decoys`, and `--combinations`. `--format` takes `tsv`, `fasta`, `count`, or `forms` in `digest`, `tsv`, `count`, or `plan` in `space`, and `tsv` or `count` in `rules --compare`.

### `missed cleavages do not apply to non-specific digestion`

Status 2. `--missed` was given with `--specificity none`. Remove `--missed`.

### `invalid length range`

Status 2. `--length` is `MIN:MAX`, with MIN at least 1. An empty MAX is unbounded, so `--length 1:` is valid. Text that is not `MIN:MAX` is followed by the value and the option; a MIN of 0, or one above MAX, by neither.

### `invalid mass range`

Status 2. `--mass` is `MIN:MAX` in daltons, with plain decimal numbers.

### `invalid mass: expected daltons, at most nine decimals`

Status 2. A mass given to `mods --mass` or `--tolerance` is not a decimal number of daltons with at most nine places.

### `invalid modification`

Status 2. The detail line says what is wrong with the declaration: it is not in the form `[TERM]@POSITIONS`, two fixed modifications sit on one position, or one modification was declared twice in one kind. A `--variable` set holds at most 32 declarations: the 33rd gives the detail `too many modifications`, with status 1, a limit. Fixed declarations cannot reach that limit, because two fixed declarations on one residue conflict. The command line holds at most 65 declarations of both kinds, and the 66th gives the same detail. A cap written on a fixed declaration, as in `[Oxidation]@M^1`, gives the detail `a fixed modification takes no cap`.

### `fixed modification leaves a residue weighing zero or less`

Status 2. The shift is so negative that a residue's mass is not positive, as with glycine (57.02 Da) and a shift of -100. A mass window is not needed for this message, and `--format count` shows it with no `--mass`.

### `unknown modification`

Status 2. The term names no record in [Unimod](Modifications-and-Masses#look-modifications-up), the modification database, as the detail line says. Find a name with `zpx mods --list`, or give an accession such as `UNIMOD:21`, a formula with the `Formula:` prefix such as `Formula:C2H3O`, or a signed mass such as `+15.994915`. A bare formula such as `C2H3O` is refused.

### `fixed modifications change span output only with a mass range`

Status 2. `tsv` and `fasta` write peptides, not [peptidoforms](Modifications-and-Masses), and they take fixed modifications only with `--mass`, a window on each peptide's mass in daltons, whose masses those modifications shift ([Fixed and variable](Modifications-and-Masses#fixed-and-variable)). `count` and `forms` do not need it.

### `variable and terminal modifications need --format forms or count`

Status 2. Variable and terminal modifications appear in peptidoforms, which `tsv` and `fasta` do not write. Use `--format forms` or `--format count`.

### `variable modifications need --max-variable`

Status 2. A variable modification needs the limit on how many may sit on one peptidoform. Give `--max-variable N`, from 0 to 5.

### `--max-variable needs variable modifications`

Status 2. `--max-variable` was given with no `--variable`. Remove it, or add the variable modification.

### `modification declared outside its Unimod sites`

Status 2. With `--strict-sites`, a declaration names a residue that its Unimod record does not list. Remove `--strict-sites`, or name a listed residue.

### `invalid numeric value`

Status 2. A number option, such as `--missed`, `--max-variable`, or `--seed`, got text that is not digits, or a number too large to hold, as `--missed 99999999999999999999999999` does.

### `decoy method needs a rule`

Status 2. `reverse-switch` and `pseudo-reverse` need a rule, and so does `--entrapment-copies`.

### `decoy method takes no rule`

Status 2. A rule was given with `reverse` or `shuffle` and no `--entrapment-copies`. Remove the rule.

### `rule has no single cleavage side`

Status 2. `reverse-switch`, `pseudo-reverse`, and the enzyme-reverse decoys of `space` need a rule with one cleavage side. The test (`src/decoy.zig`, `cleavageOf`) looks at each context of the rule. A context whose two sides hold the same number of letters is skipped. Each other context leans toward the side with fewer letters, and all of them must lean the same way. If no context is left, or they lean both ways, the rule is refused. `formic-acid` (`after DBX` and `before DBX`) and `hydroxylamine` (N before, G after) have equal sides, and the contexts of `pepsin-ph2` lean both ways. `--entrapment-copies` does not run this test, so `decoy --method reverse --entrapment-copies 1` accepts those rules.

### `invalid decoy tag`

Status 2. A tag is 1 to 64 bytes, with no space, control byte, or DEL. The empty string and `rev ` with a space are refused.

### `identity il needs I and L to weigh the same after fixed modifications`

Status 2. Under the identity policy `il`, which is the default, the collision check reads I as L ([Search space](Search-Space#decoys-and-collisions)), so I and L must weigh the same after the fixed modifications. Give the same modification to both, or use `--identity exact`, which compares residues as written. The message is the same whether or not `--identity` is given, as in the transcript above.

### `the decoy method and entrapment name different rules or seeds`

Status 2. Entrapment proteins are made with the decoy method's rule and seed, and the decoy job refuses a request whose entrapment names another. `zpx decoy` passes its one rule and one seed to both, so only a library call can reach this, and no command is shown.

### `the compared rules share a name`

Status 2. `rules --compare` needs two rules with different names.

## Limits

A value past a fixed limit. The limits are constants in the source.

```console
$ zpx check example.fasta $(printf -- '--contaminants example.fasta %.0s' $(seq 1 64))
error: too many inputs
$ zpx check example.fasta $(seq -f '--tag t%g' 1 17)
error: too many tags
$ zpx digest example.fasta --cut-after ABCDEFGHIJKLMNOPQRSTUVWXYZA
error: custom rule residue set is too long
$ zpx mods --mass 1 --combinations 3
error: invalid value: "3"
  option: --combinations
  detail: expected 1 or 2
$ zpx digest example.fasta --digest trypsin --variable "[Phospho]@S" --max-variable 6 --format count
error: --max-variable must be 0 to 5
$ zpx decoy example.fasta --digest trypsin --entrapment-copies 17
error: entrapment copies must be 1 to 16
$ head -c 1048577 /dev/zero | tr '\0' x > big-rule.json
$ zpx rules --explain --rule-file big-rule.json
error: rule file is too large
  source: "big-rule.json"
$ zpx rules --explain --definition big-rule.json
error: definition file is too large
  source: "big-rule.json"
$ { echo '>big protein'; head -c 70000 /dev/zero | tr '\0' A; echo; } > big.fasta
$ zpx space big.fasta --cut-after K --format count
error: a peptide is longer than 65,534 residues
  source: "big.fasta"
  record: 0
$ zpx space big.fasta --cut-after K --length 1:1000 --format count
records=1	residues=70000	occurrences=0	skipped=0	peptidoforms=0	targets=0	decoys=0	collisions=0
$ zpx digest big.fasta --cut-after K --format count
records=1	residues=70000	sites=0	occurrences=1
$ zpx digest big.fasta --cut-after K | sed 1,2d | cut -f 6 | wc -c
70001
```

<!-- run: skip needs 4,294,967,296 records, about 13 GB of text; it takes about three minutes on one core, so the page check does not repeat it -->
```console
$ yes '>a' | head -n 4294967296 | zpx digest - --digest trypsin --format count
error: an input holds more than 2^32 - 1 records
  source: "-":4294967297:1
```

### `too many inputs`

Status 1. A command takes at most 64 inputs, counting targets, contaminants, entrapment, and decoy inputs together. Split the job.

### `too many tags`

Status 1. `check` has built-in tags and takes up to 16 distinct `--tag` values in addition. A repeat of one of them is accepted; a 17th distinct value is refused.

### `custom rule residue set is too long`

Status 2. A residue list longer than 26 bytes is refused, before its letters are checked.

### `--max-variable must be 0 to 5`

Status 2. The limit on variable modifications per peptidoform is 0 to 5.

### `entrapment copies must be 1 to 16`

Status 2. `--entrapment-copies` is 1 to 16.

### `rule file is too large`

Status 1. A rule file is read up to 1 MiB, which is 1,048,576 bytes. A larger file is refused before it is parsed.

### `definition file is too large`

Status 1. A definition file has the same 1 MiB limit.

### `input too large`

Status 1. The job reached a limit inside its own data. The checks are:

- one record's key or value longer than 2^32 - 1 bytes, or the sorter's buffer past that size (the sort buffer normally holds 16 MiB, see [Scratch](#scratch-output-and-the-system)): `src/spill.zig`, and `src/space.zig` for one protein's residues or identifier;
- a total past 2^32 - 1: sort keys in one table (`src/spill.zig`), stored proteins, and residues and identifier bytes held by `space` (`src/space.zig`);
- a position past its field: a check offset past 2^48 (`src/check.zig`), a decoy overlap record past 2^40 (`src/overlap.zig`), a peptide tally with no partition bits left (`src/spill.zig`);
- an integer sum or length past its type: residue masses (`src/digest.zig`), and lengths plus buffer room in `src/fasta.zig`, `src/decoy.zig`, `src/rules.zig` (a protein's cleavage sites), and `src/digest.zig`.

A FASTA record of 4 GiB is not a protein. Look for a missing `>` line, since sequence lines after a missing header join the previous record. For the other checks, split the input. No command is shown for the 4 GiB case, since none of the inputs on this page reaches it.

### `an input holds more than 2^32 - 1 records`

Status 1. Record numbers start at 0, so the record numbered 2^32 - 1, the 4,294,967,296th record, is refused (`src/fasta.zig`). Split the input so that no file holds that many records. The block above was run by hand, with 4,294,967,296 header lines on standard input. It stopped at line 4,294,967,297, column 1, and took 161 seconds.

### `a count passed 2^64 - 1`

Status 1. A line counter of one input passed 2^64 - 1 (`src/fasta.zig`). No input reaches it, since the record limit above comes first.

### `a peptide is longer than 65,534 residues`

Status 1. The space stores each peptide's length in 16 bits (`src/space.zig`), and its limit, `MAX_PEPTIDE_LEN`, is one less than the largest 16-bit value, so 65,534 residues is the longest peptide it holds. Bound the length with `--length MIN:MAX`, as the second `space` run above does. `digest` writes the same peptide, 70,000 residues long, without a length limit, as the last run above shows: its peptide column is 70,001 bytes with the newline. With a variable modification it stops at the same limit, since a modification's position is held in 16 bits too (`src/mods.zig`).

## Rule and definition files

A rule file holds one cleavage rule, and a definition file holds a rule and every digestion setting ([Enzyme rules](Enzyme-Rules#rule-files), [Definition files](Definition-Files)). Each is one JSON document of at most 1 MiB. A file that cannot be opened or read is status 1. A file whose contents are wrong is status 2.

```console
$ zpx rules --explain --rule-file missing.json
error: cannot open rule file
  source: "missing.json"
  cause: FileNotFound
$ zpx rules --explain --rule-file .
error: rule file read failed
  source: "."
  cause: IsDir
$ zpx rules --explain --rule-file bad-rule.json
error: invalid rule file
  source: "bad-rule.json":1:100
  field: "kind"
  detail: expected pockets, context, or no_cleavage
$ zpx rules --explain --rule-file dup-rule.json
error: invalid rule file
  source: "dup-rule.json":1:71
  cause: DuplicateField
$ zpx rules --explain --definition missing.json
error: cannot open definition file
  source: "missing.json"
  cause: FileNotFound
$ zpx rules --explain --definition .
error: definition file read failed
  source: "."
  cause: IsDir
$ zpx rules --explain --definition bad-definition.json
error: invalid definition file
  source: "bad-definition.json":1:31
  field: "lenght"
  detail: unknown field
```

<!-- file: bad-rule.json -->
```json
{"schema":"zpx.rule.v1","name":"bad","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","kind":"regex"}
```

<!-- file: dup-rule.json -->
```json
{"schema":"zpx.rule.v1","name":"dup","kind":"pockets","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"KR"}
```

### `cannot open rule file`

Status 1. The path given to `--rule-file` could not be opened. `cause` is the system's reason, such as `FileNotFound` or `AccessDenied`. Check the path and its permissions.

### `rule file read failed`

Status 1. The file opened but could not be read. `cause` names the reason; a directory gives `IsDir`.

### `invalid rule file`

Status 2. The JSON does not parse, which `cause` and the position say, or a field is wrong, which `field` and `detail` say. A key repeated in the same object gives a line and column and `cause: DuplicateField`, and does not name the field. `zpx rules --explain --rule-file FILE` prints the rule as zpx read it.

### `cannot open definition file`

Status 1. The path given to `--definition` could not be opened. `cause` gives the system's reason.

### `definition file read failed`

Status 1. The file opened but could not be read. `cause` names the reason.

### `invalid definition file`

Status 2. Either the field named in `field` is not one zpx reads, and unknown fields are refused, not ignored (a misspelled field is the usual cause), or a known field has a value of the wrong type or range, with its own `detail`, such as `expected a non-negative integer` for `missed` given as text. A key repeated in an object gives a position and `cause: DuplicateField`, with no field name, as for `invalid rule file`. `zpx rules --explain --definition FILE` prints the definition as zpx read it.

## FASTA input

The first problem stops the reader, and the message names its place. `check` is the exception: it logs each problem and reads on ([Checking a database](Checking-a-Database#malformed-records)).

```console
$ zpx digest missing.fasta --digest trypsin
error: cannot open FASTA input
  source: "missing.fasta"
  cause: FileNotFound
$ zpx digest . --digest trypsin
error: FASTA read failed
  source: ".":1:1
  cause: IsDir
$ zpx digest commented.fasta --digest trypsin --format count
error: sequence before FASTA header
  source: "commented.fasta":1:1
$ printf '>\nAK\n' > empty-identifier.fasta
$ zpx digest empty-identifier.fasta --digest trypsin --format count
error: empty FASTA identifier
  source: "empty-identifier.fasta":1:2
$ printf '>bad\177\nA\n' > bad-identifier.fasta
$ zpx digest bad-identifier.fasta --digest trypsin --format count
error: invalid FASTA identifier byte
  source: "bad-identifier.fasta":1:5
  byte: 0x7f
$ printf '>P1\tbad\001\nAK\n' > bad-description.fasta
$ zpx digest bad-description.fasta --digest trypsin --format count
error: invalid FASTA description byte
  source: "bad-description.fasta":1:8
  byte: 0x01
$ zpx digest two-records.fasta --digest trypsin > out.tsv; echo $?
error: invalid FASTA sequence byte
  source: "two-records.fasta":4:3
  byte: 0x2a
1
$ sed 1d out.tsv | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          0      4    0       MSGK
0       P1          4      15   0       LDECRPAEYVK
0       P1          15     21   0       QTMNLR
0       P1          21     26   0       GWSFK
0       P1          26     31   0       ADLTR
$ zpx decoy example-tagged.fasta > /dev/null; echo $?
error: input record already carries a decoy tag: "rev_"
  source: "example-tagged.fasta"
  record: 1
1
$ printf '>P1\nAK\n' | zpx digest - --digest trypsin --format count
records=1	residues=2	sites=0	occurrences=1
$ gzip -c example.fasta > example.fasta.gz
$ zpx digest example.fasta.gz --digest trypsin --format count
error: sequence before FASTA header
  source: "example.fasta.gz":1:1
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
AK*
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

### `cannot open FASTA input`

Status 1. The FASTA path could not be opened. `cause` is the system's reason. Check the path.

### `FASTA read failed`

Status 1. The input opened but could not be read. `cause` names the reason; a directory gives `IsDir`.

### `sequence before FASTA header`

Status 1. Text came before the first `>` line. Blank lines and lines of spaces before the header are skipped, but any other text is not. `check` logs this problem in its report instead of stopping. A gzip-compressed file starts with bytes that are not `>`, so it gives this message at 1:1; decompress it into the pipe, as the transcript shows.

### `empty FASTA identifier`

Status 1. Nothing but spaces and tabs follows the `>`. A word after the `>` is the identifier, so `> desc` is valid.

### `invalid FASTA identifier byte`

Status 1. The identifier, the first word after the `>` and any spaces or tabs before it, holds a control byte (0x00 to 0x1f) or DEL (0x7f). The `byte` line gives its value in hex.

### `invalid FASTA description byte`

Status 1. The description, the text after the identifier, holds a control byte (0x00 to 0x1f) other than tab, or DEL (0x7f). A tab is allowed there.

### `invalid FASTA sequence byte`

Status 1. A sequence line holds a byte that is not a letter, such as `*`, or a space between two letters. Spaces and tabs at the start and end of a line are skipped. The rows of the records before the bad one are written. The bad record's rows are not, and the reader stops there, as the run above shows.

### `input record already carries a decoy tag`

Status 1. `decoy` refuses a record from a target-side input whose identifier already carries a decoy tag: the `--tag` prefix (`rev_` by default), or one of the common tags `check` knows ([Decoy tags](Checking-a-Database#decoy-tags)). The quoted value is the tag the record carries. Pass `--tagged pass` to carry tagged records through without making decoys of them, or remove them from the input. `record` is the zero-based number of the record.

### `an input changed between the check's two reads`

Status 1. `check` reads each input a second time to confirm it, and refuses an input whose bytes differ between the two reads (`src/check.zig`). Do not write to an input while `check` runs. No command is shown: the message needs an input that another process changes during the check, and this page cannot produce that.

## Scratch, output, and the system

Scratch is a directory for sorted data that does not fit the 16 MiB sort buffer. A sort whose data fits the buffer never opens scratch, so whether a command opens it depends on the size of its sorted data, not on the size of the input. It is created under `$TMPDIR`, else `/var/tmp` ([Memory and disk](Memory-and-Disk#where-scratch-goes)). `space`, `check`, and `decoy` take `--in-memory`, which keeps that data in memory instead.

```console
$ TMPDIR=missing-dir zpx space many.fasta --digest trypsin --format count
error: scratch directory failed
  source: "missing-dir"
  cause: FileNotFound
$ TMPDIR=/ zpx space many.fasta --digest trypsin --format count
error: scratch directory failed
  source: "/"
  cause: AccessDenied
$ zpx decoy example.fasta --report missing-dir/report.json > /dev/null; echo $?
error: cannot write report
  source: "missing-dir/report.json"
  cause: FileNotFound
1
$ zpx digest example.fasta --digest trypsin --format count > /dev/full; echo $?
error: output write failed
1
```

### `scratch directory failed`

Status 1. The scratch directory could not be created under `TMPDIR`, or a write to it failed. `source` names the parent directory, or the new directory once it exists, and `cause` is the system's reason: `FileNotFound` or `AccessDenied` for a parent that is missing or not writable, or the write's own error. Point `TMPDIR` at an existing writable directory with room, or add `--in-memory` where the machine has the memory.

### `cannot write report`

Status 1. `decoy --report PATH` could not create the report. The FASTA output is written before the report, so standard output already holds the decoy records when this message appears. Give a path in a writable directory.

### `output write failed`

Status 1. Writing standard output failed, for example on a full disk, so the output is partial. A reader that closed the pipe is different: that gives status 141 with no message ([Exit status](#exit-status)).

### `invalid tabular output field`

Status 1. A field of a tab-separated row holds a control byte (0x00 to 0x1f) or DEL (0x7f). The FASTA reader refuses those bytes in identifiers, so an input is not expected to produce this, and no command is shown for it. If it appears, report the command and the input.

### `out of memory`

Status 1. The system refused memory zpx asked for. A job's memory is set by constants, except that it grows with the longest protein, and in `space` with a peptide mass that occurs very often ([Memory and disk](Memory-and-Disk)); `--in-memory` adds the sorted data. Free memory, or leave out `--in-memory`. No command is shown.

### A scratch directory was left behind

A job stopped by SIGKILL (`kill -9`), SIGTERM, or SIGINT cannot remove its scratch directory, since zpx installs no signal handler. The directory is named `zpx-` followed by 16 hexadecimal digits, under `TMPDIR` or `/var/tmp`, and holds `run-N` files. A `space` run stopped by a signal during a spill leaves one behind. No command is shown, because the stop has to land during the spill; the check was made by hand with a 14 MB input held open on a pipe. `pgrep -x zpx` prints the process IDs of running zpx jobs, and prints nothing when none runs. Once it prints nothing, such a directory holds only scratch: its `run-N` files and the directory can be deleted.

## Internal

### `internal error: the build differs from its plan`

Status 1. `space` checks its own plan against the data it builds (`src/space.zig`, in many places), and this message means a check failed. No input is known to reach it, so no command is shown. Report the command, the input, and the build.

### `internal error: a call out of order`

Status 1. A library caller called a job's parts out of order, such as adding proteins to a search space after planning it, or making entrapment proteins before their pass began. The command line calls them in order, so no command is shown.
