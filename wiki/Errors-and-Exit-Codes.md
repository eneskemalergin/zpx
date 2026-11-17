# Errors and exit codes

A job either finishes or says why it did not. The first error stops the job and sets the exit status, and a failed job is never reported as a success.

```mermaid
flowchart TD
    S[a zpx command] --> U{are the options valid}
    U -->|no| E2[exit 2<br/>usage error]
    U -->|yes| R{did the job finish}
    R -->|no, and the reader<br/>closed the output| E141[exit 141]
    R -->|no, for any other reason| E1[exit 1<br/>with a diagnostic]
    R -->|yes| C{is it check, and is<br/>a record malformed}
    C -->|yes| E3[exit 3<br/>report complete]
    C -->|no| E0[exit 0]
```

<p align="center"><sub><b>Figure 1.</b> How the exit status is decided.</sub></p>

[Exit status](#exit-status) | [Reading a message](#reading-a-message) | [Errors in a database](#errors-in-a-database) | [Errors in settings](#errors-in-settings) | [Scratch and disk](#scratch-and-disk)

## Exit status

| Status | Meaning                                          |
| ------ | ------------------------------------------------ |
| 0      | success                                          |
| 1      | the job failed                                   |
| 2      | usage error                                      |
| 3      | `check` only: complete report, malformed records |
| 141    | the reader of the output closed it early         |

- Status 1 covers bad input, an unreadable file, and a full disk. Status 2 covers an unknown option, a missing value, and a bad setting.
- Status 141 is what a shell reports for a program stopped by a closed pipe, as in `zpx digest ... | head`. zpx prints nothing, since stopping was the reader's choice.
- Status 3 means the report is good to read and the database is not good to search ([Checking a database](Checking-a-Database)).

> [!NOTE]
> Output from a failed command may be partial and must be discarded. zpx writes as it reads, so the rows written before an error are real rows, but the file is not the whole answer. Check the exit status before using the output.

## Reading a message

Diagnostics go to standard error. The first line says what went wrong; indented lines say where, when there is a place to name.

```text
error: invalid definition file
  source: "bad.json"
  field: "lenght"
  detail: unknown field
```

## Errors in a database

Every command but `check` stops at the first malformed record. `check` logs each one and reads on, so run it first on a file you do not trust: it reports every problem, with line and column, in one pass ([Checking a database](Checking-a-Database#malformed-records)).

### `sequence before FASTA header`

```text
error: sequence before FASTA header
  source: "messy.fasta":1:1
```

The file has text before its first `>` line: a line of spaces, a comment, or the wrong file altogether. If `head -c 200 FILE` shows unreadable bytes, the file is compressed; zpx reads plain text, so decompress into a pipe: `gzip -dc db.fasta.gz | zpx digest - ...`.

### `cannot open FASTA input`

```text
error: cannot open FASTA input
  source: "missing.fasta"
  cause: FileNotFound
```

The `cause` line is the system's reason. Check the path and its permissions.

### `input record already carries the decoy tag`

`zpx decoy` was given a database that already has decoys, and refuses to make decoys of decoys. Pass the original target database, or add `--tagged pass` to carry the existing decoys through unchanged.

## Errors in settings

### `unknown digest profile`

```text
error: unknown digest profile: "Trypsin"
```

Profile names are lowercase and case-sensitive. `zpx rules --list` shows every name.

### `missing rule`

`digest`, `space`, and the decoy methods that place cleavage residues need a rule: `--digest NAME`, `--cut-after`, `--cut-before`, `--rule-file`, or a `--definition` file.

### `unknown modification`

```text
error: unknown modification: "[Nope]@K"
  detail: names no Unimod record
```

The term is not a Unimod name. Find the right one with `zpx mods --list | grep -i phospho`, or give a formula or a mass instead: `'[Formula:HO3P]@S,T,Y'` or `'[+79.966331]@S,T,Y'`. If the shell itself complains, quote the modification: brackets, `>`, and `^` mean something to a shell.

### `invalid definition file`

The message names the field. Unknown fields are refused, not ignored, so the usual cause is a misspelled field or a repeated key. `zpx rules --explain --definition FILE` prints the file as zpx understood it.

## Scratch and disk

`space`, `check`, and `decoy` with entrapment or an overlap report sort on scratch disk, under `$TMPDIR` or `/var/tmp` ([Memory and disk](Memory-and-Disk#where-scratch-goes)).

### The job fails while writing scratch

When the scratch disk fills, or its parent directory is missing or not writable, the job stops with status 1 and removes what it wrote. Point `TMPDIR` at a disk with room, or add `--in-memory` if the machine has the memory.

### A scratch directory was left behind

A job that is killed, by `kill -9`, a batch system's time limit, or a power loss, cannot clean up. Any directory under `$TMPDIR` or `/var/tmp` named `zpx-` and 16 hexadecimal digits, which no running zpx owns, is safe to delete.

### It is slow

Scratch is read and written at disk speed. Set `TMPDIR` to a fast local disk, not a network mount.
