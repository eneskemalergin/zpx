# Limits

What zpx cannot hold. Each bound comes from the size of a number that stores the value, or from the space file, and the lists below say which. Passing one is an error, and a setting outside its range is refused, never clamped. Malformed input is the one place `check` differs: it logs each problem and reads on ([Checking a database](Checking-a-Database#malformed-records)). Two lists in the `check` report are capped, and say so only in their counts: the first 100 problems, and the first 20 examples of each kind of duplicate.

## Inputs

| What                                   | Limit                       |
| -------------------------------------- | --------------------------- |
| Input files in one job, all roles      | 65,535                      |
| Inputs read from standard input (`-`)  | 1                           |
| Records in one input                   | 2^32 - 1                    |
| Residues in one protein                | 2^32 - 1                    |
| Records kept by one `space` job        | 2^32 - 1                    |
| Peptides or repeats, `space` file v3   | 2^32 - 1 each               |
| Forms of one peptide in a `space` file | 2^32 - 1                    |
| Records in one peptide section         | 2^40                        |
| Bytes in one input to `check`          | 2^48                        |
| Mass of one protein, with water        | 2^64 - 1 nanodaltons        |
| Counts in a count line                 | 2^64 - 1                    |
| Sequence alphabet                      | letters A to Z, either case |
| Peptide length in `space`, or modified | 65,534 residues             |

- A record names its input in 16 bits, so a job takes 65,535 inputs. `zpx space` counts the peptides of each of them ([Search space](Search-Space#what-each-input-holds)).
- A record past the 2^32 - 1 of one input stops the job with `limit.records`.
- `space` and peptidoforms leave out a peptide longer than 65,534 residues, as if `--length` ended there when its maximum is open; a `--length` maximum above 65,534 is refused as [`settings.length`](Errors-and-Exit-Codes#settingslength). Plain `digest`, `check`, and `decoy` have no such limit.
- A `space` job counts the records it keeps: those `--ambiguity reject` leaves out do not count.
- A `space --format mzpithos` file holds one row per distinct peptide and one repeat per occurrence after a peptide's first. A space past 4,294,967,295 residues or span occurrences is written as version 4, whose peptide and repeat references are 64 bits, so only version 3 has the limit on peptides and repeats; passing it, or the limit on forms of one peptide, stops the job with `limit.space-size` before the file replaces `--output`.
- `space --in-memory` holds its proteins in memory with 32-bit offsets; past 4 GiB of residues or of identifiers it keeps them in memory the way it would spool them to scratch, so no limit applies.
- A peptide section is what `decoy --overlap` and `check --definition` count; its records include the decoys and entrapment proteins `decoy` writes.
- The mass of one protein, its residues and one water, summed when a job needs masses, ends near 1.8 × 10^10 Da: one record of 90 million W passes `digest --mass`, and one of 100 million fails with `input.protein-mass`. `space` always sums masses.
- Spaces and tabs at either end of a sequence line, and a carriage return before its line feed, are dropped. A `*` is a [stop codon](Digestion#stop-codons). Any other byte in a sequence line that is not a letter fails the job, except in `check`, which logs it, drops it, and reads on ([Checking a database](Checking-a-Database#malformed-records)).
- Standard input and named pipes, such as `<(zcat db.fa.gz)`, cannot be read twice, so `check`, `decoy --order targets-first`, and `decoy --entrapment-copies` copy them to scratch first and read the copy. `space` reads each input once.
- A byte-order mark at the very start of an input is skipped. The byte 0x01, which stands between the merged headers of an NCBI nr record, is kept in the description.
- Lowercase residues are read as uppercase. Every letter is literal: B, J, X, and Z are not expanded into the residues they stand for.

## Settings

| Setting                               | Range                          |
| ------------------------------------- | ------------------------------ |
| `--max-variable`                      | 0 to 12                        |
| a variable modification's cap, `^N`   | 1 to 12                        |
| variable modifications declared       | 32                             |
| fixed modifications                   | one per residue or terminus    |
| positions in one declaration          | 114, each once                 |
| a mass in daltons                     | up to 9,223,372,036.854775807  |
| `--entrapment-copies`                 | 1 to 255                       |
| `--tag` in `check`, extra prefixes    | up to 49                       |
| `--seed`, `--missed`                  | 0 to 2^64 - 1                  |
| `--length MIN:MAX`                    | MIN at least 1, MAX 2^64 - 1   |
| `--tolerance` in `mods --mass`        | daltons, default 0.01          |
| `--combinations` in `mods --mass`     | 1 or 2                         |
| Problems listed by `check`            | the first 100; all are counted |
| Duplicate examples listed by `check`  | 20 of each kind, sorted        |
| Entrapment draws for one piece        | 20                             |

- A peptidoform keeps its modifications with it, in 16 places of fixed size: 12 for variable ones, and 4 for fixed ones at the ends of the peptide. More places would slow every search. The number of forms grows faster than the places: a peptide with 20 serines and up to 12 phosphates has 910,596.
- A modification is one bit of a 32-bit word, so 32 variable ones can be declared. The declarations of one job share 4 KiB of text.
- A mass change lies within 288,230,376 Da of zero, so the 16 of one peptidoform cannot overflow its mass.
- A copy number of `--entrapment-copies` is 8 bits.
- An entrapment piece still equal to a target-side piece after 20 draws keeps the target's residues; the report counts it as `pieces_kept` ([Decoys](Decoys#entrapment)).
- `check` keeps one bit of a 64-bit word for each tag it looks for, 15 of them its own, which leaves 49. A `--tag` that repeats one adds nothing and is always accepted.
- A tag may not hold a space, a tab, or a control byte.
- A rule file's name has no ASCII whitespace or control byte, and may not be a catalog profile's name or `custom`. Rule and definition files may be of any size, and a rule may have any number of patterns and positions.

## Formats

| Format                  | Read                       | Written |
| ----------------------- | -------------------------- | ------- |
| Protein FASTA           | yes, plain text            | yes     |
| Compressed FASTA (gzip) | no: decompress into a pipe | no      |
| `zpx.definition`        | v3, v2                     | v3      |
| `zpx.rule`              | v1                         | v1      |
| `zpx.check-report`      |                            | v4      |
| `zpx.decoy-report`      |                            | v4      |
| TSV tables              |                            | yes     |

- A `zpx.definition.v1` file is refused, with a message to write v3.
- zpx writes the definition above the `digest` and `space` tables, and in both reports when the job was given one (`null` otherwise); a rule that is not in the catalog goes into it as a `zpx.rule.v1` object ([Definition files](Definition-Files#the-tables-record-their-definition)). The `rules` and `mods` listings carry no definition.

zpx does not detect compression: a gzip file fails as text before the first header, so decompress it into a pipe.

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

```console
$ gzip -k example.fasta
$ zpx digest example.fasta.gz --digest trypsin --format count
zpx: example.fasta.gz:1:1: input error: sequence before the first header [input.sequence-before-header]
$ gzip -dc example.fasta.gz | zpx digest - --digest trypsin --format count
records=1	residues=31	sites=4	occurrences=5
```

## What zpx does not do

zpx ends at the neutral peptide and its mass. It does not read spectra, compute charge states, m/z, or fragment ions, build a fragment index, score matches, estimate false discovery rates, infer proteins, or quantify. Those belong to the search engine.

It does not yet map a list of peptides back to their proteins: the search space table gives how many proteins hold each peptide, and the first of them; only its file holds the whole list. It is tested on x86-64 Linux only.
