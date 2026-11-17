# Limits

The hard bounds on what zpx accepts. Each is checked, and passing one is a named error, never a silent truncation.

## Inputs

| What                                  | Limit                       |
| ------------------------------------- | --------------------------- |
| Input files in one job, all roles     | 64                          |
| Inputs read from standard input (`-`) | 1                           |
| Database size                         | unlimited                   |
| Records, residues, and counts         | up to 2^64 - 1              |
| Sequence alphabet                     | letters A to Z, either case |
| Peptide length in `space`             | 65,534 residues             |
| Rule file, definition file            | 1 MiB                       |

- Standard input cannot be read twice, so `decoy --order targets-first` and `decoy --entrapment-copies` need paths. `check` and `space` copy standard input to scratch first and accept it.
- A byte-order mark at the very start of an input is skipped.
- Lowercase residues are read as uppercase. Every letter is literal: B, J, X, and Z are not expanded into the residues they stand for.

## Settings

| Setting                             | Range                          |
| ----------------------------------- | ------------------------------ |
| `--max-variable`                    | 0 to 5                         |
| a variable modification's cap, `^N` | 1 to 5                         |
| `--entrapment-copies`               | 1 to 16                        |
| `--tag` in `check`, extra prefixes  | up to 16                       |
| `--length MIN:MAX`                  | MIN at least 1                 |
| `--tolerance` in `mods --mass`      | daltons, default 0.01          |
| `--combinations` in `mods --mass`   | 1 or 2                         |
| Malformed records listed by `check` | the first 100; all are counted |

## Formats

| Format                  | Read                       | Written |
| ----------------------- | -------------------------- | ------- |
| Protein FASTA           | yes, plain text            | yes     |
| Compressed FASTA (gzip) | no: decompress into a pipe | no      |
| `zpx.definition`        | v2, and v1                 |         |
| `zpx.rule`              | v1                         |         |
| `zpx.check-report`      |                            | v3      |
| `zpx.decoy-report`      |                            | v3      |
| TSV tables              |                            | yes     |

```bash
gzip -dc human.fasta.gz | zpx digest - --digest trypsin --format count
```

## What zpx does not do

zpx ends at the neutral peptide and its mass. It does not read spectra, compute charge states, m/z, or fragment ions, build a fragment index, score matches, estimate false discovery rates, infer proteins, or quantify. Those belong to the search engine.

It does not yet map a list of peptides back to their proteins; the search space already gives each peptide's proteins. And it runs on x86-64 Linux only.
