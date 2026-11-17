# Recipes

Command lines for common jobs. `example.fasta` is the protein of [Getting started](Getting-Started); the other file names stand for your own.

```mermaid
flowchart LR
    F[database.fasta] --> C[zpx check<br/>refuse a broken file]
    C --> D[zpx decoy<br/>add contaminants and decoys]
    D --> A[zpx check --definition<br/>audit the decoys]
    A --> E[your search engine]
    F --> S[zpx space<br/>or hand the engine<br/>the search space itself]
    S --> E
```

<p align="center"><sub><b>Figure 1.</b> How the recipes fit together when a database is prepared for a search.</sub></p>

[Size a digest](#size-a-digest-before-writing-it) | [Distinct peptides](#count-distinct-peptides) | [A search database](#make-a-search-database-with-contaminants) | [Audit a database](#audit-a-target-decoy-database-you-were-given) | [Gate a pipeline](#gate-a-pipeline-on-a-clean-database) | [Compare rules](#see-what-changing-the-rule-changes) | [Entrapment](#add-entrapment-proteins)

## Size a digest before writing it

`--format count` builds no peptide text.

```bash
zpx digest example.fasta --digest trypsin --missed 2 --length 7:30 --mass 800:2500 --format count
```

```text
records=1  residues=31  sites=4  occurrences=7  skipped=0
```

## Count distinct peptides

zpx writes every occurrence; `sort -u` makes them distinct. A table starts with two lines that are no rows, the set definition and the column header, so `tail -n +3` gives the rows.

```bash
zpx digest example.fasta --digest trypsin --missed 2 | tail -n +3 | cut -f6 | sort -u | wc -l
```

For distinct peptidoforms across a whole database with their proteins, use [`zpx space`](Search-Space), which does this in fixed memory.

## Make a search database with contaminants

Targets and contaminants, each followed by its decoy, with the decoys' cleavage residues put back on the enzyme's side:

```bash
zpx decoy human.fasta --contaminants contaminants.fasta \
    --method reverse-switch --digest trypsin > search.fasta
```

Add `--report report.json --overlap peptides.json` to record how the decoy peptides compare with the targets ([Decoys](Decoys#the-report)).

## Audit a target-decoy database you were given

How many records, are any malformed or duplicated, which decoy tag does it use, and do the decoys look like the targets?

```bash
zpx check search.fasta --definition peptides.json --decoy-tag rev_ > report.json
jq '.valid, .duplicates, .decoy_tags, .peptides' report.json
```

Look at `collisions_exact` (target peptides that are also decoys) and `length_distance` (0 means the decoys' lengths match the targets') in the peptide section.

## Gate a pipeline on a clean database

`check` exits 0 only when no record is malformed, so it can stop a pipeline before the search:

```bash
zpx check database.fasta > report.json || { echo "database has problems, see report.json"; exit 1; }
```

To also refuse duplicate identifiers:

```bash
test "$(jq '.duplicates.identifiers' report.json)" -eq 0
```

## See what changing the rule changes

Before switching a search from one trypsin to another, count the bonds that will move:

```bash
zpx rules --compare trypsin trypsin-no-proline human.fasta --format count
```

Drop `--format count` to list each bond with its context.

## Add entrapment proteins

One shuffled entrapment protein per target, with the same cleavage sites and composition, each with its decoy:

```bash
zpx decoy human.fasta --method reverse-switch --digest trypsin --entrapment-copies 1 > search.fasta
```

## More one-liners

```bash
# A compressed database: decompress into a pipe.
gzip -dc human.fasta.gz | zpx digest - --digest trypsin --format count

# The targets of a search space between 700 and 800 Da; the table is ordered by mass.
zpx space example.fasta --definition peptides.json | awk -F'\t' '$2 == "target" && $4 >= 700 && $4 <= 800'

# The Unimod records that explain a mass shift.
zpx mods --mass 79.966

# Peptides per protein.
zpx digest example.fasta --digest trypsin --missed 1 | tail -n +3 | cut -f2 | sort | uniq -c

# The longest peptides.
zpx digest example.fasta --digest trypsin | tail -n +3 | awk -F'\t' '{ print $4 - $3 "\t" $6 }' | sort -rn | head

# Peptides that hold a cysteine.
zpx digest example.fasta --digest trypsin | awk -F'\t' 'NR <= 2 || $6 ~ /C/'

# Two digests of one database: are they byte for byte the same?
cmp <(zpx digest a.fasta --definition peptides.json) <(zpx digest b.fasta --definition peptides.json)
```
