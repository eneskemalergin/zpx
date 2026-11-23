# Recipes

Command lines for common jobs, each run here on small files so you can see what it prints; put your own database where these use `example.fasta` or `two.fasta`. `search.fasta` is made by one recipe and audited by the next. The inputs:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

<!-- file: contaminants.fasta -->
```text
>CON1 a contaminant
GGASKLLAPRAGGVK
```

<!-- file: two.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>P2 a second protein
AGGKQTMNLRAPCK
```

<!-- file: peptides.json -->
```json
{"schema": "zpx.definition.v3", "rule": "trypsin", "missed": 1, "length": {"min": 5, "max": 30},
 "fixed": ["[Carbamidomethyl]@C"], "variable": ["[Oxidation]@M"], "max_variable": 1}
```

```mermaid
flowchart TD
    F[database.fasta] --> C{zpx check<br/>exit status}
    C -->|3: malformed| X[fix the file<br/>or ask for another]
    C -->|0| D[zpx decoy<br/>contaminants and decoys]
    C -->|0| S[zpx space<br/>the search space itself]
    D --> A[zpx check --definition<br/>--decoy-tag rev_<br/>audit the decoys]
    A --> E[your search engine]
    S --> E
```

<p align="center"><sub><b>Figure 1.</b> How the recipes fit together when a database is prepared for a search. <code>check</code> never changes the file; its exit status says whether to go on.</sub></p>

[Size a digest](#size-a-digest-before-writing-it) | [Distinct peptides](#count-distinct-peptides) | [A search database](#make-a-search-database-with-contaminants) | [Audit a database](#audit-a-target-decoy-database-you-were-given) | [Gate a pipeline](#gate-a-pipeline-on-a-clean-database) | [Compare rules](#see-what-changing-the-rule-changes) | [Entrapment](#add-entrapment-proteins)

## Size a digest before writing it

`--format count` counts the peptides without writing any of them:

```console
$ zpx digest example.fasta --digest trypsin --missed 2 --length 7:30 --mass 800:2500 --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=7
skipped=0
```

## Count distinct peptides

zpx writes every occurrence, so a peptide held by two proteins comes twice; `sort -u` makes them distinct across the whole database. A table with rows starts with two lines that are not rows, the set definition and the column header, so `tail -n +3` gives the rows. `QTMNLR` is in both proteins of `two.fasta`:

```console
$ zpx digest two.fasta --digest trypsin | tail -n +3 | wc -l
8
$ zpx digest two.fasta --digest trypsin | tail -n +3 | cut -f 6 | sort -u | wc -l
7
```

For the distinct peptidoforms of a database, each with how many proteins hold it and the first of them, use [`zpx space`](Search-Space) with `--decoys none`, or keep its `target` rows.

## Make a search database with contaminants

Targets and contaminants, each followed by its decoy. `reverse-switch` reverses each protein, then moves each K and R one place toward the start, back to the side of the bond trypsin cuts on (one already first in the reversed protein stays), so the decoy's internal peptides end in K or R as the targets' do:

```console
$ zpx decoy example.fasta --contaminants contaminants.fasta --method reverse-switch --digest trypsin > search.fasta
$ cat search.fasta
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 example protein
RTLDKAFSWRGLNMTKQVYEARPCEDKLGSM
>CON1 a contaminant
GGASKLLAPRAGGVK
>rev_CON1 a contaminant
KVGGRAPALKLSAGG
```

Add `--report report.json --overlap peptides.json` to record how the decoy peptides compare with the targets ([Decoys](Decoys#the-report)).

## Audit a target-decoy database you were given

How many records, are any malformed or duplicated, which decoy tag does it use, and do the decoys look like the targets? `--decoy-tag` puts the records whose identifier starts with the tag on the decoy side of the peptide section; without it, every record of the file counts as a target and the section sees no decoys:

```console
$ zpx check search.fasta --definition peptides.json --decoy-tag rev_ > report.json
$ jq -c '.roles.target, .roles.contaminant, .valid, .duplicates.identifiers, .decoy_tags' report.json
{"records":4,"residues":92}
{"records":0,"residues":0}
true
0
[{"tag":"rev_","position":"prefix","records":2}]
$ jq -c '.peptides | {collisions_exact, distinct_ratio, length_distance}' report.json
{"collisions_exact":0,"distinct_ratio":1.000000,"length_distance":0.153846}
```

The role counts follow the role each file was given, so all four records of `search.fasta` count as targets, its decoys and its contaminant included: `--decoy-tag` changes the peptide section, not the role counts, and `--contaminants` and `--decoy-input` give a file another role. `collisions_exact` counts target-side peptides (those of targets, contaminants, and entrapment proteins) that are also decoy peptides. `length_distance` is 0 when the decoys' peptide lengths are distributed exactly as the targets', and 1 when they never meet; two short proteins give 0.15 here ([Output reference](Output-Reference#the-peptide-section)).

## Gate a pipeline on a clean database

`check` exits 0 when it found no problem, 3 when it found one (a malformed record, or text before the first header), and 1 or 2 when it could not run at all, so test the status itself:

```console
$ zpx check example.fasta > report.json; status=$?
$ case $status in 0) echo clean ;; 3) echo "malformed records, see report.json" ;; *) echo "check failed" ;; esac
clean
```

To also refuse duplicate identifiers:

```console
$ test "$(jq '.duplicates.identifiers' report.json)" -eq 0 && echo "no duplicate identifiers"
no duplicate identifiers
```

## See what changing the rule changes

Before switching a search from one trypsin to another, count the bonds the two rules treat differently: `first_only` counts bonds only the first rule cuts, and `second_only` those only the second cuts.

```console
$ zpx rules --compare trypsin trypsin-no-proline example.fasta --format count | tr '\t' '\n'
records=1
residues=31
first_sites=4
second_sites=5
first_only=0
second_only=1
```

Without `--format count`, each such bond is listed with up to four residues of context on each side:

```console
$ zpx rules --compare trypsin trypsin-no-proline example.fasta
record	identifier	bond	cut_by	context
0	P1	9	trypsin-no-proline	DECR|PAEY
```

A bond is not a peptide, and how many peptides one extra cut changes depends on the other settings. On `example.fasta`, this one bond adds one peptide at `--missed 0`, two at `--missed 1`, removes one with `--length 7:`, which leaves both halves too short, and at `--missed 1 --length 7:` leaves the count at 5 while two of the five peptides change. [Enzyme rules](Enzyme-Rules#compare-two-rules) compares the trypsins.

## Add entrapment proteins

Entrapment proteins are shuffled copies of the targets that the sample does not hold, used to check an engine's error estimate ([Decoys](Decoys#entrapment)). One per target, with the same cleavage sites and composition, each with its decoy:

```console
$ zpx decoy example.fasta --method reverse-switch --digest trypsin --entrapment-copies 1
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 example protein
RTLDKAFSWRGLNMTKQVYEARPCEDKLGSM
>entrap_1_P1 example protein
MSGKYLADRPEVECKQLMNTRGWFSKLATDR
>rev_entrap_1_P1 example protein
RDTAKLSFWRGTNMLKQCEVERPDALKYGSM
```

## More one-liners

A compressed database: zpx reads plain text, so decompress into a pipe.

```console
$ gzip -k example.fasta
$ gzip -dc example.fasta.gz | zpx digest - --digest trypsin --format count | tr '\t' '\n'
records=1
residues=31
sites=4
occurrences=5
```

The targets of a search space between 700 and 800 Da:

```console
$ zpx space example.fasta --definition peptides.json | awk -F'\t' '$2 == "target" && $4 >= 700 && $4 <= 800 { print $3, $4 }'
QTMNLR 761.385408166
QTM[Oxidation]NLR 777.380322785
```

The Unimod records within 0.01 Da of a mass shift, closest first (`--tolerance` sets the window):

```console
$ zpx mods --mass 79.966 | head -n 3
error	delta	accessions	names
0.000330887	79.966330887	21	Phospho
-0.009184969	79.956815031	40	Sulfo
```

Peptides per protein:

```console
$ zpx digest two.fasta --digest trypsin --missed 1 | tail -n +3 | cut -f 2 | sort | uniq -c
      9 P1
      5 P2
```

The longest peptides:

```console
$ zpx digest example.fasta --digest trypsin | tail -n +3 | awk -F'\t' '{ print $4 - $3, $6 }' | sort -rn | head -n 2
11 LDECRPAEYVK
6 QTMNLR
```

Peptides that hold a cysteine, with the definition line and the header:

```console
$ zpx digest example.fasta --digest trypsin | awk -F'\t' 'NR <= 2 || $6 ~ /C/' | cut -c 1-60
#{"schema":"zpx.definition.v3","rule":"trypsin","specificity
record	identifier	start	end	missed	peptide
0	P1	4	15	0	LDECRPAEYVK
```

Two digests: are they byte for byte the same? Write each to a file, so a digest that fails stops the comparison instead of leaving two empty streams that compare equal. A copy of the database gives the same bytes:

```console
$ cp example.fasta copy.fasta
$ zpx digest example.fasta --definition peptides.json --format forms > a.tsv && \
    zpx digest copy.fasta --definition peptides.json --format forms > b.tsv && cmp a.tsv b.tsv && echo same
same
```

The definition holds a variable modification, so it needs `--format forms` or `count`: the default `tsv` refuses it. Two different settings differ first in the definition line; a diff of its fields shows which setting changed:

```console
$ zpx digest example.fasta --digest trypsin > m0.tsv && zpx digest example.fasta --digest trypsin --missed 1 > m1.tsv
$ cmp -s m0.tsv m1.tsv || echo differ
differ
$ diff <(head -n 1 m0.tsv | tr ',' '\n') <(head -n 1 m1.tsv | tr ',' '\n')
4c4
< "missed":0
---
> "missed":1
```
