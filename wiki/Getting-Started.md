# Getting started

Six short steps on one small protein. Each shows the command and exactly what it prints, so you can check your build against this page.

Save this as `example.fasta`:

<!-- file: example.fasta -->
```text
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
```

## 1. Check the database

`check` reads the file to the end and writes a JSON report: how many records and residues, each letter's count, malformed records, duplicates, and decoy tags. Its exit status is the verdict, 0 when it found no problem:

```console
$ zpx check example.fasta > report.json; echo $?
0
$ tail -n 2 report.json
  "valid": true
}
```

A file with a malformed record, here a digit in a sequence, still gets its whole report, and exits 3:

```console
$ printf '>P2 broken\nMSG1KLDECR\n' > broken.fasta
$ zpx check broken.fasta > broken.json; echo $?
3
$ tail -n 2 broken.json
  "valid": false
}
```

[Checking a database](Checking-a-Database) explains what the report holds and what counts as malformed.

## 2. See what a rule does

```console
$ zpx rules --explain trypsin | head -n 2
profile: trypsin
summary: after KR; block P; allow WKP and MRP
```

The rest of the explanation lists the exact rule and the sources it was checked against. zpx's `trypsin` cuts after K or R, not before P, except in WKP and MRP. Other tools mean slightly different things by "trypsin", and [Enzyme rules](Enzyme-Rules) shows where.

## 3. Digest

zpx writes tab-separated rows under one line that starts with `#`: the definition of the peptide set, every setting written out, so the table says how it was made ([Definition files](Definition-Files#every-table-records-its-definition)). Its start:

```console
$ zpx digest example.fasta --digest trypsin | head -n 1 | cut -c 1-60
#{"schema":"zpx.definition.v3","rule":"trypsin","specificity
```

Here `sed 1d` leaves that line out and `column` lines the columns up:

```console
$ zpx digest example.fasta --digest trypsin | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptide
0       P1          0      4    0       MSGK
0       P1          4      15   0       LDECRPAEYVK
0       P1          15     21   0       QTMNLR
0       P1          21     26   0       GWSFK
0       P1          26     31   0       ADLTR
```

Five peptides, each with where it sits in its protein: `start` is the first residue, counted from 0, and `end` is one past the last. Notice `LDECRPAEYVK`: the R before P was not cut. [Digestion](Digestion) covers missed cleavages, length limits, and specificity.

## 4. Add modifications

```console
$ zpx digest example.fasta --digest trypsin --fixed '[Carbamidomethyl]@C' \
    --variable '[Oxidation]@M' --max-variable 1 --format forms | sed 1d | column -t -s $'\t'
record  identifier  start  end  missed  peptidoform                   mass
0       P1          0      4    0       MSGK                          421.199504899
0       P1          0      4    0       M[Oxidation]SGK               437.194419518
0       P1          4      15   0       LDEC[Carbamidomethyl]RPAEYVK  1378.655100626
0       P1          15     21   0       QTMNLR                        761.385408166
0       P1          15     21   0       QTM[Oxidation]NLR             777.380322785
0       P1          21     26   0       GWSFK                         623.306746673
0       P1          26     31   0       ADLTR                         574.307474947
```

`--format forms` writes one row per peptidoform, a peptide with its modifications placed; the plain table refuses variable modifications. A fixed modification sits on every residue it matches. A variable one is optional, so with `--max-variable 1` a peptide comes once as it is and once more for each M that can carry the oxidation: `MSGK` and `QTMNLR`, the two with an M, come twice. Each row has the peptidoform's exact neutral mass. [Modifications and masses](Modifications-and-Masses) explains the notation.

## 5. Make decoys

```console
$ zpx decoy example.fasta
>P1 example protein
MSGKLDECRPAEYVKQTMNLRGWSFKADLTR
>rev_P1 example protein
RTLDAKFSWGRLNMTQKVYEAPRCEDLKGSM
```

Each protein is followed by its decoy, with `rev_` in front of its identifier. By default the decoy is the protein read backwards (`--method reverse`); [Decoys](Decoys) compares the four methods. Redirect the output to a file (`> target-decoy.fasta`) to search it.

## 6. Build the search space

```console
$ zpx space example.fasta --digest trypsin --length 5: --format count | tr '\t' '\n'
records=1
residues=31
occurrences=4
skipped=0
peptidoforms=4
targets=4
decoys=4
collisions=0
```

`space` digests, keeps each distinct peptidoform once, gives each a decoy of its own, and flags a decoy whose residues equal a target's, reading I as L for that comparison. Its decoys are made from peptides, not proteins: each peptide reversed with its last residue kept in place (`--decoys enzyme-reverse`), so a decoy of a peptide that ends at a trypsin site still ends in the K or R the enzyme cut after. They differ from the reversed protein of step 5:

```console
$ zpx space example.fasta --digest trypsin --length 5: | sed 1d | cut -f 1-5 | column -t -s $'\t'
entry  role    peptidoform  mass            pair
0      target  ADLTR        574.307474947   1
1      decoy   TLDAR        574.307474947   0
2      target  GWSFK        623.306746673   3
3      decoy   FSWGK        623.306746673   2
4      target  QTMNLR       761.385408166   5
5      decoy   LNMTQR       761.385408166   4
6      target  LDECRPAEYVK  1321.633636907  7
7      decoy   VYEAPRCEDLK  1321.633636907  6
```

Rows come by mass here, a decoy with its target's mass; `pair` is the entry of a target's decoy, or of a decoy's target. [The search space](Search-Space) explains the space, and the [Output reference](Output-Reference#space) explains every column.

## Where next

- One file can hold the settings so that the commands that take one agree on them: [Definition files](Definition-Files).
- Every command and option on one page: [Command cheat sheet](Command-Cheat-Sheet).
- Ready-made command lines for common jobs: [Recipes](Recipes).
