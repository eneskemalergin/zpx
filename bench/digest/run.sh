#!/usr/bin/env bash
# Digestion: zpx digest beside the tools that digest protein FASTA in other
# proteomics software, on the same proteins and the same definition. Every
# tool's output is checked against zpx's under the zpx definition that matches
# the tool's rule before any of it is timed.
#
#   bash bench/digest/run.sh MODE       (bash bench/digest/run.sh help)
source "$(dirname -- "$0")/../lib/bench.sh"

job "digesting protein FASTA"
truth "each protein's distinct peptides, the same as zpx's under the zpx definition that matches the tool's rule"
word title "Digestion"
word noun "digest"
word peers "digest protein FASTA"
word verb "digests"
word whole "writing every peptide"
word output "peptides"
word method "rule"
word subject "writes each protein's peptides as rows"
word profile_flag "--digest "
word compared_lead "Trypsin is not one rule: tools differ on cleaving before proline, after a terminal residue, and at ambiguity codes. zpx names each variant as a definition, and each tool is compared with the one that reproduces it."
word right_lead "Each tool's peptides, protein by protein, compared with zpx's under the matching definition before any of it is timed."
word screening_note "RPG and AlphaBase are screened but left out of the rest of this page: in the screening table their time and memory pass those of Pyteomics and pyOpenMS, the slowest tools kept. Crux lists a database's distinct peptides rather than each protein's occurrences, a different job; the space suite screens its search-space builder."
group "Reference proteomes" human,mouse
group "Swiss-Prot" swissprot

py="{tools}/venv/bin/python -I -B -W ignore {tools}/adapters/python/digest.py"
lane zpx subject "{bin} digest {in} --digest {profile} --missed {missed} --length 7:50 --specificity {spec}"
lane sage-digest equal "{bin} {in} sage:trypsin_p {missed} 7 50 tsv {semi}"
lane openms-digestor descriptive "{bin} -in {in} -out {run}.fasta -enzyme Trypsin -missed_cleavages {missed} -min_length 7 -max_length 50 -threads 1 -no_progress" \
    outputs=.fasta note="writes its peptides to a FASTA file rather than rows; no semi-specific mode"
lane pyteomics equal "$py pyteomics {in} {missed} 7 50 {spec}"
lane pyopenms equal "$py pyopenms {in} {missed} 7 50 {spec}"
lane alphabase equal "$py alphabase {in} {missed} 7 50 full"
lane rpg descriptive "{bin} -i {in} -e Trypsin -t {missed} -f tsv -n -o {run}.tsv" \
    outputs=.tsv note="writes every peptide length with its mass and pI; lengths are filtered after"

# Every candidate on one small input: the evidence for which tools the rest
# of the suite keeps.
family screen "Screening: tryptic peptides of 10 MiB of Swiss-Prot"
# RPG holds over 1 GiB on this input.
memory 2G
work list "write each protein's peptides as rows"
lanes zpx,sage-digest,openms-digestor,pyteomics,pyopenms,alphabase,rpg
param profile trypsin
param spec full
param semi ""
param missed 2
profile sage-digest trypsin-no-proline
profile openms-digestor trypsin-with-x
profile pyopenms trypsin-with-x
profile alphabase "trypsin --initiator-met"
profile rpg trypsin-with-exceptions
runs 1
differ alphabase initiator-met "applies the length bound before it drops a protein's initial methionine, so a 51-residue peptide clipped to 50 is missing"
input real swissprot xsmall

family full "Tryptic peptides of each protein, 2 missed cleavages, length 7 to 50"
look main "Speed and memory" tryptic "Tryptic peptides of each protein, 2 missed cleavages, length 7 to 50, on the reference proteomes, every peptide written to a file."
work list "write each protein's peptides as rows"
lanes zpx,sage-digest,openms-digestor,pyteomics,pyopenms
param profile trypsin
param spec full
param semi ""
param missed 2
profile sage-digest trypsin-no-proline
profile openms-digestor trypsin-with-x
profile pyopenms trypsin-with-x
input real human,mouse whole

family missed "Tryptic peptides of the human proteome by missed cleavages"
look param "Missed cleavages" tryptic "The human proteome with 0 to 3 missed cleavages allowed. Each one adds peptides, so the work grows with it; the question is whether time follows the work and whether memory stays put."
work list "write each protein's peptides as rows"
lanes zpx,sage-digest,openms-digestor,pyteomics,pyopenms
param profile trypsin
param spec full
param semi ""
vary missed 0,1,2,3
profile sage-digest trypsin-no-proline
profile openms-digestor trypsin-with-x
profile pyopenms trypsin-with-x
input real human whole

family scaling "Tryptic peptides by database size, Swiss-Prot 1 MiB to all of it"
look scaling "Database size" tryptic "Swiss-Prot in nested tiers, each holding the one below it, up to the whole database. Level throughput means time grows in step with the input; level memory means the tool streams it."
work list "write each protein's peptides as rows"
lanes zpx,sage-digest,openms-digestor
param profile trypsin
param spec full
param semi ""
param missed 2
profile sage-digest trypsin-no-proline
profile openms-digestor trypsin-with-x
runs 3
input real swissprot tiny,xsmall,small,whole

family semi "Semi-specific tryptic peptides of each protein"
look table "Semi-specific digestion" semi-specific "The human proteome with one end of each peptide free, within the same length bounds: far more peptides from the same proteins."
work list "write each protein's peptides as rows"
lanes zpx,sage-digest,pyteomics,pyopenms
param profile trypsin
param spec semi
param semi semi
param missed 2
runs 3
profile sage-digest trypsin-no-proline
profile pyopenms trypsin-with-x
input real human whole

# Peptidoforms: each tool writes every form of every peptide occurrence, with
# Carbamidomethyl fixed on C and Oxidation variable on M, at most 2 per form,
# and its mass. The peptides are Pyteomics' Expasy trypsin for both Python
# tools (zpx's trypsin); the forms and masses are each library's own.
forms="{tools}/venv/bin/python -I -B -W ignore {tools}/adapters/python/forms.py"
causes mass-constants
forms_mass="weighs residues and modifications with its own constants, within 1 ppm of zpx's exact masses"
family forms "Peptidoforms of each peptide occurrence of the human proteome"
look table "Peptidoforms" forms "Every form of every tryptic peptide occurrence of the human proteome, 2 missed cleavages, length 7 to 50, Carbamidomethyl fixed on C and Oxidation variable on M, at most 2 per form, each written with its mass."
work list "write every peptidoform with its mass as rows"
lanes zpx,pyopenms
runs 3
memory 2G
param profile trypsin
command zpx "{bin} digest {in} --digest {profile} --missed 2 --length 7:50 --fixed [Carbamidomethyl]@C --variable [Oxidation]@M --max-variable 2 --format forms"
command pyopenms "$forms pyopenms {in} 2 7 50 2"
differ pyopenms mass-constants "$forms_mass"
input real human whole

# Pyteomics enumerates forms as text, about a hundredfold zpx's time on this
# input: checked on every version, never timed.
family forms-pyteomics "Peptidoforms of each peptide occurrence of 1 MiB of Swiss-Prot"
look table "Peptidoforms, Pyteomics" forms "The same forms from 1 MiB of Swiss-Prot, checked against Pyteomics' isoforms; not timed."
work list "write every peptidoform with its mass as rows"
timing off
lanes zpx,pyteomics
memory 2G
param profile trypsin
command zpx "{bin} digest {in} --digest {profile} --missed 2 --length 7:50 --fixed [Carbamidomethyl]@C --variable [Oxidation]@M --max-variable 2 --format forms"
command pyteomics "$forms pyteomics {in} 2 7 50 2"
differ pyteomics mass-constants "$forms_mass"
input real swissprot tiny

edges full

# Each lane's output as canonical rows: `identifier TAB peptide` in the
# families of each protein's peptides, the peptide alone in the families of
# the database's distinct peptides. A zpx table starts with two lines that are
# no rows: the set definition, then the column header.
facts() {
    case "$FAMILY:$LANE" in
        forms*:zpx) awk -F'\t' 'NR > 2 { printf "%s\t%s\t%s\t%s\t%.3f\n", $2, $3, $4, $6, $7 }' ;;
        forms*:*) awk -F'\t' '{ printf "%s\t%s\t%s\t%s\t%.3f\n", $1, $2, $3, $4, $5 }' ;;
        *:zpx) awk -F'\t' 'NR > 2 { print $2 "\t" $6 }' ;;
        *:sage-digest) awk -F'\t' 'NR > 1 { print $1 "\t" $3 }' ;;
        *:openms-digestor) cat >/dev/null; awk '/^>/ { id = substr($1, 2); next } { print id "\t" $0 }' "$RUN.fasta" ;;
        *:rpg) cat >/dev/null; awk -F'\t' 'NR > 1 && length($NF) >= 7 && length($NF) <= 50 { split($1, h, " "); print h[1] "\t" $NF }' "$RUN.tsv" ;;
        *) cat ;;
    esac
}

# The cause of each differing row: in the peptidoform families, a form both
# sides write whose masses differ by at most 1 ppm beyond rounding is
# mass-constants; elsewhere, and for every other row, the shared causes.
classify() {
    if [[ "$FAMILY" != forms* ]]; then classify_pairs "$CASE_PATH"; return; fi
    awk -F'\t' '
        { key = $2 SUBSEP $3 SUBSEP $4 SUBSEP $5; mass[$1, key] = $6; keys[key] }
        END {
            for (k in keys) {
                z = mass["zpx", k]; l = mass["lane", k]; d = z - l; if (d < 0) d = -d
                if (z != "" && l != "" && d <= z * 1e-6 + 0.0011) count["mass-constants"] += 2
                else count["unexplained"] += (z != "") + (l != "")
            }
            for (c in count) printf "%s\t%d\n", c, count[c]
        }'
}

bench_main "$@"
