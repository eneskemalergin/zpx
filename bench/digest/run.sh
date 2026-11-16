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
word screening_note "RPG, AlphaBase and Crux are screened but left out of the rest of this page: on this input each takes more than twice the time and memory of Pyteomics and pyOpenMS, the slowest tools kept."
describe human "Human reference proteome, one protein per gene (UniProt UP000005640)"
describe mouse "Mouse reference proteome, every ambiguity code (UniProt UP000000589)"
describe swissprot "All of UniProtKB/Swiss-Prot, release 2026_03"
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
lane crux equal "{bin} generate-peptides --enzyme trypsin --digestion {crux_spec} --missed-cleavages {missed} --min-length 7 --max-length 50 --min-mass 0 --max-mass 1000000000 --decoy-format none --clip-nterm-methionine F --overwrite T --output-dir {run}.d {in}" \
    outdir=.d outputs=.d/generate-peptides.target.txt,.d/generate-peptides.log.txt,.d/generate-peptides.params.txt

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

# Crux writes a database's distinct peptides rather than each protein's, so
# it is screened on its own family, on the screening input.
family screen-peptides "Screening: distinct tryptic peptides of 10 MiB of Swiss-Prot"
work list "write the database's distinct peptides as rows"
lanes zpx,crux
param profile trypsin-low
param spec full
param crux_spec full-digest
param missed 2
runs 1
input real swissprot xsmall

edges full

# Each lane's output as canonical rows: `identifier TAB peptide` in the
# families of each protein's peptides, the peptide alone in the families of
# the database's distinct peptides.
facts() {
    case "$FAMILY:$LANE" in
        *peptides:zpx) awk -F'\t' 'NR > 1 { print $6 }' ;;
        *peptides:crux) cat >/dev/null; cut -f1 "$RUN.d/generate-peptides.target.txt" ;;
        *:zpx) awk -F'\t' 'NR > 1 { print $2 "\t" $6 }' ;;
        *:sage-digest) awk -F'\t' 'NR > 1 { print $1 "\t" $3 }' ;;
        *:openms-digestor) cat >/dev/null; awk '/^>/ { id = substr($1, 2); next } { print id "\t" $0 }' "$RUN.fasta" ;;
        *:rpg) cat >/dev/null; awk -F'\t' 'NR > 1 && length($NF) >= 7 && length($NF) <= 50 { split($1, h, " "); print h[1] "\t" $NF }' "$RUN.tsv" ;;
        *) cat ;;
    esac
}

bench_main "$@"
