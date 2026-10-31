#!/usr/bin/env bash
# Decoy benchmark: zpx decoy against OpenMS DecoyDatabase, Pyteomics, and pyOpenMS.
#
#   bash bench/decoy/run.sh [--quick] [--skip-agreement] [--skip-timing] [--skip-report]
#
# Agreement comes first: every tool writes each input record unchanged and a decoy for it, equal
# to zpx's for protein reversal and peptide-level reversal, and for shuffles a permutation of the
# target (OpenMS's shuffle may also mutate residues, so only its lengths are compared). Then
# zebrac times each workload with all its tools in one batch, pinned to one CPU, and report.py
# writes REPORT.md. --quick uses E. coli and yeast and 3 runs, to bring the suite up.

set -euo pipefail

suite=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# shellcheck source=../shared/tools.sh
source "$suite/../shared/tools.sh"

quick=false agreement=true timing=true report=true
while [[ $# -gt 0 ]]; do
    case $1 in
        --quick) quick=true ;;
        --skip-agreement) agreement=false ;;
        --skip-timing) timing=false ;;
        --skip-report) report=false ;;
        -h|--help) sed -n '2,/^set -euo pipefail$/p' "$0" | head -n -1; exit 0 ;;
        *) bench_fail "unknown option $1" ;;
    esac
    shift
done

bench_build_zpx
bench_require "$ZEBRAC" "$PYTHON" "$DECOYDATABASE"
if $quick; then
    proteome=$(bench_dataset ecoli)
    large=$(bench_dataset yeast)
    BENCH_RUNS=3 BENCH_WARMUP=0
else
    proteome=$(bench_dataset human)
    large=$(bench_dataset swissprot)
fi
if $agreement || $timing; then
    results=$(bench_results "$suite")
    bench_provenance "$results/provenance.tsv" "$($quick && echo quick || echo full)" "$proteome" "$large"
else
    results=$(bench_latest "$suite")
fi
export OPENMS_HOME_PATH=$results/openms-home
scratch=$(mktemp -d /var/tmp/zpx-bench-decoy.XXXXXX)
# The scratch directory is flat: every file is written directly into it.
trap 'rm -f -- "$scratch"/* && rmdir -- "$scratch"' EXIT

py=("$PYTHON" -I -B -W ignore::UserWarning "$ADAPTERS/decoy.py")
openms=("$DECOYDATABASE" -decoy_string rev_ -Decoy:keepPeptideNTerm false -threads 1 -no_progress)
# OpenMS settings per method: whole proteins reversed, peptides reversed between Trypsin/P sites
# (after K, R, and X, which OpenMS also cuts after: zpx's --cut-after KRX)
# with the cleavage residue kept, peptides shuffled.
openms_reverse=(-enzyme "no cleavage" -Decoy:keepPeptideCTerm false)
openms_pseudo=(-enzyme Trypsin/P)
openms_shuffle=(-enzyme Trypsin/P -method shuffle)

agree() {
    "$PYTHON" -I -B "$suite/agree.py" "$1" "$scratch/zpx" "$scratch/tool" "$2" "$3" | tee -a "$results/agreement.log" ||
        bench_fail "$3 disagrees; nothing was timed"
}

run_agreement() {
    local input=$1
    printf '%s\n' "$(basename "$input")" | tee -a "$results/agreement.log"
    "$ZPX" decoy "$input" > "$scratch/zpx"
    "${py[@]}" pyteomics reverse "$input" > "$scratch/tool"; agree "$input" exact "reverse: Pyteomics"
    "${py[@]}" pyopenms reverse "$input" > "$scratch/tool"; agree "$input" exact "reverse: pyOpenMS"
    "${openms[@]}" "${openms_reverse[@]}" -in "$input" -out "$scratch/tool.fasta" > /dev/null
    mv "$scratch/tool.fasta" "$scratch/tool"; agree "$input" exact "reverse: OpenMS DecoyDatabase"
    "$ZPX" decoy "$input" --method pseudo-reverse --cut-after KRX > "$scratch/zpx"
    "${py[@]}" pyopenms pseudo-reverse "$input" > "$scratch/tool"; agree "$input" exact "pseudo-reverse: pyOpenMS"
    "${openms[@]}" "${openms_pseudo[@]}" -in "$input" -out "$scratch/tool.fasta" > /dev/null
    mv "$scratch/tool.fasta" "$scratch/tool"; agree "$input" last-kept "pseudo-reverse: OpenMS DecoyDatabase"
    "$ZPX" decoy "$input" --method shuffle > "$scratch/tool"; agree "$input" permutation "shuffle: zpx"
    "${py[@]}" pyteomics shuffle "$input" > "$scratch/tool"; agree "$input" permutation "shuffle: Pyteomics"
    "${py[@]}" pyopenms shuffle "$input" > "$scratch/tool"; agree "$input" permutation "shuffle: pyOpenMS"
    "${openms[@]}" "${openms_shuffle[@]}" -in "$input" -out "$scratch/tool.fasta" > /dev/null
    mv "$scratch/tool.fasta" "$scratch/tool"; agree "$input" length "shuffle: OpenMS DecoyDatabase"
    rm -f "$scratch"/*
}

if $agreement; then
    : > "$results/agreement.log"
    run_agreement "$proteome"
    printf 'ALL PASSED\n' | tee -a "$results/agreement.log"
fi

# zebrac splits each command string on spaces, so the one OpenMS value with a space is quoted.
openms_line="${openms[*]} -out $scratch/out.fasta"
if $timing; then
    bench_batch "$results" reverse \
        "zpx=$ZPX decoy $proteome" \
        "OpenMS DecoyDatabase=$openms_line -enzyme 'no cleavage' -Decoy:keepPeptideCTerm false -in $proteome" \
        "Pyteomics=${py[*]} pyteomics reverse $proteome" \
        "pyOpenMS=${py[*]} pyopenms reverse $proteome"
    bench_batch "$results" pseudo \
        "zpx=$ZPX decoy $proteome --method pseudo-reverse --cut-after KRX" \
        "OpenMS DecoyDatabase=$openms_line ${openms_pseudo[*]} -in $proteome" \
        "pyOpenMS=${py[*]} pyopenms pseudo-reverse $proteome"
    bench_batch "$results" shuffle \
        "zpx=$ZPX decoy $proteome --method shuffle" \
        "OpenMS DecoyDatabase=$openms_line ${openms_shuffle[*]} -in $proteome" \
        "Pyteomics=${py[*]} pyteomics shuffle $proteome" \
        "pyOpenMS=${py[*]} pyopenms shuffle $proteome"
    BENCH_RUNS=$((BENCH_RUNS < 3 ? BENCH_RUNS : 3)) BENCH_WARMUP=0 bench_batch "$results" large \
        "zpx=$ZPX decoy $large --method pseudo-reverse --cut-after KRX" \
        "OpenMS DecoyDatabase=$openms_line ${openms_pseudo[*]} -in $large"
fi

if $report; then
    "$PYTHON" -I -B "$suite/report.py"
fi
