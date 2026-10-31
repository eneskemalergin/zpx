#!/usr/bin/env bash
# Digest benchmark: zpx digest against Sage, OpenMS Digestor, Pyteomics, and pyOpenMS.
#
#   bash bench/digest/run.sh [--quick] [--skip-agreement] [--skip-timing] [--skip-report]
#
# Agreement comes first: on each input, every peer's distinct peptides per protein must equal
# zpx's under the zpx profile that matches the peer's rule; a mismatch stops the run. Then zebrac
# times each workload with all its tools in one batch, pinned to one CPU (bench/shared/tools.sh),
# and report.py writes REPORT.md. --quick uses E. coli and 3 runs, to bring the suite up; its
# numbers are not for a report.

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
bench_require "$ZEBRAC" "$PYTHON" "$SAGE_DIGEST" "$DIGESTOR"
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
scratch=$(mktemp -d /var/tmp/zpx-bench-digest.XXXXXX)
# The scratch directory is flat: every file is written directly into it.
trap 'rm -f -- "$scratch"/* && rmdir -- "$scratch"' EXIT

py=("$PYTHON" -I -B -W ignore::UserWarning "$ADAPTERS/digest.py")
# Rows of every tool as `identifier<TAB>peptide`, each protein's distinct peptides once, sorted.
zpx_rows() { "$ZPX" digest "$1" --digest "$2" --missed 2 --length 7:50 --specificity "$3" | awk -F'\t' 'NR > 1 { print $2 "\t" $6 }'; }
sorted() { LC_ALL=C sort -u -S 1G -T "$scratch"; }

agree() {
    local name=$1 ours=$2 theirs=$3
    if cmp -s "$ours" "$theirs"; then
        printf 'pass  %s: %s (protein, peptide) pairs\n' "$name" "$(wc -l < "$ours")" | tee -a "$results/agreement.log"
    else
        printf 'FAIL  %s\n' "$name" | tee -a "$results/agreement.log"
        diff "$ours" "$theirs" | head -6 | tee -a "$results/agreement.log"
        bench_fail "$name disagrees; nothing was timed"
    fi
}

run_agreement() {
    local input=$1 label=$2 specificity
    printf '%s, %s\n' "$label" "$(basename "$input")" | tee -a "$results/agreement.log"
    for specificity in full semi; do
        zpx_rows "$input" trypsin "$specificity" | sorted > "$scratch/zpx-trypsin"
        zpx_rows "$input" trypsin-with-x "$specificity" | sorted > "$scratch/zpx-with-x"
        zpx_rows "$input" trypsin-no-proline "$specificity" | sorted > "$scratch/zpx-no-proline"
        "${py[@]}" pyteomics "$input" 2 7 50 "$specificity" | sorted > "$scratch/pyteomics"
        agree "$specificity: Pyteomics trypsin = zpx trypsin" "$scratch/zpx-trypsin" "$scratch/pyteomics"
        "${py[@]}" pyopenms "$input" 2 7 50 "$specificity" | sorted > "$scratch/pyopenms"
        agree "$specificity: pyOpenMS Trypsin = zpx trypsin-with-x" "$scratch/zpx-with-x" "$scratch/pyopenms"
        "$SAGE_DIGEST" "$input" sage:trypsin_p 2 7 50 tsv $([[ $specificity == semi ]] && echo semi) |
            awk -F'\t' 'NR > 1 { print $1 "\t" $3 }' | sorted > "$scratch/sage"
        agree "$specificity: Sage trypsin_p = zpx trypsin-no-proline" "$scratch/zpx-no-proline" "$scratch/sage"
        if [[ $specificity == full ]]; then
            "$DIGESTOR" -in "$input" -out "$scratch/digestor.fasta" -enzyme Trypsin -missed_cleavages 2 \
                -min_length 7 -max_length 50 -threads 1 -no_progress > /dev/null
            awk '/^>/ { id = substr($1, 2); next } { print id "\t" $0 }' "$scratch/digestor.fasta" | sorted > "$scratch/digestor"
            agree "full: OpenMS Digestor Trypsin = zpx trypsin-with-x" "$scratch/zpx-with-x" "$scratch/digestor"
        fi
    done
    rm -f "$scratch"/*
}

if $agreement; then
    : > "$results/agreement.log"
    run_agreement "$proteome" "Every tool, both specificities"
    printf 'ALL PASSED\n' | tee -a "$results/agreement.log"
fi

if $timing; then
    full=(--digest trypsin --missed 2 --length 7:50)
    digestor_args="-enzyme Trypsin -missed_cleavages 2 -min_length 7 -max_length 50 -threads 1 -no_progress"
    bench_batch "$results" full \
        "zpx=$ZPX digest $proteome ${full[*]}" \
        "Sage=$SAGE_DIGEST $proteome sage:trypsin_p 2 7 50 tsv" \
        "OpenMS Digestor=$DIGESTOR -in $proteome -out $scratch/digestor.fasta $digestor_args" \
        "Pyteomics=${py[*]} pyteomics $proteome 2 7 50 full" \
        "pyOpenMS=${py[*]} pyopenms $proteome 2 7 50 full"
    BENCH_RUNS=$((BENCH_RUNS < 3 ? BENCH_RUNS : 3)) BENCH_WARMUP=0 bench_batch "$results" semi \
        "zpx=$ZPX digest $proteome ${full[*]} --specificity semi" \
        "Sage=$SAGE_DIGEST $proteome sage:trypsin_p 2 7 50 tsv semi" \
        "Pyteomics=${py[*]} pyteomics $proteome 2 7 50 semi" \
        "pyOpenMS=${py[*]} pyopenms $proteome 2 7 50 semi"
    BENCH_RUNS=$((BENCH_RUNS < 3 ? BENCH_RUNS : 3)) BENCH_WARMUP=0 bench_batch "$results" large \
        "zpx=$ZPX digest $large ${full[*]}" \
        "Sage=$SAGE_DIGEST $large sage:trypsin_p 2 7 50 tsv" \
        "OpenMS Digestor=$DIGESTOR -in $large -out $scratch/digestor.fasta $digestor_args"
fi

if $report; then
    "$PYTHON" -I -B "$suite/report.py"
fi
