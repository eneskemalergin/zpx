#!/usr/bin/env bash
# Peptidoform benchmark: zpx digest with modifications against Pyteomics and pyOpenMS.
#
#   bash bench/forms/run.sh [--quick] [--skip-agreement] [--skip-timing] [--skip-report]
#
# Every tryptic peptide occurrence (up to 2 missed cleavages, lengths 7 to 50) with
# Carbamidomethyl fixed on C and Oxidation variable on M, at most 2 per form. Agreement comes
# first: the peptide and peptidoform counts of every tool must be equal, and zpx's written forms
# as many as it counts. Then zebrac times the tools in one batch, pinned to one CPU, and report.py
# writes REPORT.md. --quick uses E. coli.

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
bench_require "$ZEBRAC" "$PYTHON"
if $quick; then
    proteome=$(bench_dataset ecoli)
    BENCH_RUNS=3 BENCH_WARMUP=0
else
    proteome=$(bench_dataset human)
fi
if $agreement || $timing; then
    results=$(bench_results "$suite")
    bench_provenance "$results/provenance.tsv" "$($quick && echo quick || echo full)" "$proteome"
else
    results=$(bench_latest "$suite")
fi

zpx=("$ZPX" digest "$proteome" --digest trypsin --missed 2 --length 7:50 --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 2)
py=("$PYTHON" -I -B -W ignore::UserWarning "$ADAPTERS/forms.py")

if $agreement; then
    : > "$results/agreement.log"
    ours=$("${zpx[@]}" --format count | tr '\t' '\n' | awk -F= '$1 == "occurrences" || $1 == "peptidoforms"' | paste -sd'\t')
    written=$("${zpx[@]}" --format forms | awk 'NR > 1' | wc -l)
    printf '%s: zpx counts %s\n' "$(basename "$proteome")" "$ours" | tee -a "$results/agreement.log"
    [[ ${ours#*peptidoforms=} == "$written" ]] || bench_fail "zpx writes $written forms but counts ${ours#*peptidoforms=}"
    printf 'pass  zpx --format forms writes %s forms\n' "$written" | tee -a "$results/agreement.log"
    for engine in pyteomics pyopenms; do
        theirs=$("${py[@]}" "$engine" "$proteome" 2 7 50 2)
        [[ $theirs == "$ours" ]] || bench_fail "$engine counts $theirs; nothing was timed"
        printf 'pass  %s counts %s\n' "$engine" "$theirs" | tee -a "$results/agreement.log"
    done
    printf 'ALL PASSED\n' | tee -a "$results/agreement.log"
fi

if $timing; then
    # zebrac splits commands on spaces, so the declarations are passed without quotes.
    line="${zpx[*]}"
    line=${line//\'/}
    BENCH_RUNS=$((BENCH_RUNS < 3 ? BENCH_RUNS : 3)) BENCH_WARMUP=0 bench_batch "$results" forms \
        "zpx=$line --format forms" \
        "Pyteomics=${py[*]} pyteomics $proteome 2 7 50 2" \
        "pyOpenMS=${py[*]} pyopenms $proteome 2 7 50 2"
fi

if $report; then
    "$PYTHON" -I -B "$suite/report.py"
fi
