#!/usr/bin/env bash
# Check benchmark: zpx check against OpenMS FileInfo and a Pyteomics recount.
#
#   bash bench/check/run.sh [--quick] [--skip-agreement] [--skip-timing] [--skip-report]
#
# Agreement comes first: on each input, the facts the tools share (records, residues, every
# residue letter's count, duplicates, records with ambiguity codes) must be equal; a mismatch
# stops the run. Then zebrac times each workload with all its tools in one batch, pinned to one
# CPU, and report.py writes REPORT.md. --quick uses E. coli and yeast and 3 runs.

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
bench_require "$ZEBRAC" "$PYTHON" "$FILEINFO"
if $quick; then
    proteome=$(bench_dataset ecoli)
    codes=$(bench_dataset yeast)
    large=$(bench_dataset yeast)
    BENCH_RUNS=3 BENCH_WARMUP=0
else
    proteome=$(bench_dataset human)
    codes=$(bench_dataset mouse)
    large=$(bench_dataset swissprot)
fi
if $agreement || $timing; then
    results=$(bench_results "$suite")
    bench_provenance "$results/provenance.tsv" "$($quick && echo quick || echo full)" "$proteome" "$codes" "$large"
else
    results=$(bench_latest "$suite")
fi
export OPENMS_HOME_PATH=$results/openms-home
scratch=$(mktemp -d /var/tmp/zpx-bench-check.XXXXXX)
# The scratch directory is flat: every file is written directly into it.
trap 'rm -f -- "$scratch"/* && rmdir -- "$scratch"' EXIT

py=("$PYTHON" -I -B "$ADAPTERS/check.py")
fileinfo=("$FILEINFO" -threads 1 -no_progress -in)

if $agreement; then
    : > "$results/agreement.log"
    for input in "$proteome" "$codes"; do
        printf '%s\n' "$(basename "$input")" | tee -a "$results/agreement.log"
        "$ZPX" check "$input" > "$scratch/zpx.json"
        "${fileinfo[@]}" "$input" > "$scratch/fileinfo.txt"
        "${py[@]}" "$input" > "$scratch/python.json"
        "$PYTHON" -I -B "$suite/agree.py" "$scratch/zpx.json" "$scratch/fileinfo.txt" "$scratch/python.json" |
            tee -a "$results/agreement.log" || bench_fail "the check facts disagree; nothing was timed"
    done
    printf 'ALL PASSED\n' | tee -a "$results/agreement.log"
fi

if $timing; then
    for workload in proteome codes; do
        input=${!workload}
        bench_batch "$results" "$workload" \
            "zpx=$ZPX check $input" \
            "OpenMS FileInfo=${fileinfo[*]} $input" \
            "Pyteomics recount=${py[*]} $input"
    done
    BENCH_RUNS=$((BENCH_RUNS < 3 ? BENCH_RUNS : 3)) BENCH_WARMUP=0 bench_batch "$results" large \
        "zpx=$ZPX check $large" \
        "OpenMS FileInfo=${fileinfo[*]} $large" \
        "Pyteomics recount=${py[*]} $large"
fi

if $report; then
    "$PYTHON" -I -B "$suite/report.py"
fi
