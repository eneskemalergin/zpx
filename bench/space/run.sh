#!/usr/bin/env bash
# Search-space benchmark: zpx space against Sage's peptide database build.
#
#   bash bench/space/run.sh [--quick] [--skip-agreement] [--skip-timing] [--skip-limits] [--skip-report]
#
# One definition, the one Sage's configurations default to: trypsin not before P, up to 2 missed
# cleavages, lengths 7 to 50, 500 to 5,000 Da, C +57.0216 fixed, M +15.9949 variable, at most 2.
# Agreement comes first: Sage's targets, protein counts, masses, and decoys against zpx's
# (agree.py). Then zebrac times the tools in one batch, pinned to one CPU. The limits step runs
# each tool once on the semi-specific human space and on all of Swiss-Prot, under a 40 GiB
# address-space cap, and records what finished. --quick uses E. coli and yeast.

set -euo pipefail

suite=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# shellcheck source=../shared/tools.sh
source "$suite/../shared/tools.sh"

quick=false agreement=true timing=true limits=true report=true
while [[ $# -gt 0 ]]; do
    case $1 in
        --quick) quick=true ;;
        --skip-agreement) agreement=false ;;
        --skip-timing) timing=false ;;
        --skip-limits) limits=false ;;
        --skip-report) report=false ;;
        -h|--help) sed -n '2,/^set -euo pipefail$/p' "$0" | head -n -1; exit 0 ;;
        *) bench_fail "unknown option $1" ;;
    esac
    shift
done

bench_build_zpx
bench_require "$ZEBRAC" "$PYTHON" "$SAGE_SPACE"
if $quick; then
    proteome=$(bench_dataset ecoli)
    large=$(bench_dataset yeast)
    BENCH_RUNS=3 BENCH_WARMUP=0
else
    proteome=$(bench_dataset human)
    large=$(bench_dataset swissprot)
fi
if $agreement || $timing || $limits; then
    results=$(bench_results "$suite")
    bench_provenance "$results/provenance.tsv" "$($quick && echo quick || echo full)" "$proteome" "$large"
else
    results=$(bench_latest "$suite")
fi
scratch=$(mktemp -d /var/tmp/zpx-bench-space.XXXXXX)
# The scratch directory is flat: every file is written directly into it.
trap 'rm -f -- "$scratch"/* && rmdir -- "$scratch"' EXIT

# zebrac splits commands on spaces, so the declarations carry no quotes.
definition="--digest trypsin-low --missed 2 --length 7:50 --mass 500:5000 --fixed [+57.0216]@C --variable [+15.9949]@M --max-variable 2"
# The same definition as a Sage `database` object.
sage_config() {
    local fasta=$1 semi=$2
    printf '{"enzyme":{"missed_cleavages":2,"min_len":7,"max_len":50,"cleave_at":"KR","restrict":"P","c_terminal":true,"semi_enzymatic":%s},' "$semi"
    printf '"peptide_min_mass":500.0,"peptide_max_mass":5000.0,"static_mods":{"C":57.0216},"variable_mods":{"M":[15.9949]},'
    printf '"max_variable_mods":2,"generate_decoys":true,"decoy_tag":"rev_","fasta":"%s"}\n' "$fasta"
}
sage_config "$proteome" false > "$results/sage-tryptic.json"
sage_config "$proteome" true > "$results/sage-semi.json"
sage_config "$large" false > "$results/sage-large.json"

if $agreement; then
    : > "$results/agreement.log"
    printf '%s\n' "$(basename "$proteome")" | tee -a "$results/agreement.log"
    # shellcheck disable=SC2086
    "$ZPX" space "$proteome" $definition --identity exact > "$scratch/zpx.tsv"
    "$SAGE_SPACE" "$results/sage-tryptic.json" tsv > "$scratch/sage.tsv"
    "$PYTHON" -I -B "$suite/agree.py" "$scratch/zpx.tsv" "$scratch/sage.tsv" | tee -a "$results/agreement.log" ||
        bench_fail "Sage's database disagrees with zpx's space; nothing was timed"
    rm -f "$scratch"/*
    printf 'ALL PASSED\n' | tee -a "$results/agreement.log"
fi

if $timing; then
    bench_batch "$results" tryptic \
        "zpx=$ZPX space $proteome $definition" \
        "Sage=$SAGE_SPACE $results/sage-tryptic.json tsv"
fi

# One run of each tool, pinned and capped: workload, tool, exit status, seconds, peak RSS in KiB.
limit() {
    local workload=$1 tool=$2
    shift 2
    local status=0
    taskset -c "$BENCH_CPU" prlimit --as=$((40 << 30)) /usr/bin/time -f '%e %M' -o "$scratch/time" "$@" \
        > /dev/null 2> "$scratch/err" || status=$?
    read -r seconds rss < <(tail -1 "$scratch/time")
    printf '%s\t%s\t%s\t%s\t%s\n' "$workload" "$tool" "$status" "$seconds" "$rss" | tee -a "$results/limits.tsv"
}

if $limits; then
    printf 'workload\ttool\tstatus\tseconds\trss_kib\n' > "$results/limits.tsv"
    # shellcheck disable=SC2086
    limit semi zpx "$ZPX" space "$proteome" $definition --specificity semi
    limit semi Sage "$SAGE_SPACE" "$results/sage-semi.json" tsv
    # shellcheck disable=SC2086
    limit large zpx "$ZPX" space "$large" $definition
    limit large Sage "$SAGE_SPACE" "$results/sage-large.json" tsv
fi

if $report; then
    "$PYTHON" -I -B "$suite/report.py"
fi
