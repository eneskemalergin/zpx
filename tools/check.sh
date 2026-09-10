#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 0 ]]; then
    printf '%s\n' 'usage: tools/check.sh' >&2
    exit 2
fi

if [[ -z ${ZIG:-} || ! -x ${ZIG:-} ]]; then
    printf '%s\n' 'error: set ZIG to the executable Zig 0.16.0 path' >&2
    exit 2
fi

if [[ $ZIG != /* ]]; then
    printf '%s\n' 'error: ZIG must be an absolute executable path' >&2
    exit 2
fi

zig_version=$("$ZIG" version)
if [[ $zig_version != 0.16.0 ]]; then
    printf 'error: expected Zig 0.16.0, got %s\n' "$zig_version" >&2
    exit 2
fi

script_dir=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
root_dir=$(CDPATH='' cd -- "$script_dir/.." && pwd -P)
cd -- "$root_dir"

"$ZIG" fmt --check src tests build.zig build.zig.zon
"$ZIG" build test --summary all
"$ZIG" build test -Doptimize=ReleaseFast --summary all
set +e
small_output=$("$ZIG" build -Doptimize=ReleaseSmall 2>&1)
small_status=$?
set -e
[[ $small_status -ne 0 ]]
[[ $small_output == *'ReleaseSmall is not supported'* ]]
"$ZIG" build -Doptimize=ReleaseFast

binary=$root_dir/zig-out/bin/zpx
if [[ ! -x $binary ]]; then
    printf 'error: missing installed artifact: %s\n' "$binary" >&2
    exit 1
fi

check_dir=$(mktemp -d "${TMPDIR:-/tmp}/z-peptide-check.XXXXXX")
trap 'rm -rf -- "$check_dir"' EXIT

"$binary" --help >"$check_dir/help.out" 2>"$check_dir/help.err"
printf '%s\n' 'Usage: zpx [--help|--version|digest]' >"$check_dir/help.expected"
cmp -- "$check_dir/help.expected" "$check_dir/help.out"
[[ ! -s $check_dir/help.err ]]

"$binary" --version >"$check_dir/version.out" 2>"$check_dir/version.err"
printf '%s\n' '0.0.1-dev' >"$check_dir/version.expected"
cmp -- "$check_dir/version.expected" "$check_dir/version.out"
[[ ! -s $check_dir/version.err ]]

set +e
"$binary" --unknown >"$check_dir/unknown.out" 2>"$check_dir/unknown.err"
unknown_status=$?
set -e
[[ $unknown_status -eq 2 ]]
[[ ! -s $check_dir/unknown.out ]]
printf '%s\n%s\n' \
    'error: unknown option: --unknown' \
    'Usage: zpx [--help|--version|digest]' >"$check_dir/unknown.expected"
cmp -- "$check_dir/unknown.expected" "$check_dir/unknown.err"

"$binary" digest --help >"$check_dir/digest-help.out" 2>"$check_dir/digest-help.err"
printf '%s\n' \
    'Usage: zpx digest INPUT --digest DIALECT:NAME [--missed N] [--length MIN:MAX] [--format tsv|count]' \
    '' \
    'INPUT is a FASTA path or - for standard input.' \
    'Defaults: --missed 0 --length 1: --format tsv' \
    '--missed N includes peptides with 0 through N internal cleavage sites.' \
    '--length MIN:MAX is inclusive; MIN is at least 1, and an empty MAX is unbounded.' \
    'Peptides start and end at cleavage sites or protein ends. No empty peptides are emitted.' \
    'Lowercase ASCII is uppercased. A-Z are literal residues, not wildcards.' \
    'TSV preserves duplicate occurrences in input, start, then end order.' \
    'Record numbers and coordinates are zero-based; spans use [start, end) in normalized proteins.' \
    'Count output reports records, residues, internal sites, and accepted occurrences.' \
    '' \
    'Profiles are case-sensitive. All cuts are after the listed residues:' \
    '  expasy:trypsin    K,R; not before P, except in WKP and MRP.' \
    '  expasy:trypsin_p  K,R; no restriction. Project rule, not an Expasy catalog entry.' \
    '  expasy:lysc       K; no restriction.' \
    '  openms:Trypsin    K,R,X; not before P.' \
    '  openms:Trypsin/P  K,R,X; no restriction.' \
    '  openms:Lys-C      K,X; not before P.' \
    '  openms:Lys-C/P    K,X; no restriction.' \
    >"$check_dir/digest-help.expected"
cmp -- "$check_dir/digest-help.expected" "$check_dir/digest-help.out"
[[ ! -s $check_dir/digest-help.err ]]

"$binary" digest tests/data/digest.fa --digest expasy:trypsin_p --missed 1 --format count \
    >"$check_dir/count-path.out" 2>"$check_dir/count-path.err"
printf '%s\n' 'records=4	residues=19	sites=7	peptides=17' >"$check_dir/count.expected"
cmp -- "$check_dir/count.expected" "$check_dir/count-path.out"
[[ ! -s $check_dir/count-path.err ]]

"$binary" digest - --digest expasy:trypsin_p --missed 1 --format count \
    < tests/data/digest.fa >"$check_dir/count-stdin.out" 2>"$check_dir/count-stdin.err"
cmp -- "$check_dir/count-path.out" "$check_dir/count-stdin.out"
[[ ! -s $check_dir/count-stdin.err ]]

"$binary" digest tests/data/digest.fa --digest expasy:trypsin_p --missed 1 --format tsv \
    >"$check_dir/tsv-path.out" 2>"$check_dir/tsv-path.err"
"$binary" digest - --digest expasy:trypsin_p --missed 1 --format tsv \
    < tests/data/digest.fa >"$check_dir/tsv-stdin.out" 2>"$check_dir/tsv-stdin.err"
cmp -- "$check_dir/tsv-path.out" "$check_dir/tsv-stdin.out"
[[ ! -s $check_dir/tsv-path.err ]]
[[ ! -s $check_dir/tsv-stdin.err ]]

expect_error() {
    local expected_status=$1 message=$2
    shift 2
    local status=0
    "$binary" "$@" > "$check_dir/error.out" 2> "$check_dir/error.err" || status=$?
    [[ $status -eq $expected_status ]]
    [[ ! -s $check_dir/error.out ]]
    printf 'error: %s\n' "$message" > "$check_dir/error.expected"
    cmp -- "$check_dir/error.expected" "$check_dir/error.err"
}

expect_error 1 'sequence before FASTA header' digest tests/data/digest-invalid.fa --digest expasy:trypsin_p
expect_error 2 'missing FASTA input' digest
expect_error 2 'unknown digest profile' digest "$check_dir/missing.fa" --digest Trypsin
expect_error 1 'cannot open FASTA input' digest "$check_dir/missing.fa" --digest expasy:trypsin
expect_error 2 'unexpected argument' digest --help extra
expect_error 2 'unknown option' digest tests/data/digest.fa --digest=expasy:trypsin
for option in --digest --missed --length --format; do
    expect_error 2 'missing option value' digest tests/data/digest.fa "$option"
done
for value in '' -1 +1 ' 1' '1 ' 1x 18446744073709551616; do
    expect_error 2 'invalid numeric value' digest "$check_dir/missing.fa" --digest expasy:trypsin --missed "$value"
done
for value in '' :4 4 0:4 5:4 1:-1 1:2:3 1:18446744073709551616; do
    expect_error 2 'invalid length range' digest "$check_dir/missing.fa" --digest expasy:trypsin --length "$value"
done
expect_error 2 'repeated option' digest tests/data/digest.fa --digest expasy:trypsin --digest expasy:lysc
expect_error 2 'repeated option' digest tests/data/digest.fa --digest expasy:trypsin --length 1: --length 2:
expect_error 2 'repeated option' digest tests/data/digest.fa --digest expasy:trypsin --format count --format tsv
expect_error 2 'invalid output format' digest "$check_dir/missing.fa" --digest expasy:trypsin --format fasta

printf '>dense\r\nKKKK\r\n> \t\r\nKKKK\r\n' > "$check_dir/empty-id.fa"
printf '>dense\nKKKK\n' > "$check_dir/dense.fa"
printf 'records=1\tresidues=4\tsites=3\tpeptides=6\n' > "$check_dir/max-missed.expected"
for profile in expasy:trypsin expasy:trypsin_p expasy:lysc openms:Trypsin openms:Trypsin/P openms:Lys-C openms:Lys-C/P; do
    expect_error 1 'empty FASTA identifier' digest "$check_dir/empty-id.fa" --digest "$profile" --format count
    expect_error 1 'empty FASTA identifier' digest - --digest "$profile" --format tsv < "$check_dir/empty-id.fa"
    "$binary" digest "$check_dir/dense.fa" --digest "$profile" --missed 18446744073709551615 --length 2: --format count \
        > "$check_dir/max-missed.out" 2> "$check_dir/max-missed.err"
    cmp -- "$check_dir/max-missed.expected" "$check_dir/max-missed.out"
    [[ ! -s $check_dir/max-missed.err ]]
done

printf 'error: output write failed\n' > "$check_dir/write-error.expected"
awk 'BEGIN { for (i = 0; i < 300; i++) print ">protein\nAAKRR" }' > "$check_dir/many.fa"
for format in count tsv; do
    # The input line holds the child until the parent closes the output pipe.
    coproc {
        read -r
        "$binary" digest "$check_dir/many.fa" --digest expasy:trypsin --format "$format" \
            2> "$check_dir/pipe.err"
    }
    pipe_pid=$COPROC_PID
    pipe_output=${COPROC[0]}
    pipe_input=${COPROC[1]}
    exec {pipe_output}<&-
    printf '\n' >&"$pipe_input"
    exec {pipe_input}>&-
    status=0
    wait "$pipe_pid" || status=$?
    [[ $status -eq 1 ]]
    cmp -- "$check_dir/write-error.expected" "$check_dir/pipe.err"
done

if [[ -c /dev/full ]]; then
    status=0
    "$binary" digest tests/data/digest.fa --digest expasy:trypsin --format count \
        > /dev/full 2> "$check_dir/full.err" || status=$?
    [[ $status -eq 1 ]]
    cmp -- "$check_dir/write-error.expected" "$check_dir/full.err"
    status=0
    "$binary" digest "$check_dir/many.fa" --digest expasy:trypsin --format tsv \
        > /dev/full 2> "$check_dir/full.err" || status=$?
    [[ $status -eq 1 ]]
    cmp -- "$check_dir/write-error.expected" "$check_dir/full.err"
    status=0
    "$binary" --unknown > "$check_dir/stderr-full.out" 2> /dev/full || status=$?
    [[ $status -eq 1 ]]
    [[ ! -s $check_dir/stderr-full.out ]]
else
    printf '%s\n' 'skipped: final-flush failure check requires /dev/full' >&2
fi

printf '%s\n' 'root checks passed'
