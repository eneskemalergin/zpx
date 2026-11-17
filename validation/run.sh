#!/usr/bin/env bash
# Deep checks of zpx on real proteomes: the long and heavy checks that
# `zig build test` leaves out. Nothing here is timed; bench/ times.
#
#   validation/run.sh [--full] [--allow-skip] [STAGE...]
#
# The run builds zpx from this checkout twice. The Debug build, with its bounds,
# overflow, and leak checks, runs the in-depth stages: determinism, faults,
# fuzz, oracle, and rules. The ReleaseFast build, the one that ships, runs the
# stages release and memory, and only when no Debug stage of the run has failed.
#
# STAGE is one of those seven; the default is all of them, in that order.
# Without --full the inputs are the human proteome and the fuzz targets run
# 100,000 mutations each; --full adds whole Swiss-Prot and runs 2,000,000. The
# inputs are the benchmark corpus (bench/lib/corpus/make.sh all), read from
# VALIDATION_DATA, by default bench/data. VALIDATION_JOBS (default 4) is the
# most checks and compiler jobs running at once.
#
# Prints one line per check, `pass`, `fail`, or `skip`, then the totals. Exits
# 1 when a check fails or, without --allow-skip, is skipped: a skip is never a
# pass.
set -euo pipefail
export LC_ALL=C

HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
REPO="$(dirname -- "$HERE")"
DATA="${VALIDATION_DATA:-$REPO/bench/data}"
JOBS="${VALIDATION_JOBS:-4}"
STAGES_ALL=(determinism faults fuzz oracle rules release memory)
# The stages of the build that ships, which wait for the Debug stages.
STAGES_RELEASE=" release memory "

full=false
allow_skip=false
stages=()
while (($# > 0)); do
    case "$1" in
        --full) full=true ;;
        --allow-skip) allow_skip=true ;;
        -h | --help) sed -n '2,/^set -euo pipefail$/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        determinism | faults | fuzz | oracle | rules | release | memory) stages+=("$1") ;;
        *) printf 'error: unknown argument: %s\n' "$1" >&2; exit 2 ;;
    esac
    shift
done
((${#stages[@]} > 0)) || stages=("${STAGES_ALL[@]}")
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || { printf 'error: VALIDATION_JOBS must be a positive count\n' >&2; exit 2; }

if $full; then TIERS=(human swissprot); else TIERS=(human); fi

# Every file the run writes goes under WORK. Each case gets a directory there
# with zpx's scratch parent inside it, so a scratch directory a job leaves
# behind is found, and stays for inspection.
WORK="$(mktemp -d /var/tmp/zpx-validation.XXXXXX)"
DEFINITION="$HERE/definition.json"

passed=0 failed=0 skipped=0
report() { # pass|fail|skip name [detail]
    case "$1" in
        pass) passed=$((passed + 1)) ;;
        fail) failed=$((failed + 1)) ;;
        skip) skipped=$((skipped + 1)) ;;
    esac
    printf '%-4s  %-12s  %s%s\n' "$1" "$STAGE" "$2" "${3:+  ($3)}"
}

# Sets INPUT to the FASTA file of a tier, or reports a skip when the corpus lacks it.
input() { # tier
    INPUT="$DATA/real/$1/whole.fasta"
    [[ -r "$INPUT" ]] || { report skip "$1" "no $INPUT; run bench/lib/corpus/make.sh all"; return 1; }
}

# One job per case, as `name|traits|MiB|arguments`. {in} is the input and
# {def} the definition file. Traits: `spills` for a job that takes --in-memory,
# `stdin` for one that reads its input once and so takes `-`. MiB is the peak
# memory the job's --help states, which holds for every input.
CASES=(
    "digest-rows|stdin|8|digest {in} --digest trypsin --missed 2 --length 7:50"
    "digest-semi|stdin|8|digest {in} --digest trypsin --missed 2 --length 7:50 --specificity semi --format count"
    "digest-forms|stdin|8|digest {in} --digest trypsin --missed 2 --length 7:50 --fixed [Carbamidomethyl]@C --variable [Oxidation]@M --max-variable 2 --format forms"
    "decoy-reverse|stdin|8|decoy {in}"
    "decoy-switch|stdin|8|decoy {in} --method reverse-switch --digest trypsin"
    "decoy-shuffle|stdin|8|decoy {in} --method shuffle --seed 7"
    "decoy-entrap|spills|55|decoy {in} --digest trypsin --entrapment-copies 1"
    "check|spills|6|check {in}"
    "check-peptides|spills|24|check {in} --definition {def}"
    "space|spills,stdin|40|space {in} --definition {def}"
)

# Fills ARGV with a case's arguments for one input.
case_argv() { # arguments input
    local word
    read -ra ARGV <<<"$1"
    for word in "${!ARGV[@]}"; do
        ARGV[word]="${ARGV[word]//\{in\}/$2}"
        ARGV[word]="${ARGV[word]//\{def\}/$DEFINITION}"
    done
}

# Builds zpx in one mode into WORK/MODE and prints the binary's path.
build_mode() { # Debug|ReleaseFast
    local prefix="$WORK/$1"
    if [[ ! -x "$prefix/bin/zpx" ]]; then
        (cd -- "$REPO" && zig build "-Doptimize=$1" -p "$prefix" "-j$JOBS") >"$WORK/build.$1.log" 2>&1 || return 1
    fi
    printf '%s\n' "$prefix/bin/zpx"
}

# A directory for one case's pipes and logs, with zpx's scratch parent inside.
# case_done removes it; scratch_left tells whether zpx left anything there, and
# then the directory stays.
case_begin() {
    CASE_WORK="$(mktemp -d "$WORK/case.XXXXXX")"
    mkdir -- "$CASE_WORK/tmp"
    export TMPDIR="$CASE_WORK/tmp"
}
scratch_left() { [[ -n "$(find "$TMPDIR" -mindepth 1 -maxdepth 1 -print -quit)" ]]; }
case_done() {
    find "$CASE_WORK" -maxdepth 1 \( -type f -o -type p \) -exec rm -f -- {} +
    rmdir -- "$CASE_WORK/tmp" "$CASE_WORK" 2>/dev/null || true
}

# Runs the case once as written (the base) and once per variant, all at the
# same time, and compares each variant's output with the base's byte for byte
# through pipes: nothing is stored, sorted, or hashed. A variant passes when
# its bytes equal the base's, both exit 0, and it wrote nothing to stderr,
# which is where a Debug build reports a leak.
#   variant [--rows] NAME BINARY STDIN ARG...   one variant, started at once
#   same_output LABEL BINARY ARG...             the base, then every verdict
# With --rows the variant is a table compared from its column header on,
# without the line above it that records the set definition, for a base that
# is no zpx and writes none.
VARIANT_NAMES=() VARIANT_PIDS=() VARIANT_RUNS=()
variant() {
    local rows=false
    if [[ "$1" == --rows ]]; then rows=true; shift; fi
    local n=${#VARIANT_NAMES[@]} name="$1" from="$3"
    local -a command=("$2" "${@:4}")
    VARIANT_NAMES+=("$name")
    mkfifo -- "$CASE_WORK/base.$n" "$CASE_WORK/variant.$n"
    (
        status=0
        if $rows; then
            set +e
            "${command[@]}" <"$from" 2>"$CASE_WORK/err.$n" | tail -n +2 >"$CASE_WORK/variant.$n"
            status="${PIPESTATUS[0]}"
        else
            "${command[@]}" <"$from" >"$CASE_WORK/variant.$n" 2>"$CASE_WORK/err.$n" || status=$?
        fi
        printf '%s\n' "$status" >"$CASE_WORK/status.$n"
    ) &
    VARIANT_RUNS+=($!)
    cmp -s -- "$CASE_WORK/base.$n" "$CASE_WORK/variant.$n" &
    VARIANT_PIDS+=($!)
}
same_output() {
    local label="$1" n differ status base_status detail
    local -a pipes=()
    for n in "${!VARIANT_NAMES[@]}"; do pipes+=("$CASE_WORK/base.$n"); done
    set +e
    # tee -p keeps feeding the other comparisons after one has seen a difference and left.
    "${@:2}" 2>"$CASE_WORK/err.base" | tee -p -- "${pipes[@]}" >/dev/null
    base_status="${PIPESTATUS[0]}"
    set -e
    for n in "${!VARIANT_NAMES[@]}"; do
        differ=0
        wait "${VARIANT_PIDS[n]}" || differ=$?
        wait "${VARIANT_RUNS[n]}" || true
        status="$(cat -- "$CASE_WORK/status.$n" 2>/dev/null || printf 'none')"
        detail=""
        ((base_status == 0)) || detail="the base exits $base_status: $(head -c 200 -- "$CASE_WORK/err.base")"
        [[ -n "$detail" || "$status" == 0 ]] || detail="exits $status: $(head -c 200 -- "$CASE_WORK/err.$n")"
        [[ -n "$detail" || "$differ" == 0 ]] || detail="its output differs from the base's"
        [[ -n "$detail" || ! -s "$CASE_WORK/err.$n" ]] || detail="writes to stderr: $(head -c 200 -- "$CASE_WORK/err.$n")"
        [[ -n "$detail" || ! -s "$CASE_WORK/err.base" ]] || detail="the base writes to stderr: $(head -c 200 -- "$CASE_WORK/err.base")"
        if [[ -z "$detail" ]]; then report pass "$label ${VARIANT_NAMES[n]}"; else report fail "$label ${VARIANT_NAMES[n]}" "$detail"; fi
    done
    if scratch_left; then report fail "$label scratch" "left under $TMPDIR"; fi
    VARIANT_NAMES=() VARIANT_PIDS=() VARIANT_RUNS=()
}

cleanup() {
    local mode
    for mode in Debug ReleaseFast; do
        [[ -d "$WORK/$mode" ]] || continue
        rm -f -- "$WORK/$mode/bin"/* "$WORK/build.$mode.log"
        rmdir -- "$WORK/$mode/bin" "$WORK/$mode" 2>/dev/null || true
    done
    rm -f -- "$WORK/oracle" "$WORK/build.oracle.log"
    rmdir -- "$WORK" 2>/dev/null || printf 'note: files were left under %s\n' "$WORK" >&2
}
trap cleanup EXIT

DEBUG="$(build_mode Debug)" || { printf 'error: the Debug build failed; see %s\n' "$WORK/build.Debug.log" >&2; exit 1; }
RELEASE="$(build_mode ReleaseFast)" || { printf 'error: the ReleaseFast build failed; see %s\n' "$WORK/build.ReleaseFast.log" >&2; exit 1; }
# The oracle keeps its bounds and overflow checks: ReleaseSafe.
ORACLE="$WORK/oracle"
(cd -- "$REPO" && zig build-exe "$HERE/oracle.zig" -OReleaseSafe "-femit-bin=$ORACLE" --cache-dir "$REPO/.zig-cache") >"$WORK/build.oracle.log" 2>&1 ||
    { printf 'error: the oracle build failed; see %s\n' "$WORK/build.oracle.log" >&2; exit 1; }
printf 'zpx %s at %s, %s\n' "$("$RELEASE" --version)" "$(git -C "$REPO" describe --always --dirty)" "$($full && printf 'full' || printf 'quick')"

for STAGE in "${STAGES_ALL[@]}"; do
    # shellcheck source=/dev/null
    source "$HERE/$STAGE.sh"
done
debug_failed=false
for STAGE in "${stages[@]}"; do
    if [[ "$STAGES_RELEASE" == *" $STAGE "* ]]; then
        if $debug_failed; then report skip "every check" "a Debug stage failed"; continue; fi
        "stage_$STAGE"
    else
        before=$failed
        "stage_$STAGE"
        ((failed == before)) || debug_failed=true
    fi
done
printf 'pass %d  fail %d  skip %d\n' "$passed" "$failed" "$skipped"
if ((failed > 0)) || { ((skipped > 0)) && ! $allow_skip; }; then exit 1; fi
