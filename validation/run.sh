#!/usr/bin/env bash
# Deep checks of zpx on real proteomes: the long and heavy checks that
# `zig build test` leaves out. Nothing here is timed; bench/ times.
#
#   validation/run.sh [--allow-skip] [STAGE...]
#
# The run builds zpx from this checkout twice. The Debug build, with its bounds,
# overflow, and leak checks, runs the in-depth stages: determinism, edges,
# faults, oracle, and rules. The ReleaseFast build, the one that ships, runs the
# stages release and memory, and only when no Debug stage of the run has failed.
# No job runs twice for one answer: Debug leaves the checksum of each output and
# the oracle its results, and the release stage compares with those.
#
# It runs once before a release; during the work, the tests of `zig build test`
# are the check. STAGE is one of those seven, run in that order; without one all
# seven run. Both builds run on four synthetic shapes and the human proteome, and
# the ReleaseFast build on whole Swiss-Prot too, where a Debug build would take
# hours.
# The inputs are the benchmark corpus (bench/lib/corpus/make.sh all), read from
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
STAGES_ALL=(determinism edges faults oracle rules release memory)
# The stages of the build that ships, which wait for the Debug stages.
STAGES_RELEASE=" release memory "

allow_skip=false
stages=()
while (($# > 0)); do
    case "$1" in
        --allow-skip) allow_skip=true ;;
        -h | --help) sed -n '2,/^set -euo pipefail$/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        determinism | edges | faults | oracle | rules | release | memory) stages+=("$1") ;;
        *) printf 'error: unknown argument: %s\n' "$1" >&2; exit 2 ;;
    esac
    shift
done
if ((${#stages[@]} == 0)); then
    stages=("${STAGES_ALL[@]}")
fi
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || { printf 'error: VALIDATION_JOBS must be a positive count\n' >&2; exit 2; }
[[ -x /usr/bin/time ]] || { printf 'error: needs GNU time at /usr/bin/time\n' >&2; exit 2; }

# The real proteomes the stages of each build loop over. The faults take
# FAULT_TIER: each of its cases ends at the first fault, so the size costs
# little, and a job writes scratch only when its input outgrows the memory it
# holds, which no 1 MB input does.
TIERS_DEBUG=(human) TIERS_RELEASE=(human swissprot)
FAULT_TIER=human
# The synthetic shapes of the corpus (bench/lib/shapes/make.sh): proteins of
# titin's length, low-complexity repeats whose peptides crowd a few masses,
# 30-residue proteins, and ambiguity codes. Every stage that loops over the
# inputs runs on them too; whatever holds for a proteome must hold for them. What
# makes a shape hostile does not grow with its size, so the stages take its
# 1 MB tier, and the memory stage, where size is the point, its 10 MB tier.
SHAPES=(titin repeats short ambiguous)
SHAPE_TIER=tiny
INPUTS_DEBUG=("${TIERS_DEBUG[@]}" "${SHAPES[@]}")
INPUTS_RELEASE=("${TIERS_RELEASE[@]}" "${SHAPES[@]}")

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

# Sets INPUT to the FASTA file of a real tier or a shape, or reports a skip when
# the corpus lacks it.
input() { # tier-or-shape
    if [[ "$1" == human || "$1" == swissprot ]]; then
        INPUT="$DATA/real/$1/whole.fasta"
        [[ -r "$INPUT" ]] || { report skip "$1" "no $INPUT; run bench/lib/corpus/make.sh all"; return 1; }
    else
        INPUT="$DATA/shapes/$1/$SHAPE_TIER.fasta"
        [[ -r "$INPUT" ]] || { report skip "$1" "no $INPUT; run bench/lib/shapes/make.sh $1"; return 1; }
    fi
}

# The settings of a search for HLA-presented peptides, which no single enzyme cuts: every span of a
# protein within a length window, here 8 to 12 residues for class I and 12 to 25 for class II.
HLA="--digest no-cleavage --specificity none --mass 500:5000 --variable [Oxidation]@M --max-variable 1 --decoys both-ends-reverse"

# One job per case, as `name|traits|MiB|arguments`. {in} is the input, {def}
# the definition file, and {out} the file a `file` job writes. Traits: `spills`
# for a job that takes --in-memory, `stdin` for one that reads its input once
# and so takes `-`, `file` for one that writes a file instead of standard
# output, which the stages that compare outputs read back (`run_file`), and `dense`
# for one with several peptides a residue, which skips whole Swiss-Prot, where it
# would write tens of gigabytes to scratch (`runs_on`). MiB is the peak
# memory the job may reach on any input: what its --help states, or for a job
# that holds one protein at a time and states no figure, 8.
CASES=(
    "digest-rows|stdin|8|digest {in} --digest trypsin --missed 2 --length 7:50"
    "digest-semi|stdin|8|digest {in} --digest trypsin --missed 2 --length 7:50 --specificity semi --format count"
    "digest-forms|stdin|8|digest {in} --digest trypsin --missed 2 --length 7:50 --fixed [Carbamidomethyl]@C --variable [Oxidation]@M --max-variable 2 --format forms"
    "digest-mass|stdin|8|digest {in} --digest trypsin --missed 2 --mass 500:5000 --fixed [Carbamidomethyl]@C"
    "digest-reject|stdin|8|digest {in} --digest trypsin --missed 1 --mass 500: --ambiguity reject --format count"
    "digest-asp-n|stdin|8|digest {in} --digest asp-n --missed 1 --length 7:30 --specificity semi --format count"
    "digest-fasta|stdin|8|digest {in} --digest lys-c --missed 1 --format fasta"
    "decoy-reverse|stdin|8|decoy {in}"
    "decoy-switch|stdin|8|decoy {in} --method reverse-switch --digest trypsin"
    "decoy-shuffle|stdin|8|decoy {in} --method shuffle --seed 7"
    "decoy-pseudo|stdin|8|decoy {in} --method pseudo-reverse --digest trypsin"
    "decoy-overlap|spills|40|decoy {in} --overlap {def} --report /dev/stdout"
    "decoy-entrap|spills|55|decoy {in} --digest trypsin --entrapment-copies 1"
    "check|spills|6|check {in}"
    "check-peptides|spills|24|check {in} --definition {def}"
    "space|spills,stdin|40|space {in} --definition {def}"
    "space-semi|spills,stdin,dense|40|space {in} --digest trypsin --specificity semi --missed 1 --length 7:30 --format count"
    "space-file|spills,stdin,file|40|space {in} --definition {def} --format mzpithos --output {out}"
    "space-hla2|spills,stdin,dense|40|space {in} $HLA --length 12:25 --format count"
    "space-hla1-file|spills,stdin,file,dense|40|space {in} $HLA --length 8:12 --format mzpithos --output {out}"
)

# Whether a case with these traits runs on an input.
runs_on() { # tier-or-shape traits
    [[ "$1" != swissprot || ",$2," != *,dense,* ]]
}

# Fills ARGV with a case's arguments for one input.
case_argv() { # arguments input
    local word
    read -ra ARGV <<<"$1"
    for word in "${!ARGV[@]}"; do
        ARGV[word]="${ARGV[word]//\{in\}/$2}"
        ARGV[word]="${ARGV[word]//\{def\}/$DEFINITION}"
        ARGV[word]="${ARGV[word]//\{out\}/$CASE_WORK/out.mzpithos}"
    done
}

# Runs a `file` case with an output path of its own, so runs of one case at the
# same time never share a file, and prints the file to standard output, so the
# stages that compare outputs compare its bytes.
run_file() { # binary arg...
    local word out status=0
    local -a argv=()
    out="$(mktemp -u "$CASE_WORK/file.XXXXXX")"
    for word in "$@"; do
        if [[ "$word" == "$CASE_WORK/out.mzpithos" ]]; then argv+=("$out"); else argv+=("$word"); fi
    done
    "${argv[@]}" || status=$?
    if ((status == 0)); then cat -- "$out" && rm -f -- "$out"; fi
    return "$status"
}

# Builds zpx in one mode into WORK/MODE and prints the binary's path.
build_mode() { # Debug|ReleaseFast
    local prefix="$WORK/$1"
    (cd -- "$REPO" && zig build "-Doptimize=$1" -p "$prefix" "-j$JOBS") >"$WORK/build.$1.log" 2>&1 || return 1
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

# Runs the case once (the base) and once per variant, all at the same time, and
# compares each variant's output with the base's byte for byte through pipes, so
# no output is stored. A variant passes when its bytes equal the base's, both
# exit 0, and it wrote nothing to stderr, which is where a Debug build reports a
# leak.
#   variant [--rows] NAME BINARY STDIN ARG...   one variant, started at once
#   same_output LABEL STDIN BINARY ARG...       the base, then every verdict
#   same_sum LABEL SUM STDIN BINARY ARG...      one run against a checksum
# With --rows the variant is a table compared from its column header on,
# without the line above it that records the set definition, for a base that
# is no zpx and writes none. same_output sets SUM to the checksum of the base's
# output, or to nothing when a check failed; a later stage compares its own run
# with that, so the base never runs again.
VARIANT_NAMES=() VARIANT_PIDS=() VARIANT_RUNS=() SUM=""
SUM_OF_NOTHING="$(sha256sum </dev/null)"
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
    local label="$1" n differ status base_status detail failed_before=$failed
    local -a pipes=()
    for n in "${!VARIANT_NAMES[@]}"; do pipes+=("$CASE_WORK/base.$n"); done
    set +e
    # tee -p keeps feeding the other comparisons after one has seen a difference and left.
    "${@:3}" <"$2" 2>"$CASE_WORK/err.base" | tee -p -- "${pipes[@]}" | sha256sum >"$CASE_WORK/sum.base"
    base_status="${PIPESTATUS[0]}"
    set -e
    SUM="$(cat -- "$CASE_WORK/sum.base")"
    for n in "${!VARIANT_NAMES[@]}"; do
        differ=0
        wait "${VARIANT_PIDS[n]}" || differ=$?
        wait "${VARIANT_RUNS[n]}" || true
        status="$(cat -- "$CASE_WORK/status.$n" 2>/dev/null || printf 'none')"
        detail=""
        ((base_status == 0)) || detail="the base exits $base_status: $(head -c 200 -- "$CASE_WORK/err.base")"
        # Two empty outputs are equal and prove nothing: every case writes something.
        [[ -n "$detail" || "$SUM" != "$SUM_OF_NOTHING" ]] || detail="the base writes nothing"
        [[ -n "$detail" || "$differ" == 0 ]] || detail="its output differs from the base's"
        [[ -n "$detail" || "$status" == 0 ]] || detail="exits $status: $(head -c 200 -- "$CASE_WORK/err.$n")"
        [[ -n "$detail" || ! -s "$CASE_WORK/err.$n" ]] || detail="writes to stderr: $(head -c 200 -- "$CASE_WORK/err.$n")"
        [[ -n "$detail" || ! -s "$CASE_WORK/err.base" ]] || detail="the base writes to stderr: $(head -c 200 -- "$CASE_WORK/err.base")"
        if [[ -z "$detail" ]]; then report pass "$label ${VARIANT_NAMES[n]}"; else report fail "$label ${VARIANT_NAMES[n]}" "$detail"; fi
    done
    if scratch_left; then report fail "$label scratch" "left under $TMPDIR"; fi
    ((failed == failed_before)) || SUM=""
    VARIANT_NAMES=() VARIANT_PIDS=() VARIANT_RUNS=()
}
same_sum() { # [--rows] label sum stdin binary arg...
    local from=1 label wanted input status sum detail=""
    if [[ "$1" == --rows ]]; then from=2; shift; fi
    label="$1" wanted="$2" input="$3"
    set +e
    "${@:4}" <"$input" 2>"$CASE_WORK/err.base" | tail -n "+$from" | sha256sum >"$CASE_WORK/sum.base"
    status="${PIPESTATUS[0]}"
    set -e
    sum="$(cat -- "$CASE_WORK/sum.base")"
    [[ "$status" == 0 ]] || detail="exits $status: $(head -c 200 -- "$CASE_WORK/err.base")"
    [[ -n "$detail" || ! -s "$CASE_WORK/err.base" ]] || detail="writes to stderr: $(head -c 200 -- "$CASE_WORK/err.base")"
    [[ -n "$detail" || "$sum" == "$wanted" ]] || detail="its output differs"
    if [[ -z "$detail" ]]; then report pass "$label"; else report fail "$label" "$detail"; fi
    if scratch_left; then report fail "$label scratch" "left under $TMPDIR"; fi
}

# Runs a command under GNU time, which writes its peak resident memory in KiB to
# CASE_WORK/peak.NAME, and reports whether that is within the case's limit.
measured() { # name command...
    /usr/bin/time -f '%M' -o "$CASE_WORK/peak.$1" "${@:2}"
}
peak_verdict() { # label name MiB
    local peak
    peak="$(tail -n 1 -- "$CASE_WORK/peak.$2")"
    if ((peak > $3 * 1024)); then
        report fail "$1" "peak $(awk -v k="$peak" 'BEGIN { printf "%.1f", k / 1024 }') MiB is over its $3 MiB"
    else
        report pass "$1" "peak $(awk -v k="$peak" 'BEGIN { printf "%.1f", k / 1024 }') of $3 MiB"
    fi
}

cleanup() {
    local mode status=$?
    for mode in Debug ReleaseFast; do
        [[ -d "${WORK:?}/$mode" ]] || continue
        rm -f -- "${WORK:?}/$mode/bin"/*
        rmdir -- "${WORK:?}/$mode/bin" "${WORK:?}/$mode" 2>/dev/null || true
    done
    rm -f -- "${WORK:?}/oracle" "${WORK:?}"/sum.* "${WORK:?}"/answer.*
    # A run that fails keeps its build logs, which its messages name.
    if ((status == 0)); then rm -f -- "${WORK:?}/build.Debug.log" "${WORK:?}/build.ReleaseFast.log" "${WORK:?}/build.oracle.log"; fi
    rmdir -- "${WORK:?}" 2>/dev/null || printf 'note: files were left under %s\n' "$WORK" >&2
}
trap cleanup EXIT

DEBUG="$(build_mode Debug)" || { printf 'error: the Debug build failed; see %s\n' "$WORK/build.Debug.log" >&2; exit 1; }
RELEASE="$(build_mode ReleaseFast)" || { printf 'error: the ReleaseFast build failed; see %s\n' "$WORK/build.ReleaseFast.log" >&2; exit 1; }
# The oracle keeps its bounds and overflow checks: ReleaseSafe.
ORACLE="$WORK/oracle"
(cd -- "$REPO" && zig build-exe "$HERE/oracle.zig" -OReleaseSafe "-femit-bin=$ORACLE" --cache-dir "$REPO/.zig-cache") >"$WORK/build.oracle.log" 2>&1 ||
    { printf 'error: the oracle build failed; see %s\n' "$WORK/build.oracle.log" >&2; exit 1; }
printf 'zpx %s at %s\n' "$("$RELEASE" --version)" "$(git -C "$REPO" describe --always --dirty)"

for STAGE in "${STAGES_ALL[@]}"; do
    # shellcheck source=/dev/null
    source "$HERE/$STAGE.sh"
done
debug_failed=false
for STAGE in "${STAGES_ALL[@]}"; do
    [[ " ${stages[*]} " == *" $STAGE "* ]] || continue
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
