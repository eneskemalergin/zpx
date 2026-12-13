#!/usr/bin/env bash
# Benchmark core, sourced by bench/SUITE/run.sh. A suite declares its job,
# lanes, families, and inputs, and defines its facts function; this file
# checks every lane's output against the truth, times the lanes that passed in
# zebrac batches through zexec, keeps and reuses every result, and writes the
# report tables that report.sh and plot.py turn into the suite's README.
# Modes: run.sh help.
set -euo pipefail
export LC_ALL=C

BENCH="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
REPO="$(dirname -- "$BENCH")"
SUITE_DIR="$(cd -- "$(dirname -- "$0")" && pwd)"
SUITE="$(basename -- "$SUITE_DIR")"
RESULTS="$SUITE_DIR/results"
CACHE="$BENCH/cache"
# The corpus: real sources under real/ and synthetic shapes under shapes/, each
# source a directory of FASTA files with a manifest.tsv of their counts.
DATA="${BENCH_DATA:-$BENCH/data}"
# The subject binary; ZPX=PATH checks and times a build kept elsewhere.
ZPX_DEFAULT="$REPO/zig-out/bin/zpx"
ZPX="${ZPX:-$ZPX_DEFAULT}"
BENCH_CPU="${BENCH_CPU:-4}"
# A timed batch's cap, above what any tool takes: every tool has passed its
# check on that input under the check's cap. It is this high because the kernel
# scales vm.dirty_bytes to a scope's cap and pauses a program that writes past
# the share, so a small cap would time the pauses of the tools that write files.
BENCH_MEM="${BENCH_MEM:-64G}"
# Checks and edge runs are not measurements, so they run in parallel: up to
# BENCH_CHECK_CORES threads at once (a check is two, the lane and zpx beside
# it; an edge run is one), admitted while the memory caps of the running jobs
# fit BENCH_LIMIT_MEM. A check caps its lane at BENCH_CHECK_MEM (or the
# family's `memory`) and zpx at 256M; an edge run caps its lane at 2G (pyOpenMS
# holds 1.5 GiB on the 8 MiB sequence line).
BENCH_CHECK_CORES="${BENCH_CHECK_CORES:-8}"
BENCH_CHECK_MEM="${BENCH_CHECK_MEM:-1G}"
CHECK_ZPX_MEM=256M EDGE_MEM=2G
BENCH_MAX_CORES="${BENCH_MAX_CORES:-8}"
# BENCH_RUNS=N gives every batch N measured runs: a smoke run, which the
# report names as such. Unset, a batch takes 5 or its family's `runs N`.
# The most cores that any batch, and the most cores and memory that the check
# pool or one check, may take.
# A run that needs more raises these for that run alone.
BENCH_LIMIT_CORES="${BENCH_LIMIT_CORES:-8}"
BENCH_LIMIT_MEM="${BENCH_LIMIT_MEM:-8G}"

# Causes a lane may declare for a row it differs from zpx on (`differ`). Any
# other difference fails the lane's check.
CAUSES=" initiator-met ambiguity rare-residue proline-rule length-order mass-window terminal-kept mod-cap collision il-identity "
# The work every equal lane of a family does (`work`).
WORKS=" count list fasta facts sites "
LANE_CLASSES=" subject equal descriptive "
SHAPES_KNOWN=" circle square diamond triangle triangle-down plus star cross "

# --- logging ------------------------------------------------------------------
STAGE=run LOG_COLOR=""
[[ ! -t 2 ]] || LOG_COLOR=1
log() { # stage tag message
    local stamp color=""
    printf -v stamp '%(%H:%M:%S)T' -1
    if [[ -n "$LOG_COLOR" ]]; then
        case "$2" in FAIL | STOP) color=31 ;; WARN) color=33 ;; PASS | DONE) color=32 ;; CACHE | SKIP) color=2 ;; esac
    fi
    if [[ -n "$color" ]]; then
        printf '%s %-7s \e[%sm%-5s\e[0m %s\n' "$stamp" "$1" "$color" "$2" "$3" >&2
    else
        printf '%s %-7s %-5s %s\n' "$stamp" "$1" "$2" "$3" >&2
    fi
}
die() {
    log "$STAGE" STOP "$*"
    exit 1
}
duration() { if (($1 >= 60)); then printf '%d min %d s' $(($1 / 60)) $(($1 % 60)); else printf '%d s' "$1"; fi; }

# A run's own log file in results/logs/, with results/latest.log pointing at
# it, and its line in results/runs.tsv: start, end, mode, revision, batches
# timed and reused, highest load, outcome, and log. All of the run's stderr
# (log lines, build output, tool failures) goes through one awk that shows it
# and appends it, without color, to the log file; the exit trap writes the
# run's line and waits for that awk, also when a run stops.
LOG_FILE="" LOG_PID="" RUN_MODE="" RUN_T0=0 RUN_STARTED="" RUN_REV=""
run_start() { # mode
    local load
    RUN_MODE="$1" RUN_T0=$SECONDS
    mkdir -p -- "$RESULTS/logs"
    local stem n=1
    printf -v stem '%s/logs/%(%Y%m%d-%H%M%S)T-%s' "$RESULTS" -1 "$1"
    LOG_FILE="$stem.log"
    while [[ -e "$LOG_FILE" ]]; do n=$((n + 1)) LOG_FILE="$stem-$n.log"; done
    ln -sfn -- "logs/${LOG_FILE##*/}" "$RESULTS/latest.log"
    exec 2> >(awk -v file="$LOG_FILE" '{ print > "/dev/stderr"; line = $0; gsub(/\033\[[0-9;]*m/, "", line); print line >> file; fflush() }')
    LOG_PID=$!
    printf -v RUN_STARTED '%(%Y-%m-%d %H:%M:%S)T' -1
    RUN_REV="$(git -C "$REPO" rev-parse --short HEAD)"
    [[ -z "$(git -C "$REPO" status --porcelain -- src build.zig build.zig.zon bench tools | awk 'NR == 1')" ]] || RUN_REV+="+modified"
    read -r load _ </proc/loadavg
    trap 'run_end $?' EXIT
    log run START "$SUITE $1 at $RUN_REV, load $load; log ${LOG_FILE#"$REPO"/}"
    clear_stale_scratch
}
run_end() { # exit status
    local outcome=ok end batches=""
    ((${1:-0} == 0)) || outcome=stopped
    printf -v end '%(%Y-%m-%d %H:%M:%S)T' -1
    ((N_TIMED + N_CACHED == 0)) || batches=", $N_TIMED batches timed and $N_CACHED reused"
    log run END "$RUN_MODE $outcome after $(duration $((SECONDS - RUN_T0)))$batches"
    [[ -f "$RESULTS/runs.tsv" ]] || printf 'start\tend\tmode\trevision\ttimed\treused\tload_max\toutcome\tlog\n' >"$RESULTS/runs.tsv"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$RUN_STARTED" "$end" "$RUN_MODE" "$RUN_REV" "$N_TIMED" "$N_CACHED" \
        "${LOAD_MAX:--}" "$outcome" "${LOG_FILE##*/}" >>"$RESULTS/runs.tsv"
    exec 2>&-
    wait "$LOG_PID" 2>/dev/null || true
}

# --- registry -----------------------------------------------------------------
# Every tool a suite can use, one line each: id, path, the files or
# directories whose contents are part of the tool (adapters, pins), family,
# label, light and dark color, and marker shape. Color follows the
# implementation language: Zig orange for zpx, rust reds for Rust, pinks for
# C++, blues for Python, Go's cyan; tools of one language step lighter or
# darker and differ by shape. This order is the order of
# every table and legend unless a suite declares its own. BENCH_REGISTRY=FILE
# reads the same columns from FILE instead.
REGISTRY="$(cat <<'TOOLS'
id	path	deps	family	label	light	dark	shape
zpx	zig-out/bin/zpx	-	zpx	zpx	#f7a41d	#f7a41d	circle
sage-digest	tools/bin/sage-digest	-	sage	Sage	#b7410e	#e0703a	square
sage-space	tools/bin/sage-space	tools/adapters/sage/space.sh	sage	Sage	#b7410e	#e0703a	square
openms-digestor	tools/bin/Digestor	-	openms	OpenMS Digestor	#a61e4d	#f478a2	diamond
openms-decoydatabase	tools/bin/DecoyDatabase	-	openms	OpenMS DecoyDatabase	#a61e4d	#f478a2	triangle
openms-fileinfo	tools/bin/FileInfo	-	openms	OpenMS FileInfo	#a61e4d	#f478a2	triangle-down
pyteomics	tools/venv/bin/python	tools/requirements.txt,tools/adapters/python	pyteomics	Pyteomics	#3572a5	#6ea8e8	plus
pyopenms	tools/venv/bin/python	tools/requirements.txt,tools/adapters/python	pyopenms	pyOpenMS	#173e6e	#b3d1f5	star
pyopenms-entrapment	tools/venv/bin/python	tools/requirements.txt,tools/adapters/python	pyopenms	pyOpenMS shufflePeptides	#173e6e	#b3d1f5	star
crux	tools/bin/crux	-	crux	Crux	#d6336c	#f9a3c0	cross
rpg	tools/bin/rpg	tools/requirements.txt	rpg	RPG	#24496f	#8eb3dd	diamond
alphabase	tools/venv/bin/python	tools/requirements.txt,tools/adapters/python	alphabase	AlphaBase	#5b8fd0	#3d7cc9	triangle
decoypyrat	tools/bin/decoypyrat	tools/src/decoypyrat-1.0.1	decoypyrat	DecoyPyrat	#1f6f8b	#4fb3d1	circle
seqkit	tools/bin/seqkit	-	seqkit	seqkit	#007d9c	#00add8	square
TOOLS
)"
declare -A REG_PATH=() REG_DEPS=() REG_FAMILY=() REG_LABEL=() REG_LIGHT=() REG_DARK=() REG_SHAPE=() REG_ORDER=()
reg_n=0
while IFS=$'\t' read -r id path deps family label light dark shape; do
    [[ "$id" != id ]] || continue
    [[ "$path" == /* ]] || path="$REPO/$path"
    REG_PATH[$id]="$path" REG_DEPS[$id]="$deps" REG_FAMILY[$id]="$family" REG_LABEL[$id]="$label"
    REG_LIGHT[$id]="$light" REG_DARK[$id]="$dark" REG_SHAPE[$id]="$shape" REG_ORDER[$id]=$((reg_n++))
done < <(if [[ -n "${BENCH_REGISTRY:-}" ]]; then cat -- "$BENCH_REGISTRY"; else printf '%s\n' "$REGISTRY"; fi)
REG_PATH[zpx]="$ZPX"
# OpenMS tools read their shared data from the pinned source tree and keep
# their settings under the cache, not in the user's home.
# shellcheck disable=SC1091
source "$REPO/tools/versions.sh"
export OPENMS_DATA_PATH="${OPENMS_DATA_PATH:-$REPO/tools/src/$OPENMS_DIR/share/OpenMS}"
export OPENMS_HOME_PATH="${OPENMS_HOME_PATH:-$CACHE/openms-home}"

# --- declarations -------------------------------------------------------------
# Mistakes found while the suite declares are kept here and reported by
# validate, together with everything else, before any work.
DECL_ERRS=()
JOB="" TRUTH="" CUR_FAMILY="" FAMILIES=() LANES=()
declare -A LANE_CLASS=() LANE_TMPL=() LANE_NOTE=() LANE_HEADLINE=() LANE_OUTS=() LANE_OUTDIR=() LANE_CORES=() LANE_OF=()
declare -A DESCRIBE=() GROUP_OF=()
GROUP_LIST=()
declare -A FAM_TITLE=() FAM_WORK=() FAM_WORK_TEXT=() FAM_LANES=() FAM_INPUTS=() FAM_PARAMS=() FAM_VARY=()
declare -A FAM_MEM=() FAM_RUNS=() FAM_TIMING=() FAM_LOOK=() FAM_HEADING=() FAM_SHORT=() FAM_LEAD=() FAM_TMPL=() FAM_CMP=() FAM_PROFILE=() FAM_DIFFER=() DIFFER_TEXT=()

job() { JOB="$1"; }
truth() { TRUTH="$1"; }
# describe SOURCE "TEXT": how a report names a source. Every corpus source and
# every shape has a description already (default_descriptions); a suite
# declares one only to say something else.
describe() { DESCRIBE[$1]="$2"; }
# The corpus sources, from their UniProt proteome identifiers and release
# (lib/corpus/sources.tsv), and the shapes, from their catalog's description.
default_descriptions() {
    local id release url proteome rest
    while IFS=$'\t' read -r id release _ _ _ _ _ url; do
        [[ "$id" != id ]] || continue
        proteome="$(grep -o 'UP[0-9]\{9\}' <<<"$url" | head -1 || true)"
        case "$id" in
            swissprot) DESCRIBE[$id]="All of UniProtKB/Swiss-Prot, release $release" ;;
            human) DESCRIBE[$id]="Human reference proteome, one protein per gene (UniProt $proteome)" ;;
            mouse) DESCRIBE[$id]="Mouse reference proteome, every ambiguity code (UniProt $proteome)" ;;
            ecoli) DESCRIBE[$id]="E. coli reference proteome (UniProt $proteome)" ;;
            *) DESCRIBE[$id]="${id^} reference proteome (UniProt $proteome)" ;;
        esac
    done <"$BENCH/lib/corpus/sources.tsv"
    while IFS=$'\t' read -r id _ _ _ _ rest; do
        [[ "$id" != id ]] || continue
        DESCRIBE[$id]="$rest"
    done <"$BENCH/lib/shapes/shapes.tsv"
}
default_descriptions
# group "LABEL" SOURCES: the kinds of input the figures pool sources into.
group() {
    local src
    GROUP_LIST+=("$1")
    for src in ${2//,/ }; do GROUP_OF[$src]="$1"; done
}
# order LANES: this suite's table and legend order, ahead of the registry's.
order() {
    local name i=0
    for name in ${1//,/ }; do
        [[ -v "REG_ORDER[$name]" ]] || { DECL_ERRS+=("order: $name is not in the registry"); continue; }
        REG_ORDER[$name]=$((i++ - 1000))
    done
}
# lane NAME CLASS "TEMPLATE" [note=TEXT] [outputs=SUFFIXES] [outdir=NAME]
# [cores=N] [of=LANE] [headline-only]. CLASS is subject (zpx), equal (does the
# family's work and is ranked), or descriptive (shown with its note, never
# ranked). cores=N times the lane on N physical cores; of=LANE marks a thread
# variant of LANE.
lane() {
    local name="$1" class="$2" tmpl="$3" arg
    shift 3
    [[ -v "REG_PATH[$name]" ]] || DECL_ERRS+=("lane $name is not in the registry")
    LANES+=("$name")
    LANE_CLASS[$name]="$class" LANE_TMPL[$name]="$tmpl" LANE_NOTE[$name]="" LANE_HEADLINE[$name]=0
    for arg; do
        case "$arg" in
            note=*) LANE_NOTE[$name]="${arg#note=}" ;;
            headline-only) LANE_HEADLINE[$name]=1 ;;
            outputs=*) LANE_OUTS[$name]="${arg#outputs=}" ;;
            outdir=*) LANE_OUTDIR[$name]="${arg#outdir=}" ;;
            cores=*) LANE_CORES[$name]="${arg#cores=}" ;;
            of=*) LANE_OF[$name]="${arg#of=}" ;;
            *) DECL_ERRS+=("lane $name: unknown option $arg") ;;
        esac
    done
}
# family NAME "TITLE": one comparison with its own lanes, inputs, and work.
family() {
    local name="$1"
    FAMILIES+=("$name") CUR_FAMILY="$name"
    FAM_TITLE[$name]="${2:-}" FAM_WORK[$name]="" FAM_WORK_TEXT[$name]="" FAM_LANES[$name]="" FAM_INPUTS[$name]=""
    FAM_PARAMS[$name]="" FAM_VARY[$name]="" FAM_TIMING[$name]=on
    if [[ "$name" == screen* ]]; then FAM_LOOK[$name]=screen; else FAM_LOOK[$name]=main; fi
    FAM_HEADING[$name]="${2:-}" FAM_SHORT[$name]="$name" FAM_LEAD[$name]=""
}
# The declarations below belong to the family declared last.
in_family() {
    [[ -n "$CUR_FAMILY" ]] && return 0
    DECL_ERRS+=("$1 comes before any family")
    return 1
}
# work KIND "TEXT": what every equal lane of the family does.
work() { in_family work || return 0; FAM_WORK[$CUR_FAMILY]="$1" FAM_WORK_TEXT[$CUR_FAMILY]="${2:-}"; }
lanes() {
    in_family lanes || return 0
    local list="$1"
    [[ "$list" != all ]] || list="$(printf '%s,' "${LANES[@]}")"
    FAM_LANES[$CUR_FAMILY]="${list//,/ }"
}
# command LANE "TEMPLATE": the lane's command in this family.
command() { in_family command || return 0; FAM_TMPL[$CUR_FAMILY|$1]="$2"; }
# compare LANE "TEMPLATE": the command whose output the lane's check reads, when
# it differs from the timed one (rows instead of a count).
compare() { in_family compare || return 0; FAM_CMP[$CUR_FAMILY|$1]="$2"; }
# param NAME VALUE: {NAME} in this family's commands.
param() { in_family param || return 0; FAM_PARAMS[$CUR_FAMILY]+="$1=$2 "; }
# vary NAME V1,V2: one case per value on every input, the value in the case id.
vary() { in_family vary || return 0; FAM_VARY[$CUR_FAMILY]="$1 ${2//,/ }"; }
# memory SIZE: the memory cap of the family's checks, in place of BENCH_CHECK_MEM.
memory() { in_family memory || return 0; FAM_MEM[$CUR_FAMILY]="$1"; }
# input real|shape SOURCES TIERS: the family's inputs, every tier of every source.
input() { in_family input || return 0; FAM_INPUTS[$CUR_FAMILY]+="$*"$'\n'; }
# profile LANE PROFILE: the zpx profile whose rule matches the lane's rule.
profile() { in_family profile || return 0; FAM_PROFILE[$CUR_FAMILY|$1]="$2"; }
# causes NAME...: causes a suite's own classify function names, beside the
# shared ones, that its lanes may then declare with differ.
causes() { local c; for c; do CAUSES+="$c "; done; }
# differ LANE CAUSE "TEXT": a documented reason the lane's output differs from
# zpx's; rows of this cause pass the lane's check.
differ() {
    in_family differ || return 0
    FAM_DIFFER[$CUR_FAMILY|$1]+="$2 " DIFFER_TEXT[$CUR_FAMILY|$1|$2]="${3:-}"
}
# timing off: the family is checked and reported, never timed.
timing() { in_family timing || return 0; FAM_TIMING[$CUR_FAMILY]="$1"; }
# look KIND "HEADING" SHORT "LEAD": how the README shows the family. KIND is
# main (zpx's own time and memory, the others as multiples), param (a figure
# over the varied parameter), scaling (a sweep of input sizes), or table (the
# multiples alone). HEADING names its section (the title by default), SHORT
# its rows in shared tables and figures (the family's name by default), LEAD
# the line under the heading. A family without a look is main. A family named screen*
# is the screening of every candidate and takes no look.
look() {
    in_family look || return 0
    FAM_LOOK[$CUR_FAMILY]="$1"
    [[ -z "${2:-}" ]] || FAM_HEADING[$CUR_FAMILY]="$2"
    [[ -z "${3:-}" ]] || FAM_SHORT[$CUR_FAMILY]="$3"
    FAM_LEAD[$CUR_FAMILY]="${4:-}"
}
# runs N: every batch of the family takes N measured runs instead of 5 (a
# screening family takes 1, a family of long runs 3).
runs() { in_family runs || return 0; FAM_RUNS[$CUR_FAMILY]="$1"; }
# level heavy: the family runs only when BENCH_LEVEL=heavy. The routine level,
# run on every version, holds the rest: it must stay a few minutes a suite.
BENCH_LEVEL="${BENCH_LEVEL:-routine}"
level() {
    in_family level || return 0
    [[ "$1" == heavy ]] || { DECL_ERRS+=("family $CUR_FAMILY: level must be heavy"); return 0; }
    WORD[has_heavy]=yes
    [[ "$BENCH_LEVEL" != heavy ]] || return 0
    local kept=() f
    for f in "${FAMILIES[@]}"; do [[ "$f" == "$CUR_FAMILY" ]] || kept+=("$f"); done
    FAMILIES=("${kept[@]}")
}
# word KEY "TEXT": a phrase the report takes from the suite.
declare -A WORD=()
word() { WORD[$1]="$2"; }
# edges FAMILY: run that family's lanes, with their compare commands, on every
# edge input.
EDGE_FAMILY=""
edges() { EDGE_FAMILY="$1"; }
# extra NAME "COLUMNS": a suite's own untimed table, written to
# results/report/extra-NAME.tsv with these tab-separated columns. The suite
# defines extra_NAME_jobs, printing one job line per row, and extra_NAME_one,
# turning one job line into one row. Rows are cached in results/extra-NAME.tsv
# by the job line and the code that makes them (extra_NAME_one and every
# function it calls), and made in the check pool.
declare -a EXTRAS=()
declare -A EXTRA_HEAD=()
extra() { EXTRAS+=("$1"); EXTRA_HEAD[$1]="$2"; }
# rows unordered: the suite's facts are not protein rows in input order (a
# report's facts, by name), so every check compares sorted rows at once.
# Declared inside a family, it holds for that family alone.
ROWS_UNORDERED=""
declare -A FAM_UNORDERED=()
rows() {
    [[ "$1" == unordered ]] || DECL_ERRS+=("rows: unknown value $1")
    if [[ -n "$CUR_FAMILY" ]]; then FAM_UNORDERED[$CUR_FAMILY]=1; else ROWS_UNORDERED=1; fi
}
# The peptide section of a zpx decoy or check report, or of the overlap
# adapter's JSON, which writes the same shape: one `NAME TAB COUNT` row each.
peptide_section_rows() { # [file]
    jq -r '.peptides | "target-distinct\t\(.distinct.target)", "decoy-distinct\t\(.distinct.decoy)",
        "target-shared\t\(.shared.target)", "decoy-shared\t\(.shared.decoy)",
        "collisions-exact\t\(.collisions_exact)", "collisions-il\t\(.collisions_il)"' "${1:--}"
}
# edge_expect EDGE VERDICT: zpx's own verdict on an edge row in this suite,
# where its job sets a contract the shared row does not (a decoy job refuses
# a record already named as a decoy).
declare -A EDGE_EXPECT=()
edge_expect() { EDGE_EXPECT[$1]="$2"; }

# --- identities ---------------------------------------------------------------
# Programs and pinned files: size and content CRC, so rebuilding or
# reinstalling the same bytes keeps their checks and timings.
binid() { local f; for f; do printf '%s:%s\n' "$(stat -L -c %s -- "$f")" "$(cksum <"$f" | cut -d' ' -f1)"; done | paste -sd, -; }
# A directory: the CRC of every file in it, in name order.
dirid() { (cd -- "$1" && find . -type f -print0 | sort -z | xargs -0r cksum | cksum | cut -d' ' -f1); }
# The default zpx is what it is built from: the committed trees of src and
# build.zig, the package hashes in build.zig.zon, and the Zig version.
# Uncommitted changes, or ZPX=PATH, use the binary's bytes.
zpx_id() {
    local src="" build=""
    if [[ "$ZPX" == "$ZPX_DEFAULT" && -z "$(git -C "$REPO" status --porcelain -- src build.zig build.zig.zon 2>/dev/null | head -1)" ]]; then
        src="$(git -C "$REPO" rev-parse --short=12 HEAD:src 2>/dev/null)" build="$(git -C "$REPO" rev-parse --short=12 HEAD:build.zig 2>/dev/null)"
    fi
    if [[ -z "$src" || -z "$build" ]]; then
        binid "$ZPX"
        return
    fi
    printf 'src:%s:%s:%s:zig-%s\n' "$src" "$build" "$(sed -n 's/^ *\.hash = "\([^"]*\)",*$/\1/p' "$REPO/build.zig.zon" | paste -sd+ -)" "$ZIG_VERSION"
}
progid() { if [[ "$1" == "$ZPX" ]]; then zpx_id; else binid "$1"; fi; }
# A dependency directory counts by the files of it the command names (an
# adapter script among several), or whole when it names none, so a new
# adapter for one suite leaves every other lane of its tool as it was.
deps_id() { # registry deps field, [command]
    local dep path named
    [[ "$1" != - ]] || return 0
    for dep in ${1//,/ }; do
        path="$REPO/$dep"
        if [[ -d "$path" ]]; then
            named="$(grep -o "{tools}/${dep#tools/}/[A-Za-z0-9_./-]*" <<<"${2:-}" | sed "s|^{tools}/${dep#tools/}/||" | sort -u || true)"
            if [[ -n "$named" ]]; then
                printf '%s:%s\n' "$dep" "$(cd -- "$path" && cksum $named | cksum | cut -d' ' -f1)"
            else
                printf '%s:%s\n' "$dep" "$(dirid "$path")"
            fi
        else
            printf '%s:%s\n' "$dep" "$(binid "$path")"
        fi
    done | paste -sd, -
}
lane_tmpl() { printf '%s\n' "${FAM_TMPL[${2:-}|$1]:-${LANE_TMPL[$1]}}"; } # lane [family]
cmp_tmpl() { if [[ -v "FAM_CMP[$2|$1]" ]]; then printf '%s\n' "${FAM_CMP[$2|$1]}"; else lane_tmpl "$1" "$2"; fi; } # lane family
# A lane is its program, the files it depends on, and its command in the
# family, so a changed tool, adapter, pin, or command line checks and times it
# again, and nothing else does.
# Identities are computed once per run, in this shell, before any subshell
# needs them (warm_ids), because a subshell's memo dies with it.
declare -A LANE_ID_MEMO=()
ZIG_VERSION=""
warm_ids() {
    local fam name
    ZIG_VERSION="${ZIG_VERSION:-$(zig version)}"
    for name in "${LANES[@]}"; do
        lane_id "$name" >/dev/null
        for fam in "${FAMILIES[@]}"; do lane_id "$name" "$fam" >/dev/null; done
    done
}
lane_id() { # lane [family]
    local memo="$1|${2:-}"
    if [[ ! -v "LANE_ID_MEMO[$memo]" ]]; then
        local tmpl
        tmpl="$(lane_tmpl "$1" "${2:-}") $(cmp_tmpl "$1" "${2:-}" 2>/dev/null || true)"
        LANE_ID_MEMO[$memo]="$(progid "${REG_PATH[$1]}")#$(deps_id "${REG_DEPS[$1]}" "$tmpl")#$(printf '%s' "$(lane_tmpl "$1" "${2:-}")" | cksum | cut -d' ' -f1)"
    fi
    printf '%s\n' "${LANE_ID_MEMO[$memo]}"
}

# --- cases --------------------------------------------------------------------
# Every case: family, case id, path, records, residues, bytes, source, tier,
# kind, and parameters (NAME=VALUE;... in name order, - for none).
manifest_row() { # source directory, tier -> file records residues bytes
    [[ -r "$1/manifest.tsv" ]] || return 1
    awk -F'\t' -v t="$2" 'NR > 1 && $1 == t { print $2, $3, $4, $5; found = 1; exit } END { exit !found }' "$1/manifest.tsv"
}
sorted_params() { if [[ -z "$1" ]]; then printf -- '-\n'; else tr ';' '\n' <<<"$1" | sort | paste -sd';' -; fi; }
emit_cases() { # family id-stem path records residues bytes source tier kind
    local params="" kv vname vals v
    for kv in ${FAM_PARAMS[$1]}; do params+="${params:+;}$kv"; done
    read -r vname vals <<<"${FAM_VARY[$1]}"
    if [[ -z "$vname" ]]; then
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "$(sorted_params "$params")"
        return 0
    fi
    for v in $vals; do
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2:$vname=$v" "$3" "$4" "$5" "$6" "$7" "$8" "$9" \
            "$(sorted_params "${params:+$params;}$vname=$v")"
    done
}
all_cases() {
    local fam kind sources tiers src tier dir file rec res bytes
    for fam in "${FAMILIES[@]}"; do
        while read -r kind sources tiers; do
            [[ -n "$kind" ]] || continue
            case "$kind" in
                real) dir="$DATA/real" ;;
                shape) dir="$DATA/shapes" ;;
                *) die "family $fam: unknown input kind $kind" ;;
            esac
            for src in ${sources//,/ }; do
                for tier in ${tiers//,/ }; do
                    read -r file rec res bytes < <(manifest_row "$dir/$src" "$tier") || die "no manifest row: $kind $src $tier"
                    emit_cases "$fam" "$src:$tier" "$dir/$src/$file" "$rec" "$res" "$bytes" "$src" "$tier" "$kind"
                done
            done
        done <<<"${FAM_INPUTS[$fam]}"
    done
}
# CASES=REGEX keeps the cases whose FAMILY:ID it matches, in every mode.
cases() {
    if [[ -n "${CASES:-}" ]]; then
        all_cases | awk -F'\t' -v re="$CASES" '($1 ":" $2) ~ re'
    else
        all_cases
    fi
}

# --- validation ---------------------------------------------------------------
to_bytes() { # SIZE with an optional K, M, G, or T suffix
    local n="${1%[KMGT]}"
    case "$1" in
        *K) printf '%s\n' $((n << 10)) ;;
        *M) printf '%s\n' $((n << 20)) ;;
        *G) printf '%s\n' $((n << 30)) ;;
        *T) printf '%s\n' $((n << 40)) ;;
        *) printf '%s\n' "$n" ;;
    esac
}
size_ok() { [[ "$1" =~ ^[1-9][0-9]*[KMGT]?$ ]]; }
# A memory size that is well formed and within BENCH_LIMIT_MEM.
check_size() { # what size
    if ! size_ok "$2"; then
        errs+=("$1: $2 is not a byte count or K, M, G, T size")
    elif size_ok "$BENCH_LIMIT_MEM" && (($(to_bytes "$2") > $(to_bytes "$BENCH_LIMIT_MEM"))); then
        errs+=("$1: $2 is above BENCH_LIMIT_MEM ($BENCH_LIMIT_MEM)")
    fi
}
# Declaration mistakes stop every mode before any work, all of them at once.
validate() {
    local errs=("${DECL_ERRS[@]}") fam name src kv ph tmpl known subjects=0 key size cause
    local -A seen=()
    [[ -n "$JOB" ]] || errs+=("job is not declared")
    [[ -n "$TRUTH" ]] || errs+=("truth is not declared")
    [[ "$BENCH_CHECK_CORES" =~ ^[1-9][0-9]*$ ]] || errs+=("BENCH_CHECK_CORES must be a positive count")
    [[ ! "$BENCH_CHECK_CORES$BENCH_LIMIT_CORES" =~ ^[0-9]+$ ]] || ((BENCH_CHECK_CORES <= BENCH_LIMIT_CORES)) || errs+=("BENCH_CHECK_CORES $BENCH_CHECK_CORES is above BENCH_LIMIT_CORES ($BENCH_LIMIT_CORES)")
    check_size BENCH_CHECK_MEM "$BENCH_CHECK_MEM"
    [[ "$BENCH_CPU" =~ ^[0-9]+$ ]] || errs+=("BENCH_CPU must be a CPU number")
    if [[ "$BENCH_MAX_CORES" =~ ^[1-9][0-9]*$ && "$BENCH_LIMIT_CORES" =~ ^[1-9][0-9]*$ ]]; then
        ((BENCH_MAX_CORES <= BENCH_LIMIT_CORES)) || errs+=("BENCH_MAX_CORES $BENCH_MAX_CORES is above BENCH_LIMIT_CORES ($BENCH_LIMIT_CORES)")
    else
        errs+=("BENCH_MAX_CORES and BENCH_LIMIT_CORES must be positive counts")
    fi
    size_ok "$BENCH_LIMIT_MEM" || errs+=("BENCH_LIMIT_MEM: $BENCH_LIMIT_MEM is not a byte count or K, M, G, T size")
    size_ok "$BENCH_MEM" || errs+=("BENCH_MEM: $BENCH_MEM is not a byte count or K, M, G, T size")
    for name in "${LANES[@]}"; do
        [[ "$LANE_CLASSES" == *" ${LANE_CLASS[$name]} "* ]] || errs+=("lane $name: class ${LANE_CLASS[$name]} is not subject, equal, or descriptive")
        [[ "${LANE_CLASS[$name]}" != subject ]] || subjects=$((subjects + 1))
        [[ "${LANE_CLASS[$name]}" != subject || "$name" == zpx ]] || errs+=("lane $name: only zpx is the subject")
        [[ "${LANE_CLASS[$name]}" != descriptive || -n "${LANE_NOTE[$name]}" ]] || errs+=("lane $name: a descriptive lane needs note= with its reason")
        if [[ -v "LANE_CORES[$name]" ]]; then
            if [[ ! "${LANE_CORES[$name]}" =~ ^[1-9][0-9]*$ ]]; then
                errs+=("lane $name: cores=${LANE_CORES[$name]} is not a positive count")
            elif ((LANE_CORES[$name] > BENCH_MAX_CORES)); then
                errs+=("lane $name: cores=${LANE_CORES[$name]} is above BENCH_MAX_CORES ($BENCH_MAX_CORES)")
            fi
        fi
        [[ ! -v "LANE_OF[$name]" || -v "LANE_TMPL[${LANE_OF[$name]}]" ]] || errs+=("lane $name: of=${LANE_OF[$name]} names no declared lane")
        if [[ -v "REG_SHAPE[$name]" ]]; then
            [[ "$SHAPES_KNOWN" == *" ${REG_SHAPE[$name]} "* ]] || errs+=("tool $name: unknown shape ${REG_SHAPE[$name]}")
            [[ -n "${REG_LABEL[$name]}" ]] || errs+=("tool $name has no label")
        fi
    done
    ((subjects == 1)) || errs+=("exactly one subject lane must be declared, not $subjects")
    ((${#FAMILIES[@]})) || errs+=("no family declared")
    for fam in "${FAMILIES[@]}"; do
        [[ -z "${seen[$fam]:-}" ]] || errs+=("family $fam is declared twice")
        seen[$fam]=1
        [[ -n "${FAM_TITLE[$fam]}" ]] || errs+=("family $fam has no title")
        case "${FAM_LOOK[$fam]}" in
            screen) [[ "$fam" == screen* ]] || errs+=("family $fam: look screen belongs to a family named screen*") ;;
            main | param | scaling | table)
                [[ "$fam" != screen* ]] || errs+=("family $fam: a screening family takes no look")
                [[ "${FAM_LOOK[$fam]}" != param || -n "${FAM_VARY[$fam]}" ]] || errs+=("family $fam: look param needs a vary")
                ;;
            *) errs+=("family $fam: look must be main, param, scaling, or table") ;;
        esac
        [[ -n "${FAM_WORK[$fam]}" && "$WORKS" == *" ${FAM_WORK[$fam]} "* ]] || errs+=("family $fam: work must be one of${WORKS% }")
        [[ -n "${FAM_WORK_TEXT[$fam]}" ]] || errs+=("family $fam: work needs its text")
        [[ -n "${FAM_LANES[$fam]}" ]] || errs+=("family $fam declares no lanes")
        [[ -n "${FAM_INPUTS[$fam]}" ]] || errs+=("family $fam declares no inputs")
        [[ "${FAM_TIMING[$fam]}" =~ ^(on|off)$ ]] || errs+=("family $fam: timing must be off")
        [[ -z "${FAM_RUNS[$fam]:-}" || "${FAM_RUNS[$fam]}" =~ ^[0-9]*[13579]$ ]] || errs+=("family $fam: runs must be an odd count")
        [[ ! -v "FAM_MEM[$fam]" ]] || check_size "family $fam: memory" "${FAM_MEM[$fam]}"
        known=" bin in run tools definitions profile ${FAM_VARY[$fam]%% *} "
        for kv in ${FAM_PARAMS[$fam]}; do known+="${kv%%=*} "; done
        local looks=()
        for name in ${FAM_LANES[$fam]}; do
            if [[ ! -v "LANE_TMPL[$name]" ]]; then
                errs+=("family $fam: lane $name is not declared")
                continue
            fi
            tmpl="$(lane_tmpl "$name" "$fam") $(cmp_tmpl "$name" "$fam")"
            for ph in $(grep -o '{[a-z0-9_]*}' <<<"$tmpl" | tr -d '{}' || true); do
                [[ "$known" == *" $ph "* ]] || errs+=("family $fam: lane $name uses {$ph}, which no param line declares")
            done
            [[ ! -v "REG_LIGHT[$name]" ]] || looks+=("${REG_LIGHT[$name]}|${REG_SHAPE[$name]}|$name")
        done
        # Two tools of one figure need a color or a shape of their own.
        while read -r key; do
            [[ -z "$key" ]] || errs+=("family $fam: lanes ${key//,/ and } share a color and a shape")
        done < <(printf '%s\n' "${looks[@]}" | awk -F'|' '{ k = $1 "|" $2; names[k] = names[k] (names[k] == "" ? "" : ",") $3; n[k]++ } END { for (k in n) if (n[k] > 1) print names[k] }')
        [[ " ${FAM_LANES[$fam]} " == *" zpx "* ]] || errs+=("family $fam does not hold the zpx lane")
    done
    for key in "${!FAM_PROFILE[@]}"; do
        [[ " ${FAM_LANES[${key%%|*}]:-} " == *" ${key#*|} "* ]] || errs+=("family ${key%%|*}: profile names ${key#*|}, which is not one of its lanes")
    done
    for key in "${!FAM_DIFFER[@]}"; do
        [[ " ${FAM_LANES[${key%%|*}]:-} " == *" ${key#*|} "* ]] || errs+=("family ${key%%|*}: differ names ${key#*|}, which is not one of its lanes")
        for cause in ${FAM_DIFFER[$key]}; do
            [[ "$CAUSES" == *" $cause "* ]] || errs+=("family ${key%%|*}: lane ${key#*|}: unknown cause $cause")
            [[ -n "${DIFFER_TEXT[$key|$cause]}" ]] || errs+=("family ${key%%|*}: lane ${key#*|}: cause $cause needs its text")
        done
    done
    [[ -z "$EDGE_FAMILY" || -v "FAM_TITLE[$EDGE_FAMILY]" ]] || errs+=("edges: no family $EDGE_FAMILY")
    local kind sources tiers tier dir
    for fam in "${FAMILIES[@]}"; do
        while read -r kind sources tiers; do
            [[ -n "$kind" ]] || continue
            case "$kind" in
                real) dir="$DATA/real" ;;
                shape) dir="$DATA/shapes" ;;
                *) errs+=("family $fam: unknown input kind $kind"); continue ;;
            esac
            [[ -n "$tiers" ]] || errs+=("family $fam: input $kind $sources names no tier")
            for src in ${sources//,/ }; do
                [[ -n "${DESCRIBE[$src]:-}" ]] || errs+=("source $src has no describe line")
                for tier in ${tiers//,/ }; do
                    manifest_row "$dir/$src" "$tier" >/dev/null || errs+=("family $fam: no manifest row for $kind $src $tier")
                done
            done
        done <<<"${FAM_INPUTS[$fam]}"
    done
    ((${#errs[@]} == 0)) && return 0
    printf 'run.sh: %s\n' "${errs[@]}" | awk '!seen[$0]++' >&2
    exit 2
}

# --- init ---------------------------------------------------------------------
ISSUES=() STOPS=0
issue() { ISSUES+=("$1: $2"); [[ "$1" != stop ]] || STOPS=$((STOPS + 1)); }
# Cheap checks of the tools, the machine, and the inputs; nothing is started
# but zebrac and zig to read their versions.
run_init() {
    STAGE=init
    local c name bin dep paranoid uid ctl missing load i tag
    for c in awk cksum flock git systemd-run taskset zebrac zig; do
        builtin command -v "$c" >/dev/null || issue stop "$c not found"
    done
    # 0.6.0 and 0.6.1 count the CPU events of earlier runs too.
    [[ "$(zebrac --version 2>/dev/null)" =~ ^zebrac\ 0\.(6\.[2-9]|7\.[0-9]+)$ ]] || issue stop "zebrac 0.6.2 to 0.7.x expected"
    [[ "$(zig version 2>/dev/null)" == 0.16.0 ]] || issue stop "zig 0.16.0 expected"
    read -r paranoid </proc/sys/kernel/perf_event_paranoid
    ((paranoid <= 2)) || issue stop "perf_event_paranoid is $paranoid; zebrac needs 2 or lower"
    uid="$(id -u)"
    ctl="/sys/fs/cgroup/user.slice/user-$uid.slice/user@$uid.service/cgroup.subtree_control"
    [[ -S "${XDG_RUNTIME_DIR:-/run/user/$uid}/bus" && -r "$ctl" && "$(<"$ctl")" == *cpu*memory* ]] ||
        issue stop "the user systemd scope cannot apply cpu and memory limits"
    if [[ ! -x "$ZPX" ]]; then
        if [[ "$ZPX" == "$ZPX_DEFAULT" ]]; then issue note "zpx is not built; the mode builds it"; else issue stop "ZPX is not executable: $ZPX"; fi
    elif [[ "$ZPX" == "$ZPX_DEFAULT" && -n "$(find "$REPO/src" "$REPO/build.zig" "$REPO/build.zig.zon" -newer "$ZPX" -print -quit 2>/dev/null)" ]]; then
        issue note "zpx is older than its source; the mode rebuilds it"
    fi
    for name in "${LANES[@]}"; do
        [[ "$name" != zpx ]] || continue
        bin="${REG_PATH[$name]:-}"
        [[ -x "$bin" ]] || { issue lane "$name: ${bin#"$REPO"/} is not executable (tools/install.sh)"; continue; }
        [[ "${REG_DEPS[$name]}" != - ]] || continue
        for dep in ${REG_DEPS[$name]//,/ }; do
            [[ -e "$REPO/$dep" ]] || issue lane "$name: $dep is missing"
        done
    done
    missing="$(cases | cut -f3 | sort -u | while read -r p; do [[ -f "$p" ]] || printf '%s\n' "${p#"$REPO"/}"; done | awk 'NR <= 3')"
    [[ -z "$missing" ]] || issue stop "declared input missing: ${missing//$'\n'/, }"
    read -r load _ </proc/loadavg
    awk -v l="$load" -v c="$BENCH_LIMIT_CORES" 'BEGIN { exit !(l > c) }' && issue note "load average $load is above the $BENCH_LIMIT_CORES-core budget"
    for i in "${ISSUES[@]}"; do
        case "$i" in stop:*) tag=STOP ;; lane:*) tag=WARN ;; *) tag=NOTE ;; esac
        log init "$tag" "${i#*: }"
    done
    log init "$( ((STOPS)) && echo STOP || echo PASS)" "${#LANES[@]} lanes, ${#FAMILIES[@]} families, ${#ISSUES[@]} issues"
}

# --- builds -------------------------------------------------------------------
# The default zpx is built ReleaseFast before a check or a timing; Zig's cache
# makes that a no-op when nothing changed. ZPX=PATH is never built.
ensure_zpx() {
    STAGE=build
    [[ "$ZPX" == "$ZPX_DEFAULT" ]] || return 0
    log build RUN "zpx (ReleaseFast)"
    (cd "$REPO" && in_scope 200% 4G zig build -Doptimize=ReleaseFast -j2) || die "zpx did not build"
    LANE_ID_MEMO=()
    warm_ids
}

# The latest and the highest one-minute load seen at the run's stage boundaries and batch starts.
LOAD_MAX="" LOAD_NOW=""
note_load() {
    local load
    read -r load _ </proc/loadavg
    LOAD_NOW=$load
    if [[ -z "$LOAD_MAX" ]] || awk -v a="$load" -v b="$LOAD_MAX" 'BEGIN { exit !(a > b) }'; then LOAD_MAX="$load"; fi
}
# The report and the figures, from the report tables.
render() {
    STAGE=report
    [[ "${BENCH_RENDER:-1}" == 1 ]] || return 0
    [[ ! -f "$BENCH/lib/plot.py" ]] || OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "$REPO/tools/venv/bin/python" -I "$BENCH/lib/plot.py" "$REPORT_TABLES" "$RESULTS/figures"
    [[ ! -f "$BENCH/lib/report.sh" ]] || bash "$BENCH/lib/report.sh" "$SUITE_DIR"
}

# --- scopes -------------------------------------------------------------------
# Locks, resource scopes, and scratch directories.
# One run that times at a time on this machine, and checks beside it only in
# shared mode: timing takes the lock exclusively, checks take it shared. The
# lock is released when the process exits.
take_lock() { # shared|exclusive
    local mode=-s
    [[ "$1" == shared ]] || mode=-x
    exec 8>"${XDG_RUNTIME_DIR:-/run/user/$(id -u)}/zpx-bench.lock"
    flock -n "$mode" 8 || die "another benchmark run holds the execution lock"
}

# Runs a command in a transient systemd scope with a CPU quota and a memory
# cap, without swap, so a tool over its cap is killed instead of paging.
in_scope() { # quota memory command...
    local quota="$1" memory="$2"
    shift 2
    systemd-run --user --scope -q -p "CPUQuota=$quota" -p "MemoryMax=$memory" -p MemorySwapMax=0 -- "$@"
}

# The pool of parallel check and edge jobs: a job starts once its threads and
# memory cap fit beside the running ones (BENCH_CHECK_CORES, BENCH_LIMIT_MEM).
declare -A POOL_CORES=() POOL_BYTES=()
POOL_USED_CORES=0 POOL_USED_BYTES=0
pool_reap() {
    local done=""
    wait -n -p done "${!POOL_CORES[@]}" || true
    [[ -n "$done" && -v "POOL_CORES[$done]" ]] || return 0
    POOL_USED_CORES=$((POOL_USED_CORES - POOL_CORES[$done])) POOL_USED_BYTES=$((POOL_USED_BYTES - POOL_BYTES[$done]))
    unset "POOL_CORES[$done]" "POOL_BYTES[$done]"
}
pool_admit() { # cores bytes: waits until a job of that size fits
    local limit
    limit="$(to_bytes "$BENCH_LIMIT_MEM")"
    while ((${#POOL_CORES[@]} > 0 && (POOL_USED_CORES + $1 > BENCH_CHECK_CORES || POOL_USED_BYTES + $2 > limit))); do pool_reap; done
}
pool_add() { # pid cores bytes
    POOL_CORES[$1]="$2" POOL_BYTES[$1]="$3"
    POOL_USED_CORES=$((POOL_USED_CORES + $2)) POOL_USED_BYTES=$((POOL_USED_BYTES + $3))
}
pool_drain() { while ((${#POOL_CORES[@]} > 0)); do pool_reap; done; }

# A scratch directory under /var/tmp, removed by clear_scratch.
# Named after the run's process, so a later run can tell a stopped run's
# directories from a live one's.
scratch_dir() { mktemp -d "/var/tmp/zpx-run-$$-$1.XXXXXX"; }
# Removes the files a run left in its scratch directory and in the named
# subdirectories, then the directories. A subdirectory nobody named stays,
# with a note, instead of being removed blind.
clear_scratch() { # dir [subdirectory...]
    local dir="$1" sub
    shift
    for sub; do
        [[ -d "$dir/$sub" ]] || continue
        rm -f -- "$dir/$sub"/* "$dir/$sub"/.[!.]* 2>/dev/null || true
        rmdir -- "$dir/$sub" 2>/dev/null || log "$STAGE" WARN "kept unexpected outputs in $dir/$sub"
    done
    rm -f -- "$dir"/* "$dir"/.[!.]* 2>/dev/null || true
    rmdir -- "$dir" 2>/dev/null || log "$STAGE" WARN "kept unexpected outputs in $dir"
}
# The scratch directories of runs that stopped before clearing them: each
# job directory one level down, then the run's directory, file by file.
clear_stale_scratch() {
    local d pid sub n=0 name
    local -a outs=()
    for name in "${!LANE_OUTDIR[@]}"; do outs+=("run${LANE_OUTDIR[$name]}"); done
    for d in /var/tmp/zpx-run-*; do
        [[ -d "$d" ]] || continue
        pid="${d#/var/tmp/zpx-run-}" pid="${pid%%-*}"
        [[ ! -d "/proc/$pid" ]] || continue
        for sub in "$d"/*/; do [[ ! -d "$sub" ]] || clear_scratch "${sub%/}" "${outs[@]}"; done
        clear_scratch "$d" "${outs[@]}"
        n=$((n + 1))
    done
    ((n == 0)) || log run NOTE "cleared the scratch of $n stopped runs' directories"
}

# --- checks -------------------------------------------------------------------
# Every lane's output on every case against the truth, the cause of every row
# that differs, and every lane on every edge input. A lane is timed on a case
# only after its check there passed. The truth is the suite's truth_rows
# output when it defines that function (counts from the corpus manifest or the
# shape generator; zpx is checked too), and otherwise zpx's own output under
# the profile the suite declares for the lane (`profile LANE PROFILE` fills
# {profile}). The suite's facts function turns a lane's output, read on stdin,
# into canonical rows; LANE, FAMILY, CASE, PARAMS, and PROFILE (the zpx
# settings the lane is compared under) name what produced it,
# and RUN is the {run} prefix of the files a lane writes instead of printing.
CHECKS_FILE="$RESULTS/checks.tsv"
CHECKS_HEAD=$'key\tfamily\tcase\tlane\toutcome\tzpx_rows\tlane_rows\tdiffering\tcauses\tseconds\tnote'
# A lane's run in a check gets this long, in seconds.
BENCH_CHECK_TIMEOUT="${BENCH_CHECK_TIMEOUT:-3600}"

# Splits a command into ARRAY as zebrac does for timing: on spaces, a single-
# or double-quoted part kept whole ('no cleavage').
split_cmd() { # array command
    local -n into="$1"
    mapfile -d '' -t into < <(xargs printf '%s\0' <<<"$2")
}
# Fills a command template for one run. {definitions} is the directory of the
# definition files a profile names (bench/lib/definitions/NAME.json).
expand() { # template lane input params profile run
    local t="$1" kv
    t="${t//\{bin\}/${REG_PATH[$2]}}" t="${t//\{in\}/$3}" t="${t//\{tools\}/$REPO/tools}" t="${t//\{definitions\}/$BENCH/lib/definitions}"
    t="${t//\{run\}/$6}" t="${t//\{profile\}/$5}"
    if [[ "$4" != - ]]; then for kv in ${4//;/ }; do t="${t//\{${kv%%=*}\}/${kv#*=}}"; done; fi
    printf '%s\n' "$t"
}
# The code that decides a verdict: these functions and the suite's facts, so
# a changed fact or checker checks again and a changed report does not.
# The code that decides a verdict: these entry points and every function they
# call, found by name in their bodies (comments are not part of declare -f).
# Log, scratch, cache, and report code is skipped, so editing it keeps every
# cached check.
CHECK_ROOTS="check_one edge_one edge_verdict facts truth_rows classify"
# Declarations are skipped too: their names are ordinary words (lane, input,
# work) that check code uses, and what they declare reaches a verdict through
# the lane identities and parameters instead.
VERDICT_SKIP=" log note die duration scratch_dir clear_scratch job truth describe group order lane family in_family work lanes command compare param vary memory input profile differ timing runs look word edges causes edge_expect extra rows "
verdict_code() { # root function names...
    local -A defined=() seen=()
    local queue=() f w
    for f in $(compgen -A function); do defined[$f]=1; done
    for f; do [[ -z "${defined[$f]:-}" ]] || queue+=("$f"); done
    while ((${#queue[@]} > 0)); do
        f="${queue[0]}" queue=("${queue[@]:1}")
        [[ -z "${seen[$f]:-}" ]] || continue
        seen[$f]=1
        for w in $(declare -f "$f" | tr -c 'A-Za-z0-9_\n' ' '); do
            [[ -n "${defined[$w]:-}" && -z "${seen[$w]:-}" && "$VERDICT_SKIP" != *" $w "* ]] && queue+=("$w")
        done
    done
    for f in $(printf '%s\n' "${!seen[@]}" | sort); do declare -f "$f"; done
}
# The memory caps are part of it: a run killed at its cap fails its check.
# The fact scripts a suite's facts run (lib/*_facts.py) are verdict code too.
check_code_id() { { verdict_code $CHECK_ROOTS; cat -- "$BENCH"/lib/*_facts.py 2>/dev/null; printf '%s\n' "$BENCH_CHECK_MEM" "$CHECK_ZPX_MEM" "$EDGE_MEM"; } | cksum | cut -d' ' -f1; }
# The profile that makes zpx's rule the lane's, or the family's own.
lane_profile() { # family lane
    local p="${FAM_PROFILE[$1|$2]:-}" kv
    if [[ -z "$p" ]]; then
        for kv in ${FAM_PARAMS[$1]}; do [[ "${kv%%=*}" != profile ]] || p="${kv#*=}"; done
    fi
    printf '%s\n' "${p:--}"
}
check_key() { # family case path params lane
    local profile truth
    profile="$(lane_profile "$1" "$5")"
    if declare -F truth_rows >/dev/null; then truth=rows; else truth="$(lane_id zpx "$1")#$(cmp_tmpl zpx "$1" | cksum | cut -d' ' -f1)"; fi
    printf '%s|%s|%s|%s|%s|%s|%s|%s\n' "$5" "$(lane_id "$5" "$1")#$(cmp_tmpl "$5" "$1" | cksum | cut -d' ' -f1)" \
        "$(TZ=UTC stat -L -c '%s:%y:%i' -- "$3")" "$4" "$profile" "$truth" "$CHECK_CODE" "-"
}

# Runs one lane's compare command on one case into canonical, sorted rows.
# Prints the exit status and the seconds the command took.
lane_rows() { # family case path params lane profile work out
    local fam="$1" case="$2" path="$3" params="$4" name="$5" profile="$6" work="$7" out="$8" cmd t0 rc
    local -a argv
    cmd="$(expand "$(cmp_tmpl "$name" "$fam")" "$name" "$path" "$params" "$profile" "$work/run")"
    split_cmd argv "$cmd"
    t0="$(date +%s%N)"
    set +e
    local cap="${FAM_MEM[$fam]:-$BENCH_CHECK_MEM}"
    [[ "$name" != zpx ]] || cap="$CHECK_ZPX_MEM"
    (cd "$work" && in_scope 100% "$cap" timeout "$BENCH_CHECK_TIMEOUT" "${argv[@]}" 2>"$work/err.$name") |
        LANE="$name" FAMILY="$fam" CASE="$case" PARAMS="$params" PROFILE="$profile" RUN="$work/run" facts |
        LC_ALL=C sort -u --parallel=1 -S 200M -T "$work" >"$out"
    rc="${PIPESTATUS[0]}"
    set -e
    printf '%s %s\n' "$rc" "$((($(date +%s%N) - t0) / 1000000000))"
}
# The truth rows of one case for one profile, made once per run and shared by
# every lane that compares against them.
truth_file() { # family case path params profile -> path
    local fam="$1" case="$2" path="$3" params="$4" profile="$5" f part rc
    f="$RUN_WORK/truth.$(printf '%s|%s|%s|%s' "$fam" "$case" "$params" "$profile" | cksum | cut -d' ' -f1)"
    part="$f.part.$BASHPID"
    if [[ ! -f "$f" ]]; then
        if declare -F truth_rows >/dev/null; then
            FAMILY="$fam" CASE="$case" CASE_PATH="$path" PARAMS="$params" truth_rows | LC_ALL=C sort -u --parallel=1 -S 200M -T "$RUN_WORK" >"$part"
        else
            # Its own directory: zpx may write files beside its output ({run}), and
            # truths of other profiles are made at the same time.
            local work
            work="$(scratch_dir truth)"
            read -r rc _ < <(lane_rows "$fam" "$case" "$path" "$params" zpx "$profile" "$work" "$part")
            ((rc == 0)) || die "zpx failed on $fam $case with profile $profile: $(head -c 300 "$work/err.zpx")"
            clear_scratch "$work"
        fi
        mv -- "$part" "$f"
    fi
    printf '%s\n' "$f"
}

# The cause of every row that differs, from rows `zpx TAB ROW` (only in the
# truth) and `lane TAB ROW` (only in the lane's output). Prints `cause TAB
# rows` lines. A suite may define classify with the same contract; the
# default reads rows of `protein TAB peptide` and the proteins they come from.
classify_pairs() { # fasta
    awk -F'\t' '
        FNR == NR {
            side[NR] = $1; protein[NR] = $2; peptide[NR] = $3; n = NR
            need[$2] = 1
            on[$1 "\t" $2 "\t" $3] = 1
            next
        }
        /^>/ { id = substr($0, 2); sub(/[ \t].*/, "", id); keep = (id in need); next }
        keep { line = toupper($0); gsub(/[ \t\r]/, "", line); seq[id] = seq[id] line }
        END {
            for (i = 1; i <= n; i++) {
                p = peptide[i]; s = seq[protein[i]]; other = (side[i] == "zpx") ? "lane" : "zpx"
                at = index(s, p)
                before = (at > 1) ? substr(s, at - 1, 1) : ""
                after = substr(s, at + length(p), 1)
                folded = p; gsub(/I/, "L", folded)
                if (p ~ /[BJXZ]/) cause = "ambiguity"
                else if (p ~ /[UO]/) cause = "rare-residue"
                else if (at == 2 && substr(s, 1, 1) == "M") cause = "initiator-met"
                else if (at == 1 && substr(p, 1, 1) == "M" && (other "\t" protein[i] "\t" substr(p, 2)) in on) cause = "initiator-met"
                else if ((before ~ /[KR]/ && p ~ /^P/) || (p ~ /[KR]$/ && after == "P") || p ~ /[KR]P/) cause = "proline-rule"
                else if (folded != p || (other "\t" protein[i] "\t" folded) in on) cause = "il-identity"
                else cause = "unexplained"
                count[cause]++
            }
            for (c in count) printf "%s\t%d\n", c, count[c]
        }' - "$1" | sort
}

# Compares two streams of `protein TAB peptide` rows (or bare peptides, one
# block) whose proteins come in the input's order: the truth on fd 3 (ARGV 2),
# the lane on stdin. Each protein's rows are compared as sets as both streams
# reach it, so nothing is sorted or kept beyond one protein. Prints `zpx TAB
# ROW` and `lane TAB ROW` for rows only on one side, and writes the distinct
# row counts of each side to COUNTS. Exits 3 when a stream leaves input order
# or names a protein the input lacks: the caller then compares sorted files.
stream_diff() { # fasta truth counts
    gawk -F'\t' -v fasta="$1" -v truth="$2" -v counts="$3" '
        function key(line,   i) { i = index(line, "\t"); return i ? substr(line, 1, i - 1) : "" }
        function next_line(s,   r, line) {
            r = (s == "T") ? (getline line < truth) : (getline line < "/dev/stdin")
            if (r <= 0) { delete pend[s]; return 0 }
            pend[s] = line; return 1
        }
        # The next protein of stream S into SET; 0 at the end of the stream.
        function block(s, set,   id, o) {
            delete set
            if (!(s in pend)) return 0
            id = key(pend[s]); bid[s] = id
            if (id != "" && !(id in ord)) exit 3
            o = (id == "") ? 0 : ord[id]
            if (o <= last[s]) exit 3
            last[s] = o
            do { if (!(pend[s] in set)) { set[pend[s]] = 1; n[s]++ } } while (next_line(s) && key(pend[s]) == id)
            return 1
        }
        function rank(s) { return bid[s] == "" ? 0 : ord[bid[s]] }
        BEGIN {
            while ((getline line < fasta) > 0) if (substr(line, 1, 1) == ">") { id = substr(line, 2); sub(/[ \t].*/, "", id); if (!(id in ord)) ord[id] = ++no }
            last["T"] = last["L"] = -1
            next_line("T"); next_line("L")
            ht = block("T", ts); hl = block("L", ls)
            while (ht || hl) {
                if (ht && hl && bid["T"] == bid["L"]) {
                    for (r in ts) if (!(r in ls)) print "zpx\t" r
                    for (r in ls) if (!(r in ts)) print "lane\t" r
                    ht = block("T", ts); hl = block("L", ls)
                } else if (hl && (!ht || rank("L") < rank("T"))) {
                    for (r in ls) print "lane\t" r
                    hl = block("L", ls)
                } else {
                    for (r in ts) print "zpx\t" r
                    ht = block("T", ts)
                }
            }
            printf "%d %d\n", n["T"], n["L"] > counts
        }'
}
# The lane and zpx under the lane's profile, run side by side and compared by
# stream_diff into WORK/diff. Sets SC_RC (the lane's exit), SC_SECS, SC_TN, and
# SC_LN; fails when the streams need the sorted comparison instead.
stream_check() { # family case path params lane profile work
    local fam="$1" case="$2" path="$3" params="$4" name="$5" profile="$6" work="$7" zcmd lcmd t0 drc zpid zrc
    local -a zargv largv
    zcmd="$(expand "$(cmp_tmpl zpx "$fam")" zpx "$path" "$params" "$profile" "$work/zrun")"
    lcmd="$(expand "$(cmp_tmpl "$name" "$fam")" "$name" "$path" "$params" "$profile" "$work/run")"
    split_cmd zargv "$zcmd"
    split_cmd largv "$lcmd"
    t0="$(date +%s%N)"
    set +e
    exec 3< <(
        (cd "$work" && in_scope 100% "$CHECK_ZPX_MEM" timeout "$BENCH_CHECK_TIMEOUT" "${zargv[@]}" 2>"$work/err.zpx") |
            LANE=zpx FAMILY="$fam" CASE="$case" PARAMS="$params" PROFILE="$profile" RUN="$work/zrun" facts
        printf '%s\n' "${PIPESTATUS[0]}" >"$work/zrc"
    )
    zpid=$!
    (cd "$work" && in_scope 100% "${FAM_MEM[$fam]:-$BENCH_CHECK_MEM}" timeout "$BENCH_CHECK_TIMEOUT" "${largv[@]}" 2>"$work/err.$name") |
        LANE="$name" FAMILY="$fam" CASE="$case" PARAMS="$params" PROFILE="$profile" RUN="$work/run" facts |
        stream_diff "$path" /dev/fd/3 "$work/counts" >"$work/diff"
    SC_RC="${PIPESTATUS[0]}" drc="${PIPESTATUS[2]}"
    exec 3<&-
    wait "$zpid"
    set -e
    SC_SECS="$((($(date +%s%N) - t0) / 1000000000))"
    zrc="$(cat "$work/zrc" 2>/dev/null)"
    rm -f -- "$work/zrc"
    [[ "$drc" != 3 ]] || { rm -f -- "$work/diff" "$work/counts"; return 1; }
    ((zrc == 0)) || die "zpx failed on $fam $case with profile $profile: $(head -c 300 "$work/err.zpx")"
    ((drc == 0)) || die "the comparison of $name on $fam $case failed (exit $drc)"
    read -r SC_TN SC_LN <"$work/counts"
    rm -f -- "$work/counts"
}

# One check job: one lane on one case. Prints one checks.tsv row.
check_one() { # key family case path params lane
    local key="$1" fam="$2" case="$3" path="$4" params="$5" name="$6" profile truth work rc secs out_rows truth_rows_n diff causes note=-
    profile="$(lane_profile "$fam" "$name")"
    work="$(scratch_dir check)"
    local unordered="$ROWS_UNORDERED${FAM_UNORDERED[$fam]:-}"
    if ! declare -F truth_rows >/dev/null && [[ -z "$unordered" ]] && stream_check "$fam" "$case" "$path" "$params" "$name" "$profile" "$work"; then
        rc="$SC_RC" secs="$SC_SECS" truth_rows_n="$SC_TN" out_rows="$SC_LN"
    else
        declare -F truth_rows >/dev/null || [[ -n "$unordered" ]] || log check NOTE "$fam $case $name: rows out of input order, compared sorted"
        truth="$(truth_file "$fam" "$case" "$path" "$params" "$profile")"
        read -r rc secs < <(lane_rows "$fam" "$case" "$path" "$params" "$name" "$profile" "$work" "$work/rows")
        truth_rows_n="$(wc -l <"$truth")" out_rows="$(wc -l <"$work/rows")"
        ((rc != 0)) || LC_ALL=C comm -3 "$truth" "$work/rows" | awk -F'\t' 'BEGIN { OFS = "\t" } /^\t/ { $1 = "lane"; print; next } { print "zpx", $0 }' >"$work/diff"
        rm -f -- "$work/rows"
    fi
    if ((rc != 0)); then
        if ((rc == 137)); then note="killed at its memory cap (${FAM_MEM[$fam]:-$BENCH_CHECK_MEM})"
        elif ((rc == 124)); then note="stopped after ${BENCH_CHECK_TIMEOUT} s"
        else note="exit $rc: $(head -c 200 -- "$work/err.$name" | tr '\t\n' '  ')"; fi
        printf '%s\t%s\t%s\t%s\terror\t%s\t%s\t-\t-\t%s\t%s\n' "$key" "$fam" "$case" "$name" "$truth_rows_n" "$out_rows" "$secs" "$note"
    else
        diff="$(wc -l <"$work/diff")"
        causes=-
        if ((diff > 0)); then
            if declare -F classify >/dev/null; then
                causes="$(FAMILY="$fam" CASE="$case" CASE_PATH="$path" LANE="$name" classify <"$work/diff" | paste -sd, - | tr '\t' ':')"
            else
                causes="$(classify_pairs "$path" <"$work/diff" | paste -sd, - | tr '\t' ':')"
            fi
        fi
        printf '%s\t%s\t%s\t%s\tran\t%s\t%s\t%s\t%s\t%s\t-\n' "$key" "$fam" "$case" "$name" "$truth_rows_n" "$out_rows" "$diff" "${causes:--}" "$secs"
    fi
    clear_scratch "$work" ${LANE_OUTDIR[$name]:+run${LANE_OUTDIR[$name]}}
}

# pass when the lane ran and every differing row has a cause the suite
# declared for it; fail otherwise.
check_status() { # family lane outcome causes
    local c
    [[ "$3" == ran ]] || { printf 'fail\n'; return; }
    [[ "$4" != - ]] || { printf 'pass\n'; return; }
    for c in ${4//,/ }; do
        [[ " ${FAM_DIFFER[$1|$2]:-} " == *" ${c%%:*} "* ]] || { printf 'fail\n'; return; }
    done
    printf 'pass\n'
}

declare -A CHECK_ROW=()
# checks.tsv, then checks.tsv.new: the rows of a run that stopped before
# saving, each appended as its check ended, so a stopped run loses nothing.
load_checks() {
    local key rest f
    for f in "$CHECKS_FILE" "$CHECKS_FILE.new"; do
        [[ -f "$f" ]] || continue
        while IFS=$'\t' read -r key rest; do
            [[ "$key" != key ]] || continue
            CHECK_ROW[$key]="$key"$'\t'"$rest"
        done <"$f"
    done
}
save_checks() {
    { printf '%s\n' "$CHECKS_HEAD"; printf '%s\n' "${CHECK_ROW[@]}" | LC_ALL=C sort -t $'\t' -k2,2 -k3,3 -k4,4 -k1,1; } >"$CHECKS_FILE.part"
    mv -- "$CHECKS_FILE.part" "$CHECKS_FILE"
    rm -f -- "$CHECKS_FILE.new"
}
# Every (case, lane) pair to check, with its key: lanes of each case's family,
# and zpx too when the suite's truth is not zpx.
check_plan() {
    local fam case path params name
    while IFS=$'\t' read -r fam case path _ _ _ _ _ _ params; do
        for name in ${FAM_LANES[$fam]}; do
            [[ "$name" != zpx ]] || declare -F truth_rows >/dev/null || continue
            printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$(check_key "$fam" "$case" "$path" "$params" "$name")" "$fam" "$case" "$path" "$params" "$name"
        done
    done < <(cases)
}

run_checks() {
    STAGE=check
    local plan todo=() line key n=0 out fails=0 status row profile t0 bytes
    local -a todo_truth
    CHECK_CODE="$(check_code_id)"
    mkdir -p -- "$RESULTS"
    load_checks
    mapfile -t plan < <(check_plan)
    for line in "${plan[@]}"; do
        key="${line%%$'\t'*}"
        [[ -v "CHECK_ROW[$key]" ]] || todo+=("$line")
    done
    log check RUN "${#plan[@]} checks, $((${#plan[@]} - ${#todo[@]})) cached, ${#todo[@]} to run"
    if ((${#todo[@]})); then
        RUN_WORK="$(scratch_dir run)"
        out="$RUN_WORK/rows"
        mkdir -p -- "$out"
        # A suite's own truth files first, one at a time, so parallel lanes
        # share them; zpx's own output streams beside each lane instead.
        local -A made=()
        todo_truth=()
        if declare -F truth_rows >/dev/null; then todo_truth=("${todo[@]}"); fi
        for line in "${todo_truth[@]}"; do
            IFS=$'\t' read -r _ fam case path params name <<<"$line"
            profile="$(lane_profile "$fam" "$name")"
            [[ ! -v "made[$fam|$case|$profile]" ]] || continue
            made[$fam|$case|$profile]=1 t0=$SECONDS
            truth_file "$fam" "$case" "$path" "$params" "$profile" >/dev/null
            log check TRUTH "$fam $case --digest $profile in $(duration $((SECONDS - t0)))"
        done
        for line in "${todo[@]}"; do
            IFS=$'\t' read -r key fam case path params name <<<"$line"
            n=$((n + 1))
            bytes=$(($(to_bytes "${FAM_MEM[$fam]:-$BENCH_CHECK_MEM}") + $(to_bytes "$CHECK_ZPX_MEM")))
            pool_admit 2 "$bytes"
            {
                t0=$SECONDS
                check_one "$key" "$fam" "$case" "$path" "$params" "$name" >"$out/$n"
                [[ ! -s "$out/$n" ]] || cat -- "$out/$n" >>"$CHECKS_FILE.new"
                log check RAN "$n of ${#todo[@]}: $fam $case $name in $(duration $((SECONDS - t0)))"
            } &
            pool_add $! 2 "$bytes"
        done
        pool_drain
        # A new row replaces the one its family, case, and lane had before.
        local -A fresh=()
        for ((i = 1; i <= n; i++)); do
            row="$(cat "$out/$i")"
            [[ -n "$row" ]] || die "check job $i wrote no row"
            IFS=$'\t' read -r key fam case name _ <<<"$row"
            fresh[$fam|$case|$name]="$key"
            CHECK_ROW[$key]="$row"
        done
        for key in "${!CHECK_ROW[@]}"; do
            IFS=$'\t' read -r _ fam case name _ <<<"${CHECK_ROW[$key]}"
            [[ ! -v "fresh[$fam|$case|$name]" || "${fresh[$fam|$case|$name]}" == "$key" ]] || unset "CHECK_ROW[$key]"
        done
        save_checks
        for ((i = 1; i <= n; i++)); do rm -f -- "$out/$i"; done
        rmdir -- "$out"
        clear_scratch "$RUN_WORK"
    fi
    for line in "${plan[@]}"; do
        key="${line%%$'\t'*}"
        IFS=$'\t' read -r _ fam case name outcome zr lr diff causes secs note <<<"${CHECK_ROW[$key]}"
        status="$(check_status "$fam" "$name" "$outcome" "$causes")"
        if [[ "$status" == pass ]]; then
            if [[ "$causes" == - ]]; then log check PASS "$fam $case $name: $lr rows"; else log check PASS "$fam $case $name: $lr rows, causes $causes"; fi
        else
            fails=$((fails + 1))
            log check FAIL "$fam $case $name: ${note/#-/$diff rows differ ($causes)}"
        fi
    done
    log check "$( ((fails)) && echo FAIL || echo DONE)" "$((${#plan[@]} - fails)) of ${#plan[@]} checks pass"
}
# Whether a lane passed its check on a case, for the timing stage.
check_passed() { # family case path params lane
    local key row
    key="$(check_key "$1" "$2" "$3" "$4" "$5")"
    row="${CHECK_ROW[$key]:-}"
    [[ -n "$row" ]] || return 1
    IFS=$'\t' read -r _ _ _ _ outcome _ _ _ causes _ <<<"$row"
    [[ "$(check_status "$1" "$5" "$outcome" "$causes")" == pass ]]
}

# Every lane of the edge family on every edge input (make_edges writes them), with
# the family's compare command. A lane's verdict is right when it accepts a
# valid input and rejects a malformed one, wrong when it accepts a malformed
# one with exit 0, refused when it rejects a valid one, crash on a signal, and
# policy on a row where FASTA leaves the choice to the tool; zpx is held to
# its contract on every row.
EDGES_FILE="$RESULTS/edges.tsv"
# The edge inputs: small FASTA files, each valid, malformed, or a policy case
# where FASTA leaves the choice to the tool, with the verdict the zpx contract
# sets for strict reading (every job but check) and the fault lenient reading
# (check) names. Columns: name, kind, strict verdict, lenient fault, label.
EDGE_ROWS="$(cat <<'ROWS'
empty	valid	accept	clean	An empty file
blank-lines	valid	accept	clean	Blank lines between records
no-final-newline	valid	accept	clean	No newline after the last line
crlf	valid	accept	clean	CR LF line ends
lowercase	valid	accept	clean	Lowercase residues
padded-lines	valid	accept	clean	Spaces and tabs around sequence lines
empty-record-end	valid	accept	clean	A last record with no sequence
empty-record-middle	valid	accept	clean	A record with no sequence between two others
duplicate-identifier	valid	accept	clean	Two records with one identifier
byte-order-mark	valid	accept	clean	A UTF-8 byte-order mark before the first header
rare-residues	valid	accept	clean	Selenocysteine U and pyrrolysine O
ambiguity-codes	valid	accept	clean	Ambiguity codes B, J, X, Z
long-line	valid	accept	clean	One sequence line of 8 MiB
long-header	valid	accept	clean	A header of 1 MiB
utf8-description	valid	accept	clean	UTF-8 text in a description
tab-description	valid	accept	clean	A tab inside a description
merged-headers	valid	accept	clean	Headers merged with 0x01, as in NCBI nr
text-before-header	malformed	reject	sequence_before_header	A sequence line before the first header
empty-identifier	malformed	reject	empty_identifier	A header of spaces and a tab after >
bare-header	malformed	reject	empty_identifier	A header of > alone
control-identifier	malformed	reject	invalid_identifier_byte	A control byte in an identifier
control-description	malformed	reject	invalid_description_byte	A control byte in a description
cr-line-ends	malformed	reject	invalid_description_byte	CR line ends without LF
digit-in-sequence	malformed	reject	invalid_sequence_byte	A digit in a sequence
space-in-sequence	malformed	reject	invalid_sequence_byte	A space inside a sequence line
nul-in-sequence	malformed	reject	invalid_sequence_byte	A NUL byte in a sequence
non-ascii-sequence	malformed	reject	invalid_sequence_byte	A non-ASCII byte in a sequence
gzip-bytes	malformed	reject	sequence_before_header	A gzip file read as text
terminal-stop	policy	accept	clean	A stop * ending a sequence
internal-stop	policy	accept	clean	A stop * inside a sequence
gap	policy	reject	invalid_sequence_byte	A gap - in a sequence
comment-line	policy	reject	invalid_sequence_byte	A ; comment line inside a record
space-before-identifier	policy	accept	clean	A space between > and the identifier
tagged-record	policy	accept	clean	A record already named rev_
ROWS
)"
# Two ordinary records; most edge files change one byte or line of them.
EDGE_ONE='>sp|E1|EDGE_1 First edge record\nMKRAPEPTIDEKAAGW\n'
EDGE_TWO='>sp|E2|EDGE_2 Second edge record\nMAAKLLSTRWQ\n'
# A sequence line of N residues.
edge_residues() { awk -v n="$1" 'BEGIN { s = "ACDEFGHIKLMNPQRSTVWY"; while (n >= 20) { printf "%s", s; n -= 20 } printf "%s\n", substr(s, 1, n) }'; }

edge_bytes() { # name
    case "$1" in
        empty) : ;;
        tagged-record) printf "$EDGE_ONE"'>rev_sp|E2|EDGE_2 Already a decoy\nMAAKLLSTRWQ\n' ;;
        blank-lines) printf "\n$EDGE_ONE\n\n$EDGE_TWO\n" ;;
        no-final-newline) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nMAAKLLSTRWQ' ;;
        crlf) printf "$EDGE_ONE$EDGE_TWO" | sed 's/$/\r/' ;;
        lowercase) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nmaaklLSTRWQ\n' ;;
        padded-lines) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\n  MAAKL\t\nLSTRWQ  \n' ;;
        empty-record-end) printf "$EDGE_ONE"'>sp|E2|EDGE_2 No sequence\n' ;;
        empty-record-middle) printf "$EDGE_ONE"'>sp|E3|EDGE_3 No sequence\n'"$EDGE_TWO" ;;
        duplicate-identifier) printf "$EDGE_ONE"'>sp|E1|EDGE_1 Same identifier\nMAAKLLSTRWQ\n' ;;
        byte-order-mark) printf '\xef\xbb\xbf'"$EDGE_ONE$EDGE_TWO" ;;
        rare-residues) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Rare residues\nMAAKUUSTROWQ\n' ;;
        ambiguity-codes) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Ambiguity codes\nMABKJLSTXRZWQ\n' ;;
        long-line) printf "$EDGE_ONE"'>sp|E2|EDGE_2 One long line\n'; edge_residues 8388608 ;;
        long-header) printf '>sp|E1|EDGE_1 '; awk 'BEGIN { while (n++ < 1048576 / 8) printf "longtext" }'; printf '\nMKRAPEPTIDEK\n'"$EDGE_TWO" ;;
        utf8-description) printf '>sp|E1|EDGE_1 Prot\xc3\xa9ine \xce\xb1-chain\nMKRAPEPTIDEK\n'"$EDGE_TWO" ;;
        merged-headers) printf '>E1.1 First edge record\x01E1.2 First record elsewhere\nMKRAPEPTIDEK\n'"$EDGE_TWO" ;;
        tab-description) printf '>sp|E1|EDGE_1 First\tedge record\nMKRAPEPTIDEK\n'"$EDGE_TWO" ;;
        text-before-header) printf 'MKRAPEPTIDEK\n'"$EDGE_ONE$EDGE_TWO" ;;
        empty-identifier) printf "$EDGE_ONE"'>  \t\nMAAKLLSTRWQ\n' ;;
        bare-header) printf "$EDGE_ONE"'>\nMAAKLLSTRWQ\n' ;;
        control-identifier) printf "$EDGE_ONE"'>sp|E2\x01|EDGE_2 Second edge record\nMAAKLLSTRWQ\n' ;;
        control-description) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second\x07edge record\nMAAKLLSTRWQ\n' ;;
        cr-line-ends) printf "$EDGE_ONE$EDGE_TWO" | tr '\n' '\r' ;;
        digit-in-sequence) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nMAAKL1LSTRWQ\n' ;;
        space-in-sequence) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nMAAKL LSTRWQ\n' ;;
        nul-in-sequence) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nMAAKL\x00LSTRWQ\n' ;;
        non-ascii-sequence) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nMAAKL\xc3\xa9LSTRWQ\n' ;;
        internal-stop) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nMAAKL*LSTRWQ\n' ;;
        gzip-bytes) printf "$EDGE_ONE$EDGE_TWO" | gzip -cn ;;
        terminal-stop) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nMAAKLLSTRWQ*\n' ;;
        gap) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\nMAAKL--LSTRWQ\n' ;;
        comment-line) printf "$EDGE_ONE"'>sp|E2|EDGE_2 Second edge record\n;an old comment\nMAAKLLSTRWQ\n' ;;
        space-before-identifier) printf "$EDGE_ONE"'> sp|E2|EDGE_2 Second edge record\nMAAKLLSTRWQ\n' ;;
        *) die "no bytes for edge $1" ;;
    esac
}
# Writes every edge input to DATA/edges/, again whenever the rows or their
# bytes change.
make_edges() {
    local dir="$DATA/edges" key name
    key="$({ printf '%s\n' "$EDGE_ROWS"; declare -f edge_bytes; } | cksum | cut -d' ' -f1)"
    [[ "$(cat "$dir/edges.key" 2>/dev/null)" != "$key" ]] || return 0
    mkdir -p -- "$dir"
    rm -f -- "$dir/edges.key"
    while IFS=$'\t' read -r name _; do
        edge_bytes "$name" >"$dir/$name.fasta.part"
        mv -- "$dir/$name.fasta.part" "$dir/$name.fasta"
    done <<<"$EDGE_ROWS"
    printf '%s\n' "$key" >"$dir/edges.key"
}
edge_verdict() { # lane kind expected rc [cell]
    local name="$1" kind="$2" expected="$3" rc="$4" cell="${5:-}"
    if ((rc == 137)); then printf 'over-budget\n'; return; fi
    if [[ "$cell" == "reject: another reason" ]]; then printf 'wrong\n'; return; fi
    if ((rc > 128)); then printf 'crash\n'; return; fi
    if [[ "$kind" == policy && "$name" != zpx ]]; then printf 'policy\n'; return; fi
    if [[ "$expected" == accept ]]; then
        if ((rc == 0)); then printf 'right\n'; else printf 'refused\n'; fi
    else
        if ((rc == 0)); then printf 'wrong\n'; else printf 'right\n'; fi
    fi
}
run_edges() {
    [[ -n "$EDGE_FAMILY" ]] || return 0
    STAGE=edges
    local fam="$EDGE_FAMILY" params="" kv name edge kind expected label file key rc cell work total=0 ran=0 fails=0 verdict n=0 i
    local -a todo=()
    local -A have=()
    make_edges
    CHECK_CODE="${CHECK_CODE:-$(check_code_id)}"
    for kv in ${FAM_PARAMS[$fam]}; do params+="${params:+;}$kv"; done
    params="$(sorted_params "$params")"
    if [[ -f "$EDGES_FILE" ]]; then
        while IFS=$'\t' read -r key rest; do [[ "$key" == key ]] || have[$key]="$key"$'\t'"$rest"; done <"$EDGES_FILE"
    fi
    local -A prefix=() eid=() current=()
    for name in ${FAM_LANES[$fam]}; do prefix[$name]="$name|$(lane_id "$name" "$fam")#$(cmp_tmpl "$name" "$fam" | cksum | cut -d' ' -f1)"; done
    while IFS=$'\t' read -r edge _; do eid[$edge]="$(binid "$DATA/edges/$edge.fasta")"; done <<<"$EDGE_ROWS"
    while IFS=$'\t' read -r edge _; do
        for name in ${FAM_LANES[$fam]}; do
            key="${prefix[$name]}|$edge|${eid[$edge]}|$CHECK_CODE"
            current[$key]=1
            total=$((total + 1))
            [[ -v "have[$key]" ]] || todo+=("$key"$'\t'"$edge"$'\t'"$name")
        done
    done <<<"$EDGE_ROWS"
    if ((${#todo[@]})); then
        work="$(scratch_dir edges)"
        for i in "${todo[@]}"; do
            n=$((n + 1))
            pool_admit 1 "$(to_bytes "$EDGE_MEM")"
            edge_one "$i" "$fam" "$params" "$work" "$n" >"$work/row.$n" &
            pool_add $! 1 "$(to_bytes "$EDGE_MEM")"
        done
        pool_drain
        for ((i = 1; i <= n; i++)); do
            row="$(cat "$work/row.$i")"
            [[ -n "$row" ]] || die "edge job $i wrote no row"
            have[${row%%$'\t'*}]="$row"
            rm -f -- "$work/row.$i"
        done
        ran=$n
        clear_scratch "$work"
    fi
    while IFS=$'\t' read -r edge kind expected _ label; do
        expected="${EDGE_EXPECT[$edge]:-$expected}"
        for name in ${FAM_LANES[$fam]}; do
            [[ "$name" == zpx ]] || continue
            key="${prefix[$name]}|$edge|${eid[$edge]}|$CHECK_CODE"
            IFS=$'\t' read -r _ _ _ rc cell <<<"${have[$key]}"
            verdict="$(edge_verdict "$name" "$kind" "$expected" "$rc" "$cell")"
            if [[ "$verdict" != right ]]; then
                fails=$((fails + 1))
                log edges FAIL "zpx on $edge: $cell, expected $expected"
            fi
        done
    done <<<"$EDGE_ROWS"
    # Only the rows of the current lanes, inputs, and check code: one row per
    # edge and lane, so a reader never meets an older verdict.
    { printf 'key\tedge\tlane\trc\tcell\n'; for key in "${!current[@]}"; do [[ ! -v "have[$key]" ]] || printf '%s\n' "${have[$key]}"; done | LC_ALL=C sort -t $'\t' -k2,2 -k3,3; } >"$EDGES_FILE.part"
    mv -- "$EDGES_FILE.part" "$EDGES_FILE"
    log edges "$( ((fails)) && echo FAIL || echo DONE)" "$total lane runs on edge inputs, $ran run now; zpx off its contract on $fails"
    ((fails == 0))
}
# Every extra table's rows: cached rows for job lines already made by the
# same code, the rest made in the check pool, two threads and the check
# memory cap twice over each.
run_extras() {
    local name code jobs line key n t0 bytes out work f
    STAGE=extra
    for name in "${EXTRAS[@]}"; do
        declare -F "extra_${name}_jobs" "extra_${name}_one" >/dev/null || die "extra $name: the suite defines no extra_${name}_jobs or extra_${name}_one"
        code="$(verdict_code "extra_${name}_one" | cksum | cut -d' ' -f1)"
        local -A row=()
        local file="$RESULTS/extra-$name.tsv"
        for f in "$file" "$file.new"; do
            [[ -f "$f" ]] || continue
            while IFS=$'\t' read -r key line; do row[$key]="$line"; done <"$f"
        done
        mapfile -t jobs < <("extra_${name}_jobs")
        local -a todo=()
        for line in "${jobs[@]}"; do
            key="$(printf '%s|%s' "$code" "$line" | cksum | cut -d' ' -f1)"
            [[ -v "row[$key]" ]] || todo+=("$key"$'\t'"$line")
        done
        log extra RUN "$name: ${#jobs[@]} rows, $((${#jobs[@]} - ${#todo[@]})) cached, ${#todo[@]} to make"
        if [[ -n "${EXTRA_REUSE:-}" && ${#todo[@]} -gt 0 ]]; then
            log extra SKIP "$name: a report makes no rows; ${#todo[@]} wait for check or release"
            todo=()
        fi
        if ((${#todo[@]})); then
            work="$(scratch_dir extra)"
            bytes=$((2 * $(to_bytes "$BENCH_CHECK_MEM")))
            n=0
            for line in "${todo[@]}"; do
                n=$((n + 1))
                pool_admit 2 "$bytes"
                {
                    t0=$SECONDS
                    out="$("extra_${name}_one" "${line#*$'\t'}")" || out=""
                    if [[ -n "$out" ]]; then printf '%s\t%s\n' "${line%%$'\t'*}" "$out" >>"$file.new"; log extra RAN "$name $n of ${#todo[@]} in $(duration $((SECONDS - t0)))"
                    else log extra FAIL "$name: no row for ${line#*$'\t'}"; fi
                } &
                pool_add $! 2 "$bytes"
            done
            pool_drain
            clear_scratch "$work"
            [[ ! -f "$file.new" ]] || while IFS=$'\t' read -r key line; do row[$key]="$line"; done <"$file.new"
            { for key in "${!row[@]}"; do printf '%s\t%s\n' "$key" "${row[$key]}"; done; } | LC_ALL=C sort >"$file.part"
            mv -- "$file.part" "$file"
            rm -f -- "$file.new"
        fi
        # The rows of the current jobs, in job order, for the report.
        EXTRA_ROWS[$name]="$(for line in "${jobs[@]}"; do
            key="$(printf '%s|%s' "$code" "$line" | cksum | cut -d' ' -f1)"
            [[ ! -v "row[$key]" ]] || printf '%s\n' "${row[$key]}"
        done)"
        unset row
    done
}
declare -A EXTRA_ROWS=()

# One lane on one edge input, in its own subdirectory of the edge run's
# scratch. Prints one edges.tsv row.
edge_one() { # key-edge-lane fam params work n
    local key edge name fam="$2" params="$3" dir="$4/$5" cmd rc cell
    local -a argv
    IFS=$'\t' read -r key edge name <<<"$1"
    mkdir -p -- "$dir"
    cmd="$(expand "$(cmp_tmpl "$name" "$fam")" "$name" "$DATA/edges/$edge.fasta" "$params" "$(lane_profile "$fam" "$name")" "$dir/run")"
    split_cmd argv "$cmd"
    set +e
    (cd "$dir" && in_scope 100% "$EDGE_MEM" timeout 120 "${argv[@]}" >"$dir/edge.out" 2>&1)
    rc=$?
    set -e
    if ((rc == 0)); then cell=accept; elif ((rc == 137)); then cell="killed at cap"; elif ((rc > 128)); then cell="crash (signal $((rc - 128)))"; else cell=reject; fi
    # zpx must refuse a malformed input for the fault the row names, in its
    # error (strict jobs) or its report (check): any other failure is not the
    # contract.
    if [[ "$name" == zpx && "$cell" == reject ]]; then
        local fault pattern
        fault="$(awk -F'\t' -v e="$edge" '$1 == e { print $4; exit }' <<<"$EDGE_ROWS")"
        if [[ -n "$fault" && "$fault" != clean ]]; then
            # check's report names the fault (invalid_sequence_byte); a strict job's error line ends
            # in its code ([input.sequence-byte]).
            pattern="${fault//_/[_ ](FASTA )?}"
            code="${fault#invalid_}"
            code="${code//_/-}"
            grep -Eq -- "$pattern|\[input\.$code\]" "$dir/edge.out" || cell="reject: another reason"
        fi
    fi
    rm -f -- "$dir/edge.out"
    clear_scratch "$dir" ${LANE_OUTDIR[$name]:+run${LANE_OUTDIR[$name]}}
    printf '%s\t%s\t%s\t%s\t%s\n' "$key" "$edge" "$name" "$rc" "$cell"
}

# --- timing -------------------------------------------------------------------
# One zebrac batch per case, every lane through zexec, each batch kept under
# results/batches/ and reused while its identity holds.
ZEXEC="$CACHE/zexec"
BATCHES="$RESULTS/batches"
WARMUPS=1
# Measured runs for ab by the time one run of zpx takes: odd counts, since
# zebrac's median of an even count is the upper middle run.
runs_for() { # microseconds -> runs
    if [[ -n "${BENCH_RUNS:-}" ]]; then echo "$BENCH_RUNS"; return; fi
    if (($1 < 100000)); then echo 31; elif (($1 < 1000000)); then echo 21; elif (($1 < 10000000)); then echo 11; elif (($1 < 60000000)); then echo 5; else echo 3; fi
}

ensure_zexec() {
    if [[ ! -x "$ZEXEC" || "$BENCH/lib/zexec.zig" -nt "$ZEXEC" ]]; then
        log build RUN zexec
        mkdir -p -- "$CACHE"
        zig build-exe "$BENCH/lib/zexec.zig" -OReleaseSmall -fstrip -fsingle-threaded -target x86_64-linux-none -femit-bin="$ZEXEC"
    fi
}
# N physical cores from BENCH_CPU upward (then from 0), one CPU of each.
cpu_set() { # count -> comma-separated CPUs
    local n="$1" cpu first list="" got=0 last
    last=$(($(nproc --all) - 1))
    for cpu in $(seq "$BENCH_CPU" "$last") $(seq 0 $((BENCH_CPU - 1))); do
        first="$(sed 's/[,-].*//' "/sys/devices/system/cpu/cpu$cpu/topology/thread_siblings_list")"
        [[ "$first" == "$cpu" ]] || continue
        list+="${list:+,}$cpu" got=$((got + 1))
        ((got < n)) || break
    done
    ((got == n)) || die "the machine has fewer than $n physical cores from CPU $BENCH_CPU"
    printf '%s\n' "$list"
}
lane_cores() { printf '%s\n' "${LANE_CORES[$1]:-1}"; }
# The zexec command string of one lane in a batch: its per-run outputs go to
# OUT under @RUN@, which zexec removes after each run.
timed_spec() { # family lane input params dir out cpus
    local fam="$1" name="$2" spec suffix cmd
    cmd="$(expand "$(lane_tmpl "$name" "$fam")" "$name" "$3" "$4" "$(lane_profile "$fam" "$name")" "$6/@RUN@")"
    spec="$ZEXEC -r $5/$name.tsv -c $(cut -d, -f1-"$(lane_cores "$name")" <<<"$7")"
    local outs="${LANE_OUTS[$name]:-}"
    for suffix in ${outs//,/ }; do spec+=" -u $6/@RUN@$suffix"; done
    if [[ -n "${LANE_OUTDIR[$name]:-}" ]]; then spec+=" -m $6/@RUN@${LANE_OUTDIR[$name]} -D $6/@RUN@${LANE_OUTDIR[$name]}"; fi
    printf '%s -- %s\n' "$spec" "$cmd"
}

# Measured runs per release batch: 5, or the family's `runs N`; BENCH_RUNS
# overrides both. A fixed count keeps a batch's identity independent of how
# long anything took, so identical cases share one batch.
DEFAULT_RUNS=5

# The batch of one case into CASE_RUNS and CASE_LANES: zpx and every lane that
# passed its check there, so every ratio comes from one batch.
CASE_RUNS="" CASE_LANES=""
case_batch() { # family case path params
    local fam="$1" case="$2" path="$3" params="$4" name first
    first="$(cases | awk -F'\t' -v f="$fam" '$1 == f && !n++ { print $2 }')"
    CASE_LANES=zpx
    for name in ${FAM_LANES[$fam]}; do
        [[ "$name" != zpx ]] || continue
        [[ "${LANE_HEADLINE[$name]}" == 0 || "$case" == "$first" ]] || continue
        if ! check_passed "$fam" "$case" "$path" "$params" "$name"; then
            log time SKIP "$fam $case $name: its check did not pass"
            continue
        fi
        CASE_LANES+=" $name"
    done
    CASE_RUNS="${BENCH_RUNS:-${FAM_RUNS[$fam]:-$DEFAULT_RUNS}}"
}
batch_meta() { # family case path params runs lanes cpus memory
    local name
    printf 'family\t%s\ncase\t%s\ninput\t%s\nparams\t%s\nruns\t%s\nwarmups\t%s\ncpus\t%s\nmemory\t%s\nzexec\t%s\nzebrac\t%s\n' \
        "$1" "$2" "$(TZ=UTC stat -L -c '%s:%y:%i' -- "$3")" "$4" "$5" "$WARMUPS" "$7" "$8" "$(binid "$ZEXEC")" "$(zebrac --version)"
    for name in $6; do
        # Screening picks the candidates: it is timed again when a candidate
        # changes, not on every zpx build, so zpx's identity is left out.
        if [[ "$name" == zpx && "${FAM_LOOK[$1]}" == screen ]]; then printf 'lane\tzpx\tany\n'; continue; fi
        printf 'lane\t%s\t%s\n' "$name" "$(lane_id "$name" "$1")"
    done
}
# A batch is identified by what it ran, not by the family that asked for it:
# its meta without the family and case lines. Two families with the same
# input, parameters, run count, and lanes share one batch.
batch_id() { tail -n +3 <<<"$1" | cksum | cut -d' ' -f1; } # meta
batch_dir() { # family case meta
    printf '%s/%s.%s.%s\n' "$BATCHES" "$1" "$(tr -c 'A-Za-z0-9_.=-' '_' <<<"$2" | sed 's/_$//')" "$(batch_id "$3")"
}
# A timed batch of any family whose identity is META's, or nothing.
same_batch() { # meta
    local id d
    id="$(batch_id "$1")"
    for d in "$BATCHES"/*."$id"; do
        [[ -f "$d/summary.tsv" && "$(tail -n +3 "$d/meta.tsv" 2>/dev/null)" == "$(tail -n +3 <<<"$1")" ]] || continue
        printf '%s\n' "$d"
        return
    done
}

# Times one batch, or reuses it, and leaves summary.tsv in its directory,
# named in BATCH_DIR.
BATCH_DIR=""
run_batch() { # family case path params runs lanes
    local fam="$1" case="$2" path="$3" params="$4" runs="$5" lanes="$6" cores=1 name cpus mem meta dir out cmds=() rc
    for name in $lanes; do (($(lane_cores "$name") <= cores)) || cores="$(lane_cores "$name")"; done
    cpus="$(cpu_set "$cores")" mem="$BENCH_MEM"
    meta="$(batch_meta "$fam" "$case" "$path" "$params" "$runs" "$lanes" "$cpus" "$mem")"
    dir="$(batch_dir "$fam" "$case" "$meta")"
    local same
    same="$(same_batch "$meta")"
    if [[ -n "$same" ]]; then
        if [[ "$same" == "$dir" ]]; then log time CACHE "$fam $case: $lanes"; else log time CACHE "$fam $case: $lanes, the batch ${same##*/}"; fi
        N_CACHED=$((N_CACHED + 1))
        BATCH_DIR="$same"
        return
    fi
    BATCH_DIR=""
    if [[ "$TIME_MODE" != run ]]; then
        log time SKIP "$fam $case: not timed for these lanes yet"
        return
    fi
    mkdir -p -- "$dir"
    for name in $lanes; do rm -f -- "$dir/$name.tsv"; done
    out="$(scratch_dir out)"
    for name in $lanes; do cmds+=("$(timed_spec "$fam" "$name" "$path" "$params" "$dir" "$out" "$cpus")"); done
    log time RUN "$fam $case: $runs runs of $lanes on CPUs $cpus"
    cat -- "$path" >/dev/null
    note_load
    # The load as the batch starts, which the report states with its batches.
    printf '%s\n' "$LOAD_NOW" >"$dir/load"
    set +e
    (cd "$out" && in_scope "$((cores * 100))%" "$mem" taskset -c "$cpus" zebrac -q -w "$WARMUPS" -i "$runs" -a "$runs" -d 1 --json="$dir/zebrac.json.part" -- "${cmds[@]}")
    rc=$?
    set -e
    clear_scratch "$out"
    ((rc == 0)) || die "zebrac failed on $fam $case (exit $rc)"
    for name in $lanes; do
        [[ "$(wc -l <"$dir/$name.tsv")" == $((runs + WARMUPS)) ]] || die "$fam $case $name: $(wc -l <"$dir/$name.tsv") zexec lines for $((runs + WARMUPS)) runs"
        awk -F'\t' '$5 != 0 { exit 1 }' "$dir/$name.tsv" || die "$fam $case $name: a run failed"
    done
    mv -- "$dir/zebrac.json.part" "$dir/zebrac.json"
    summarize "$dir" "$lanes" >"$dir/summary.tsv.part"
    mv -- "$dir/summary.tsv.part" "$dir/summary.tsv"
    printf '%s\n' "$meta" >"$dir/meta.tsv"
    N_TIMED=$((N_TIMED + 1))
    BATCH_DIR="$dir"
}
# Medians of a batch: wall time, quartiles, and counters from zebrac, in
# command order; peak RSS, CPU time, and faults from zexec's lines, warmups
# left out.
SUMMARY_HEAD=$'lane\truns\tfailed\twall_ns\twall_q1_ns\twall_q3_ns\trss_kib\trss_min_kib\trss_max_kib\tcpu_us\tuser_us\tsys_us\tfaults\tinstructions\tcycles\tcache_misses\tbranch_misses'
column_median() { sort -n | awk '{ v[NR] = $1 } END { print (NR ? v[int((NR + 1) / 2)] : "-") }'; }
summarize() { # dir lanes
    local dir="$1" i=0 name z rss
    printf '%s\n' "$SUMMARY_HEAD"
    for name in $2; do
        z="$(jq -r --argjson i "$i" '.results[$i] | [.sample_count, .failed_sample_count, .wall_time.median, .wall_time.q1, .wall_time.q3, .instructions.median, .cpu_cycles.median, .cache_misses.median, .branch_misses.median] | map(if type == "number" then (floor | tostring) else "-" end) | join("\t")' "$dir/zebrac.json")"
        IFS=$'\t' read -r n failed wall q1 q3 ins cyc cmiss bmiss <<<"$z"
        tail -n +$((WARMUPS + 1)) "$dir/$name.tsv" >"$dir/$name.measured"
        rss="$(cut -f1 "$dir/$name.measured" | sort -n | awk '{ v[NR] = $1 } END { print v[int((NR + 1) / 2)] "\t" v[1] "\t" v[NR] }')"
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$n" "$failed" "$wall" "$q1" "$q3" "$rss" \
            "$(awk -F'\t' '{ print $2 + $3 }' "$dir/$name.measured" | column_median)" \
            "$(cut -f2 "$dir/$name.measured" | column_median)" "$(cut -f3 "$dir/$name.measured" | column_median)" \
            "$(cut -f4 "$dir/$name.measured" | column_median)" "$ins" "$cyc" "$cmiss" "$bmiss"
        rm -f -- "$dir/$name.measured"
        i=$((i + 1))
    done
}

# Every timed case, in case order. TIME_MODE=reuse reads stored batches and
# times nothing, for a report.
TIME_MODE=run N_TIMED=0 N_CACHED=0
CURRENT_BATCHES=()
run_timing() {
    STAGE=time
    local fam case path params runs lanes line planned=0
    ensure_zexec
    mkdir -p -- "$BATCHES"
    local -a all
    mapfile -t all < <(cases)
    for line in "${all[@]}"; do
        IFS=$'\t' read -r fam case path _ _ _ _ _ _ params <<<"$line"
        [[ "${FAM_TIMING[$fam]}" == on ]] || continue
        planned=$((planned + 1))
        case_batch "$fam" "$case" "$path" "$params"
        run_batch "$fam" "$case" "$path" "$params" "$CASE_RUNS" "$CASE_LANES"
        [[ -z "$BATCH_DIR" ]] || CURRENT_BATCHES+=("$fam"$'\t'"$case"$'\t'"$BATCH_DIR")
    done
    # A report never drops all its timings because another zebrac is installed.
    ((planned == 0 || ${#CURRENT_BATCHES[@]} > 0)) || [[ "$TIME_MODE" == run ]] ||
        die "no stored timings of $(zebrac --version); time the suite again, or put the zebrac that timed it first in PATH"
    log time DONE "$N_TIMED batches timed, $N_CACHED reused"
}

# --- report tables ------------------------------------------------------------
# The only files report.sh and plot.py read, in results/report/, written after
# the checks, the edge runs, and the timing stage.
REPORT_TABLES="$RESULTS/report"

# A tool's version: zpx's own, else NAME_VERSION from tools/versions.sh, else
# the pin of the package in tools/requirements.txt.
tool_version() { # lane
    local family="${REG_FAMILY[$1]}" var line
    if [[ "$1" == zpx ]]; then
        line="$("$ZPX" --version 2>/dev/null | awk 'NR == 1 { print $NF }')" || line=""
        printf '%s\n' "${line:--}"
        return
    fi
    var="$(tr 'a-z-' 'A-Z_' <<<"$family")_VERSION"
    line="$(sed -n "/^$var=/{s///p;q}" "$REPO/tools/versions.sh" 2>/dev/null)"
    if [[ -z "$line" ]]; then line="$(sed -n "/^$family==/I{s/^$family==//Ip;q}" "$REPO/tools/requirements.txt" 2>/dev/null)"; fi
    printf '%s\n' "${line:--}"
}
# One table file, written whole or not at all.
table() { # name; rows on stdin
    cat >"$REPORT_TABLES/$1.part"
    mv -- "$REPORT_TABLES/$1.part" "$REPORT_TABLES/$1"
}

write_tables() {
    STAGE=report
    local name fam case dir key row status outcome zr lr diff causes note c rest edge kind expected label rc cell order=0 cores command vary
    mkdir -p -- "$REPORT_TABLES"
    {
        printf 'key\tvalue\n'
        printf 'suite\t%s\ntitle\t%s\njob\t%s\ntruth\t%s\n' "$SUITE" "${WORD[title]:-$JOB}" "$JOB" "$TRUTH"
        printf 'zpx_version\t%s\n' "$(tool_version zpx)"
        printf 'level\t%s\n' "$BENCH_LEVEL"
        printf 'zpx_revision\t%s\n' "$(git -C "$REPO" log -1 --format=%h -- src build.zig build.zig.zon)"
        printf 'zpx_modified\t%s\n' "$([[ -z "$(git -C "$REPO" status --porcelain -- src build.zig build.zig.zon | head -1)" ]] && echo no || echo yes)"
        printf 'date\t%s\n' "$(date -u +%F)"
        printf 'cpu_model\t%s\n' "$(awk -F': ' '/^model name/ { print $2; exit }' /proc/cpuinfo)"
        printf 'kernel\t%s\n' "$(uname -r)"
        printf 'zebrac_version\t%s\n' "$(zebrac --version | awk '{ print $2 }')"
        printf 'zig_version\t%s\n' "$(zig version)"
        printf '%s\n' "${CURRENT_BATCHES[@]}" | awk -F'\t' '{ f = $3 "/load"; if ((getline l < f) > 0) { if (n == 0 || l < lo) lo = l; if (n == 0 || l > hi) hi = l; n++ } close(f) }
            END { printf "load_min\t%s\nload_max\t%s\n", n ? lo : "-", n ? hi : "-" }'
        printf 'batches\t%s\n' "$(printf '%s\n' "${CURRENT_BATCHES[@]}" | awk -F'\t' '{ n = split($3, p, "/"); printf "%s%s", sep, p[n]; sep = " " }')"
        if [[ -n "${BENCH_RUNS:-}" ]]; then
            printf 'runs_rule\t%s\n' "A smoke run: every batch took $BENCH_RUNS measured runs (BENCH_RUNS), whatever its time; not a result."
        else
            printf 'runs_rule\t%s\n' "Every lane of a case runs in one zebrac batch, in rotating order, after one warmup, for $DEFAULT_RUNS measured runs, or fewer where a family of long runs declares it; the Runs column gives each batch's count."
        fi
    } | table meta.tsv
    { printf 'key\tvalue\n'; for key in "${!WORD[@]}"; do printf '%s\t%s\n' "$key" "${WORD[$key]}"; done | sort; } | table words.tsv
    {
        printf 'lane\tlabel\ttool_family\tclass\tlight\tdark\tshape\tversion\tnote\torder\tcores\tof\tcommand\n'
        for name in "${LANES[@]}"; do
            order=$((order + 1))
            command="${LANE_TMPL[$name]//\{bin\}/${REG_PATH[$name]}}" command="${command//\{tools\}/tools}"
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "${REG_LABEL[$name]}" "${REG_FAMILY[$name]}" "${LANE_CLASS[$name]}" \
                "${REG_LIGHT[$name]}" "${REG_DARK[$name]}" "${REG_SHAPE[$name]}" "$(tool_version "$name")" "${LANE_NOTE[$name]:--}" "$order" \
                "$(lane_cores "$name")" "${LANE_OF[$name]:--}" "${command//"$REPO"\//}"
        done
    } | table lanes.tsv
    {
        printf 'family\ttitle\twork\twork_text\ttiming\tlook\theading\tshort\tlead\tvary\n'
        for fam in "${FAMILIES[@]}"; do
            vary="${FAM_VARY[$fam]%% *}"
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$fam" "${FAM_TITLE[$fam]}" "${FAM_WORK[$fam]}" "${FAM_WORK_TEXT[$fam]}" "${FAM_TIMING[$fam]}" \
                "${FAM_LOOK[$fam]}" "${FAM_HEADING[$fam]:--}" "${FAM_SHORT[$fam]:--}" "${FAM_LEAD[$fam]:--}" "${vary:--}"
        done
    } | table families.tsv
    {
        printf 'family\tcase\tsource\ttier\tkind\trecords\tresidues\tbytes\tgroup\tlabel\n'
        cases | while IFS=$'\t' read -r fam case _ rec res bytes src tier kind _; do
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$fam" "$case" "$src" "$tier" "$kind" "$rec" "$res" "$bytes" "${GROUP_OF[$src]:--}" "${DESCRIBE[$src]}"
        done
    } | table cases.tsv
    if ((${#CURRENT_BATCHES[@]})); then
        {
            printf 'family\tcase\t%s\n' "${SUMMARY_HEAD}"
            for row in "${CURRENT_BATCHES[@]}"; do
                IFS=$'\t' read -r fam case dir <<<"$row"
                tail -n +2 "$dir/summary.tsv" | awk -v f="$fam" -v c="$case" 'BEGIN { OFS = "\t" } { print f, c, $0 }'
            done
        } | table summary.tsv
    fi
    local -a plan
    mapfile -t plan < <(check_plan)
    if ((${#plan[@]})); then
        {
            printf 'family\tcase\tlane\tprofile\tstatus\tzpx_rows\tlane_rows\tdiffering\tnote\n'
            for row in "${plan[@]}"; do
                key="${row%%$'\t'*}"
                IFS=$'\t' read -r _ fam case _ _ name <<<"$row"
                if [[ -v "CHECK_ROW[$key]" ]]; then
                    IFS=$'\t' read -r _ _ _ _ outcome zr lr diff causes _ note <<<"${CHECK_ROW[$key]}"
                    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$fam" "$case" "$name" "$(lane_profile "$fam" "$name")" "$(check_status "$fam" "$name" "$outcome" "$causes")" "$zr" "$lr" "$diff" "$note"
                else
                    printf '%s\t%s\t%s\t%s\tskip\t-\t-\t-\tnot checked yet\n' "$fam" "$case" "$name" "$(lane_profile "$fam" "$name")"
                fi
            done
        } | table checks.tsv
        {
            printf 'family\tlane\tcause\trows\tdeclared\n'
            for row in "${plan[@]}"; do
                key="${row%%$'\t'*}"
                [[ -v "CHECK_ROW[$key]" ]] || continue
                IFS=$'\t' read -r _ fam _ _ _ name <<<"$row"
                IFS=$'\t' read -r _ _ _ _ _ _ _ _ causes _ <<<"${CHECK_ROW[$key]}"
                [[ "$causes" != - ]] || continue
                for c in ${causes//,/ }; do printf '%s\t%s\t%s\t%s\n' "$fam" "$name" "${c%%:*}" "${c##*:}"; done
            done | awk -F'\t' '{ k = $1 "\t" $2 "\t" $3; n[k] += $4 } END { for (k in n) print k "\t" n[k] }' | sort |
                while IFS=$'\t' read -r fam name c rows; do
                    [[ " ${FAM_DIFFER[$fam|$name]:-} " == *" $c "* ]] && printf '%s\t%s\t%s\t%s\tyes\n' "$fam" "$name" "$c" "$rows" || printf '%s\t%s\t%s\t%s\tno\n' "$fam" "$name" "$c" "$rows"
                done
        } | table causes.tsv
        [[ "$(wc -l <"$REPORT_TABLES/causes.tsv")" -gt 1 ]] || rm -f -- "$REPORT_TABLES/causes.tsv"
    fi
    if [[ -n "$EDGE_FAMILY" && -f "$EDGES_FILE" ]]; then
        {
            printf 'edge\tkind\tlabel\texpected\tlane\tverdict\tcell\n'
            while IFS=$'\t' read -r edge kind expected _ label; do
                expected="${EDGE_EXPECT[$edge]:-$expected}"
                        for name in ${FAM_LANES[$EDGE_FAMILY]}; do
                    row="$(awk -F'\t' -v e="$edge" -v l="$name" '$2 == e && $3 == l { print $4 "\t" $5; exit }' "$EDGES_FILE")"
                    [[ -n "$row" ]] || continue
                    IFS=$'\t' read -r rc cell <<<"$row"
                    status="$(edge_verdict "$name" "$kind" "$expected" "$rc" "$cell")"
                    [[ "$status" != wrong ]] || cell="wrong: accept"
                    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$edge" "$kind" "$label" "$expected" "$name" "$status" "$cell"
                done
            done <<<"$EDGE_ROWS"
        } | table edges.tsv
    fi
    for name in "${EXTRAS[@]}"; do
        [[ -n "${EXTRA_ROWS[$name]:-}" ]] || continue
        { printf '%s\n' "${EXTRA_HEAD[$name]}"; printf '%s\n' "${EXTRA_ROWS[$name]}"; } | table "extra-$name.tsv"
    done
    log report DONE "tables in ${REPORT_TABLES#"$REPO"/}"
}

# --- quick checks -------------------------------------------------------------
# The cases a development check times (picks), and two zpx builds against
# each other with an A/A control (ab).
PICKS_FILE="$RESULTS/picks.tsv"
AB_FILE="$RESULTS/ab.txt"

# Per family, the timed case where zpx leads its fastest equal rival by the
# least: the case a change is likeliest to lose, so a regression watch, not a
# showcase. Read from the report's summary table.
write_picks() {
    local summary="$REPORT_TABLES/summary.tsv"
    [[ -f "$summary" ]] || return 0
    awk -F'\t' 'NR == FNR { if (FNR > 1) class[$1] = $4; next }
        FNR == 1 { next }
        $3 == "zpx" { z[$1 "\t" $2] = $6; next }
        class[$3] == "equal" { k = $1 "\t" $2; if (!(k in best) || $6 < best[k]) { best[k] = $6; rival[k] = $3 } }
        END {
            print "family\tcase\trival\tlead"
            for (k in best) { if (!(k in z) || z[k] <= 0) continue; split(k, p, "\t"); lead = best[k] / z[k]
                if (!(p[1] in pick) || lead < low[p[1]]) { pick[p[1]] = k; low[p[1]] = lead; who[p[1]] = rival[k] } }
            for (f in pick) printf "%s\t%s\t%.3f\n", pick[f], who[f], low[f]
        }' "$REPORT_TABLES/lanes.tsv" "$summary" | { read -r head; printf '%s\n' "$head"; sort; } >"$PICKS_FILE.part"
    mv -- "$PICKS_FILE.part" "$PICKS_FILE"
}
pick_rows() {
    [[ -f "$PICKS_FILE" ]] || die "no picks yet; run release, which writes results/picks.tsv"
    tail -n +2 "$PICKS_FILE"
}
# The case line of a pick, from the declared cases.
pick_case() { cases | awk -F'\t' -v f="$1" -v c="$2" '$1 == f && $2 == c'; }

# A zpx build of a commit, made once and kept under bench/cache/bin/SHA/.
build_rev() { # rev -> binary
    local sha src bin
    sha="$(git -C "$REPO" rev-parse --verify "$1^{commit}")" || die "no commit $1"
    bin="$CACHE/bin/$sha/bin/zpx"
    if [[ ! -x "$bin" ]]; then
        src="$CACHE/src/$sha"
        if [[ ! -f "$src/build.zig" ]]; then
            mkdir -p -- "$src"
            git -C "$REPO" archive "$sha" | tar -x -C "$src"
        fi
        log build RUN "zpx at ${sha:0:12} (ReleaseFast)"
        (cd "$src" && in_scope 200% 4G zig build -Doptimize=ReleaseFast -j2 -p "$CACHE/bin/$sha" >&2) || die "zpx at ${sha:0:12} did not build"
    fi
    printf '%s\n' "$bin"
}

# Times commands in one zebrac batch through zexec and prints, per command,
# `wall_ns rss_kib instructions`. Used by ab and peer, which keep their own
# results.
quick_batch() { # dir runs cmd...
    local dir="$1" runs="$2" i=0 cmd out rc
    shift 2
    local -a specs=()
    mkdir -p -- "$dir"
    out="$(scratch_dir out)"
    for cmd; do
        rm -f -- "$dir/$i.tsv"
        specs+=("$ZEXEC -r $dir/$i.tsv -c $(cpu_set 1) -- $cmd")
        i=$((i + 1))
    done
    set +e
    (cd "$out" && in_scope 100% "$BENCH_MEM" taskset -c "$(cpu_set 1)" zebrac -q -w "$WARMUPS" -i "$runs" -a "$runs" -d 1 --json="$dir/zebrac.json" -- "${specs[@]}")
    rc=$?
    set -e
    clear_scratch "$out"
    ((rc == 0)) || die "zebrac failed (exit $rc)"
    for ((i = 0; i < $#; i++)); do
        printf '%s\t%s\t%s\n' "$(jq -r --argjson i "$i" '.results[$i].wall_time.median | floor' "$dir/zebrac.json")" \
            "$(tail -n +$((WARMUPS + 1)) "$dir/$i.tsv" | cut -f1 | column_median)" \
            "$(jq -r --argjson i "$i" '.results[$i].instructions.median // 0 | floor' "$dir/zebrac.json")"
    done
}

# Points the zpx lane at another build, so its commands and identity follow.
use_zpx() { REG_PATH[zpx]="$1" ZPX="$1"; LANE_ID_MEMO=(); warm_ids; }

# ab: build A (a commit) and B (the working tree, or a second commit); on each
# pick, check that A's and B's rows are the same, then time A, A again, and B
# in one batch, three batches in all. B is faster or slower only when its
# change passes twice the largest A/A spread and 3 percent; a time verdict
# whose instruction counts differ by under 1 percent is marked layout (where
# the linker placed the code). Memory differs only by more than the A/A
# spread plus one 256 KiB step.
run_ab() { # rev-a [rev-b]
    STAGE=ab
    local a b fam case path params runs line i dir work ch sp verdict mem_v am bm ai bi spread_kib wall
    a="$(build_rev "$1")"
    if [[ -n "${2:-}" ]]; then b="$(build_rev "$2")"; else ensure_zpx; b="$ZPX"; fi
    ensure_zexec
    {
        printf 'ab %s against %s, %s\n' "$1" "${2:-the working tree}" "$(date -u '+%F %H:%M')"
        printf 'case\tA ms\tB ms\tchange %%\tA/A %%\tinstr %%\tverdict\tA KiB\tB KiB\tmemory\n'
    } >"$AB_FILE.part"
    while IFS=$'\t' read -r fam case _ _; do
        line="$(pick_case "$fam" "$case")"
        [[ -n "$line" ]] || { log ab SKIP "$fam $case is no longer declared"; continue; }
        IFS=$'\t' read -r _ _ path _ _ _ _ _ _ params <<<"$line"
        work="$(scratch_dir ab)"
        use_zpx "$a"
        lane_rows "$fam" "$case" "$path" "$params" zpx "$(lane_profile "$fam" zpx)" "$work" "$work/a" >/dev/null
        use_zpx "$b"
        lane_rows "$fam" "$case" "$path" "$params" zpx "$(lane_profile "$fam" zpx)" "$work" "$work/b" >/dev/null
        if ! cmp -s "$work/a" "$work/b"; then
            log ab FAIL "$fam $case: A and B write different rows; not timed"
            clear_scratch "$work"
            continue
        fi
        clear_scratch "$work"
        local cmd_a cmd_b
        use_zpx "$a"
        cmd_a="$(expand "$(lane_tmpl zpx "$fam")" zpx "$path" "$params" "$(lane_profile "$fam" zpx)" -)"
        use_zpx "$b"
        cmd_b="$(expand "$(lane_tmpl zpx "$fam")" zpx "$path" "$params" "$(lane_profile "$fam" zpx)" -)"
        # The pick's own release batch gives zpx's time, and so the sample count.
        wall="$(awk -F'\t' -v f="$fam" -v c="$case" '$1 == f && $2 == c && $3 == "zpx" { print $6 }' "$REPORT_TABLES/summary.tsv" 2>/dev/null)"
        runs="$(runs_for "$((${wall:-1000000000} / 1000))")"
        dir="$RESULTS/ab/$fam.$(tr -c 'A-Za-z0-9_.=-' '_' <<<"$case" | sed 's/_$//')"
        local -a ch_all=() sp_all=() am_all=() bm_all=() ai_all=() bi_all=() wa=() wb=()
        for i in 1 2 3; do
            mapfile -t rows < <(quick_batch "$dir/$i" "$runs" "$cmd_a" "$cmd_a" "$cmd_b")
            IFS=$'\t' read -r a1 m1 i1 <<<"${rows[0]}"
            IFS=$'\t' read -r a2 m2 _ <<<"${rows[1]}"
            IFS=$'\t' read -r bb mb ib <<<"${rows[2]}"
            ch_all+=("$(awk -v a1="$a1" -v a2="$a2" -v b="$bb" 'BEGIN { printf "%.3f", 100 * (b / ((a1 + a2) / 2) - 1) }')")
            sp_all+=("$(awk -v a1="$a1" -v a2="$a2" 'BEGIN { d = a1 - a2; if (d < 0) d = -d; printf "%.3f", 100 * d / ((a1 + a2) / 2) }')")
            am_all+=("$m1" "$m2") bm_all+=("$mb") ai_all+=("$i1") bi_all+=("$ib") wa+=("$(((a1 + a2) / 2))") wb+=("$bb")
        done
        ch="$(printf '%s\n' "${ch_all[@]}" | column_median)"
        sp="$(printf '%s\n' "${sp_all[@]}" | sort -n | tail -1)"
        verdict="$(awk -v c="$ch" -v s="$sp" 'BEGIN { if (c < -2 * s && c < -3) print "faster"; else if (c > 2 * s && c > 3) print "slower"; else print "within noise" }')"
        ai="$(printf '%s\n' "${ai_all[@]}" | column_median)" bi="$(printf '%s\n' "${bi_all[@]}" | column_median)"
        local instr
        instr="$(awk -v a="$ai" -v b="$bi" 'BEGIN { if (a > 0) printf "%.2f", 100 * (b / a - 1); else print "-" }')"
        if [[ "$verdict" != "within noise" && "$instr" != - ]] && awk -v d="$instr" 'BEGIN { exit !(d < 1 && d > -1) }'; then verdict+=": layout"; fi
        am="$(printf '%s\n' "${am_all[@]}" | column_median)" bm="$(printf '%s\n' "${bm_all[@]}" | column_median)"
        spread_kib=$(($(printf '%s\n' "${am_all[@]}" | sort -n | tail -1) - $(printf '%s\n' "${am_all[@]}" | sort -n | head -1)))
        mem_v="$(awk -v a="$am" -v b="$bm" -v s="$spread_kib" 'BEGIN { d = b - a; if (d > s + 256) print "larger"; else if (-d > s + 256) print "smaller"; else print "same" }')"
        printf '%s %s\t%.1f\t%.1f\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$fam" "$case" \
            "$(printf '%s\n' "${wa[@]}" | column_median | awk '{ print $1 / 1e6 }')" "$(printf '%s\n' "${wb[@]}" | column_median | awk '{ print $1 / 1e6 }')" \
            "$ch" "$sp" "$instr" "$verdict" "$am" "$bm" "$mem_v" >>"$AB_FILE.part"
        log ab DONE "$fam $case: $verdict ($ch %, A/A $sp %), memory $mem_v"
    done < <(pick_rows)
    printf 'Change: B against the mean of the two A runs, the median of three batches. A/A: the largest spread between the two A runs.\n' >>"$AB_FILE.part"
    mv -- "$AB_FILE.part" "$AB_FILE"
    cat -- "$AB_FILE"
}


# The suite's fact functions: facts, and optionally truth_rows and classify.
# shellcheck disable=SC1091

# --- modes --------------------------------------------------------------------
usage() {
    cat <<USAGE
bench/$SUITE/run.sh MODE: ${JOB:-no job declared}

  init    check tools, versions, inputs, and the machine; runs nothing timed
  check   check every lane's output on every case against the truth, name the
          cause of every row that differs, and run every lane on the edge
          inputs; only new lane and input pairs run (results/checks.tsv)
  list    every case: family, id, path, records, residues, bytes, source,
          tier, kind, parameters
  release check, time every case not yet timed, write the report tables,
          the figures, and README.md; a repeat with nothing new takes seconds
  report  the report tables, figures, and README.md from stored checks and
          batches; times nothing
  ab REV [REV2]
          zpx at REV against the working tree (or REV2) on the picks: same
          rows first, then A, A again, and B in three batches; the acceptance
          check of a zpx change (results/ab.txt)
  summary the page across every suite, bench/README.md, and its figures, from
          each suite's stored report tables; times nothing
  help    this text

CASES=REGEX keeps only the cases whose FAMILY:ID it matches. ZPX=PATH uses
another zpx build. BENCH_DATA=DIR reads the corpus from DIR. BENCH_RUNS=N
times every batch N times, for a smoke run. Results and caches live in
bench/SUITE/results/ and bench/cache/, both ignored by git and reused.
USAGE
}
bench_main() {
    local mode="${1:-}" n
    mapfile -t LANES < <(for n in "${LANES[@]}"; do printf '%s %s\n' "${REG_ORDER[$n]:-9999}" "$n"; done | sort -n | cut -d' ' -f2)
    case "$mode" in
        "" | help | -h | --help) usage; return 0 ;;
        summary) bash "$BENCH/lib/summary.sh"; return 0 ;;
        init | list | check | release | report | ab) validate ;;
        *) usage >&2; exit 2 ;;
    esac
    case "$mode" in check | release | report | ab) warm_ids ;; esac
    case "$mode" in
        init)
            run_init
            ((STOPS == 0)) || exit 2
            # Notes inform; a lane issue (a peer missing) fails.
            [[ "${ISSUES[*]}" != *"lane: "* ]] || exit 1
            ;;
        list) cases ;;
        check)
            declare -F facts >/dev/null || die "the suite defines no facts function"
            run_init
            ((STOPS == 0)) || exit 2
            run_start check
            take_lock shared
            ensure_zpx
            run_checks
            run_edges
            run_extras
            ;;
        release)
            declare -F facts >/dev/null || die "the suite defines no facts function"
            run_init
            ((STOPS == 0)) || exit 2
            run_start release
            take_lock exclusive
            note_load
            ensure_zpx
            run_checks
            run_edges
            run_extras
            run_timing
            note_load
            write_tables
            write_picks
            render
            ;;
        ab)
            [[ -n "${2:-}" ]] || die "usage: run.sh ab REV [REV2]"
            run_init
            ((STOPS == 0)) || exit 2
            run_start ab
            take_lock exclusive
                    CHECK_CODE="$(check_code_id)"
            run_ab "$2" "${3:-}"
            ;;
        report)
            TIME_MODE=reuse
            CHECK_CODE="$(check_code_id)"
            load_checks
            # A report never publishes checks it does not have: every planned
            # check must be cached under the current check code.
            local missing
            missing="$(check_plan | while IFS=$'\t' read -r key _; do [[ -v "CHECK_ROW[$key]" ]] || echo x; done | wc -l)"
            ((missing == 0)) || die "$missing checks are not cached under the current check code; run check first"
            note_load
            EXTRA_REUSE=1 run_extras
            run_timing
            write_tables
            write_picks
            render
            ;;
    esac
}
