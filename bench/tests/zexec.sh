#!/usr/bin/env bash
# Checks zexec: the usage line, argument and environment passing, exit status
# and signals, the per-run token, CPU pinning, the output files and
# directories it makes and removes, and its failures. Builds
# bench/cache/zexec when stale.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bench="$(dirname -- "$here")"
src="$bench/lib/zexec.zig" x="$bench/cache/zexec"
if [[ ! -x "$x" || "$src" -nt "$x" ]]; then
    mkdir -p -- "$bench/cache"
    zig build-exe "$src" -OReleaseSmall -fstrip -fsingle-threaded -target x86_64-linux-none -femit-bin="$x"
fi
work="$(mktemp -d /var/tmp/zpx-bench-zexec.XXXXXX)"
cleanup() {
    rm -f -- "$work"/{r,out,err,kept/stray,cpus}
    rmdir -- "$work/kept" "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}
expect() { # status message-part zexec-args...
    local status="$1" part="$2" got=0
    shift 2
    ("$x" "$@" 2>"$work/err" >/dev/null; exit $?) 2>/dev/null || got=$?
    [[ "$got" == "$status" ]] || fail "status $got, wanted $status: zexec $*"
    [[ -z "$part" ]] || grep -qF -- "$part" "$work/err" || fail "stderr lacks '$part': $(cat "$work/err")"
}

# Arguments reach the program unchanged, and one line of six numbers is appended per run.
"$x" -r "$work/r" -- /usr/bin/printf '[%s]\n' 'a b' '' '-o' '--' >"$work/out"
printf '[a b]\n[]\n[-o]\n[--]\n' | cmp -s - "$work/out" || fail 'arguments changed'
"$x" -r "$work/r" -- /usr/bin/true
[[ "$(wc -l <"$work/r")" == 2 ]] || fail 'not one line per run'
awk -F'\t' 'NF != 6 || $5 != 0 { exit 1 } { for (i = 1; i <= 6; i++) if ($i !~ /^[0-9]+$/) exit 1 }' "$work/r" || fail "usage line: $(cat "$work/r")"

# Environment passes through; the exit status and the signal are the program's own.
ZEXEC_PROBE=yes "$x" -r "$work/r" -- /usr/bin/env | grep -qx 'ZEXEC_PROBE=yes' || fail 'environment not passed'
expect 3 '' -r "$work/r" -- /usr/bin/bash -c 'exit 3'
expect 143 '' -r "$work/r" -- /usr/bin/bash -c 'kill -TERM $$'

# @RUN@ is the same in paths and arguments within a run; -u removes the file
# after the run, -m makes a directory, and -D removes it when empty.
"$x" -r "$work/r" -m "$work/d.@RUN@" -u "$work/d.@RUN@/f" -D "$work/d.@RUN@" -- /usr/bin/bash -c 'printf x >"$1/f"; [[ -f "$1/f" ]]' _ "$work/d.@RUN@" ||
    fail 'the directory or the file of a run was missing during it'
[[ -z "$(ls -d "$work"/d.* 2>/dev/null)" ]] || fail 'the run directory was not removed'
expect 126 'not empty' -r "$work/r" -m "$work/kept" -D "$work/kept" -- /usr/bin/bash -c 'printf x >"$1/stray"' _ "$work/kept"
[[ -f "$work/kept/stray" ]] || fail 'zexec removed a file nobody named'

# -c pins the program to the CPUs given.
"$x" -r "$work/r" -c 0 -- /usr/bin/awk '/^Cpus_allowed_list/ { print $2 }' /proc/self/status >"$work/cpus"
[[ "$(cat "$work/cpus")" == 0 ]] || fail "pinned to $(cat "$work/cpus"), wanted 0"

# Failures name their step and exit 127.
expect 127 'missing -r FILE' -- /usr/bin/true
expect 127 "needs a path with '/'" -r "$work/r" -- true
expect 127 'unknown option' -x y -- /usr/bin/true
expect 127 'exec' -r "$work/r" -- /nonexistent/program

printf 'bench zexec: ok\n'
