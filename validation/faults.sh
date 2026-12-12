# Faults: when the system refuses a job, the job stops with status 1 and the
# diagnostic that names the fault, its cause, and the path it concerns, or with
# 141 and nothing on stderr when the reader of its output leaves, or by the
# signal that stops it, and removes its scratch directory in every case. The
# stage runs the Debug build; the release stage runs the same faults on the
# ReleaseFast build.
#
# The whole of stderr, without its final newline, must match `pattern`, an
# extended regular expression; a diagnostic that names the wrong cause or
# prints a garbled path fails.
fault_verdict() { # label expected-status pattern status
    local detail="" err
    err="$(cat -- "$CASE_WORK/err")"
    [[ "$4" == "$2" ]] || detail="exits $4, not $2: $(head -c 200 -- "$CASE_WORK/err")"
    [[ -n "$detail" || "$err" =~ ^$3$ ]] || detail="stderr is not as expected: $(head -c 300 -- "$CASE_WORK/err" | tr '\n' '|')"
    if [[ -z "$detail" ]] && scratch_left; then detail="scratch left under $TMPDIR"; fi
    if [[ -z "$detail" ]]; then report pass "$1"; else report fail "$1" "$detail"; fi
}
# `text` with every character an extended regular expression gives a meaning
# taken literally.
literal() { sed 's/[][\\.*^$+?(){}|]/\\&/g' <<<"$1"; }
# The diagnostic of a failed scratch directory.
scratch_failure() { # path-pattern message cause
    printf 'zpx: %s: system error: %s: %s \\[system\\.scratch\\]\n  hint: set TMPDIR to another disk, or pass --in-memory' "$1" "$2" "$3"
}
stage_faults() { faults_of "$DEBUG"; }
faults_of() { # binary
    local zpx="$1" name status left
    local -A arguments=()
    input "$FAULT_TIER" || return 0
    for name in "${CASES[@]}"; do arguments[${name%%|*}]="${name##*|}"; done

    # The scratch disk fills: a file-size limit of 64 KiB, with its signal
    # ignored so that the write fails as it does on a full disk. The table, the
    # count, and the space file each write scratch of their own kind.
    for name in space space-semi space-file decoy-entrap; do
        case_begin
        case_argv "${arguments[$name]}" "$INPUT"
        status=0
        (trap '' XFSZ; ulimit -f 64; exec "$zpx" "${ARGV[@]}") >/dev/null 2>"$CASE_WORK/err" || status=$?
        fault_verdict "$name, scratch disk full" 1 "$(scratch_failure "$(literal "$TMPDIR")/zpx-[0-9a-f]{16}" "scratch failed" "file too large")" "$status"
        case_done
    done

    # The space file's disk fills while the file is written: the same limit on
    # the output, with the scratch in memory so that the output is what fails.
    # The file must not appear, and no temporary file may stay beside it.
    case_begin
    case_argv "${arguments[space-file]}" "$INPUT"
    status=0
    (trap '' XFSZ; ulimit -f 64; exec "$zpx" "${ARGV[@]}" --in-memory) >/dev/null 2>"$CASE_WORK/err" || status=$?
    fault_verdict "space-file, output disk full" 1 "zpx: $(literal "$CASE_WORK/out.mzpithos"): system error: cannot write the output: file too large \\[system\\.write\\]" "$status"
    left="$(find "$CASE_WORK" -mindepth 1 -maxdepth 1 -type f ! -name err -print -quit)"
    [[ -z "$left" ]] || report fail "space-file, output disk full" "left $left"
    case_done

    # The scratch parent is missing, then not writable. Root writes to a read-only
    # directory, so the second case is a skip for root.
    case_begin
    case_argv "${arguments[space]}" "$INPUT"
    status=0
    TMPDIR="$CASE_WORK/absent" "$zpx" "${ARGV[@]}" >/dev/null 2>"$CASE_WORK/err" || status=$?
    fault_verdict "space, scratch parent missing" 1 "$(scratch_failure "$(literal "$CASE_WORK/absent")" "cannot make a scratch directory" "no such file")" "$status"
    if ((EUID == 0)); then
        report skip "space, scratch parent read-only" "root writes to a read-only directory"
    else
        status=0
        # The subshell restores the directory's mode however it exits.
        (
            trap 'chmod 755 -- "$TMPDIR"' EXIT
            trap 'exit 130' HUP INT TERM
            chmod 555 -- "$TMPDIR"
            "$zpx" "${ARGV[@]}" >/dev/null 2>"$CASE_WORK/err"
        ) || status=$?
        fault_verdict "space, scratch parent read-only" 1 "$(scratch_failure "$(literal "$TMPDIR")" "cannot make a scratch directory" "permission denied")" "$status"
    fi
    case_done

    # The reader of the output leaves after its first 64 KiB.
    for name in digest-rows decoy-reverse space; do
        case_begin
        case_argv "${arguments[$name]}" "$INPUT"
        set +e
        "$zpx" "${ARGV[@]}" 2>"$CASE_WORK/err" | head -c 65536 >/dev/null
        status="${PIPESTATUS[0]}"
        set -e
        fault_verdict "$name, reader leaves early" 141 "" "$status"
        case_done
    done

    # The job is stopped by a signal while its scratch is on disk.
    local signal pid
    for signal in TERM HUP; do
        case_begin
        case_argv "${arguments[space]}" "$INPUT"
        "$zpx" "${ARGV[@]}" >/dev/null 2>"$CASE_WORK/err" &
        pid=$!
        until scratch_left || ! kill -0 "$pid" 2>/dev/null; do sleep 0.02; done
        kill -s "$signal" "$pid"
        status=0
        { wait "$pid"; } 2>/dev/null || status=$?
        fault_verdict "space, stopped by SIG$signal" "$((128 + $(kill -l "$signal")))" "" "$status"
        case_done
    done

    # The output device is full.
    if [[ ! -c /dev/full ]]; then
        report skip "output device full" "needs /dev/full"
        return 0
    fi
    for name in digest-rows space; do
        case_begin
        case_argv "${arguments[$name]}" "$INPUT"
        status=0
        "$zpx" "${ARGV[@]}" >/dev/full 2>"$CASE_WORK/err" || status=$?
        fault_verdict "$name, output device full" 1 'zpx: system error: cannot write the output: no space left on device \[system\.write\]' "$status"
        case_done
    done
}
