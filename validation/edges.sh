# Edges, in the Debug build: every job on every file of the edge set, which a
# benchmark suite's check mode writes (bench/lib/bench.sh make_edges): FASTA
# that is empty, malformed, oddly laid out, or holds bytes a reader must
# refuse. On none may a job crash or trap. It either succeeds, `check` also
# with status 3 for malformed records, and then leaves stderr empty, so
# nothing leaked; or it refuses with status 1 or 2, a diagnostic that starts
# with zpx:, and no leak report. A diagnostic holding the bytes the Debug
# allocator writes over freed memory (0xaa) read something already freed. No
# run may leave its scratch directory behind. The cases with several peptides a
# residue skip a file past 2 MB, the one long line, where they would write more
# than the rest of the run together and read the line as every other case does.
edge_verdict() { # job status
    local first
    first="$(head -n 1 -- "$CASE_WORK/err")"
    case "$2" in
        0) [[ ! -s "$CASE_WORK/err" ]] || { printf 'exits 0 and writes to stderr: %s' "$(head -c 200 -- "$CASE_WORK/err")"; return; } ;;
        3) [[ "$1" == check* ]] || { printf 'exits 3, which only check may'; return; }
           [[ ! -s "$CASE_WORK/err" ]] || { printf 'exits 3 and writes to stderr: %s' "$(head -c 200 -- "$CASE_WORK/err")"; return; } ;;
        1 | 2) [[ "$first" == 'zpx: '* ]] || { printf 'exits %s without a diagnostic: %s' "$2" "$(head -c 200 -- "$CASE_WORK/err")"; return; }
           ! grep -q 'xaa\\xaa\\xaa\\xaa' -- "$CASE_WORK/err" || { printf 'its diagnostic reads freed memory: %s' "$first"; return; }
           ! grep -q 'leaked' -- "$CASE_WORK/err" || { printf 'refuses and leaks: %s' "$(grep -m 1 'leaked' -- "$CASE_WORK/err")"; return; } ;;
        *) printf 'exits %s: %s' "$2" "$(head -c 300 -- "$CASE_WORK/err" | tr '\n' '|')"; return ;;
    esac
    ! scratch_left || printf 'leaves scratch under %s' "$TMPDIR"
}
stage_edges() {
    local file spec name traits args detail refused failures n status
    local -a files=("$DATA"/edges/*.fasta) works=() names=()
    [[ -r "${files[0]}" ]] || { report skip "edge files" "no $DATA/edges; run a benchmark suite in check mode, which writes them"; return 0; }
    for file in "${files[@]}"; do
        works=() names=()
        # Every job on the file at once, up to JOBS, each in a case directory of its own. The
        # job's stderr goes to its file; the subshell's, where bash reports a crash, is dropped.
        for spec in "${CASES[@]}"; do
            IFS='|' read -r name traits _ args <<<"$spec"
            [[ ",$traits," != *,dense,* ]] || (($(stat -L -c %s -- "$file") < 2097152)) || continue
            case_begin
            case_argv "$args" "$file"
            works+=("$CASE_WORK") names+=("$name")
            while (($(jobs -rp | wc -l) >= JOBS)); do wait -n || true; done
            (
                status=0
                "$DEBUG" "${ARGV[@]}" >/dev/null 2>"$CASE_WORK/err" || status=$?
                printf '%s\n' "$status" >"$CASE_WORK/status"
            ) 2>/dev/null &
        done
        wait
        refused=0 failures=0
        for n in "${!works[@]}"; do
            CASE_WORK="${works[n]}" TMPDIR="${works[n]}/tmp"
            status="$(cat -- "$CASE_WORK/status")"
            detail="$(edge_verdict "${names[n]}" "$status")"
            ((status != 1 && status != 2)) || refused=$((refused + 1))
            if [[ -n "$detail" ]]; then
                report fail "${file##*/} ${names[n]}" "$detail"
                failures=$((failures + 1))
            fi
            if [[ -n "$detail" ]] && scratch_left; then :; else case_done; fi
        done
        ((failures > 0)) || report pass "${file##*/}" "${#works[@]} jobs, $refused refused"
    done
}
