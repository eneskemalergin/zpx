# Memory, in the ReleaseFast build: each job's peak resident memory stays within what its --help states,
# on every input. The limit is the same for the human proteome and for whole
# Swiss-Prot: a job that grows with its input fails here. The isobaric shape, whose peptides share a few
# masses, runs here alone and at its 1 MB tier: that is enough to outgrow a slice, and its scratch grows with it.
stage_memory() {
    local tier spec name traits limit args status peak SHAPE_TIER=xsmall
    local SHAPES=("${SHAPES[@]}" isobaric)
    [[ -x /usr/bin/time ]] || { report skip "peak memory" "needs GNU time at /usr/bin/time"; return 0; }
    for tier in "${INPUTS[@]}" isobaric; do
        SHAPE_TIER=xsmall
        [[ "$tier" != isobaric ]] || SHAPE_TIER=tiny
        input "$tier" || continue
        case_begin
        for spec in "${CASES[@]}"; do
            IFS='|' read -r name traits _ args <<<"$spec"
            runs_on "$tier" "$traits" || continue
            case_argv "$args" "$INPUT"
            while (($(jobs -rp | wc -l) >= JOBS)); do wait -n || true; done
            (
                status=0
                /usr/bin/time -f '%M' -o "$CASE_WORK/peak.$name" "$RELEASE" "${ARGV[@]}" >/dev/null 2>"$CASE_WORK/err.$name" || status=$?
                printf '%s\n' "$status" >"$CASE_WORK/status.$name"
            ) &
        done
        wait
        for spec in "${CASES[@]}"; do
            IFS='|' read -r name traits limit _ <<<"$spec"
            runs_on "$tier" "$traits" || continue
            status="$(cat -- "$CASE_WORK/status.$name")"
            if [[ "$status" != 0 ]]; then
                report fail "$tier $name" "exits $status: $(head -c 200 -- "$CASE_WORK/err.$name")"
                continue
            fi
            peak="$(tail -n 1 -- "$CASE_WORK/peak.$name")"
            if ((peak > limit * 1024)); then
                report fail "$tier $name" "peak $(awk -v k="$peak" 'BEGIN { printf "%.1f", k / 1024 }') MiB is over its $limit MiB"
            else
                report pass "$tier $name" "peak $(awk -v k="$peak" 'BEGIN { printf "%.1f", k / 1024 }') of $limit MiB"
            fi
        done
        if scratch_left; then report fail "$tier scratch" "left under $TMPDIR"; fi
        case_done
    done
}
