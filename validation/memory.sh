# Memory, in the ReleaseFast build: each job's peak resident memory stays within what its --help states
# on hostile inputs large enough to show growth. The release stage measures the same on the proteomes. A
# case with several peptides a residue writes gigabytes on a hostile input, so one such case runs, on the
# two inputs that crowd single masses: repeats, whose peptides occur hundreds of thousands of times, and
# at 1 MB proteins of I and L alone, whose peptides of one length all weigh the same.
stage_memory() {
    local tier spec name traits
    local -a plain=() crowded=()
    for spec in "${CASES[@]}"; do
        IFS='|' read -r name traits _ <<<"$spec"
        [[ ",$traits," == *,dense,* ]] || plain+=("$spec")
        [[ "$name" != space-hla1-file ]] || crowded+=("$spec")
    done
    for tier in "${SHAPES[@]}"; do
        if [[ "$tier" == repeats ]]; then memory_of "$tier" xsmall "${plain[@]}" "${crowded[@]}"; else memory_of "$tier" xsmall "${plain[@]}"; fi
    done
    memory_of il-only tiny "${crowded[@]}"
}
memory_of() { # shape tier case...
    local tier="$1" spec name limit args status SHAPE_TIER="$2"
    input "$tier" || return 0
    case_begin
    for spec in "${@:3}"; do
        IFS='|' read -r name _ _ args <<<"$spec"
        case_argv "$args" "$INPUT"
        while (($(jobs -rp | wc -l) >= JOBS)); do wait -n || true; done
        (
            status=0
            measured "$name" "$RELEASE" "${ARGV[@]}" >/dev/null 2>"$CASE_WORK/err.$name" || status=$?
            printf '%s\n' "$status" >"$CASE_WORK/status.$name"
        ) &
    done
    wait
    for spec in "${@:3}"; do
        IFS='|' read -r name _ limit _ <<<"$spec"
        status="$(cat -- "$CASE_WORK/status.$name")"
        if [[ "$status" != 0 ]]; then
            report fail "$tier $name" "exits $status: $(head -c 200 -- "$CASE_WORK/err.$name")"
        else
            peak_verdict "$tier $name" "$name" "$limit"
        fi
    done
    if scratch_left; then report fail "$tier scratch" "left under $TMPDIR"; fi
    case_done
}
