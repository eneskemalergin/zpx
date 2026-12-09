# The build that ships, after the Debug stages: on every case the ReleaseFast
# build writes the bytes the Debug build writes, so nothing the optimizer does,
# and no undefined behavior the Debug build would trap, changes a result, and its
# peak resident memory stays within what the job's --help states. It is compared
# with the checksum the determinism stage left, or with a Debug run when that
# stage did not run. Whole Swiss-Prot, too large for a Debug build, compares two
# ways to run the job: with its scratch on disk and in memory, or from the file
# and from standard input. Then the system faults and the oracle's comparisons
# again, on the build users run.
stage_release() {
    local tier spec name traits limit args
    local -a debug release shipped argv
    for tier in "${INPUTS_RELEASE[@]}"; do
        input "$tier" || continue
        for spec in "${CASES[@]}"; do
            IFS='|' read -r name traits limit args <<<"$spec"
            runs_on "$tier" "$traits" || continue
            case_begin
            case_argv "$args" "$INPUT"
            argv=("${ARGV[@]}")
            # `shipped` is the run whose memory is measured.
            debug=("$DEBUG") release=("$RELEASE") shipped=(measured "$name" "$RELEASE")
            [[ ",$traits," != *,file,* ]] || debug=(run_file "${debug[@]}") release=(run_file "${release[@]}") shipped=(run_file "${shipped[@]}")
            if [[ -s "$WORK/sum.$tier.$name" ]]; then
                same_sum "$tier $name equals Debug" "$(cat -- "$WORK/sum.$tier.$name")" /dev/null "${shipped[@]}" "${argv[@]}"
            else
                if [[ "$tier" != swissprot ]]; then
                    variant "equals Debug" "${debug[0]}" /dev/null "${debug[@]:1}" "${argv[@]}"
                elif [[ ",$traits," == *,spills,* ]]; then
                    variant in-memory "${release[0]}" /dev/null "${release[@]:1}" "${argv[@]}" --in-memory
                else
                    case_argv "$args" -
                    variant stdin "${release[0]}" "$INPUT" "${release[@]:1}" "${ARGV[@]}"
                fi
                same_output "$tier $name" /dev/null "${shipped[@]}" "${argv[@]}"
            fi
            peak_verdict "$tier $name" "$name" "$limit"
            case_done
        done
    done
    faults_of "$RELEASE"
    oracle_of "$RELEASE" "${INPUTS_RELEASE[@]}"
}
