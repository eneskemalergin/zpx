# The build that ships, after the Debug stages: on every case the ReleaseFast
# build writes the bytes the Debug build writes, so nothing the optimizer does,
# and no undefined behavior the Debug build would trap, changes a result. Then
# the system faults and the oracle's comparisons again, on the build users run.
stage_release() {
    local tier spec name traits args
    local -a debug release
    for tier in "${INPUTS[@]}"; do
        input "$tier" || continue
        for spec in "${CASES[@]}"; do
            IFS='|' read -r name traits _ args <<<"$spec"
            runs_on "$tier" "$traits" || continue
            case_begin
            case_argv "$args" "$INPUT"
            debug=("$DEBUG") release=("$RELEASE")
            [[ ",$traits," != *,file,* ]] || debug=(run_file "$DEBUG") release=(run_file "$RELEASE")
            variant "equals Debug" "${release[0]}" /dev/null "${release[@]:1}" "${ARGV[@]}"
            same_output "$tier $name" "${debug[@]}" "${ARGV[@]}"
            case_done
        done
    done
    faults_of "$RELEASE"
    oracle_of "$RELEASE"
}
