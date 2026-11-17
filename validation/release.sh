# The build that ships, after the Debug stages: on every case the ReleaseFast
# build writes the bytes the Debug build writes, so nothing the optimizer does,
# and no undefined behavior the Debug build would trap, changes a result. Then
# the system faults and the oracle's comparisons again, on the build users run.
stage_release() {
    local tier spec name args
    for tier in "${INPUTS[@]}"; do
        input "$tier" || continue
        for spec in "${CASES[@]}"; do
            IFS='|' read -r name _ _ args <<<"$spec"
            case_begin
            case_argv "$args" "$INPUT"
            variant "equals Debug" "$RELEASE" /dev/null "${ARGV[@]}"
            same_output "$tier $name" "$DEBUG" "${ARGV[@]}"
            case_done
        done
    done
    faults_of "$RELEASE"
    oracle_of "$RELEASE"
}
