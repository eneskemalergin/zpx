# Determinism, in the Debug build: the same input and settings give the same
# bytes, however the job runs. Each case's output is compared with that of a
# second run, of a run that keeps its scratch in memory, and of a run that
# reads the input from standard input; a `file` case compares the files it
# writes. Every run must also leave stderr empty,
# which is where the Debug build's allocator reports, at exit, each allocation
# the job did not free. zpx leaves through `exit` when a job fails, before
# that report, so the leak check covers the runs that succeed.
stage_determinism() {
    local tier spec name traits args
    local -a base run
    for tier in "${INPUTS[@]}"; do
        input "$tier" || continue
        for spec in "${CASES[@]}"; do
            IFS='|' read -r name traits _ args <<<"$spec"
            case_begin
            case_argv "$args" "$INPUT"
            base=("${ARGV[@]}")
            run=("$DEBUG")
            [[ ",$traits," != *,file,* ]] || run=(run_file "$DEBUG")
            variant again "${run[0]}" /dev/null "${run[@]:1}" "${base[@]}"
            [[ ",$traits," != *,spills,* ]] || variant in-memory "${run[0]}" /dev/null "${run[@]:1}" "${base[@]}" --in-memory
            if [[ ",$traits," == *,stdin,* ]]; then
                case_argv "$args" -
                variant stdin "${run[0]}" "$INPUT" "${run[@]:1}" "${ARGV[@]}"
            fi
            same_output "$tier $name" "${run[@]}" "${base[@]}"
            case_done
        done
    done
}
