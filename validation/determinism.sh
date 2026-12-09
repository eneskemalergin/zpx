# Determinism, in the Debug build: the same input and settings give the same
# bytes, however the job runs. Each case runs twice at once, on two different
# paths: from standard input where the job takes it, and against that with its
# scratch in memory, or, for a job that writes no scratch, from the file. A job
# that takes no standard input runs from the file, on disk and in memory. A
# `file` case compares the files it writes. Every run must also leave stderr
# empty, which is where the Debug build's allocator reports, at exit, each
# allocation the job did not free. The checksum of the output stays for the
# release stage.
stage_determinism() {
    local tier spec name traits args from
    local -a base run
    for tier in "${INPUTS_DEBUG[@]}"; do
        input "$tier" || continue
        for spec in "${CASES[@]}"; do
            IFS='|' read -r name traits _ args <<<"$spec"
            runs_on "$tier" "$traits" || continue
            case_begin
            run=("$DEBUG")
            [[ ",$traits," != *,file,* ]] || run=(run_file "$DEBUG")
            case_argv "$args" "$INPUT"
            if [[ ",$traits," == *,spills,* ]]; then
                variant in-memory "${run[0]}" /dev/null "${run[@]:1}" "${ARGV[@]}" --in-memory
            else
                variant "from the file" "${run[0]}" /dev/null "${run[@]:1}" "${ARGV[@]}"
            fi
            from=/dev/null
            if [[ ",$traits," == *,stdin,* ]]; then
                from="$INPUT"
                case_argv "$args" -
            fi
            base=("${ARGV[@]}")
            same_output "$tier $name" "$from" "${run[@]}" "${base[@]}"
            [[ -z "$SUM" ]] || printf '%s\n' "$SUM" >"$WORK/sum.$tier.$name"
            case_done
        done
    done
}
