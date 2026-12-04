# Fuzzing, in the Debug build: the whole test step, `zig build test`, with the
# fuzz targets of the test suites on many more seeded mutations of their corpus
# than the step runs by default. The rounds are fixed, with or without --full, so
# the step's binaries are built once and reused from the cache. The stage stops
# after 15 minutes of wall time, its build included, and a stage that reaches
# the limit fails.
FUZZ_ROUNDS=100000
FUZZ_LIMIT=900

stage_fuzz() {
    local what="zig build test with $FUZZ_ROUNDS fuzz rounds" status=0
    (cd -- "$REPO" && timeout --kill-after=30 "$FUZZ_LIMIT" \
        zig build test "-Dfuzz-rounds=$FUZZ_ROUNDS" "-j$JOBS") >"$WORK/fuzz.log" 2>&1 || status=$?
    case $status in
        0)
            report pass "$what"
            rm -f -- "$WORK/fuzz.log"
            ;;
        124 | 137) report fail "$what" "stopped at the $((FUZZ_LIMIT / 60))-minute limit; see $WORK/fuzz.log" ;;
        *) report fail "$what" "see $WORK/fuzz.log" ;;
    esac
}
