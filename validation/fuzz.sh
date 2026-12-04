# Fuzzing, in the Debug build: the whole test step, `zig build test`, with the
# fuzz targets of the test suites on many more seeded mutations of their corpus
# than the step runs by default.
stage_fuzz() {
    local rounds=100000
    ! $full || rounds=2000000
    if (cd -- "$REPO" && zig build test "-Dfuzz-rounds=$rounds" "-j$JOBS") >"$WORK/fuzz.log" 2>&1; then
        report pass "zig build test with $rounds fuzz rounds"
        rm -f -- "$WORK/fuzz.log"
    else
        report fail "zig build test with $rounds fuzz rounds" "see $WORK/fuzz.log"
    fi
}
