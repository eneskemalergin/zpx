# Fuzzing, in the Debug build: every fuzz target of the test suites on many
# more seeded mutations of its corpus than `zig build test` runs by default.
stage_fuzz() {
    local rounds=100000
    ! $full || rounds=2000000
    if (cd -- "$REPO" && zig build test "-Dfuzz-rounds=$rounds" "-j$JOBS") >"$WORK/fuzz.log" 2>&1; then
        report pass "$rounds mutations of each target"
        rm -f -- "$WORK/fuzz.log"
    else
        report fail "$rounds mutations of each target" "see $WORK/fuzz.log"
    fi
}
