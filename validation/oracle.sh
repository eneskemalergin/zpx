# Oracle, in the Debug build: zpx against oracle.zig, a plain second
# implementation that shares no code with it. Counts are compared as text;
# peptidoforms with their masses and decoy records byte for byte, through pipes.
# The stage runs the Debug build; the release stage runs the same comparisons
# on the ReleaseFast build, and it also compares Swiss-Prot's peptidoform rows.
stage_oracle() {
    oracle_of "$DEBUG" first
    oracle_duplicates "$DEBUG"
}

# Runs zpx for a text comparison: TEXT is its standard output and TEXT_STATUS
# its exit status. Its stderr goes to text.err, which oracle_text checks.
zpx_text() { # command...
    TEXT_STATUS=0
    TEXT="$("$@" 2>"$CASE_WORK/text.err")" || TEXT_STATUS=$?
}
# Reports whether zpx's text equals the oracle's, and whether zpx exited 0
# and wrote nothing to stderr.
oracle_text() { # label oracle
    local detail=""
    [[ "$TEXT_STATUS" == 0 ]] || detail="zpx exits $TEXT_STATUS: $(head -c 200 -- "$CASE_WORK/text.err")"
    [[ -n "$detail" || ! -s "$CASE_WORK/text.err" ]] || detail="zpx writes to stderr: $(head -c 200 -- "$CASE_WORK/text.err")"
    [[ -n "$detail" || ( -n "$2" && "$2" == "$TEXT" ) ]] || detail="the oracle writes '$2', zpx '$TEXT'"
    if [[ -z "$detail" ]]; then report pass "$1" "$2"; else report fail "$1" "$detail"; fi
}
# Compares zpx's output with the oracle's byte for byte.
oracle_bytes() { # label zpx-binary oracle-arguments -- zpx-arguments
    local label="$1" zpx="$2" at
    shift 2
    for ((at = 1; at <= $#; at++)); do [[ "${!at}" != -- ]] || break; done
    case_begin
    # The oracle writes the column header and the rows; zpx's table has the set definition line above them.
    if [[ "$1" == forms ]]; then
        variant --rows "equals the oracle" "$zpx" /dev/null "${@:at + 1}"
    else
        variant "equals the oracle" "$zpx" /dev/null "${@:at + 1}"
    fi
    same_output "$label" "$ORACLE" "${@:1:at - 1}"
    case_done
}
# The database census of zpx's `check` against the oracle's, both as sorted JSON.
oracle_census() { # label binary file
    zpx_text "$2" check "$3"
    TEXT="$(jq -S -c '{records: ([.inputs[].records] | add), residues: ([.inputs[].residues] | add), letters: .residues, duplicate_identifiers: .duplicates.identifiers, duplicate_sequences: .duplicates.sequences}' <<<"$TEXT" || true)"
    oracle_text "$1" "$("$ORACLE" check "$3" | jq -S -c .)"
}
# Peptidoform rows are compared on every input, or with `first` on every input
# but Swiss-Prot, where a Debug build would take most of an hour.
oracle_of() { # binary [first]
    local zpx="$1" rows="${2:-every}" tier in limit
    local -a digest forms
    for tier in "${INPUTS[@]}"; do
        input "$tier" || continue
        in="$INPUT"
        digest=("$zpx" digest "$in" --digest trypsin --length 7:50 --format count)
        case_begin
        zpx_text "${digest[@]}" --missed 0
        oracle_text "$tier occurrences, no missed cleavage" "$("$ORACLE" count "$in" full 0 7 50)"
        zpx_text "${digest[@]}" --missed 2
        oracle_text "$tier occurrences, 2 missed" "$("$ORACLE" count "$in" full 2 7 50)"
        zpx_text "${digest[@]}" --missed 2 --initiator-met
        oracle_text "$tier occurrences, initiator" "$("$ORACLE" count "$in" full 2 7 50 initiator)"
        zpx_text "${digest[@]}" --missed 2 --specificity semi
        oracle_text "$tier occurrences, semi-specific" "$("$ORACLE" count "$in" semi 2 7 50)"
        zpx_text "${digest[@]}" --specificity none
        oracle_text "$tier occurrences, non-specific" "$("$ORACLE" count "$in" none 0 7 50)"
        for limit in 1 3 5; do
            zpx_text "${digest[@]}" --missed 2 --variable '[Oxidation]@M' --variable '[Phospho]@S,T,Y' --max-variable "$limit"
            TEXT="$(grep -o 'peptidoforms=[0-9]*' <<<"$TEXT" || true)"
            oracle_text "$tier peptidoforms, at most $limit variable" "$("$ORACLE" formcount "$in" 2 7 50 "$limit")"
        done
        zpx_text "$zpx" digest "$in" --digest trypsin --missed 2 --length 7:50 --mass 500:5000 --fixed '[Carbamidomethyl]@C' --format count
        oracle_text "$tier occurrences in a mass window" "$("$ORACLE" masscount "$in" 2 7 50 500 5000)"
        # The oracle holds every distinct peptide of these in memory, more than whole Swiss-Prot's
        # fit in the run's budget.
        if [[ "$tier" != swissprot ]]; then
            zpx_text "$zpx" space "$in" --definition "$DEFINITION" --format count
            oracle_text "$tier search space, I read as L" "$("$ORACLE" space "$in" 2 7 50 2 il)"
            zpx_text "$zpx" space "$in" --definition "$DEFINITION" --identity exact --format count
            oracle_text "$tier search space, residues as written" "$("$ORACLE" space "$in" 2 7 50 2 exact)"
            oracle_census "$tier database census" "$zpx" "$in"
            TEXT_STATUS=0
            "$zpx" decoy "$in" --overlap "$DEFINITION" --report "$CASE_WORK/report.json" >/dev/null 2>"$CASE_WORK/text.err" || TEXT_STATUS=$?
            TEXT="$(jq -S -c .peptides "$CASE_WORK/report.json" || true)"
            oracle_text "$tier peptide overlap" "$("$ORACLE" overlap "$in" 2 7 50 | jq -S -c .)"
        fi
        if scratch_left; then report fail "$tier scratch" "left under $TMPDIR"; fi
        case_done

        if [[ "$rows" == every || "$tier" != swissprot ]]; then
            forms=(digest "$in" --digest trypsin --missed 1 --length 7:30 --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M'
                --variable '[Phospho]@S,T,Y' --variable '[Acetyl]@Protein-N-term' --variable '[Gln->pyro-Glu]@N-term:Q' --max-variable 2 --format forms)
            oracle_bytes "$tier peptidoforms and masses" "$zpx" forms "$in" 1 7 30 2 -- "${forms[@]}"
        fi
        oracle_bytes "$tier targets and reversed decoys" "$zpx" decoys "$in" -- decoy "$in" --order targets-first
        oracle_bytes "$tier decoys, initiator kept" "$zpx" decoys "$in" keep -- decoy "$in" --order targets-first --keep-initiator
    done
}
# The census's repeated identifiers and sequences occur only in the duplicates
# shape, so the oracle stage compares the census on that shape as well.
oracle_duplicates() { # binary
    local in="$DATA/shapes/duplicates/$SHAPE_TIER.fasta"
    if [[ ! -r "$in" ]]; then
        report skip "duplicates database census" "no $in; run bench/lib/shapes/make.sh duplicates"
        return 0
    fi
    case_begin
    oracle_census "duplicates database census" "$1" "$in"
    if scratch_left; then report fail "duplicates scratch" "left under $TMPDIR"; fi
    case_done
}
