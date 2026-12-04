# Rules, in the Debug build: the rules the catalog takes from Pyteomics,
# OpenMS, and Bioconductor's cleaver. For each source rule, the expression the
# catalog records must be the source's own, and zpx's cleavage sites must be
# the sites that expression gives, on every sequence of one, two, and three
# letters and on the contexts the rules distinguish. Trypsin is also checked
# against a saved answer of Expasy's PeptideCutter on one sequence. Each source
# needs its peer installed (tools/install.sh); without it the comparison is a
# reported skip.

# The sequences: the empty one, every sequence of 1 to 3 letters, the contexts
# the rules single out, each context with every letter at every position, and
# a long run of one letter.
rule_sequences() {
    awk 'BEGIN {
        letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
        print ""
        for (a = 1; a <= 26; a++) print substr(letters, a, 1)
        for (a = 1; a <= 26; a++) for (b = 1; b <= 26; b++) print substr(letters, a, 1) substr(letters, b, 1)
        for (a = 1; a <= 26; a++) for (b = 1; b <= 26; b++) for (c = 1; c <= 26; c++)
            print substr(letters, a, 1) substr(letters, b, 1) substr(letters, c, 1)
        n = split("WKP MRP CKD DKD CKH CKY CRK RRH RRR DDEKA ADGRA IEPDA FAHDA DVADA DMQDA LEVDA LEHDA VEHDA DEVDA IETDA LETDA IEADA AAAFLA AAALQA AALQ AFQQ KPA AEA AFPRQA GRG", contexts, " ")
        for (i = 1; i <= n; i++) print contexts[i]
        run = ""; for (i = 0; i < 96; i++) run = run "A"; print run
        print "GPRGA"; print "HKPPA"; print "AKPAXPA"
        for (i = 1; i <= n; i++) for (at = 1; at <= length(contexts[i]); at++) for (a = 1; a <= 26; a++)
            print substr(contexts[i], 1, at - 1) substr(letters, a, 1) substr(contexts[i], at + 1)
    }'
}

# The internal cleavage sites zpx finds with one profile, as `INDEX TAB SITES`
# for every sequence: the ends of the peptides it writes with no missed
# cleavage, except each sequence's own end.
rule_sites() { # profile
    "$DEBUG" digest "$CASE_WORK/sequences.fa" --digest "$1" --format tsv 2>>"$CASE_WORK/err" |
        awk -F'\t' '
            FNR == NR { len[FNR - 1] = length($0); n = FNR; next }
            FNR <= 2 { next } # the set definition, then the column header
            $4 < len[$1] { sites[$1] = sites[$1] (sites[$1] == "" ? "" : ",") $4 }
            END { for (i = 0; i < n; i++) print i "\t" sites[i] }' "$CASE_WORK/sequences" -
}

# Compares one source's rules: what zpx gives, in the peer's own format,
# against what the peer writes.
rule_source() { # label catalog-source key prefix peer-command...
    local label="$1" source="$2" key="$3" prefix="$4" profile selector expression rules
    shift 4
    : >"$CASE_WORK/selectors"
    : >"$CASE_WORK/selectors.names"
    : >"$CASE_WORK/zpx"
    while IFS=$'\t' read -r profile selector expression; do
        selector="${selector#"$prefix"}"
        printf '%s\n' "$selector" >>"$CASE_WORK/selectors.names"
        printf '%s\t%s\n' "$key" "$selector" >>"$CASE_WORK/selectors"
        printf 'rule\t%s\t%s\t%s\n' "$key" "$selector" "$expression" >>"$CASE_WORK/zpx"
        [[ -s "$CASE_WORK/sites.$profile" ]] || rule_sites "$profile" >"$CASE_WORK/sites.$profile"
        awk -v key="$key" -v selector="$selector" '{ print "sites\t" key "\t" selector "\t" $0 }' "$CASE_WORK/sites.$profile" >>"$CASE_WORK/zpx"
    done < <(awk -F'\t' -v source="$source" '$2 == source { print $1 "\t" $3 "\t" $4 }' "$CASE_WORK/evidence")
    rules="$(wc -l <"$CASE_WORK/selectors")"
    if ! "$@" >"$CASE_WORK/peer" 2>"$CASE_WORK/peer.err"; then
        report fail "$label" "the peer fails: $(head -c 200 -- "$CASE_WORK/peer.err")"
    elif ((rules == 0)); then
        report fail "$label" "the catalog names no rule of this source"
    elif cmp -s -- "$CASE_WORK/zpx" "$CASE_WORK/peer"; then
        report pass "$label" "$rules rules, each expression and its sites on $(wc -l <"$CASE_WORK/sequences") sequences"
    else
        report fail "$label" "first difference, zpx then the peer: $(diff -- "$CASE_WORK/zpx" "$CASE_WORK/peer" | grep '^[<>]' | head -n 2 | cut -c1-120 | tr '\n' ' ')"
    fi
}

stage_rules() {
    local enzymes openms_dir cleaver profile sequence sites
    local -a python=("$REPO/tools/venv/bin/python")
    case_begin
    rule_sequences >"$CASE_WORK/sequences"
    awk '{ print ">s" NR - 1; print }' "$CASE_WORK/sequences" >"$CASE_WORK/sequences.fa"
    # Every evidence entry of every profile: profile, source, selector, expression.
    : >"$CASE_WORK/evidence"
    "$DEBUG" rules --list >"$CASE_WORK/profiles" 2>>"$CASE_WORK/err" || report fail "rules --list" "exits non-zero"
    while IFS= read -r profile; do
        "$DEBUG" rules --explain "$profile" </dev/null 2>>"$CASE_WORK/err" | awk -v profile="$profile" '
            function flush() { if (source != "") print profile "\t" source "\t" selector "\t" expression; source = "" }
            /^evidence:$/ { inside = 1; next }
            !inside { next }
            /^  \[[0-9]+\]$/ { flush(); next }
            /^    source: / { source = substr($0, 13) }
            /^    selector: / { selector = substr($0, 15) }
            /^    expression: / { expression = substr($0, 17) }
            END { flush() }' >>"$CASE_WORK/evidence" || report fail "rules --explain $profile" "exits non-zero"
    done < <(awk -F'\t' 'NR > 1 { print $1 }' "$CASE_WORK/profiles")

    if [[ -x "${python[0]}" ]]; then
        python+=(-I -B "$REPO/tools/adapters/python/rules.py" "$CASE_WORK/selectors" "$CASE_WORK/sequences")
        rule_source "Pyteomics expasy_rules" "Pyteomics expasy_rules" expasy pyteomics: "${python[@]}"
        rule_source "Pyteomics psims_rules" "Pyteomics psims_rules" psims "" "${python[@]}"
        openms_dir="$(sed -n 's/^OPENMS_DIR=//p' "$REPO/tools/versions.sh")"
        enzymes="$REPO/tools/src/$openms_dir/share/OpenMS/CHEMISTRY/Enzymes.xml"
        if [[ -f "$enzymes" ]]; then
            rule_source "OpenMS Enzymes.xml" "OpenMS Enzymes.xml" openms "" "${python[@]}" "$enzymes"
        else
            report skip "OpenMS Enzymes.xml" "no OpenMS source under tools/src; run tools/install.sh openms"
        fi
    else
        report skip "Pyteomics and OpenMS rules" "no tools/venv; run tools/install.sh python"
    fi

    # cleaver's R sources at the pinned version. It is run once, for its own
    # rules: R is the slowest peer here.
    cleaver="$REPO/tools/src/cleaver-$(sed -n 's/^CLEAVER_VERSION=//p' "$REPO/tools/versions.sh")/R"
    if [[ -d "$cleaver" ]] && command -v Rscript >/dev/null; then
        rule_source "Bioconductor cleaver" "Bioconductor cleaver" cleaver cleaver: \
            Rscript --vanilla "$REPO/tools/adapters/r/cleaver.R" "$cleaver" "$CASE_WORK/selectors.names" "$CASE_WORK/sequences"
    else
        report skip "Bioconductor cleaver" "needs Rscript and cleaver's sources; run tools/install.sh cleaver"
    fi

    # PeptideCutter's answer for trypsin on one sequence: line 1 the sequence,
    # line 2 its cleavage sites, the last of them the sequence's end.
    sequence="$(sed -n 1p "$HERE/peptidecutter.txt")"
    printf '%s\n' "$sequence" >"$CASE_WORK/sequences"
    printf '>s0\n%s\n' "$sequence" >"$CASE_WORK/sequences.fa"
    sites="$(sed -n 2p "$HERE/peptidecutter.txt" | awk -v end="${#sequence}" '{ for (i = 1; i <= NF; i++) if ($i < end) printf "%s%s", (n++ ? "," : ""), $i; print "" }')"
    if [[ "$(rule_sites trypsin-with-exceptions)" == "0"$'\t'"$sites" ]]; then
        report pass "ExPASy PeptideCutter" "trypsin, ${#sequence} residues"
    else
        report fail "ExPASy PeptideCutter" "trypsin-with-exceptions cuts elsewhere than PeptideCutter"
    fi

    [[ ! -s "$CASE_WORK/err" ]] || report fail "zpx diagnostics" "$(head -c 200 -- "$CASE_WORK/err")"
    if scratch_left; then report fail "scratch" "left under $TMPDIR"; fi
    case_done
}
