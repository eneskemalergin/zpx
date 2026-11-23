#!/usr/bin/env bash
# Decoys: zpx decoy beside the tools that write decoy protein databases in
# other proteomics software, method by method. Every tool's decoys are checked
# against zpx's under the zpx settings that reproduce its method before any of
# it is timed; shuffles, which no two tools do alike, by residue composition.
#
#   bash bench/decoy/run.sh MODE       (bash bench/decoy/run.sh help)
source "$(dirname -- "$0")/../lib/bench.sh"

job "writing target-decoy protein databases"
truth "each protein's decoy, the same as zpx's under the zpx settings that reproduce the tool's method, and each target unchanged"
word title "Decoys"
word noun "decoy"
word peers "write decoy protein databases"
word verb "writes the target-decoy database of"
word whole "every target followed by its decoy"
word output "decoys"
word method "decoy method"
word subject "writes each target and its decoy as FASTA"
word profile_flag "decoy "
word compared_lead "A decoy method is a family of rules: tools differ on terminal residues, on where a cleavage residue goes, and on how they shuffle. Each tool is compared with the zpx settings that reproduce its method."
word right_lead "Each tool's decoys, protein by protein, compared with zpx's under the matching settings before any of it is timed; shuffled decoys, which no two tools draw alike, are compared by residue composition."
word screening_note "Every candidate here writes a decoy protein database and is kept. AlphaBase and Crux also make decoys, but of peptides inside their own search setup rather than as a protein database, so they are not candidates for this job."
word extra_quality_heading "Decoy quality"
word extra_quality_lead "Untimed. Each tool's database for each method, on the human proteome, counted by zpx check under one definition: trypsin, 2 missed cleavages, length 7 to 50. Each share is of the distinct decoy peptides. A decoy peptide that is also a target peptide can only ever match as a target, and fewer distinct decoys than targets thins the decoy side; neither number is an FDR claim."
word extra_quality_columns "Method|Tool|Input|Target peptides|Decoy peptides|Also targets|Share|Also targets, I = L|Share, I = L|Decoys over targets"
group "Reference proteomes" human,mouse
group "Swiss-Prot" swissprot

causes switch-wrap kr-run mutated
switch_wrap="switches a protein's first residue with its last when the protein ends in K or R, so the decoy starts with the initiator M"
kr_run="switches a run of K and R left to right, so the run's order differs from zpx's"

py="{tools}/venv/bin/python -I -B -W ignore {tools}/adapters/python/decoy.py"
overlap="{tools}/venv/bin/python -I -B -W ignore {tools}/adapters/python/overlap.py"
openms="{bin} -in {in} -out {run}.fasta -decoy_string rev_ -Decoy:keepPeptideNTerm false -threads 1 -no_progress"
lane zpx subject "{bin} decoy {in} {profile}"
lane openms-decoydatabase equal "$openms" outputs=.fasta
lane pyteomics equal "$py pyteomics reverse {in}"
lane pyopenms equal "$py pyopenms reverse {in}"
lane decoypyrat equal "{bin} {in} -c KR -x -i -k -d rev -o {run}.fasta -t {run}.tmp" outputs=.fasta,.tmp
lane pyopenms-entrapment descriptive "$overlap pyopenms entrapment {in}" note="retries a shuffle that is too like its own peptide, never checking it against the other target peptides as zpx does, so it does less work"

# DecoyDatabase writes each target followed by its decoy; its check reads the
# decoys alone (-only_decoy), in input order, against zpx's decoys-only order.
openms_reverse="-enzyme 'no cleavage' -Decoy:keepPeptideCTerm false"
openms_pseudo="-enzyme Trypsin/P"
openms_shuffle="-enzyme Trypsin/P -method shuffle"

# Every candidate on one small input, each with its own method: the evidence
# for which tools the rest of the suite keeps.
family screen "Screening: decoys of 10 MiB of Swiss-Prot"
work fasta "write a target-decoy FASTA"
lanes zpx,openms-decoydatabase,pyteomics,pyopenms,decoypyrat
runs 1
profile zpx "--method reverse"
command openms-decoydatabase "$openms $openms_reverse"
compare openms-decoydatabase "$openms $openms_reverse -only_decoy"
profile openms-decoydatabase "--method reverse --order decoys-only"
profile pyteomics "--method reverse"
profile pyopenms "--method reverse"
profile decoypyrat "--method reverse-switch --cut-after KR --order decoys-only"
differ decoypyrat switch-wrap "$switch_wrap"
differ decoypyrat kr-run "$kr_run"
input real swissprot xsmall

family reverse "Each protein reversed"
look main "Reversed proteins" reverse "Each protein read backwards, the decoy method most search engines default to."
work fasta "write a target-decoy FASTA"
lanes zpx,openms-decoydatabase,pyteomics,pyopenms
profile zpx "--method reverse"
command openms-decoydatabase "$openms $openms_reverse"
compare openms-decoydatabase "$openms $openms_reverse -only_decoy"
profile openms-decoydatabase "--method reverse --order decoys-only"
profile pyteomics "--method reverse"
profile pyopenms "--method reverse"
input real human,mouse whole

family pseudo "Each peptide reversed, cleavage residues kept"
look main "Peptide-level reversal" pseudo-reverse "Each segment between Trypsin/P sites read backwards, its cleavage residue kept in place, so a decoy peptide keeps its target's mass and terminal residue."
work fasta "write a target-decoy FASTA"
lanes zpx,openms-decoydatabase,pyopenms
profile zpx "--method pseudo-reverse --cut-after KRX"
command openms-decoydatabase "$openms $openms_pseudo"
compare openms-decoydatabase "$openms $openms_pseudo -only_decoy"
command pyopenms "$py pyopenms pseudo-reverse {in}"
profile openms-decoydatabase "--method pseudo-reverse --cut-after KRX --order decoys-only"
profile pyopenms "--method pseudo-reverse --cut-after KRX"
differ openms-decoydatabase terminal-kept "keeps the protein's last residue last, where zpx reverses the final segment whole, the protein's end being no cleavage site"
input real human,mouse whole

family shuffle "Each protein shuffled"
look main "Shuffled proteins" shuffle "Each protein's residues permuted; every tool draws its own permutation, so the check holds each decoy to its target's residues."
work fasta "write a target-decoy FASTA"
lanes zpx,openms-decoydatabase,pyteomics,pyopenms
profile zpx "--method shuffle"
command openms-decoydatabase "$openms $openms_shuffle"
compare openms-decoydatabase "$openms $openms_shuffle -only_decoy"
command pyteomics "$py pyteomics shuffle {in}"
command pyopenms "$py pyopenms shuffle {in}"
profile openms-decoydatabase "--method shuffle --order decoys-only"
profile pyteomics "--method shuffle"
profile pyopenms "--method shuffle"
differ openms-decoydatabase mutated "changes residues of a shuffled peptide still too like its target after 30 attempts in all, so the decoy no longer holds its target's residues"
input real human whole

family switch "Each protein reversed, cleavage residues switched back"
look main "Reverse and switch" reverse-switch "Each protein reversed, then each K and R moved past its neighbor back to the C-terminal side of its bond: DecoyPyrat's method, made without its shuffling or isobaric changes."
work fasta "write the decoys"
lanes zpx,decoypyrat
profile zpx "--method reverse-switch --cut-after KR --order decoys-only"
profile decoypyrat "--method reverse-switch --cut-after KR --order decoys-only"
differ decoypyrat switch-wrap "$switch_wrap"
differ decoypyrat kr-run "$kr_run"
input real human,mouse whole

family scaling "Reversed proteins by database size, Swiss-Prot 1 MiB to all of it"
# DecoyDatabase holds the whole database in memory.
memory 4G
look scaling "Database size" reverse "Swiss-Prot in nested tiers, each holding the one below it, up to the whole database. Level throughput means time grows in step with the input; level memory means the tool streams it."
work fasta "write a target-decoy FASTA"
lanes zpx,openms-decoydatabase,pyteomics,pyopenms
runs 3
profile zpx "--method reverse"
command openms-decoydatabase "$openms $openms_reverse"
compare openms-decoydatabase "$openms $openms_reverse -only_decoy"
profile openms-decoydatabase "--method reverse --order decoys-only"
profile pyteomics "--method reverse"
profile pyopenms "--method reverse"
input real swissprot tiny,xsmall,small,whole

# Peptide overlap: each tool writes the target-decoy database of reversed
# proteins and counts the peptides its targets and decoys share, under a
# definition named by its profile (bench/lib/definitions): after K and R for
# zpx, Pyteomics, and DecoyPyrat; after K, R, and X for pyOpenMS, whose
# Trypsin/P also cuts after X. A family compares the counts every one of its
# tools reports (overlap_facts). check --definition counts the same section
# from a ready database; the check suite checks it and times nothing of it.
family overlap "Peptide overlap, 2 missed cleavages, length 7 to 50"
look table "Peptide overlap" overlap "Each tool writes every protein reversed and counts distinct target and decoy peptides, those held by two or more proteins, and the target peptides also among the decoys, exactly and I read as L: up to 2 missed cleavages, 7 to 50 residues, cut after K and R (pyOpenMS's Trypsin/P also cuts after X, so it is compared under that rule)."
work facts "count the peptides targets and decoys share"
rows unordered
lanes zpx,pyteomics,pyopenms
runs 3
memory 2G
command zpx "{bin} decoy {in} --method reverse --overlap {definitions}/{profile}.json --report {run}.json"
command pyteomics "$overlap pyteomics decoy [KR] 2 7 50 {in} {run}.json"
command pyopenms "$overlap pyopenms decoy Trypsin/P 2 7 50 {in} {run}.json"
profile zpx after-kr-missed-2
profile pyteomics after-kr-missed-2
profile pyopenms after-krx-missed-2
input real human,mouse whole

family overlap-scaling "Peptide overlap by database size, Swiss-Prot 1 MiB to all of it"
look scaling "Peptide overlap by database size" overlap "Swiss-Prot in nested tiers under the one definition DecoyPyrat digests with: fully cleaved after K and R, 5 residues or more; the count compared is the target peptides also among the decoys, I read as L, the one DecoyPyrat reports. DecoyPyrat holds every target and decoy peptide in memory; zpx groups them in fixed memory, past which they go to scratch disk."
work facts "count the peptides targets and decoys share"
rows unordered
lanes zpx,decoypyrat
runs 3
memory 4G
command zpx "{bin} decoy {in} --method reverse --overlap {definitions}/{profile}.json --report {run}.json"
command decoypyrat "{bin} {in} -c KR -x -s -k -d rev -o {run}.fasta -t {run}.tmp"
profile zpx after-kr-full
profile decoypyrat after-kr-full
input real swissprot tiny,xsmall,small,whole

family entrapment "Entrapment proteins, one copy per target"
look table "Entrapment proteins" entrapment "Each tool writes every target, its reversed decoy, one entrapment protein of shuffled tryptic peptides, and that protein's decoy. zpx shuffles each piece again while it equals any target piece of 5 or more residues, I read as L; pyOpenMS shufflePeptides retries against the piece's own sequence only."
work fasta "write a target-decoy-entrapment FASTA"
lanes zpx,pyopenms-entrapment
runs 5
profile zpx "--entrapment-copies 1 --digest trypsin"
profile pyopenms-entrapment "--entrapment-copies 1 --digest trypsin"
input real human whole
input real swissprot xsmall

edges reverse
edge_expect tagged-record reject

# Each record as `identifier TAB role TAB sequence`, role T for a target and D
# for a decoy named by its target's identifier, the sequence uppercase. In the
# shuffle family a decoy's sequence is its residues in sorted order, so any
# permutation of the target compares equal.
facts() {
    if [[ "$FAMILY" == overlap* ]]; then overlap_facts; return; fi
    local file=-
    case "$LANE" in
        openms-decoydatabase | decoypyrat) cat >/dev/null; file="$RUN.fasta" ;;
    esac
    awk -v sorted="$([[ "$FAMILY" == shuffle ]] && echo 1)" -v trapped="$([[ "$FAMILY" == entrapment ]] && echo 1)" '
        function flush(   role, id, i, n, c, s) {
            if (head == "") return
            id = head; role = "T"
            if (substr(id, 1, 4) == "rev_") { id = substr(id, 5); role = "D" }
            if (substr(id, 1, 9) == "entrap_1_") { id = substr(id, 10); role = "E" role }
            s = toupper(seq)
            if ((sorted && role == "D") || (trapped && role ~ /^E/)) { n = split(s, c, ""); asort(c); s = ""; for (i = 1; i <= n; i++) s = s c[i] }
            print id "\t" role "\t" s
        }
        /^>/ { flush(); head = substr($1, 2); seq = ""; next }
        { gsub(/[ \t\r]/, ""); seq = seq $0 }
        END { flush() }' "$file"
}

# The peptide counts of a target-decoy database as `NAME TAB VALUE`: from zpx's
# report, DecoyPyrat's printed summary, or the overlap adapter's JSON. A
# family compares the counts every one of its tools reports: DecoyPyrat
# reports the target peptides among the decoys with I read as L alone.
overlap_facts() {
    local keep="target-distinct,decoy-distinct,target-shared,decoy-shared,collisions-exact,collisions-il"
    [[ "$FAMILY" == overlap ]] || keep="collisions-il"
    case "$LANE" in
        decoypyrat) awk -F: '$1 == "#intersection" { print "collisions-il\t" $2 + 0 }' ;;
        *) cat >/dev/null; peptide_section_rows "$RUN.json" ;;
    esac | awk -F'\t' -v keep=",$keep," 'index(keep, "," $1 ",")'
}

# The cause of each decoy that differs from zpx's, from the input's targets:
# terminal-kept, zpx's decoy with the final segment reversed but for the
# protein's last residue (DecoyDatabase); switch-wrap and kr-run, a decoy
# equal to DecoyPyrat's own revswitch (reverse, then swap each K and R with
# the residue before it, left to right, the first with the last), by whether
# the protein ends in K or R; mutated, a shuffled decoy whose residues are not
# its target's.
classify() {
    # Counts carry no protein to find a cause in.
    if [[ "$FAMILY" == overlap* ]]; then awk 'END { if (NR) printf "unexplained\t%d\n", NR }'; return; fi
    awk -F'\t' -v fasta="$CASE_PATH" -v family="$FAMILY" '
        BEGIN {
            while ((getline line < fasta) > 0) {
                if (substr(line, 1, 1) == ">") { id = substr(line, 2); sub(/[ \t].*/, "", id); continue }
                gsub(/[ \t\r]/, "", line); target[id] = target[id] toupper(line)
            }
        }
        function revswitch(t,   n, i, r, a, c) {
            n = length(t)
            for (i = 1; i <= n; i++) r[i - 1] = substr(t, n - i + 1, 1)
            for (i = 0; i < n; i++) {
                c = r[i]
                if (c == "K" || c == "R") { a = (i == 0) ? n - 1 : i - 1; r[i] = r[a]; r[a] = c }
            }
            c = ""; for (i = 0; i < n; i++) c = c r[i]
            return c
        }
        function terminal_kept(t, z,   start, i, tail, rev) {
            start = 0
            for (i = 2; i <= length(t); i++) if (index("KRX", substr(t, i - 1, 1))) start = i - 1
            if (length(t) - start < 2) return ""
            tail = substr(t, start + 1, length(t) - start - 1)
            rev = ""; for (i = length(tail); i >= 1; i--) rev = rev substr(tail, i, 1)
            return substr(z, 1, start) rev substr(t, length(t), 1)
        }
        $3 == "D" { got[$1, $2] = $4; ids[$2] }
        END {
            for (id in ids) {
                z = got["zpx", id]; l = got["lane", id]; t = target[id]
                if (z == "" || l == "") { count["unexplained"] += (z != "") + (l != ""); continue }
                if (family == "shuffle") cause = (length(l) == length(t)) ? "mutated" : "unexplained"
                else if (l == terminal_kept(t, z)) cause = "terminal-kept"
                else if (l == revswitch(t)) cause = (substr(t, length(t), 1) ~ /[KR]/) ? "switch-wrap" : "kr-run"
                else cause = "unexplained"
                count[cause] += 2
            }
            for (c in count) printf "%s\t%d\n", c, count[c]
        }'
}

# Decoy quality, untimed: each method's target-decoy database from each tool,
# on the human proteome, counted by zpx check under one definition (trypsin,
# 2 missed cleavages, length 7 to 50; bench/lib/definitions): distinct target
# and decoy peptides, decoy peptides also among the targets, exactly and with
# I read as L, each as a share of the distinct decoys, and distinct decoys
# over distinct targets. A tool that writes decoys alone is joined with the
# input's targets.
extra quality "method	lane	input	target_peptides	decoy_peptides	shared	shared_share	shared_il	shared_il_share	unique_ratio"
QUALITY_FAMILIES="reverse pseudo shuffle switch"
extra_quality_jobs() {
    local fam name path case
    for fam in $QUALITY_FAMILIES; do
        IFS=$'\t' read -r case path < <(cases | awk -F'\t' -v f="$fam" '$1 == f && $2 ~ /^human:/ && !n++ { print $2 "\t" $3 }')
        [[ -n "$path" ]] || continue
        for name in ${FAM_LANES[$fam]}; do
            printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$fam" "$name" "$path" "$case" "$(lane_id "$name" "$fam")" "$(TZ=UTC stat -L -c '%s:%y:%i' -- "$path")"
        done
    done
}
extra_quality_one() { # family lane path case lane-id input-id
    local fam name path case work cmd db rc
    IFS=$'\t' read -r fam name path case _ <<<"$1"
    work="$(scratch_dir quality)"
    cmd="$(expand "$(lane_tmpl "$name" "$fam")" "$name" "$path" - "$(lane_profile "$fam" "$name")" "$work/run")"
    local -a argv
    split_cmd argv "$cmd"
    (cd "$work" && in_scope 100% "${FAM_MEM[$fam]:-$BENCH_CHECK_MEM}" timeout "$BENCH_CHECK_TIMEOUT" "${argv[@]}" >"$work/out.fasta" 2>/dev/null)
    rc=$?
    db="$work/out.fasta"
    [[ ! -s "$work/run.fasta" ]] || db="$work/run.fasta"
    if ((rc == 0)); then
        if ! grep -q '^>[^r]' "$db" && ! grep -q '^>r[^e]' "$db"; then cat -- "$path" "$db" >"$work/joined.fasta"; db="$work/joined.fasta"; fi
        "$ZPX" check "$db" --definition "$BENCH/lib/definitions/trypsin-missed-2.json" --decoy-tag rev_ >"$work/report.json" || true
        jq -r --arg f "$fam" --arg l "$name" --arg c "$case" '.peptides | [$f, $l, $c, .distinct.target, .distinct.decoy,
            .collisions_exact, (.collisions_exact / .distinct.decoy), .collisions_il, (.collisions_il / .distinct.decoy),
            (.distinct.decoy / .distinct.target)] | @tsv' "$work/report.json"
    fi
    rm -f -- "$work"/{out.fasta,run.fasta,run.tmp,joined.fasta,report.json}
    rmdir -- "$work"
    ((rc == 0))
}

bench_main "$@"
