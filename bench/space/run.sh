#!/usr/bin/env bash
# Search spaces: zpx space beside the tools that build a target-decoy peptide
# database in other proteomics software, under one definition every one of
# them can express: Sage's defaults, and without an enzyme for HLA peptides.
# Every tool's targets and decoys are checked against zpx's, in the tool's own
# decoy convention, before any of it is timed.
#
#   bash bench/space/run.sh MODE       (bash bench/space/run.sh help)
#
# BENCH_LEVEL=heavy adds whole Swiss-Prot, the semi-specific space of the
# human proteome, where Sage holds tens of GiB, and HLA class II lengths; its
# memory cap rises to match.
[[ "${BENCH_LEVEL:-routine}" != heavy ]] || BENCH_LIMIT_MEM="${BENCH_LIMIT_MEM:-64G}"
source "$(dirname -- "$0")/../lib/bench.sh"

job "building target-decoy search spaces"
truth "every target peptidoform, the proteins holding it, and its mass, the same as zpx's, and the decoys zpx's targets give in the tool's convention"
word title "Search spaces"
word noun "space"
word peers "build a target-decoy peptide database"
word verb "builds the search space of"
word whole "every target peptidoform and its decoy written"
word output "peptidoforms"
word method "definition"
word subject "writes every distinct target peptidoform with its exact mass, the proteins holding it, its decoy, and a collision flag, as a table"
word profile_flag "space, then space_facts.py "
word compared_lead "A search space is one definition applied to a whole database: the rule, missed cleavages, lengths, the mass window, and the modifications give every target peptidoform, each with its exact mass and the proteins holding it, then one decoy per target. zpx builds it in peptide-mass slices in fixed memory and writes it in mass order; Sage, the search engine it is compared with, holds the whole space in memory first. Every tool is given Sage's defaults, but for the spaces without an enzyme, whose settings are given with them; decoy conventions differ, so zpx's targets are turned into each tool's decoys before comparing."
word right_lead "Each tool's targets, with the proteins holding each and its mass, and its decoys, compared with zpx's before any of it is timed."
word screening_note "Crux is screened but left out of the rest of this page: in the screening table its time and memory pass Sage's, the tool kept. Pyteomics and pyOpenMS have no search-space builder, and AlphaBase's library builder has no adapter here yet, so none of them is a candidate."
group "Reference proteomes" human,mouse
group "Swiss-Prot" swissprot
rows unordered

# Sage's defaults: trypsin not before P, 7 to 50 residues, 500 to 5,000 Da,
# C +57.0216 fixed, M +15.9949 variable; {missed}, {maxvar}, and {spec} vary.
lane zpx subject "{bin} space {in} --digest trypsin-low --missed {missed} --length 7:50 --mass 500:5000 --fixed [+57.0216]@C --variable [+15.9949]@M --max-variable {maxvar} --specificity {spec}" outputs=.mzp
lane sage-space equal "{tools}/adapters/sage/space.sh {bin} {in} {run} tsv {missed} 7 50 500.0 5000.0 {maxvar} {spec}" outputs=.json
lane crux equal "{bin} tide-index --overwrite T --missed-cleavages {missed} --min-length 7 --max-length 50 --min-mass 500 --max-mass 5000 --mods-spec C+57.0216,{maxvar}M+15.9949 --max-mods {maxvar} --decoy-format peptide-reverse --peptide-list T --output-dir {run}.d {in} {run}.d" \
    outdir=.d outputs=.d/tide-index.peptides.txt,.d/tide-index.log.txt,.d/tide-index.params.txt,.d/tide-index.params.mztab,.d/pepix,.d/protix,.d/residue_stat
causes f32-mass
sage_mass="sums single-precision masses, within 1 ppm of zpx's exact sum"

# Every candidate on one small input: the evidence for which tools the rest of
# the suite keeps.
family screen "Screening: the search space of 10 MiB of Swiss-Prot"
work list "write every target peptidoform and its decoy"
lanes zpx,sage-space,crux
runs 1
memory 8G
param missed 2
param maxvar 2
param spec full
profile sage-space sage
profile crux crux
differ sage-space f32-mass "$sage_mass"
differ crux f32-mass "rounds masses to four decimals, within 1 ppm of zpx's"
differ crux mass-window "applies the mass window to the unmodified peptide, so oxidized forms past 5,000 Da stay in"
differ crux rare-residue "weighs selenocysteine (U) 18.011 Da heavier than zpx's residue mass"
input real swissprot xsmall

family proteome "Search space of each reference proteome"
look main "Speed and memory" sage-defaults "Every distinct target peptidoform and its decoy, on the reference proteomes, under Sage's default definition."
work list "write every target peptidoform and its decoy"
lanes zpx,sage-space
memory 8G
param missed 2
param maxvar 2
param spec full
profile sage-space sage
differ sage-space f32-mass "$sage_mass"
input real human,mouse whole

family mods "Search space of the human proteome by variable modifications"
look param "Variable modifications" sage-defaults "The human proteome with 0 to 3 oxidized methionines allowed per peptidoform. Each adds forms, so the work grows with it; the question is whether time follows the work and whether memory stays put."
work list "write every target peptidoform and its decoy"
lanes zpx,sage-space
memory 8G
param missed 2
param spec full
vary maxvar 0,1,2,3
profile sage-space sage
differ sage-space f32-mass "$sage_mass"
input real human whole

family scaling "Search space by database size, Swiss-Prot in nested tiers"
look scaling "Database size" sage-defaults "Swiss-Prot in nested tiers, each holding the one below it: 1 and 10 MiB on every version, to all of it at the heavy level. zpx builds in peptide-mass slices in fixed memory, so its memory stays put as the space grows; Sage holds every peptide in memory before it writes."
work list "write every target peptidoform and its decoy"
lanes zpx,sage-space
runs 3
param missed 2
param maxvar 2
param spec full
profile sage-space sage
differ sage-space f32-mass "$sage_mass"
if [[ "$BENCH_LEVEL" == heavy ]]; then
    memory 64G
    input real swissprot tiny,xsmall,small,whole
else
    memory 8G
    input real swissprot tiny,xsmall
fi

family semi "Semi-specific search space of the human proteome"
look table "Semi-specific" sage-defaults "The human proteome with one end of each peptide free, within the same bounds: tens of times the forms of the same proteins."
level heavy
work list "write every target peptidoform and its decoy"
lanes zpx,sage-space
runs 3
memory 64G
param missed 2
param maxvar 2
param spec semi
profile sage-space sage
differ sage-space f32-mass "$sage_mass"
input real human whole

# Without an enzyme: every span of a protein within a length window, as a
# search for HLA-presented peptides takes it. The input is 1 MiB because Sage
# holds every peptide in memory: 2.4 GiB there at class I lengths. zpx alone
# builds the class I space of a whole proteome.
hla_zpx="--specificity none --mass 500:5000 --fixed [+57.0216]@C --variable [+15.9949]@M --max-variable 1 --decoys both-ends-reverse"
family hla1 "Search space without an enzyme, HLA class I lengths"
look table "Without an enzyme, class I" class-I "HLA molecules present peptides that no enzyme rule describes, so a search for them takes every span of a protein within a length window: here 8 to 12 residues, as class I holds them, with at most one oxidized methionine. That is about five spans a residue, against a fifth of one for the tryptic spaces above. The input is 1 MiB of Swiss-Prot, because Sage holds every peptide in memory."
work list "write every target peptidoform and its decoy"
lanes zpx,sage-space
command zpx "{bin} space {in} --length 8:12 $hla_zpx"
command sage-space "{tools}/adapters/sage/space.sh {bin} {in} {run} tsv 0 8 12 500.0 5000.0 1 none"
runs 3
memory 4G
profile sage-space sage
differ sage-space f32-mass "$sage_mass"
input real swissprot tiny

family hla2 "Search space without an enzyme, HLA class II lengths"
look table "Without an enzyme, class II" class-II "The same input and settings at 12 to 25 residues, as class II holds them: about thirteen spans a residue."
level heavy
work list "write every target peptidoform and its decoy"
lanes zpx,sage-space
command zpx "{bin} space {in} --length 12:25 $hla_zpx"
command sage-space "{tools}/adapters/sage/space.sh {bin} {in} {run} tsv 0 12 25 500.0 5000.0 1 none"
runs 1
memory 12G
profile sage-space sage
differ sage-space f32-mass "$sage_mass"
input real swissprot tiny

family hla-human "Search space of the human proteome without an enzyme, HLA class I lengths"
look table "Without an enzyme, whole proteome" class-I "The class I space of the whole human proteome, 8 to 12 residues under the same settings, by zpx alone: Sage is not run at this size."
work list "write every target peptidoform of a proteome and its decoy without an enzyme"
lanes zpx
command zpx "{bin} space {in} --length 8:12 $hla_zpx"
runs 3
input real human whole

# The space as the file a search engine opens. No other tool writes one, so
# this is zpx's own time, not a comparison.
family file "Space file of the human proteome"
look table "The space file" sage-defaults "The human proteome's space under Sage's defaults, written with \`--format mzpithos\`: each distinct peptide once, with its mass, its occurrences, and the set definition its modified forms and decoys are derived from. It is one file for a program to open, where the table lists every peptidoform."
work list "write the space file"
lanes zpx
command zpx "{bin} space {in} --digest trypsin-low --missed 2 --length 7:50 --mass 500:5000 --fixed [+57.0216]@C --variable [+15.9949]@M --max-variable 2 --format mzpithos --output {run}.mzp"
input real human whole

edges proteome

# What each space holds, untimed: zpx's counts before the build (plan) and
# after it (count), and Sage's targets and decoys, on the reference proteomes.
# zpx keeps one decoy for every target and flags the collisions; Sage drops a
# decoy whose residues equal a target's.
word extra_content_heading "What each space holds"
word extra_content_lead "Untimed, under Sage's defaults. zpx counts its space twice: before building it (plan: the spans in the mass window and their forms, one per occurrence) and after (count: the same, then the distinct targets). The forms of both must agree, or the row is not written. zpx keeps one decoy for every target and flags each decoy whose residues equal a target's (collisions); Sage drops such a decoy, so its decoys fall short of its targets by about the collisions."
word extra_content_columns "Input|Proteins|Spans|Skipped|Forms|Targets|Decoys|Collisions|Sage targets|Sage decoys"
extra content "input	records	occurrences	skipped	planned	targets	decoys	collisions	sage_targets	sage_decoys"
extra_content_jobs() {
    local case path
    while IFS=$'\t' read -r case path; do
        printf '%s\t%s\t%s\n' "$case" "$path" "$(TZ=UTC stat -L -c '%s:%y:%i' -- "$path")"
    done < <(cases | awk -F'\t' '$1 == "proteome" { print $2 "\t" $3 }')
}
extra_content_one() { # case path input-id
    local case path work zcmd scmd plan count sage
    IFS=$'\t' read -r case path _ <<<"$1"
    work="$(scratch_dir content)"
    zcmd="$(expand "$(lane_tmpl zpx proteome)" zpx "$path" "missed=2;maxvar=2;spec=full" - "$work/run")"
    scmd="$(expand "$(lane_tmpl sage-space proteome)" sage-space "$path" "missed=2;maxvar=2;spec=full" - "$work/run")"
    local -a za sa
    split_cmd za "$zcmd"
    split_cmd sa "${scmd/ tsv / count }"
    plan="$(in_scope 100% 1G "${za[@]}" --format plan)" && count="$(in_scope 100% 1G "${za[@]}" --format count)" &&
        sage="$(cd "$work" && in_scope 100% 8G "${sa[@]}")"
    local rc=$?
    rm -f -- "$work/run.json"
    rmdir -- "$work"
    ((rc == 0)) || return 1
    # The plan's peptidoforms must be the count's: a mismatch writes no row.
    printf '%s\n%s\n%s\n' "$plan" "$count" "$sage" | awk -v c="$case" '
        { n = split($0, kv, "\t"); for (i = 1; i <= n; i++) { split(kv[i], p, "="); v[NR, p[1]] = p[2] } }
        END { if (v[1, "peptidoforms"] != v[2, "peptidoforms"]) exit 1
              printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", c, v[2, "records"], v[2, "occurrences"], v[2, "skipped"], v[1, "peptidoforms"],
              v[2, "targets"], v[2, "decoys"], v[2, "collisions"], v[3, "targets"], v[3, "decoys"] }'
}

# What the space file holds and takes on disk beside the table, untimed. The
# file keeps neither the modified forms nor the decoys, which a reader derives.
word extra_size_heading "What the space file takes on disk"
word extra_size_lead "Untimed: the same space as the table and as the space file. The table holds a line for every target peptidoform and every decoy; the file holds each distinct peptide once and the definition that gives its forms and decoys, so the two hold the same space, not the same rows."
word extra_size_columns "Input|Space|Table rows|Table, MiB|File, MiB"
extra size "input	space	rows	table	file"
extra_size_jobs() {
    local fam case path
    while IFS=$'\t' read -r fam case path; do
        printf '%s\t%s\t%s\t%s\n' "$fam" "$case" "$path" "$(TZ=UTC stat -L -c '%s:%y:%i' -- "$path")"
    done < <(cases | awk -F'\t' '$1 == "file" || $1 == "hla1" { print $1 "\t" $2 "\t" $3 }')
}
extra_size_one() { # family case path input-id
    local fam case path params=- search="no enzyme, 8 to 12" work table rc
    local -a cmd
    IFS=$'\t' read -r fam case path _ <<<"$1"
    # The file family's space is the main table's.
    [[ "$fam" != file ]] || { fam=proteome params="missed=2;maxvar=2;spec=full" search="trypsin, 7 to 50"; }
    work="$(scratch_dir size)"
    split_cmd cmd "$(expand "$(lane_tmpl zpx "$fam")" zpx "$path" "$params" - "$work/run")"
    # Two lines come before the rows: the definition and the column names.
    table="$(in_scope 100% 1G "${cmd[@]}" | wc -lc | awk '{ printf "%d\t%.0f", $1 - 2, $2 / 1048576 }')" &&
        in_scope 100% 1G "${cmd[@]}" --format mzpithos --output "$work/run.mzp" >/dev/null &&
        printf '%s\t%s\t%s\t%.0f\n' "$case" "$search" "$table" "$(awk -v b="$(stat -c %s -- "$work/run.mzp")" 'BEGIN { print b / 1048576 }')"
    rc=$?
    rm -f -- "$work/run.mzp"
    rmdir -- "$work"
    return "$rc"
}

# What entrapment made from a proteome shares with it, untimed: a shuffled
# protein can hold a peptide that a real one holds too, and a match to that
# peptide is no false one. `zpx decoy` shuffles between the sites of a rule,
# which a search without an enzyme does not cut at.
word extra_shared_heading "What entrapment shares with the targets"
word extra_shared_lead "Untimed, one entrapment copy of the human proteome by \`zpx decoy --entrapment-copies 1\`, seed 0, and no modifications: the distinct entrapment peptides of each search, those a human protein holds too, with I read as L, and their share. Without an enzyme, shuffling between trypsin's sites leaves more of them than shuffling each protein whole (\`no-cleavage\`)."
word extra_shared_columns "Search|Lengths|Shuffled under|Entrapment peptides|Shared|Share"
extra shared "search	lengths	shuffle	entrapment	shared	shared_share"
extra_shared_jobs() {
    local path="$DATA/real/human/whole.fasta" id
    [[ -f "$path" && -n "$(cases | awk -F'\t' '$1 == "hla1"')" ]] || return 0
    id="$(TZ=UTC stat -L -c '%s:%y:%i' -- "$path")"
    printf '%s\t%s\t%s\t%s\t%s\n' trypsin 7:50 trypsin "$path" "$id" none 8:12 trypsin "$path" "$id" none 8:12 no-cleavage "$path" "$id"
}
extra_shared_one() { # search lengths shuffle path input-id
    local search lengths shuffle path zpx work rc
    local -a rule=(--specificity none)
    IFS=$'\t' read -r search lengths shuffle path _ <<<"$1"
    [[ "$search" == none ]] || rule=(--digest "$search" --missed 2)
    zpx="$(expand "{bin}" zpx "$path" - - -)"
    work="$(scratch_dir shared)"
    in_scope 100% 1G "$zpx" decoy "$path" --digest "$shuffle" --entrapment-copies 1 --order targets-first |
        awk '/^>/ { keep = /^>entrap_/ } keep' >"$work/entrapment.fasta" &&
        in_scope 100% 1G "$zpx" space "$path" --entrapment "$work/entrapment.fasta" "${rule[@]}" --length "$lengths" --format count >"$work/counts"
    rc=$?
    ((rc != 0)) || awk -F'\t' -v s="$search" -v l="$lengths" -v r="$shuffle" '
        $1 == "role=entrapment" { split($2, all, "="); split($3, only, "=") }
        END { if (!(all[2] > 0)) exit 1
              printf "%s\t%s\t%s\t%d\t%d\t%.6f\n", s, l, r, all[2], all[2] - only[2], (all[2] - only[2]) / all[2] }' "$work/counts" || rc=1
    rm -f -- "$work/entrapment.fasta" "$work/counts"
    rmdir -- "$work"
    return "$rc"
}

# Each tool's space as rows: `T TAB peptidoform TAB proteins TAB mass` for a
# target, the mass to 0.001 Da, and `D TAB peptidoform` for a decoy; zpx's
# space in the convention of the tool it is compared with (PROFILE), made by
# bench/lib/space_facts.py.
facts() {
    case "$LANE" in
        zpx) "$REPO/tools/venv/bin/python" -I -B "$BENCH/lib/space_facts.py" "$PROFILE" ;;
        sage-space) awk -F'\t' '{ if ($1 == "1") printf "T\t%s\t%s\t%.3f\n", $2, $4, $3; else print "D\t" $2 }' ;;
        crux) cat >/dev/null
              awk -F'\t' 'NR > 1 { n = split($4, p, ","); delete seen; c = 0; for (i = 1; i <= n; i++) { sub(/\([0-9]+\)$/, "", p[i]); if (!(p[i] in seen)) { seen[p[i]]; c++ } }
                  printf "T\t%s\t%d\t%.3f\n", $1, c, $3 }' "$RUN.d/tide-index.peptides.txt" ;;
    esac
}

# The cause of each differing row: f32-mass, a target both sides hold whose
# masses differ by at most 1 ppm beyond rounding; rare-residue, one whose
# masses differ more and whose residues hold U or O; mass-window, a target only the tool holds
# whose own mass passes 5,000 Da.
classify() {
    awk -F'\t' '
        $2 == "T" { key = $3 SUBSEP $4; mass[$1, key] = $5; keys[key]; if ($1 == "lane") over[key] = ($5 + 0 > 5000); next }
        { count["unexplained"]++ }
        END {
            for (k in keys) {
                z = mass["zpx", k]; l = mass["lane", k]
                d = z - l; if (d < 0) d = -d
                # 1 ppm, and the 0.001 Da both masses were rounded to.
                split(k, kp, SUBSEP)
                if (z != "" && l != "" && d <= z * 1e-6 + 0.0011) count["f32-mass"] += 2
                else if (z != "" && l != "" && kp[1] ~ /[UO]/) count["rare-residue"] += 2
                else if (z == "" && over[k]) count["mass-window"]++
                else count["unexplained"] += (z != "") + (l != "")
            }
            for (c in count) printf "%s\t%d\n", c, count[c]
        }'
}

bench_main "$@"
