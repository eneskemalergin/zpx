#!/usr/bin/env bash
# Database checks: zpx check beside the tools that report a protein FASTA's
# facts in other proteomics software. Each tool reports its own subset of the
# facts; each is compared with zpx on that subset, input by input, before any
# of it is timed.
#
#   bash bench/check/run.sh MODE       (bash bench/check/run.sh help)
source "$(dirname -- "$0")/../lib/bench.sh"

job "checking protein FASTA databases"
truth "every fact the tool reports, the same as zpx's: records, residues, each letter's count, duplicates, and the shortest and longest sequence"
word title "Database checks"
word noun "check"
word peers "report the facts of a protein FASTA"
word verb "checks"
word whole "reading every record"
word output "facts"
word method "input"
word subject "reports records, residues, each letter's count, duplicates, lengths, decoy tags, and every malformed record, as JSON"
word profile_flag "check, on "
word compared_lead "Each tool reports its own subset of a database's facts: OpenMS FileInfo counts records, residues, letters, and duplicate sequences; the Pyteomics recount adds duplicate identifiers; seqkit counts records, residues, and lengths. Each is compared with zpx on the facts it reports, named after it."
word right_lead "Each tool's facts on each input compared with zpx's, fact by fact, before any of it is timed."
word screening_note "Every candidate here reports a database's facts and is kept. seqkit reports far fewer of them, so it is shown as descriptive, the floor of reading a FASTA file, and never ranked."
group "Reference proteomes" human,mouse
group "Swiss-Prot" swissprot
group "Target-decoy databases" human-decoys,decoy-mixed
rows unordered

lane zpx subject "{bin} check {in}"
lane openms-fileinfo equal "{bin} -threads 1 -no_progress -in {in}"
lane pyteomics equal "{tools}/venv/bin/python -I -B {tools}/adapters/python/check.py {in}"
overlap="{tools}/venv/bin/python -I -B -W ignore {tools}/adapters/python/overlap.py"
lane pyopenms equal "$overlap pyopenms definition Trypsin/P 2 7 50 rev_ {in}"
lane seqkit descriptive "{bin} stats -T -a {in}" note="reports records, residues, and lengths only, so it does less work than the others"

FILEINFO_FACTS="records,residues,letters,duplicate-sequences"
PYTEOMICS_FACTS="records,residues,letters,duplicate-sequences,duplicate-identifiers"
SEQKIT_FACTS="records,residues,lengths"

# Every candidate on one small input.
family screen "Screening: facts of 10 MiB of Swiss-Prot"
work facts "report a database's facts"
lanes zpx,openms-fileinfo,pyteomics,seqkit
runs 1
profile openms-fileinfo "$FILEINFO_FACTS"
profile pyteomics "$PYTEOMICS_FACTS"
profile seqkit "$SEQKIT_FACTS"
input real swissprot xsmall

family proteome "Facts of each reference proteome"
look main "Speed and memory" facts "Every record read and every fact reported, on the reference proteomes."
work facts "report a database's facts"
lanes zpx,openms-fileinfo,pyteomics,seqkit
profile openms-fileinfo "$FILEINFO_FACTS"
profile pyteomics "$PYTEOMICS_FACTS"
profile seqkit "$SEQKIT_FACTS"
input real human,mouse whole

family scaling "Facts by database size, Swiss-Prot 1 MiB to all of it"
look scaling "Database size" facts "Swiss-Prot in nested tiers, each holding the one below it, up to the whole database. Level throughput means time grows in step with the input; level memory means the tool streams it."
# FileInfo and the recount hold every sequence to find duplicates.
memory 4G
work facts "report a database's facts"
lanes zpx,openms-fileinfo,pyteomics,seqkit
runs 3
profile openms-fileinfo "$FILEINFO_FACTS"
profile pyteomics "$PYTEOMICS_FACTS"
profile seqkit "$SEQKIT_FACTS"
input real swissprot tiny,xsmall,small,whole

# The peptide section of a target-decoy database: each tool digests every
# record, a record named rev_ being a decoy, and counts distinct target and
# decoy peptides, those held by two or more records, and the target peptides
# also among the decoys, exactly and I read as L. Checked here, untimed: the
# decoy suite times the same counting (its overlap family).
family definition "Peptide section of a target-decoy database"
look table "Peptide section" definition "Each tool digests every record of a target-decoy database, up to 2 missed cleavages, 7 to 50 residues, cut after K and R (pyOpenMS's Trypsin/P also cuts after X, so it is compared under that rule), and counts what its targets and decoys share. Checked, not timed: the decoy suite times this counting."
work facts "count the peptides targets and decoys share"
timing off
lanes zpx,pyteomics,pyopenms
memory 2G
command zpx "{bin} check {in} --definition {definitions}/{profile}.json --decoy-tag rev_"
command pyteomics "$overlap pyteomics definition [KR] 2 7 50 rev_ {in}"
command pyopenms "$overlap pyopenms definition Trypsin/P 2 7 50 rev_ {in}"
profile zpx after-kr-missed-2
profile pyteomics after-kr-missed-2
profile pyopenms after-krx-missed-2
input shape human-decoys whole
input shape decoy-mixed xsmall

edges proteome

# Each fact as `NAME TAB VALUE`, NAME prefixed by its group (letters:A,
# lengths:shortest) where a group holds several. Only the groups in PROFILE
# are kept, so zpx is held to the facts the lane it is compared with reports.
facts() {
    if [[ "$FAMILY" == definition ]]; then definition_facts; return; fi
    case "$LANE" in
        zpx)
            jq -r '([.inputs[].records] | add) as $r | ([.inputs[].residues] | add) as $n
                | "records\t\($r)", "residues\t\($n)",
                  (.residues | to_entries[] | select(.value > 0) | "letters:\(.key)\t\(.value)"),
                  "duplicate-sequences\t\(.duplicates.sequences)", "duplicate-identifiers\t\(.duplicates.identifiers)",
                  "lengths:shortest\t\([.inputs[].shortest] | min)", "lengths:longest\t\([.inputs[].longest] | max)"' ;;
        openms-fileinfo)
            awk -F': *' '/^Number of sequences +:/ { print "records\t" $2 + 0 }
                /^Total amino acids +:/ { print "residues\t" $2 + 0 }
                /^# duplicated sequences:/ { print "duplicate-sequences\t" $2 + 0 }
                /^  [A-Za-z]:\t/ { split($0, p, "\t"); l = toupper(substr(p[1], 3, 1)); if (p[2] + 0 > 0) n[l] += p[2] }
                END { for (l in n) print "letters:" l "\t" n[l] }' ;;
        pyteomics)
            jq -r '"records\t\(.records)", "residues\t\(.residues)",
                (.letters | to_entries[] | select(.value > 0) | "letters:\(.key)\t\(.value)"),
                "duplicate-sequences\t\(.duplicate_sequences)", "duplicate-identifiers\t\(.duplicate_identifiers)"' ;;
        seqkit)
            awk -F'\t' 'NR == 2 { print "records\t" $4; print "residues\t" $5; print "lengths:shortest\t" $6; print "lengths:longest\t" $8 }' ;;
    esac | awk -F'\t' -v want=",$PROFILE," 'want == ",-," || index(want, "," (split($1, g, ":") ? g[1] : $1) ",")'
}

# The peptide section: zpx's report and the overlap adapter's JSON share a
# shape (peptide_section_rows).
definition_facts() { peptide_section_rows; }

# Facts carry no protein to find a cause in: every difference is unexplained.
classify() { awk 'END { if (NR) printf "unexplained\t%d\n", NR }'; }

bench_main "$@"
