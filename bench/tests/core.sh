#!/usr/bin/env bash
# Checks the benchmark core on fixtures, without the corpus: declarations and
# validation, identities, the edge inputs, the check stage with fake tools
# whose differences are known, the timing stage, and the quick checks. Each
# part runs in a subshell with its own scratch directory and cleanup.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bench="$(dirname -- "$here")"
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}
# Removes the run logs a suite's runs wrote under RESULTS.
clear_logs() { # results-dir...
    local d f
    for d; do
        for f in "$d"/logs/*.log; do [[ ! -f "$f" ]] || rm -f -- "$f"; done
        rm -f -- "$d/latest.log" "$d/runs.tsv"
        [[ ! -d "$d/logs" ]] || rmdir -- "$d/logs"
    done
}

declarations() (
work="$(mktemp -d /var/tmp/zpx-bench-core.XXXXXX)"
cleanup() {
    rm -f -- "$work"/data/real/human/{manifest.tsv,whole.fasta,tiny.fasta} "$work"/data/real/mouse/{manifest.tsv,whole.fasta} \
        "$work"/data/shapes/titin/{manifest.tsv,small.fasta} "$work/suite/run.sh" "$work"/{out,err,fake-zpx,dep/a}
    rmdir -- "$work"/data/real/human "$work"/data/real/mouse "$work"/data/shapes/titin "$work"/data/real "$work"/data/shapes \
        "$work/data" "$work/suite" "$work/dep" "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}

for f in "$bench"/lib/bench.sh "$bench"/lib/*/make.sh "$bench"/tests/*.sh "$bench"/*/run.sh; do bash -n "$f" || fail "syntax: $f"; done

# A fixture corpus: two real sources and one shape, each with its manifest.
mkdir -p -- "$work"/data/real/human "$work"/data/real/mouse "$work"/data/shapes/titin "$work/suite" "$work/dep"
printf '>sp|P1|A\nMKRAPEPTIDEK\n>sp|P2|B\nMAAK\n' >"$work/data/real/human/whole.fasta"
printf '>sp|P1|A\nMKRAPEPTIDEK\n' >"$work/data/real/human/tiny.fasta"
printf '>sp|Q1|C\nMKKR\n' >"$work/data/real/mouse/whole.fasta"
printf '>t1\nMAAAAAAAAK\n' >"$work/data/shapes/titin/small.fasta"
printf 'tier\tfile\trecords\tresidues\tbytes\nwhole\twhole.fasta\t2\t16\t34\ntiny\ttiny.fasta\t1\t12\t22\n' >"$work/data/real/human/manifest.tsv"
printf 'tier\tfile\trecords\tresidues\tbytes\nwhole\twhole.fasta\t1\t4\t14\n' >"$work/data/real/mouse/manifest.tsv"
printf 'tier\tfile\trecords\tresidues\tbytes\nsmall\tsmall.fasta\t1\t10\t15\n' >"$work/data/shapes/titin/manifest.tsv"
export BENCH_DATA="$work/data"

suite() { # extra declaration lines -> suite/run.sh
    cat >"$work/suite/run.sh" <<EOF
source "$bench/lib/bench.sh"
job "digesting protein FASTA"
truth "the distinct peptides of each protein"
describe human "Human reference proteome"
describe mouse "Mouse reference proteome"
describe titin "Few very long proteins"
lane zpx subject "{bin} digest {in} --format count"
lane pyteomics equal "{bin} -I {tools}/adapters/python/digest.py pyteomics {in} {missed}"
family full "Tryptic peptides"
work count "count the distinct peptides"
lanes zpx,pyteomics
param missed 2
input real human whole,tiny
input real mouse whole
$1
facts() { cat; }
if [[ "\${1:-}" == __probe ]]; then shift; "\$@"; exit; fi
bench_main "\$@"
EOF
}

# Help, an unknown mode, and a valid suite's cases.
suite ''
bash "$work/suite/run.sh" help | grep -q '^  check ' || fail 'help lacks check'
if bash "$work/suite/run.sh" nonsense >/dev/null 2>&1; then fail 'an unknown mode was accepted'; fi
bash "$work/suite/run.sh" list >"$work/out" || fail 'list failed on a valid suite'
[[ "$(wc -l <"$work/out")" == 3 ]] || fail "list: expected 3 cases, got $(wc -l <"$work/out")"
printf 'full\thuman:whole\t%s\t2\t16\t34\thuman\twhole\treal\tmissed=2\n' "$work/data/real/human/whole.fasta" | cmp -s - <(head -1 "$work/out") ||
    fail "list: unexpected first case: $(head -1 "$work/out")"
CASES='^full:mouse' bash "$work/suite/run.sh" list >"$work/out"
[[ "$(cut -f2 "$work/out")" == mouse:whole ]] || fail 'CASES did not keep only the mouse case'

# A varied parameter gives one case per value, named in the id; parameters are
# in name order.
suite 'vary depth 1,3'
bash "$work/suite/run.sh" list >"$work/out"
[[ "$(wc -l <"$work/out")" == 6 ]] || fail 'vary: expected 6 cases'
grep -qP '\thuman:tiny:depth=3\t.*\tdepth=3;missed=2$' "$work/out" || fail 'vary: case id or parameter order is wrong'

# A shape input.
suite 'family scale "Scale"
work count "count the distinct peptides"
lanes zpx
input shape titin small'
bash "$work/suite/run.sh" list >"$work/out"
grep -qP '^scale\ttitin:small\t.*\ttitin\tsmall\tshape\t-$' "$work/out" || fail "shape case: $(grep titin "$work/out")"

# Validation names each mistake and stops before any work.
expect_invalid() { # declarations, message part
    suite "$1"
    if bash "$work/suite/run.sh" list >/dev/null 2>"$work/err"; then fail "accepted: $1"; fi
    grep -qF -- "$2" "$work/err" || fail "message lacks '$2': $(cat "$work/err")"
}
expect_invalid 'truth ""' 'truth is not declared'
expect_invalid 'lane sage-digest subject "{bin} {in}"' 'only zpx is the subject'
expect_invalid 'lane openms-digestor descriptive "{bin} -in {in}"' 'a descriptive lane needs note='
expect_invalid 'lane nosuch equal "{bin}"' 'lane nosuch is not in the registry'
expect_invalid 'family other ""
work count "x"
lanes zpx
input real human whole' 'family other has no title'
expect_invalid 'family other "Other"
lanes zpx
input real human whole' 'family other: work must be one of'
expect_invalid 'family other "Other"
work count "x"
lanes pyteomics
input real human whole' 'family other does not hold the zpx lane'
expect_invalid 'family other "Other"
work count "x"
lanes zpx,sage-digest
input real human whole' 'family other: lane sage-digest is not declared'
expect_invalid 'command zpx "{bin} digest {in} --length {length}"' 'uses {length}, which no param line declares'
expect_invalid 'memory 9G' 'family full: memory: 9G is above BENCH_LIMIT_MEM (8G)'
expect_invalid 'differ pyteomics nosuch "x"' 'lane pyteomics: unknown cause nosuch'
expect_invalid 'differ pyteomics initiator-met ""' 'cause initiator-met needs its text'
expect_invalid 'profile sage-digest trypsin' 'profile names sage-digest, which is not one of its lanes'
expect_invalid 'input real rat whole' 'source rat has no describe line'
expect_invalid 'input real mouse tiny' 'no manifest row for real mouse tiny'
expect_invalid 'lane pyopenms equal "{bin} {in}" cores=12' 'cores=12 is above BENCH_MAX_CORES (8)'
expect_invalid 'lane pyopenms equal "{bin} {in}" speed=1' 'lane pyopenms: unknown option speed=1'
suite ''
if BENCH_MAX_CORES=16 bash "$work/suite/run.sh" list >/dev/null 2>"$work/err"; then fail 'BENCH_MAX_CORES=16 was accepted'; fi
grep -qF 'BENCH_MAX_CORES 16 is above BENCH_LIMIT_CORES (8)' "$work/err" || fail "core limit message: $(cat "$work/err")"
if BENCH_MEM=16G bash "$work/suite/run.sh" list >/dev/null 2>"$work/err"; then fail 'BENCH_MEM=16G was accepted'; fi
BENCH_MAX_CORES=16 BENCH_LIMIT_CORES=16 bash "$work/suite/run.sh" list >/dev/null || fail 'a raised core limit was refused'

# Two lanes that share a color and a shape cannot share a family.
expect_invalid 'lane sage-space equal "{bin} {in}"
lane sage-digest equal "{bin} {in}"
family both "Both"
work count "x"
lanes zpx,sage-digest,sage-space
input real human whole' 'lanes sage-digest and sage-space share a color and a shape'

# Identities: the same bytes keep a binary's identity; a changed command, a
# changed binary, or a changed dependency changes a lane's.
suite ''
printf 'one' >"$work/fake-zpx"
chmod +x "$work/fake-zpx"
a="$(ZPX="$work/fake-zpx" bash "$work/suite/run.sh" __probe lane_id zpx full)"
b="$(ZPX="$work/fake-zpx" bash "$work/suite/run.sh" __probe lane_id zpx full)"
[[ "$a" == "$b" ]] || fail 'lane identity is not stable'
printf 'two' >"$work/fake-zpx"
c="$(ZPX="$work/fake-zpx" bash "$work/suite/run.sh" __probe lane_id zpx full)"
[[ "$a" != "$c" ]] || fail 'a rebuilt zpx kept its identity'
suite 'command zpx "{bin} digest {in} --format tsv"'
d="$(ZPX="$work/fake-zpx" bash "$work/suite/run.sh" __probe lane_id zpx full)"
[[ "$c" != "$d" ]] || fail 'a changed command kept the lane identity'
e="$(ZPX="$work/fake-zpx" bash "$work/suite/run.sh" __probe lane_id zpx)"
[[ "$d" != "$e" ]] || fail 'the family command and the default command share an identity'
printf 'x' >"$work/dep/a"
f1="$(bash "$work/suite/run.sh" __probe dirid "$work/dep")"
printf 'y' >"$work/dep/a"
f2="$(bash "$work/suite/run.sh" __probe dirid "$work/dep")"
[[ "$f1" != "$f2" ]] || fail 'a changed file kept its directory identity'
[[ "$(bash "$work/suite/run.sh" __probe to_bytes 8G)" == 8589934592 ]] || fail 'to_bytes 8G'

)

edges_writer() (
work="$(mktemp -d /var/tmp/zpx-bench-edgetest.XXXXXX)"
cleanup() {
    local f
    for f in "$work"/data/edges/*.fasta; do rm -f -- "$f"; done
    rm -f -- "$work/data/edges/edges.key" "$work"/suite/run.sh "$work"/rows
    rmdir -- "$work/data/edges" "$work/data" "$work/suite" "$work" 2>/dev/null || true
}
trap cleanup EXIT
mkdir -p -- "$work/suite" "$work/data"
printf 'source "%s/lib/bench.sh"\nif [[ "${1:-}" == __probe ]]; then shift; "$@"; exit; fi\n' "$bench" >"$work/suite/run.sh"
export BENCH_DATA="$work/data"
dir="$work/data/edges"
bash "$work/suite/run.sh" __probe make_edges || fail 'the edge writer failed'
bash "$work/suite/run.sh" __probe eval 'printf "%s\n" "$EDGE_ROWS"' >"$work/rows"
while IFS=$'\t' read -r name kind strict lenient label; do
    [[ -f "$dir/$name.fasta" ]] || fail "no file for $name"
    [[ "$kind" =~ ^(valid|malformed|policy)$ && "$strict" =~ ^(accept|reject)$ && -n "$label" ]] || fail "edge row $name"
    [[ "$kind" != valid || ("$strict" == accept && "$lenient" == clean) ]] || fail "$name: a valid row must be accepted and clean"
    [[ "$kind" != malformed || ("$strict" == reject && "$lenient" != clean) ]] || fail "$name: a malformed row must be refused and name a fault"
done <"$work/rows"
[[ "$(wc -l <"$work/rows")" == "$(ls "$dir"/*.fasta | wc -l)" ]] || fail 'not one file per edge row'
head1() { od -An -tx1 -N "$2" "$dir/$1.fasta" | tr -d ' \n'; }
[[ ! -s "$dir/empty.fasta" ]] || fail 'empty is not empty'
[[ "$(head1 byte-order-mark 3)" == efbbbf ]] || fail 'byte-order-mark does not start with EF BB BF'
[[ "$(head1 gzip-bytes 2)" == 1f8b ]] || fail 'gzip-bytes is not gzip'
grep -q $'\r$' "$dir/crlf.fasta" || fail 'crlf has no CR'
[[ "$(tr -cd '\n' <"$dir/cr-line-ends.fasta" | wc -c)" == 0 ]] || fail 'cr-line-ends holds an LF'
[[ "$(tr -cd '\000' <"$dir/nul-in-sequence.fasta" | wc -c)" == 1 ]] || fail 'nul-in-sequence holds no NUL'
(($(stat -c %s "$dir/long-line.fasta") > 8388608)) || fail 'long-line is under 8 MiB'
(($(head -1 "$dir/long-header.fasta" | wc -c) > 1048576)) || fail 'long-header is under 1 MiB'
touch -d '2000-01-01' "$dir/edges.key"
bash "$work/suite/run.sh" __probe make_edges
[[ "$(stat -c %Y "$dir/edges.key")" == "$(date -d 2000-01-01 +%s)" ]] || fail 'the edge files were written again with nothing changed'
)

checks() (
work="$(mktemp -d /var/tmp/zpx-bench-checktest.XXXXXX)"
before="$(ls -d /var/tmp/zpx-run-* 2>/dev/null || true)"
cleanup() {
    local name
    rm -f -- "$work"/suite/results/{checks.tsv,edges.tsv} "$work"/suite/run.sh "$work"/edge/results/{checks.tsv,edges.tsv} "$work"/edge/run.sh \
        "$work"/bin/{fake-zpx,peer-met,peer-junk,peer-crash,peer-fat,peer-lax} "$work"/{tools.tsv,out,err} \
        "$work"/data/real/human/{whole.fasta,manifest.tsv}
    if [[ -d "$work/data/edges" ]]; then
        for name in "$work"/data/edges/*.fasta; do rm -f -- "$name"; done
        rm -f -- "$work/data/edges/edges.key"
    fi
    clear_logs "$work"/suite/results "$work"/edge/results
    rmdir -- "$work"/suite/results "$work"/suite "$work"/edge/results "$work"/edge "$work"/bin "$work"/data/real/human "$work"/data/real \
        "$work"/data/edges "$work"/data "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}

mkdir -p -- "$work"/bin "$work"/suite "$work"/edge "$work"/data/real/human
printf '>P1 first\nMKRAPEPTIDEKPAAR\n>P2 second\nAAKPLLRMM\n>P3 third\nMSSSKAAA\n' >"$work/data/real/human/whole.fasta"
printf 'tier\tfile\trecords\tresidues\tbytes\nwhole\twhole.fasta\t3\t33\t%s\n' "$(stat -c %s "$work/data/real/human/whole.fasta")" >"$work/data/real/human/manifest.tsv"
# Tryptic pairs, protein TAB peptide, cutting after K or R; trypsin-p does not
# cut before P.
cat >"$work/bin/fake-zpx" <<'EOF'
#!/usr/bin/env bash
awk -v rule="$1" '/^>/ { if (id != "") emit(); id = substr($1, 2); seq = ""; next } { seq = seq $0 } END { if (id != "") emit() }
function emit(i, c, start) { start = 1; for (i = 1; i < length(seq); i++) { c = substr(seq, i, 1); if ((c == "K" || c == "R") && !(rule == "trypsin-p" && substr(seq, i + 1, 1) == "P")) { print id "\t" substr(seq, start, i - start + 1); start = i + 1 } } print id "\t" substr(seq, start) }' "$2"
EOF
printf '#!/usr/bin/env bash\n"%s/fake-zpx" trypsin "$1" | awk -F"\\t" '"'"'!seen[$1]++ && $2 ~ /^M/ { print $1 "\\t" substr($2, 2); next } { print }'"'"'\n' "$work/bin" >"$work/bin/peer-met"
printf '#!/usr/bin/env bash\n"%s/fake-zpx" trypsin "$1"\nprintf "P1\\tWWWWWW\\n"\n' "$work/bin" >"$work/bin/peer-junk"
printf '#!/usr/bin/env bash\nkill -SEGV $$\n' >"$work/bin/peer-crash"
# Killed the way a memory cap kills, without filling memory.
printf '#!/usr/bin/env bash\nkill -KILL $$\n' >"$work/bin/peer-fat"
printf '#!/usr/bin/env bash\nexit 0\n' >"$work/bin/peer-lax"
chmod +x "$work"/bin/*
{
    printf 'id\tpath\tdeps\tfamily\tlabel\tlight\tdark\tshape\n'
    printf 'zpx\tzig-out/bin/zpx\t-\tzpx\tzpx\t#f7a41d\t#f7a41d\tcircle\n'
    for t in peer-same:fake-zpx:square peer-pro:fake-zpx:diamond peer-met:peer-met:triangle peer-junk:peer-junk:plus \
        peer-crash:peer-crash:star peer-fat:peer-fat:cross peer-lax:peer-lax:triangle-down; do
        IFS=: read -r id bin shape <<<"$t"
        printf '%s\t%s/bin/%s\t-\tpeers\t%s\t#6f6f6f\t#b8b8b8\t%s\n' "$id" "$work" "$bin" "$id" "$shape"
    done
} >"$work/tools.tsv"
export BENCH_DATA="$work/data" BENCH_REGISTRY="$work/tools.tsv"

cat >"$work/suite/run.sh" <<EOF
source "$bench/lib/bench.sh"
job "digesting protein FASTA"
truth "zpx's pairs under the profile that matches each tool"
describe human "Fixture proteins"
lane zpx subject "{bin} {profile} {in}"
lane peer-same equal "{bin} trypsin {in}"
lane peer-pro equal "{bin} trypsin-p {in}"
lane peer-met equal "{bin} {in}"
lane peer-junk equal "{bin} {in}"
lane peer-crash equal "{bin}"
lane peer-fat equal "{bin}"
family full "Tryptic pairs"
work list "list the (protein, peptide) pairs"
lanes zpx,peer-same,peer-pro,peer-met,peer-junk,peer-crash,peer-fat
param profile trypsin
memory 64M
profile peer-pro trypsin-p
differ peer-met initiator-met "writes the first peptide without its initiator methionine"
input real human whole
facts() { cat; }
if [[ "\${1:-}" == __probe ]]; then shift; "\$@"; exit; fi
bench_main "\$@"
EOF

if ZPX="$work/bin/fake-zpx" bash "$work/suite/run.sh" check >"$work/out" 2>"$work/err"; then :; fi
row() { awk -F'\t' -v l="$1" '$4 == l' "$work/suite/results/checks.tsv"; }
[[ "$(row peer-same | cut -f5,8)" == $'ran\t0' ]] || fail "peer-same: $(row peer-same)"
[[ "$(row peer-pro | cut -f5,8)" == $'ran\t0' ]] || fail "peer-pro did not match under its profile: $(row peer-pro)"
[[ "$(row peer-met | cut -f8,9)" == $'4\tinitiator-met:4' ]] || fail "peer-met causes: $(row peer-met)"
[[ "$(row peer-junk | cut -f9)" == unexplained:1 ]] || fail "peer-junk causes: $(row peer-junk)"
[[ "$(row peer-crash | cut -f5)" == error ]] || fail "peer-crash: $(row peer-crash)"
row peer-fat | grep -q 'killed at its memory cap (64M)' || fail "peer-fat: $(row peer-fat)"
grep -q 'PASS  full human:whole peer-met' "$work/err" || fail 'peer-met did not pass with its declared cause'
grep -q 'FAIL  full human:whole peer-junk' "$work/err" || fail 'peer-junk did not fail'
grep -q 'DONE\|FAIL  3 of 6 checks pass' "$work/err" || fail "summary line: $(tail -1 "$work/err")"
ZPX="$work/bin/fake-zpx" bash "$work/suite/run.sh" __probe check_status full peer-pro ran proline-rule:3 | grep -qx fail || fail 'an undeclared cause passed'

# A second check runs nothing; a changed command checks that lane again; a
# function no verdict reaches keeps every check; a changed fact checks every
# lane again.
ZPX="$work/bin/fake-zpx" bash "$work/suite/run.sh" check >/dev/null 2>"$work/err" || true
grep -q '6 checks, 6 cached, 0 to run' "$work/err" || fail "the cache was not used: $(grep 'checks,' "$work/err")"
sed -i 's|^lane peer-junk equal "{bin} {in}"|lane peer-junk equal "{bin}  {in}"|' "$work/suite/run.sh"
ZPX="$work/bin/fake-zpx" bash "$work/suite/run.sh" check >/dev/null 2>"$work/err" || true
grep -q '6 checks, 5 cached, 1 to run' "$work/err" || fail "a changed command: $(grep 'checks,' "$work/err")"
sed -i 's/^job .*/&\nword extra "a phrase"/' "$work/suite/run.sh"
ZPX="$work/bin/fake-zpx" bash "$work/suite/run.sh" check >/dev/null 2>"$work/err" || true
grep -q '6 checks, 6 cached, 0 to run' "$work/err" || fail "a new declaration: $(grep 'checks,' "$work/err")"
printf 'unrelated() { echo report; }\n' >>"$work/suite/run.sh"
ZPX="$work/bin/fake-zpx" bash "$work/suite/run.sh" check >/dev/null 2>"$work/err" || true
grep -q '6 checks, 6 cached, 0 to run' "$work/err" || fail "a function no verdict reaches: $(grep 'checks,' "$work/err")"
sed -i 's/^facts() { cat; }$/facts() { cat -; }/' "$work/suite/run.sh"
ZPX="$work/bin/fake-zpx" bash "$work/suite/run.sh" check >/dev/null 2>"$work/err" || true
grep -q '6 checks, 0 cached, 6 to run' "$work/err" || fail "a changed fact: $(grep 'checks,' "$work/err")"
[[ "$(awk 'END { print NR }' "$work/suite/results/checks.tsv")" == 7 ]] || fail 'checks.tsv holds more than one row per family, case, and lane'

# The edge inputs: the real zpx keeps its contract on every row, and a tool
# that accepts everything is wrong on malformed rows and policy on policy rows.
repo="$(dirname -- "$bench")"
if [[ -x "$repo/zig-out/bin/zpx" ]]; then
    cat >"$work/edge/run.sh" <<EOF
source "$bench/lib/bench.sh"
job "digesting protein FASTA"
truth "zpx's count line"
describe human "Fixture proteins"
lane zpx subject "{bin} digest {in} --digest trypsin --format count"
lane peer-lax equal "{bin} {in}"
family full "Counts"
work count "count the peptides"
lanes zpx,peer-lax
input real human whole
edges full
facts() { cat; }
if [[ "\${1:-}" == __probe ]]; then shift; "\$@"; exit; fi
bench_main "\$@"
EOF
    ZPX="$repo/zig-out/bin/zpx" bash "$work/edge/run.sh" check >"$work/out" 2>"$work/err" || true
    grep -q "zpx off its contract on 0" "$work/err" || fail "zpx on the edge inputs: $(grep -E 'edges' "$work/err" | tail -3)"
    rows="$(ZPX="$repo/zig-out/bin/zpx" bash "$work/edge/run.sh" __probe eval 'printf "%s\n" "$EDGE_ROWS"' | wc -l)"
    [[ "$(awk -F'\t' '$3 == "zpx"' "$work/edge/results/edges.tsv" | wc -l)" == "$rows" ]] || fail 'zpx did not run on every edge input'
    while IFS=$'\t' read -r edge kind expected _; do
        rc="$(awk -F'\t' -v e="$edge" '$2 == e && $3 == "peer-lax" { print $4 }' "$work/edge/results/edges.tsv")"
        v="$(ZPX="$repo/zig-out/bin/zpx" bash "$work/edge/run.sh" __probe edge_verdict peer-lax "$kind" "$expected" "$rc")"
        case "$kind" in
            valid) [[ "$v" == right ]] ;;
            malformed) [[ "$v" == wrong ]] ;;
            policy) [[ "$v" == policy ]] ;;
        esac || fail "peer-lax on $edge: $v"
    done < <(ZPX="$repo/zig-out/bin/zpx" bash "$work/edge/run.sh" __probe eval 'printf "%s\n" "$EDGE_ROWS"')
else
    printf 'skip: zig-out/bin/zpx is not built; edge inputs not checked\n' >&2
fi

# A run clears the scratch a stopped run left: its job directories, then its own.
stale="$(mktemp -d /var/tmp/zpx-run-999999999-check.XXXXXX)"
mkdir -- "$stale/1"
: >"$stale/diff"
: >"$stale/1/err.peer-same"
ZPX="$work/bin/fake-zpx" bash "$work/suite/run.sh" check >/dev/null 2>"$work/err" || true
[[ ! -e "$stale" ]] || fail "a stopped run's scratch was left: $(ls -R "$stale")"
grep -q "cleared the scratch of 1 stopped runs' directories" "$work/err" || fail 'the stale scratch was not named in the log'

# Every run writes its own log, latest.log points at the newest, and runs.tsv
# holds one line per run with its outcome.
log="$work/suite/results/latest.log"
[[ -L "$log" && -f "$log" ]] || fail "check wrote no latest.log"
grep -q ' run     START ' "$log" && grep -q ' run     END   check ok after ' "$log" || fail "the run log lacks its START or END line"
[[ "$(tail -n +2 "$work/suite/results/runs.tsv" | wc -l)" == "$(ls "$work"/suite/results/logs/*.log | wc -l)" ]] || fail "runs.tsv and the logs disagree"
awk -F'\t' 'NR > 1 && $8 != "ok" && $8 != "stopped" { exit 1 }' "$work/suite/results/runs.tsv" || fail "runs.tsv has an unknown outcome"

after="$(ls -d /var/tmp/zpx-run-* 2>/dev/null || true)"
[[ "$before" == "$after" ]] || fail "scratch left behind: $after"
)

timing() (
work="$(mktemp -d /var/tmp/zpx-bench-timetest.XXXXXX)"
before="$(ls -d /var/tmp/zpx-run-* 2>/dev/null || true)"
cleanup() {
    local d f
    for d in "$work"/suite/results/batches/*/; do
        [[ -d "$d" ]] || continue
        rm -f -- "$d"/{meta.tsv,load,summary.tsv,zebrac.json,zpx.tsv,peer-same.tsv,peer-slow.tsv,peer-out.tsv}
        rmdir -- "$d"
    done
    for f in meta words lanes families cases summary checks causes threads edges; do rm -f -- "$work/suite/results/report/$f.tsv"; done
    rm -f -- "$work"/suite/results/{checks.tsv,probes.tsv,picks.tsv} "$work"/suite/run.sh "$work"/bin/{fake-zpx,peer-slow,peer-junk,peer-out} \
        "$work"/{tools.tsv,out,err} "$work"/data/real/human/{whole.fasta,manifest.tsv}
    clear_logs "$work"/suite/results
    rmdir -- "$work"/suite/results/report "$work"/suite/results/batches "$work"/suite/results "$work"/suite "$work"/bin \
        "$work"/data/real/human "$work"/data/real "$work"/data "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}

mkdir -p -- "$work"/bin "$work"/suite "$work"/data/real/human
printf '>P1 first\nMKRAPEPTIDEKPAAR\n>P2 second\nAAKPLLRMM\n' >"$work/data/real/human/whole.fasta"
printf 'tier\tfile\trecords\tresidues\tbytes\nwhole\twhole.fasta\t2\t25\t%s\n' "$(stat -c %s "$work/data/real/human/whole.fasta")" >"$work/data/real/human/manifest.tsv"
printf '#!/usr/bin/env bash\nawk '"'"'/^>/ { id = substr($1, 2); next } { print id "\\t" $0 }'"'"' "$1"\n' >"$work/bin/fake-zpx"
printf '#!/usr/bin/env bash\nsleep 0.15\nexec "%s/fake-zpx" "$1"\n' "$work/bin" >"$work/bin/peer-slow"
printf '#!/usr/bin/env bash\n"%s/fake-zpx" "$1"\nprintf "P9\\tWWW\\n"\n' "$work/bin" >"$work/bin/peer-junk"
printf '#!/usr/bin/env bash\n"%s/fake-zpx" "$1" | tee "$2.out"\n' "$work/bin" >"$work/bin/peer-out"
chmod +x "$work"/bin/*
{
    printf 'id\tpath\tdeps\tfamily\tlabel\tlight\tdark\tshape\n'
    printf 'zpx\tzig-out/bin/zpx\t-\tzpx\tzpx\t#f7a41d\t#f7a41d\tcircle\n'
    for t in peer-same:fake-zpx:square peer-slow:peer-slow:diamond peer-junk:peer-junk:plus peer-out:peer-out:star; do
        IFS=: read -r id bin shape <<<"$t"
        printf '%s\t%s/bin/%s\t-\tpeers\t%s\t#6f6f6f\t#b8b8b8\t%s\n' "$id" "$work" "$bin" "$id" "$shape"
    done
} >"$work/tools.tsv"
export BENCH_DATA="$work/data" BENCH_REGISTRY="$work/tools.tsv" BENCH_RENDER=0 ZPX="$work/bin/fake-zpx" BENCH_RUNS=3
cat >"$work/suite/run.sh" <<EOF
source "$bench/lib/bench.sh"
job "listing records"
truth "zpx's rows"
describe human "Fixture proteins"
word title "Listing records"
lane zpx subject "{bin} {in}"
lane peer-same equal "{bin} {in}"
lane peer-slow equal "{bin} {in}"
lane peer-junk equal "{bin} {in}"
lane peer-out equal "{bin} {in} {run}" outputs=.out
family rows "Rows"
work list "list one row per record"
lanes zpx,peer-same,peer-slow,peer-junk,peer-out
input real human whole
facts() { cat; }
if [[ "\${1:-}" == __probe ]]; then shift; "\$@"; exit; fi
bench_main "\$@"
EOF

bash "$work/suite/run.sh" release >"$work/out" 2>"$work/err" || fail "release failed: $(tail -5 "$work/err")"
batch="$(ls -d "$work"/suite/results/batches/*/)"
[[ "$(wc -l <<<"$batch")" == 1 ]] || fail 'not one batch for the case'
s="$batch/summary.tsv"
[[ "$(cut -f1 "$s" | tail -n +2 | paste -sd' ' -)" == "zpx peer-same peer-slow peer-out" ]] || fail "batch lanes: $(cut -f1 "$s" | paste -sd' ' -)"
grep -q 'SKIP  rows human:whole peer-junk: its check did not pass' "$work/err" || fail 'peer-junk was not left out'
awk -F'\t' 'NR > 1 && $2 != 3 { exit 1 }' "$s" || fail "runs: $(cut -f2 "$s" | paste -sd' ' -), wanted 3 (BENCH_RUNS)"
grep -qx 'runs	3' "$batch/meta.tsv" || fail 'meta.tsv runs'
# Without BENCH_RUNS the count follows the time of one run.
[[ "$(BENCH_RUNS= bash "$work/suite/run.sh" __probe runs_for 50000) $(BENCH_RUNS= bash "$work/suite/run.sh" __probe runs_for 150000) $(BENCH_RUNS= bash "$work/suite/run.sh" __probe runs_for 70000000)" == "31 21 3" ]] || fail 'runs_for thresholds'
# The summary's RSS median and minimum are those of zexec's measured lines.
want="$(tail -n +2 "$batch/zpx.tsv" | cut -f1 | sort -n | awk '{ v[NR] = $1 } END { print v[2] "\t" v[1] }')"
[[ "$(awk -F'\t' '$1 == "zpx" { print $7 "\t" $8 }' "$s")" == "$want" ]] || fail "zpx RSS median and minimum: $(awk -F'\t' '$1 == "zpx"' "$s")"
[[ "$(awk -F'\t' '$1 == "zpx" { print $4 }' "$s")" == "$(jq -r '.results[0].wall_time.median | floor' "$batch/zebrac.json")" ]] || fail 'zpx wall median is not zebrac'"'"'s'
(($(awk -F'\t' '$1 == "peer-slow" { print $4 }' "$s") > 150000000)) || fail 'peer-slow wall time is under its sleep'
r="$work/suite/results/report"
for f in meta words lanes families cases summary checks causes; do [[ -f "$r/$f.tsv" ]] || fail "report table $f.tsv missing"; done
[[ ! -e "$r/threads.tsv" ]] || fail 'threads.tsv written without thread variants'
grep -qx $'rows\tpeer-junk\tunexplained\t1\tno' "$r/causes.tsv" || fail "causes.tsv: $(cat "$r/causes.tsv")"
grep -qx $'title\tListing records' "$r/meta.tsv" || fail 'meta title'
[[ "$(awk -F'\t' 'NR > 1' "$r/summary.tsv" | wc -l)" == 4 ]] || fail 'summary.tsv rows'
awk -F'\t' 'NR > 1 { for (i = 1; i <= NF; i++) if ($i == "") exit 1 }' "$r"/*.tsv || fail 'an empty cell in a report table'

# A second release reuses the batch; a report times nothing and writes the same summary.
cp -- "$r/summary.tsv" "$work/out"
bash "$work/suite/run.sh" release >/dev/null 2>"$work/err" || fail "second release failed: $(tail -3 "$work/err")"
grep -q '0 batches timed, 1 reused' "$work/err" || fail "reuse: $(grep 'batches timed' "$work/err")"
bash "$work/suite/run.sh" report >/dev/null 2>"$work/err" || fail "report failed: $(tail -3 "$work/err")"
if grep -q 'RUN ' "$work/err"; then fail 'report ran something'; fi
cmp -s "$work/out" "$r/summary.tsv" || fail 'the report summary differs from the release one'
# A report refuses to publish checks it does not have under the current code.
sed -i 's/^facts() { cat; }$/facts() { cat -; }/' "$work/suite/run.sh"
if bash "$work/suite/run.sh" report >/dev/null 2>"$work/err"; then fail 'a report ran without current checks'; fi
grep -q 'checks are not cached under the current check code; run check first' "$work/err" || fail "report refusal: $(tail -1 "$work/err")"
sed -i 's/^facts() { cat -; }$/facts() { cat; }/' "$work/suite/run.sh"
# A family with the same input, parameters, run count, and lanes shares the
# batch instead of timing it again.
sed -i 's/^input real human whole$/&\nfamily again "Rows again"\nwork list "list one row per record"\nlanes zpx,peer-same,peer-slow,peer-junk,peer-out\ninput real human whole/' "$work/suite/run.sh"
bash "$work/suite/run.sh" release >/dev/null 2>"$work/err" || fail "release with a second family failed: $(tail -3 "$work/err")"
grep -q '0 batches timed, 2 reused' "$work/err" || fail "a shared batch: $(grep 'batches timed' "$work/err")"
grep -q 'CACHE again human:whole: .*, the batch rows\.human_whole\.' "$work/err" || fail 'the second family did not name the shared batch'
[[ "$(ls -d "$work"/suite/results/batches/*/ | wc -l)" == 1 ]] || fail 'the second family made a batch of its own'

after="$(ls -d /var/tmp/zpx-run-* 2>/dev/null || true)"
[[ "$before" == "$after" ]] || fail "scratch left behind: $after"
)

quick_checks() (
work="$(mktemp -d /var/tmp/zpx-bench-quicktest.XXXXXX)"
before="$(ls -d /var/tmp/zpx-run-* 2>/dev/null || true)"
cleanup() {
    local d f
    for d in "$work"/suite/results/batches/*/ "$work"/suite/results/ab/*/*/ "$work"/suite/results/peer/*/; do
        [[ -d "$d" ]] || continue
        rm -f -- "$d"/{meta.tsv,load,summary.tsv,zebrac.json,zpx.tsv,peer-same.tsv,0.tsv,1.tsv,2.tsv}
        rmdir -- "$d"
    done
    rmdir -- "$work"/suite/results/ab/* 2>/dev/null || true
    for f in meta words lanes families cases summary checks causes threads; do rm -f -- "$work/suite/results/report/$f.tsv"; done
    rm -f -- "$work"/suite/results/{checks.tsv,probes.tsv,picks.tsv,ab.txt,peer.txt} "$work"/suite/run.sh \
        "$work"/bin/{fake-zpx,build-same,build-slow,build-other} "$work"/{tools.tsv,out,err} "$work"/data/real/human/{whole.fasta,manifest.tsv}
    clear_logs "$work"/suite/results
    rmdir -- "$work"/suite/results/report "$work"/suite/results/batches "$work"/suite/results/ab "$work"/suite/results/peer \
        "$work"/suite/results "$work"/suite "$work"/bin "$work"/data/real/human "$work"/data/real "$work"/data "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}

mkdir -p -- "$work"/bin "$work"/suite "$work"/data/real/human
printf '>P1 first\nMKRAPEPTIDEKPAAR\n>P2 second\nAAKPLLRMM\n' >"$work/data/real/human/whole.fasta"
printf 'tier\tfile\trecords\tresidues\tbytes\nwhole\twhole.fasta\t2\t25\t%s\n' "$(stat -c %s "$work/data/real/human/whole.fasta")" >"$work/data/real/human/manifest.tsv"
printf '#!/usr/bin/env bash\nawk '"'"'/^>/ { id = substr($1, 2); next } { print id "\\t" $0 }'"'"' "$1"\n' >"$work/bin/fake-zpx"
cp -- "$work/bin/fake-zpx" "$work/bin/build-same"
printf '#!/usr/bin/env bash\nsleep 0.04\nexec "%s/fake-zpx" "$1"\n' "$work/bin" >"$work/bin/build-slow"
printf '#!/usr/bin/env bash\n"%s/fake-zpx" "$1"\nprintf "P3\\tX\\n"\n' "$work/bin" >"$work/bin/build-other"
chmod +x "$work"/bin/*
{
    printf 'id\tpath\tdeps\tfamily\tlabel\tlight\tdark\tshape\n'
    printf 'zpx\tzig-out/bin/zpx\t-\tzpx\tzpx\t#f7a41d\t#f7a41d\tcircle\n'
    printf 'peer-same\t%s/bin/fake-zpx\t-\tpeers\tpeer-same\t#6f6f6f\t#b8b8b8\tsquare\n' "$work"
} >"$work/tools.tsv"
export BENCH_DATA="$work/data" BENCH_REGISTRY="$work/tools.tsv" BENCH_RENDER=0 ZPX="$work/bin/fake-zpx" BENCH_RUNS=3
cat >"$work/suite/run.sh" <<EOF
source "$bench/lib/bench.sh"
job "listing records"
truth "zpx's rows"
describe human "Fixture proteins"
lane zpx subject "{bin} {in}"
lane peer-same equal "{bin} {in}"
family rows "Rows"
work list "list one row per record"
lanes zpx,peer-same
input real human whole
# A build of a commit is a fake build named by the commit.
build_rev() { printf '%s/bin/build-%s\n' "$work" "\$1"; }
facts() { cat; }
if [[ "\${1:-}" == __probe ]]; then shift; "\$@"; exit; fi
bench_main "\$@"
EOF

bash "$work/suite/run.sh" release >/dev/null 2>"$work/err" || fail "release: $(tail -3 "$work/err")"
[[ "$(tail -n +2 "$work/suite/results/picks.tsv" | cut -f1-3)" == $'rows\thuman:whole\tpeer-same' ]] || fail "picks: $(cat "$work/suite/results/picks.tsv")"

bash "$work/suite/run.sh" ab same >"$work/out" 2>"$work/err" || fail "ab same: $(tail -3 "$work/err")"
grep -qP '^rows human:whole\t.*\twithin noise\t' "$work/out" || fail "ab on an equal build: $(cat "$work/out")"
ZPX="$work/bin/build-slow" bash "$work/suite/run.sh" ab same >"$work/out" 2>"$work/err" || fail "ab slow: $(tail -3 "$work/err")"
grep -qP '^rows human:whole\t.*\tslower(: layout)?\t' "$work/out" || fail "ab on a slower build: $(cat "$work/out")"
ZPX="$work/bin/build-other" bash "$work/suite/run.sh" ab same >"$work/out" 2>"$work/err" || true
grep -q 'A and B write different rows; not timed' "$work/err" || fail "ab on builds with other rows: $(tail -3 "$work/err")"


after="$(ls -d /var/tmp/zpx-run-* 2>/dev/null || true)"
[[ "$before" == "$after" ]] || fail "scratch left behind: $after"
)

left() { ls -d /var/tmp/zpx-bench-{core,edgetest,checktest,timetest,quicktest}.* 2>/dev/null || true; }
before="$(left)"
declarations
edges_writer
checks
timing
quick_checks
[[ "$(left)" == "$before" ]] || fail "a part left its scratch directory: $(left)"
printf 'bench core: ok\n'
