#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 0 ]]; then
    printf '%s\n' 'usage: validation/check.sh' >&2
    exit 2
fi

if [[ -z ${ZIG:-} || ! -x ${ZIG:-} ]]; then
    printf '%s\n' 'error: set ZIG to the executable Zig 0.16.0 path' >&2
    exit 2
fi

if [[ $ZIG != /* ]]; then
    printf '%s\n' 'error: ZIG must be an absolute executable path' >&2
    exit 2
fi

zig_version=$("$ZIG" version)
if [[ $zig_version != 0.16.0 ]]; then
    printf 'error: expected Zig 0.16.0, got %s\n' "$zig_version" >&2
    exit 2
fi

script_dir=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
root_dir=$(CDPATH='' cd -- "$script_dir/.." && pwd -P)
cd -- "$root_dir"

# --- Toolchain and build checks ---

"$ZIG" fmt --check src tests examples tools/unimod.zig validation/oracle.zig bench/lib/zexec.zig build.zig build.zig.zon
"$ZIG" build test examples tools --summary all
"$ZIG" build test examples -Doptimize=ReleaseFast --summary all
set +e
small_output=$("$ZIG" build -Doptimize=ReleaseSmall 2>&1)
small_status=$?
set -e
[[ $small_status -ne 0 ]]
[[ $small_output == *'ReleaseSmall is not supported'* ]]
"$ZIG" build -Doptimize=ReleaseFast

binary=$root_dir/zig-out/bin/zpx
if [[ ! -x $binary ]]; then
    printf 'error: missing installed artifact: %s\n' "$binary" >&2
    exit 1
fi

check_dir=$(mktemp -d "${TMPDIR:-/var/tmp}/zpx-check.XXXXXX")
# The scratch directory is flat: every file is written directly into it.
trap 'rm -f -- "${check_dir:?}"/* && rmdir -- "${check_dir:?}"' EXIT

# --- Installed command checks ---

"$binary" --help >"$check_dir/help.out" 2>"$check_dir/help.err"
IFS= read -r first_line <"$check_dir/help.out"
[[ $first_line == 'Usage: zpx COMMAND [OPTIONS]' ]]
for name in digest rules decoy check mods space; do
    grep -q "^  $name " "$check_dir/help.out"
done
[[ ! -s $check_dir/help.err ]]

"$binary" --version >"$check_dir/version.out" 2>"$check_dir/version.err"
sed -n 's/^ *\.version = "\(.*\)",$/\1/p' build.zig.zon >"$check_dir/version.expected"
cmp -- "$check_dir/version.expected" "$check_dir/version.out"
[[ ! -s $check_dir/version.err ]]

set +e
"$binary" --unknown >"$check_dir/unknown.out" 2>"$check_dir/unknown.err"
unknown_status=$?
set -e
[[ $unknown_status -eq 2 ]]
[[ ! -s $check_dir/unknown.out ]]
IFS= read -r first_line <"$check_dir/unknown.err"
[[ $first_line == 'zpx: usage error: unknown option --unknown [usage.unknown-option]' ]]

# --- Command behavior checks ---

# A command's help: on standard output alone, starting with its usage line. The text itself is
# the command's to state; its tests and this check do not repeat it.
expect_help() {
    local name=$1 usage=$2 first
    "$binary" "$name" --help >"$check_dir/$name-help.out" 2>"$check_dir/$name-help.err"
    IFS= read -r first <"$check_dir/$name-help.out"
    [[ $first == "$usage"* ]]
    [[ ! -s $check_dir/$name-help.err ]]
}

expect_help digest 'Usage: zpx digest INPUT'

# A table from its column header on, written beside it as NAME.rows, after checking that its
# first line records the set definition: `#` and one zpx.definition.v3 object.
table_rows() {
    local table=$1 first
    IFS= read -r first <"$table"
    [[ $first == '#{"schema":"zpx.definition.v3",'*'}' ]]
    tail -n +2 -- "$table" >"${table%.out}.rows"
}

# A job whose output goes into its own input would read what it writes without end, so it is
# refused; the size limit holds the damage if it is not.
cp -- tests/data/digest.fa "$check_dir/own.fa"
set +e
(ulimit -f 1024; "$binary" decoy "$check_dir/own.fa" --order targets-first >>"$check_dir/own.fa" 2>"$check_dir/own.err")
own_status=$?
set -e
[[ $own_status -eq 2 && "$(<"$check_dir/own.err")" == *'a file this job reads [usage.output]' ]]
cmp -- tests/data/digest.fa "$check_dir/own.fa"

"$binary" digest tests/data/mods.fa --digest trypsin --missed 1 --fixed '[Carbamidomethyl]@C' \
    --variable '[Oxidation]@M' --variable '[Phospho]@S,T,Y' --variable '[Acetyl]@Protein-N-term' \
    --variable '[Gln->pyro-Glu]@N-term:Q' --max-variable 2 --format forms >"$check_dir/forms.out" 2>"$check_dir/forms.err"
table_rows "$check_dir/forms.out"
cmp -- tests/golden/mods/forms.tsv "$check_dir/forms.rows"
[[ ! -s $check_dir/forms.err ]]

expect_help mods 'Usage: zpx mods --list'

"$binary" mods --explain '[Oxidation]@M^2' >"$check_dir/mods-explain.out" 2>"$check_dir/mods-explain.err"
grep -Fqx 'accession: 35' "$check_dir/mods-explain.out"
grep -Fqx 'delta: 15.994914619' "$check_dir/mods-explain.out"
grep -Fqx 'cap: 2' "$check_dir/mods-explain.out"
[[ ! -s $check_dir/mods-explain.err ]]

expect_help rules 'Usage: zpx rules --list'

"$binary" rules --compare trypsin trypsin-no-proline - --format count <tests/data/digest-profiles.fa \
    >"$check_dir/compare.out" 2>"$check_dir/compare.err"
printf '%s\n' $'records=3\tresidues=23\tfirst_sites=4\tsecond_sites=5\tfirst_only=0\tsecond_only=1' >"$check_dir/compare.expected"
cmp -- "$check_dir/compare.expected" "$check_dir/compare.out"
[[ ! -s $check_dir/compare.err ]]

expect_help decoy 'Usage: zpx decoy INPUT'

"$binary" decoy - --report "$check_dir/decoy-report.json" <tests/data/decoy.fa \
    >"$check_dir/decoy.out" 2>"$check_dir/decoy.err"
cmp -- tests/golden/decoy/reverse.fa "$check_dir/decoy.out"
[[ ! -s $check_dir/decoy.err ]]
grep -q '"decoys": 5$' "$check_dir/decoy-report.json"

expect_help check 'Usage: zpx check INPUT'
expect_help space 'Usage: zpx space INPUT'

set +e
"$binary" check tests/data/check-malformed.fa --tag good >"$check_dir/check.out" 2>"$check_dir/check.err"
check_status=$?
set -e
[[ $check_status -eq 3 ]]
cmp -- tests/golden/check/malformed.json "$check_dir/check.out"
[[ ! -s $check_dir/check.err ]]

"$binary" rules --list >"$check_dir/profiles.out" 2>"$check_dir/profiles.err"
[[ ! -s $check_dir/profiles.err ]]
IFS= read -r profile_header <"$check_dir/profiles.out"
[[ $profile_header == $'name\tkind\tsummary\tsources' ]]
grep -Fqx $'trypsin\tcontext\tafter KR; block P; allow WKP and MRP\tPyteomics expasy_rules,Sage adapter' "$check_dir/profiles.out"

"$binary" rules --explain trypsin-no-proline >"$check_dir/explain.out" 2>"$check_dir/explain.err"
[[ ! -s $check_dir/explain.err ]]
grep -Fqx 'profile: trypsin-no-proline' "$check_dir/explain.out"
grep -Fqx '  kind: pockets' "$check_dir/explain.out"
grep -Fqx '  cut: [KR]' "$check_dir/explain.out"
! grep -q '^policy:' "$check_dir/explain.out"
grep -Fqx '    source: Pyteomics psims_rules' "$check_dir/explain.out"
grep -Fqx '    expression: (?<=[KR])' "$check_dir/explain.out"

"$binary" digest tests/data/digest.fa --digest trypsin-no-proline --missed 1 --format count \
    >"$check_dir/count-path.out" 2>"$check_dir/count-path.err"
printf '%s\n' $'records=4\tresidues=19\tsites=7\toccurrences=17' >"$check_dir/count.expected"
cmp -- "$check_dir/count.expected" "$check_dir/count-path.out"
[[ ! -s $check_dir/count-path.err ]]

"$binary" digest tests/data/digest.fa --cut-after K --format count \
    >"$check_dir/custom-count.out" 2>"$check_dir/custom-count.err"
printf '%s\n' $'records=4\tresidues=19\tsites=4\toccurrences=7' >"$check_dir/custom-count.expected"
cmp -- "$check_dir/custom-count.expected" "$check_dir/custom-count.out"
[[ ! -s $check_dir/custom-count.err ]]

"$binary" digest tests/data/digest.fa --cut-after K --specificity semi --missed 1 --length 2:5 \
    >"$check_dir/semi.out" 2>"$check_dir/semi.err"
table_rows "$check_dir/semi.out"
cmp -- tests/golden/digest/semi.tsv "$check_dir/semi.rows"
[[ ! -s $check_dir/semi.err ]]
"$binary" digest tests/data/digest.fa --cut-after K --specificity none --length 3:4 \
    >"$check_dir/none.out" 2>"$check_dir/none.err"
table_rows "$check_dir/none.out"
cmp -- tests/golden/digest/none.tsv "$check_dir/none.rows"
[[ ! -s $check_dir/none.err ]]
"$binary" digest tests/data/digest.fa --cut-after K --missed 1 --initiator-met \
    >"$check_dir/initiator.out" 2>"$check_dir/initiator.err"
table_rows "$check_dir/initiator.out"
cmp -- tests/golden/digest/initiator.tsv "$check_dir/initiator.rows"
[[ ! -s $check_dir/initiator.err ]]

"$binary" rules --explain --definition tests/data/digest-definition.json >"$check_dir/definition-explain.out" 2>"$check_dir/definition-explain.err"
[[ ! -s $check_dir/definition-explain.err ]]
grep -Fqx 'profile: trypsin' "$check_dir/definition-explain.out"
grep -Fqx '  specificity: semi' "$check_dir/definition-explain.out"
grep -Fqx '  initiator_met: true' "$check_dir/definition-explain.out"
"$binary" digest tests/data/digest.fa --definition tests/data/digest-definition.json --format count \
    >"$check_dir/definition-count.out" 2>"$check_dir/definition-count.err"
printf '%s\n' $'records=4\tresidues=19\tsites=4\toccurrences=6' >"$check_dir/definition-count.expected"
cmp -- "$check_dir/definition-count.expected" "$check_dir/definition-count.out"
"$binary" digest tests/data/digest.fa --digest trypsin --specificity semi --missed 2 --length 7:50 --initiator-met --format count \
    >"$check_dir/flags-count.out" 2>"$check_dir/flags-count.err"
cmp -- "$check_dir/flags-count.out" "$check_dir/definition-count.out"
[[ ! -s $check_dir/definition-count.err && ! -s $check_dir/flags-count.err ]]

printf '%s' '{"schema":"zpx.rule.v1","name":"pipe","kind":"pockets","alphabet":"ABCDEFGHIJKLMNOPQRSTUVWXYZ","boundary":"internal","direction":"after","cut":"K"}' > "$check_dir/rule.json"
"$binary" digest tests/data/digest.fa --rule-file <(cat "$check_dir/rule.json") --format count \
    > "$check_dir/rule-pipe.out" 2> "$check_dir/rule-pipe.err"
cmp -- "$check_dir/custom-count.expected" "$check_dir/rule-pipe.out"
[[ ! -s $check_dir/rule-pipe.err ]]

"$binary" digest - --digest trypsin-no-proline --missed 1 --format count \
    < tests/data/digest.fa >"$check_dir/count-stdin.out" 2>"$check_dir/count-stdin.err"
cmp -- "$check_dir/count-path.out" "$check_dir/count-stdin.out"
[[ ! -s $check_dir/count-stdin.err ]]

"$binary" digest tests/data/digest.fa --digest trypsin-no-proline --missed 1 --format tsv \
    >"$check_dir/tsv-path.out" 2>"$check_dir/tsv-path.err"
table_rows "$check_dir/tsv-path.out"
"$binary" digest - --digest trypsin-no-proline --missed 1 --format tsv \
    < tests/data/digest.fa >"$check_dir/tsv-stdin.out" 2>"$check_dir/tsv-stdin.err"
cmp -- "$check_dir/tsv-path.out" "$check_dir/tsv-stdin.out"
[[ ! -s $check_dir/tsv-path.err ]]
[[ ! -s $check_dir/tsv-stdin.err ]]

"$binary" digest tests/data/digest.fa --digest lys-c --format fasta \
    >"$check_dir/fasta-path.out" 2>"$check_dir/fasta-path.err"
"$binary" digest - --digest lys-c --format fasta \
    < tests/data/digest.fa >"$check_dir/fasta-stdin.out" 2>"$check_dir/fasta-stdin.err"
cmp -- "$check_dir/fasta-path.out" "$check_dir/fasta-stdin.out"
printf '%s\n' \
    '>alpha' 'MK' \
    '>alpha' 'WK' \
    '>alpha' 'RPAAK' \
    '>lowercase' 'AAK' \
    '>lowercase' 'RP' \
    '>lowercase' 'AAK' \
    '>lowercase' 'RP' \
    >"$check_dir/fasta.expected"
cmp -- "$check_dir/fasta.expected" "$check_dir/fasta-path.out"
[[ ! -s $check_dir/fasta-path.err ]]
[[ ! -s $check_dir/fasta-stdin.err ]]

expect_error() {
    local expected_status=$1 message=$2
    shift 2
    local status=0
    "$binary" "$@" > "$check_dir/error.out" 2> "$check_dir/error.err" || status=$?
    [[ $status -eq $expected_status ]]
    [[ ! -s $check_dir/error.out ]]
    printf '%s\n' "$message" > "$check_dir/error.expected"
    cmp -- "$check_dir/error.expected" "$check_dir/error.err"
}

# --- Digest validation and profile checks ---

expect_error 1 'zpx: tests/data/digest-invalid.fa:1:1: input error: sequence before the first header [input.sequence-before-header]' digest tests/data/digest-invalid.fa --digest trypsin-no-proline
expect_error 2 'zpx: usage error: no FASTA input given [usage.missing-input]' digest
expect_error 2 'zpx: --digest openms:Trypsin: settings error: no profile has this name [settings.profile]' digest "$check_dir/missing.fa" --digest 'openms:Trypsin'
expect_error 1 "zpx: $check_dir/missing.fa: system error: cannot open: no such file [system.open]" digest "$check_dir/missing.fa" --digest trypsin
expect_error 2 'zpx: usage error: unexpected argument extra [usage.unexpected-argument]' digest --help extra
expect_error 2 'zpx: usage error: unknown option --digest=trypsin [usage.unknown-option]' digest tests/data/digest.fa --digest=trypsin
for option in --digest --specificity --missed --length --format --cut-after --cut-before --restrict; do
    expect_error 2 "zpx: usage error: $option needs a value [usage.missing-value]" digest tests/data/digest.fa "$option"
done
expect_error 2 'zpx: usage error: --explain needs a value [usage.missing-value]' rules --explain
expect_error 2 'zpx: usage error: unknown option --list-profiles [usage.unknown-option]' digest --list-profiles
expect_error 2 'zpx: usage error: no FASTA input given [usage.missing-input]' rules --compare trypsin trypsin-low
for value in -1 +1 1x 18446744073709551616; do
    expect_error 2 "zpx: --missed $value: settings error: expected a non-negative integer [settings.number]" digest "$check_dir/missing.fa" --digest trypsin --missed "$value"
done
for value in '' ' 1' '1 '; do
    expect_error 2 "zpx: --missed \"$value\": settings error: expected a non-negative integer [settings.number]" digest "$check_dir/missing.fa" --digest trypsin --missed "$value"
done
for value in :4 4 1:-1 1:2:3 1:18446744073709551616; do
    expect_error 2 "zpx: --length $value: settings error: expected MIN:MAX, such as 7:50 or 7: [settings.length]" digest "$check_dir/missing.fa" --digest trypsin --length "$value"
done
expect_error 2 'zpx: --length "": settings error: expected MIN:MAX, such as 7:50 or 7: [settings.length]' digest "$check_dir/missing.fa" --digest trypsin --length ''
expect_error 2 'zpx: --length 0:4: settings error: expected a positive integer [settings.length]' digest "$check_dir/missing.fa" --digest trypsin --length 0:4
expect_error 2 'zpx: --length 5:4: settings error: the minimum is above the maximum [settings.length]' digest "$check_dir/missing.fa" --digest trypsin --length 5:4
expect_error 2 'zpx: usage error: --digest given twice [usage.repeated-option]' digest tests/data/digest.fa --digest trypsin --digest lys-c
expect_error 2 'zpx: usage error: --length given twice [usage.repeated-option]' digest tests/data/digest.fa --digest trypsin --length 1: --length 2:
expect_error 2 'zpx: usage error: --format given twice [usage.repeated-option]' digest tests/data/digest.fa --digest trypsin --format count --format tsv
expect_error 2 'zpx: usage error: --initiator-met given twice [usage.repeated-option]' digest tests/data/digest.fa --digest trypsin --initiator-met --initiator-met
expect_error 2 'zpx: usage error: --digest given with --definition; the file states the settings [usage.conflict]' digest tests/data/digest.fa --definition tests/data/digest-definition.json --digest trypsin
expect_error 1 "zpx: $check_dir/missing.json: system error: cannot open: no such file [system.open]" digest tests/data/digest.fa --definition "$check_dir/missing.json"
expect_error 2 'zpx: usage error: --digest and --cut-after given together; choose one rule [usage.conflict]' digest tests/data/digest.fa --digest trypsin --cut-after K
expect_error 2 "zpx: --cut-after k: settings error: 'k' is no residue; residues are A to Z [settings.residues]" digest tests/data/digest.fa --cut-after k
expect_error 2 'zpx: settings error: a custom rule needs --cut-after or --cut-before [settings.residues]' digest tests/data/digest.fa --restrict P
expect_error 2 'zpx: --format invalid: settings error: expected tsv, fasta, count, or forms [settings.choice]' digest "$check_dir/missing.fa" --digest trypsin --format invalid
expect_error 2 'zpx: --specificity partial: settings error: expected full, semi, or none [settings.choice]' digest "$check_dir/missing.fa" --digest trypsin --specificity partial
expect_error 2 'zpx: --missed 1: settings error: missed cleavages do not apply to --specificity none [settings.missed]' digest "$check_dir/missing.fa" --digest trypsin --specificity none --missed 1

printf '>dense\r\nKKKK\r\n> \t\r\nKKKK\r\n' > "$check_dir/empty-id.fa"
printf '>dense\nKKKK\n' > "$check_dir/dense.fa"
printf 'records=1\tresidues=4\tsites=3\toccurrences=6\n' > "$check_dir/max-missed.expected"
core_profiles=(
    trypsin trypsin-with-exceptions trypsin-no-proline
    trypsin-with-x trypsin-with-x-no-proline
    lys-c lys-c-with-x lys-c-with-x-no-proline
)
for profile in "${core_profiles[@]}"; do
    expect_error 1 'zpx: (standard input):3:4: input error: record 2 has an empty identifier [input.empty-identifier]' digest - --digest "$profile" --format tsv < "$check_dir/empty-id.fa"
    "$binary" digest "$check_dir/dense.fa" --digest "$profile" --missed 18446744073709551615 --length 2: --format count \
        > "$check_dir/max-missed.out" 2> "$check_dir/max-missed.err"
    cmp -- "$check_dir/max-missed.expected" "$check_dir/max-missed.out"
    [[ ! -s $check_dir/max-missed.err ]]
done

while IFS=$'\t' read -r profile kind _; do
    [[ $profile == name ]] && continue
    [[ -n $profile && -n $kind ]] || {
        printf 'error: malformed profile listing row\n' >&2
        exit 1
    }
    expect_error 1 "zpx: $check_dir/empty-id.fa:3:4: input error: record 2 has an empty identifier [input.empty-identifier]" digest "$check_dir/empty-id.fa" --digest "$profile" --format count
done < "$check_dir/profiles.out"

# --- Search space checks ---

"$binary" space tests/data/digest.fa --digest trypsin --format count > "$check_dir/space-count.out" 2> "$check_dir/space-count.err"
printf '%s\n' $'records=4\tresidues=19\toccurrences=7\tskipped=0\tpeptidoforms=7\ttargets=5\tdecoys=5\tcollisions=4' \
    > "$check_dir/space-count.expected"
cmp -- "$check_dir/space-count.expected" "$check_dir/space-count.out"
[[ ! -s $check_dir/space-count.err ]]

# A space of several slices, about 2 million span occurrences: the rows agree with the counts,
# and the proteins held in memory give the same rows as the proteins spooled.
awk 'BEGIN {
    srand(7)
    for (i = 0; i < 2000; i++) {
        printf ">p%d\n", i
        for (j = 0; j < 400; j++) printf "%s", substr("ACDEFGHIKLMNPQRSTVWY", int(rand() * 20) + 1, 1)
        printf "\n"
    }
}' > "$check_dir/space.fa"
space_args=(space "$check_dir/space.fa" --digest trypsin --specificity semi --missed 1
    --fixed '[Carbamidomethyl]@C' --variable '[Oxidation]@M' --max-variable 2)
space_count=$("$binary" "${space_args[@]}" --format count 2> "$check_dir/space-count-run.err")
[[ ! -s $check_dir/space-count-run.err ]]
[[ $space_count =~ targets=([0-9]+).decoys=([0-9]+) ]]
space_targets=${BASH_REMATCH[1]}
space_decoys=${BASH_REMATCH[2]}
"$binary" "${space_args[@]}" > "$check_dir/space.tsv" 2> "$check_dir/space-tsv.err"
[[ ! -s $check_dir/space-tsv.err ]]
# The line above the header records the definition, with the decoys and identity the space used.
IFS= read -r space_definition <"$check_dir/space.tsv"
[[ $space_definition == '#{"schema":"zpx.definition.v3","rule":"trypsin","specificity":"semi","missed":1,'*'"fixed":["[Carbamidomethyl]@C"],"variable":["[Oxidation]@M"],"max_variable":2,"strict_sites":false,"decoys":{"method":"enzyme-reverse","collisions":"flag"},"identity":"il"}' ]]
[[ $(awk -F '\t' '$2 == "target"' "$check_dir/space.tsv" | wc -l) -eq $space_targets ]]
[[ $(awk -F '\t' '$2 == "decoy"' "$check_dir/space.tsv" | wc -l) -eq $space_decoys ]]
"$binary" "${space_args[@]}" --in-memory 2> "$check_dir/space-memory.err" | cmp -- "$check_dir/space.tsv" -
[[ ! -s $check_dir/space-memory.err ]]

# Standard input read twice: targets-first and entrapment generation read its copy, on scratch
# disk or in memory, and write what the run on the path writes.
for twice in '--order targets-first' '--digest trypsin --entrapment-copies 1'; do
    read -ra twice_args <<<"$twice"
    "$binary" decoy "$check_dir/space.fa" "${twice_args[@]}" > "$check_dir/twice-path.fa" 2> "$check_dir/twice-path.err"
    [[ ! -s $check_dir/twice-path.err && -s $check_dir/twice-path.fa ]]
    "$binary" decoy - "${twice_args[@]}" < "$check_dir/space.fa" 2> "$check_dir/twice.err" | cmp -- "$check_dir/twice-path.fa" -
    [[ ! -s $check_dir/twice.err ]]
    "$binary" decoy - "${twice_args[@]}" --in-memory < "$check_dir/space.fa" 2> "$check_dir/twice.err" | cmp -- "$check_dir/twice-path.fa" -
    [[ ! -s $check_dir/twice.err ]]
done

# One peptide at one exact mass, 1,599,994 times, past what a slice holds: sorted on scratch, it
# gives its counts, and the rows the proteins held in memory give.
awk 'BEGIN { printf ">r\n"; for (i = 0; i < 1600000; i++) printf "A"; printf "\n" }' > "$check_dir/poly-a.fa"
poly_args=(space "$check_dir/poly-a.fa" --digest trypsin --specificity none --length 7:7)
"$binary" "${poly_args[@]}" --format count > "$check_dir/poly-a-count.out" 2> "$check_dir/poly-a-count.err"
printf '%s\n' $'records=1\tresidues=1600000\toccurrences=1599994\tskipped=0\tpeptidoforms=1599994\ttargets=1\tdecoys=1\tcollisions=1' \
    > "$check_dir/poly-a-count.expected"
cmp -- "$check_dir/poly-a-count.expected" "$check_dir/poly-a-count.out"
[[ ! -s $check_dir/poly-a-count.err ]]
"$binary" "${poly_args[@]}" > "$check_dir/poly-a.tsv" 2> "$check_dir/poly-a-tsv.err"
[[ ! -s $check_dir/poly-a-tsv.err ]]
[[ $(awk -F '\t' '$2 == "target"' "$check_dir/poly-a.tsv" | wc -l) -eq 1 ]]
[[ $(awk -F '\t' '$2 == "decoy"' "$check_dir/poly-a.tsv" | wc -l) -eq 1 ]]
"$binary" "${poly_args[@]}" --in-memory 2> "$check_dir/poly-a-memory.err" | cmp -- "$check_dir/poly-a.tsv" -
[[ ! -s $check_dir/poly-a-memory.err ]]
expect_error 2 'zpx: --digest formic-acid: settings error: needs a rule whose cuts sit on one side [settings.cleavage-side]' space tests/data/digest.fa --digest formic-acid
expect_error 2 'zpx: --decoys shuffle: settings error: expected enzyme-reverse, both-ends-reverse, or none [settings.choice]' space tests/data/digest.fa --digest trypsin --decoys shuffle

# --- Shared output files ---

# Output and diagnostics land where the file's offset stands, between what is written there
# before and after them.
{ printf 'before\n'; "$binary" digest tests/data/digest.fa --digest trypsin --format count 2> "$check_dir/shared-count.err"; printf 'after\n'; } \
    > "$check_dir/shared.out"
printf 'before\n%s\nafter\n' $'records=4\tresidues=19\tsites=4\toccurrences=7' > "$check_dir/shared.expected"
cmp -- "$check_dir/shared.expected" "$check_dir/shared.out"
[[ ! -s $check_dir/shared-count.err ]]
"$binary" digest 2> "$check_dir/alone.err" || true
{ printf 'before\n' >&2; "$binary" digest || true; printf 'after\n' >&2; } 2> "$check_dir/shared.err"
{ printf 'before\n'; cat -- "$check_dir/alone.err"; printf 'after\n'; } > "$check_dir/shared-err.expected"
cmp -- "$check_dir/shared-err.expected" "$check_dir/shared.err"

# --- Output failure checks ---

printf 'zpx: system error: cannot write the output: no space left on device [system.write]\n' > "$check_dir/write-error.expected"
awk 'BEGIN { for (i = 0; i < 300; i++) print ">protein\nAAKRR" }' > "$check_dir/many.fa"
for format in count tsv fasta; do
    # The input line holds the child until the parent closes the output pipe.
    coproc {
        read -r
        "$binary" digest "$check_dir/many.fa" --digest trypsin --format "$format" \
            2> "$check_dir/pipe.err"
    }
    pipe_pid=$COPROC_PID
    pipe_output=${COPROC[0]}
    pipe_input=${COPROC[1]}
    exec {pipe_output}<&-
    printf '\n' >&"$pipe_input"
    exec {pipe_input}>&-
    status=0
    wait "$pipe_pid" || status=$?
    [[ $status -eq 141 ]]
    [[ ! -s $check_dir/pipe.err ]]
done

# A job that fails on its input keeps its status and its message when the reader has left.
printf '>p\nAK1R\n' > "$check_dir/bad.fa"
printf 'zpx: %s:2:3: input error: byte '"'"'1'"'"' is not a residue, in record 1 (p) [input.sequence-byte]\n' "$check_dir/bad.fa" > "$check_dir/bad.expected"
coproc {
    read -r
    "$binary" digest "$check_dir/bad.fa" --digest trypsin 2> "$check_dir/bad.err"
}
pipe_pid=$COPROC_PID
pipe_output=${COPROC[0]}
pipe_input=${COPROC[1]}
exec {pipe_output}<&-
printf '\n' >&"$pipe_input"
exec {pipe_input}>&-
status=0
wait "$pipe_pid" || status=$?
[[ $status -eq 1 ]]
cmp -- "$check_dir/bad.expected" "$check_dir/bad.err"

if [[ -c /dev/full ]]; then
    status=0
    "$binary" digest tests/data/digest.fa --digest trypsin --format count \
        > /dev/full 2> "$check_dir/full.err" || status=$?
    [[ $status -eq 1 ]]
    cmp -- "$check_dir/write-error.expected" "$check_dir/full.err"
    for format in tsv fasta; do
        status=0
        "$binary" digest "$check_dir/many.fa" --digest trypsin --format "$format" \
            > /dev/full 2> "$check_dir/full.err" || status=$?
        [[ $status -eq 1 ]]
        cmp -- "$check_dir/write-error.expected" "$check_dir/full.err"
    done
    status=0
    "$binary" --unknown > "$check_dir/unknown-full.out" 2> /dev/full || status=$?
    [[ $status -eq 1 ]]
    [[ ! -s $check_dir/unknown-full.out ]]
else
    printf '%s\n' 'error: the final-flush failure check requires /dev/full' >&2
    exit 1
fi

printf '%s\n' 'root checks passed'
