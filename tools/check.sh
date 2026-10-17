#!/usr/bin/env bash

set -euo pipefail

if [[ $# -ne 0 ]]; then
    printf '%s\n' 'usage: tools/check.sh' >&2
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

"$ZIG" fmt --check src tests examples build.zig build.zig.zon
"$ZIG" build test --summary all
"$ZIG" build test -Doptimize=ReleaseFast --summary all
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

check_dir=$(mktemp -d "${TMPDIR:-/var/tmp}/z-peptide-check.XXXXXX")
# The scratch directory is flat: every file is written directly into it.
trap 'rm -f -- "$check_dir"/* && rmdir -- "$check_dir"' EXIT

# --- Installed command checks ---

"$binary" --help >"$check_dir/help.out" 2>"$check_dir/help.err"
printf '%s\n' 'Usage: zpx [--help|--version|digest|rules|decoy|check|mods|space]' >"$check_dir/help.expected"
cmp -- "$check_dir/help.expected" "$check_dir/help.out"
[[ ! -s $check_dir/help.err ]]

"$binary" --version >"$check_dir/version.out" 2>"$check_dir/version.err"
printf '%s\n' '0.0.1-dev' >"$check_dir/version.expected"
cmp -- "$check_dir/version.expected" "$check_dir/version.out"
[[ ! -s $check_dir/version.err ]]

set +e
"$binary" --unknown >"$check_dir/unknown.out" 2>"$check_dir/unknown.err"
unknown_status=$?
set -e
[[ $unknown_status -eq 2 ]]
[[ ! -s $check_dir/unknown.out ]]
printf '%s\n%s\n' \
    'error: unknown option: --unknown' \
    'Usage: zpx [--help|--version|digest|rules|decoy|check|mods|space]' >"$check_dir/unknown.expected"
cmp -- "$check_dir/unknown.expected" "$check_dir/unknown.err"

# --- Digest behavior checks ---

"$binary" digest --help >"$check_dir/digest-help.out" 2>"$check_dir/digest-help.err"
printf '%s\n' \
    'Usage: zpx digest INPUT --digest NAME [--specificity full|semi|none] [--missed N] [--length MIN:MAX] [--initiator-met] [--mass MIN:MAX]' \
    '                        [--fixed MOD]... [--variable MOD]... [--max-variable N] [--strict-sites] [--format tsv|fasta|count|forms]' \
    '       zpx digest INPUT --definition PATH [--format tsv|fasta|count|forms]' \
    '' \
    'INPUT is a FASTA path or - for standard input.' \
    'Defaults: --specificity full --missed 0 --length 1: --format tsv' \
    '--specificity full keeps peptides whose both ends are cleavage sites or protein ends; semi needs one such end; none keeps every substring.' \
    '--missed N includes peptides with 0 through N internal cleavage sites; it does not apply to --specificity none.' \
    '--length MIN:MAX is inclusive; MIN is at least 1, and an empty MAX is unbounded.' \
    '--initiator-met also starts peptides after a protein-initial M; that bond is not a cleavage site and never counts as missed.' \
    '--mass MIN:MAX keeps peptides whose neutral monoisotopic mass, residues plus water, is MIN to MAX daltons inclusive; an empty MAX is unbounded.' \
    'With --mass, peptides containing B, J, X, or Z have no mass and are left out.' \
    'Masses are exact decimals with at most nine places; residue masses sum AME2020 monoisotopic element masses.' \
    '' \
    'MOD is a ProForma 2.1 global modification without its angle brackets: [TERM]@POSITIONS, and for a variable one optionally ^N.' \
    'TERM is a Unimod name (Oxidation, optionally U:Oxidation), a Unimod accession (UNIMOD:35), a formula (Formula:C2H3NO, isotopes as [13C2]), or a signed mass in daltons (+15.994915).' \
    "POSITIONS lists residues and termini: M, S,T,Y, N-term, C-term, N-term:Q (a Q at the peptide's start), Protein-N-term, Protein-C-term, Protein-N-term:M." \
    '--fixed MOD places the modification on every position it matches; --variable MOD makes it optional there. Each repeats.' \
    "A position takes at most one modification; a variable one placed on a fixed one's position replaces it." \
    '--max-variable N (0 to 5) is the most variable modifications one peptidoform carries; it is required with --variable.' \
    'A variable MOD ending in ^N (1 to 5), as [Phospho]@S,T,Y^2, carries at most N of that modification in one peptidoform.' \
    '--strict-sites refuses a Unimod modification on a position none of its Unimod specificities covers.' \
    'Unimod is the snapshot of 2026-02-17; modification masses sum AME2020 element masses over each composition.' \
    '--format forms writes one row per peptidoform: record, identifier, start, end, missed, the ProForma 2.1 peptidoform with every modification inline, and its mass with nine decimals; --mass applies to that mass.' \
    'With modifications that are not fixed on residues anywhere, --format count adds peptidoforms, the peptides a variable modification may take, and the most forms of one peptide; tsv and fasta take only fixed modifications on residues, which then apply to --mass.' \
    'No empty peptides are emitted.' \
    'Lowercase ASCII is uppercased. A-Z are literal residues, not wildcards.' \
    'TSV preserves duplicate occurrences in input, start, then end order.' \
    'FASTA emits one record per accepted occurrence using the input identifier token as its header.' \
    'FASTA preserves duplicate occurrences in input, start, then end order.' \
    'Record numbers and coordinates are zero-based; spans use [start, end) in normalized proteins.' \
    'Count output reports records, residues, internal sites, and accepted occurrences; with --mass or forms, also the occurrences skipped for holding B, J, X, or Z.' \
    'Output from a failed command may be partial and must be discarded.' \
    '' \
    'Profile names are case-sensitive canonical identities. Use zpx rules --list for the catalog or zpx rules --explain NAME for one rule.' \
    'Custom rules use --cut-after RESIDUES or --cut-before RESIDUES, with optional --restrict RESIDUES.' \
    'Complex custom rules use --rule-file PATH with the bounded zpx.rule.v1 JSON format.' \
    '--definition PATH reads the rule and every digestion setting from one zpx.definition.v2 (or v1) JSON file; only --format may accompany it.' \
    'For --cut-after, --restrict excludes the next residue; for --cut-before, it excludes the cut residue.' \
    'Custom rules are bounded residue sets or fixed-width contexts; arbitrary regular expressions are not accepted.' \
    >"$check_dir/digest-help.expected"
cmp -- "$check_dir/digest-help.expected" "$check_dir/digest-help.out"
[[ ! -s $check_dir/digest-help.err ]]

"$binary" digest tests/data/mods.fa --digest trypsin --missed 1 --fixed '[Carbamidomethyl]@C' \
    --variable '[Oxidation]@M' --variable '[Phospho]@S,T,Y' --variable '[Acetyl]@Protein-N-term' \
    --variable '[Gln->pyro-Glu]@N-term:Q' --max-variable 2 --format forms >"$check_dir/forms.out" 2>"$check_dir/forms.err"
cmp -- tests/golden/mods/forms.tsv "$check_dir/forms.out"
[[ ! -s $check_dir/forms.err ]]

"$binary" mods --help >"$check_dir/mods-help.out" 2>"$check_dir/mods-help.err"
printf '%s\n' \
    'Usage: zpx mods --list' \
    '       zpx mods --explain MOD' \
    '       zpx mods --mass DELTA [--tolerance DA] [--combinations 1|2]' \
    '' \
    'The Unimod snapshot of 2026-02-17, every record compiled in; deltas sum AME2020 element masses over each composition.' \
    "--list writes TSV: accession, name, delta, unimod_delta (as Unimod tabulates it), formula (usable as Formula:), and sites (Unimod's specificities as positions, ; between them)." \
    "--explain MOD explains a declaration ([Oxidation]@M^2) or a bare term (Oxidation, UNIMOD:35, Formula:C2H3NO, +15.994915): its record, delta, formula, Unimod's sites, and the declared positions and cap." \
    "--mass DELTA writes TSV of every record whose delta is within --tolerance daltons of DELTA (default 0.01), and with --combinations 2 every unordered pair whose summed delta is: error (delta minus DELTA), delta, accessions, and names, a pair's joined by +, closest first." \
    'Masses are exact decimals with at most nine places.' \
    >"$check_dir/mods-help.expected"
cmp -- "$check_dir/mods-help.expected" "$check_dir/mods-help.out"
[[ ! -s $check_dir/mods-help.err ]]

"$binary" mods --explain '[Oxidation]@M^2' >"$check_dir/mods-explain.out" 2>"$check_dir/mods-explain.err"
grep -Fqx 'accession: UNIMOD:35' "$check_dir/mods-explain.out"
grep -Fqx 'delta: 15.994914619' "$check_dir/mods-explain.out"
grep -Fqx 'cap: 2' "$check_dir/mods-explain.out"
[[ ! -s $check_dir/mods-explain.err ]]

"$binary" rules --help >"$check_dir/rules-help.out" 2>"$check_dir/rules-help.err"
printf '%s\n' \
    'Usage: zpx rules --list' \
    '       zpx rules --explain NAME' \
    '       zpx rules --explain --rule-file PATH' \
    '       zpx rules --explain --cut-after RESIDUES|--cut-before RESIDUES [--restrict RESIDUES]' \
    '       zpx rules --explain --definition PATH' \
    '       zpx rules --compare RULE RULE INPUT [--format tsv|count]' \
    '' \
    '--list writes the profile catalog: name, status, shape, summary, and evidence.' \
    '--explain writes the compiled rule, its policy, and its sources; with --definition, also every digestion setting.' \
    '--compare reports the bonds of INPUT where exactly one of the two rules cuts.' \
    'RULE is a profile name, or a zpx.rule.v1 file path when it contains a slash or ends in .json.' \
    'INPUT is a FASTA path or - for standard input.' \
    'TSV rows give the record, the identifier, the bond (zero-based: between residues bond - 1 and bond), the rule that cuts it, and up to four residues on each side of it.' \
    "Count output reports records, residues, each rule's sites, and the bonds only the first or only the second rule cuts." \
    'Profile names are case-sensitive canonical identities.' \
    'Output from a failed command may be partial and must be discarded.' \
    >"$check_dir/rules-help.expected"
cmp -- "$check_dir/rules-help.expected" "$check_dir/rules-help.out"
[[ ! -s $check_dir/rules-help.err ]]

"$binary" rules --compare trypsin trypsin-no-proline - --format count <tests/data/digest-profiles.fa \
    >"$check_dir/compare.out" 2>"$check_dir/compare.err"
printf '%s\n' $'records=3\tresidues=23\tfirst_sites=4\tsecond_sites=5\tfirst_only=0\tsecond_only=1' >"$check_dir/compare.expected"
cmp -- "$check_dir/compare.expected" "$check_dir/compare.out"
[[ ! -s $check_dir/compare.err ]]

"$binary" decoy --help >"$check_dir/decoy-help.out" 2>"$check_dir/decoy-help.err"
printf '%s\n' \
    'Usage: zpx decoy INPUT [--method reverse|reverse-switch|pseudo-reverse|shuffle] [RULE] [--keep-initiator] [--seed N] [--tag TEXT] [--tagged fail|pass] [--order interleaved|targets-first|decoys-only] [--report PATH]' \
    '                 [--contaminants PATH]... [--contaminant-decoys yes|no] [--entrapment PATH]... [--decoy-input PATH]...' \
    '                 [--entrapment-copies N [--entrapment-tag TEXT]] [--overlap DEFINITION]' \
    '' \
    'Writes a target-decoy protein FASTA: each target record, and a decoy of it whose identifier starts with the tag.' \
    'INPUT is a FASTA path or - for standard input.' \
    'Defaults: --method reverse --tag rev_ --tagged fail --order interleaved --seed 0' \
    'reverse reads each protein backwards.' \
    "reverse-switch reverses each protein, then moves each cleavage residue past the residue next to it, back to its rule's side of the bond." \
    "pseudo-reverse reverses each segment between the rule's cleavage sites, keeping the residue at each site in place." \
    'shuffle permutes each protein with xoshiro256** seeded from --seed, the identifier, and the residues; it is meant for entrapment and comparisons, not searches.' \
    'RULE is --digest NAME, --rule-file PATH, or --cut-after RESIDUES|--cut-before RESIDUES with optional --restrict RESIDUES.' \
    'reverse-switch and pseudo-reverse need a RULE whose cleavage residues sit on one side of the bond; restrictions do not change which residues move. The other methods take a RULE only with --entrapment-copies, which uses the same RULE.' \
    '--keep-initiator keeps a leading M first; it applies to reverse and shuffle. --seed applies to shuffle and entrapment generation.' \
    '--tagged fail stops at an input record whose identifier already starts with the tag; pass writes such records as targets and never decoys them again.' \
    'INPUT holds the targets. --contaminants and --entrapment add target-side inputs (an entrapment input is a proteome absent from the sample); --decoy-input adds a database of decoys. Each may repeat.' \
    "--entrapment-copies N (1 to 16) writes N shuffled-peptide entrapment proteins after each target, named TAG, the copy number, _, and the target's identifier (--entrapment-tag, default entrap_), each with its decoy. It needs a RULE: each piece between sites is shuffled among letters the rule treats alike, so sites, lengths, and composition stay; a piece of 5 or more residues equal to a target-side piece under I = L is shuffled again, up to 20 times, else left as the target's. It reads the inputs twice and needs paths." \
    '--overlap DEFINITION digests every written record under a zpx.definition.v2 file (v1 is also read) and adds an overlap section to the report (it needs --report): distinct peptides per role, target-side peptides also among the decoys (exact and I = L), the decoy-to-target peptide ratio, length and mass distances, the entrapment ratio, and duplicate identifiers and sequences. It holds every written residue and one key per peptide.' \
    'Contaminants get decoys unless --contaminant-decoys no. Decoy-input records are written as decoys, with the tag in front when they lack it, and never transformed.' \
    '--order targets-first writes every target-side record, then every decoy, reading the inputs twice; it needs paths. Decoy-input records come last in every order.' \
    'Records are written as > identifier, a space and the description when there is one, then the uppercase sequence on one line.' \
    '--report PATH writes a zpx.decoy-report.v2 JSON document with the settings and, per role, the records, residues, and decoys written.' \
    'Output from a failed command may be partial and must be discarded.' \
    >"$check_dir/decoy-help.expected"
cmp -- "$check_dir/decoy-help.expected" "$check_dir/decoy-help.out"
[[ ! -s $check_dir/decoy-help.err ]]

"$binary" decoy - --report "$check_dir/decoy-report.json" <tests/data/decoy.fa \
    >"$check_dir/decoy.out" 2>"$check_dir/decoy.err"
cmp -- tests/golden/decoy/reverse.fa "$check_dir/decoy.out"
[[ ! -s $check_dir/decoy.err ]]
grep -q '"decoys": 5$' "$check_dir/decoy-report.json"

"$binary" check --help >"$check_dir/check-help.out" 2>"$check_dir/check-help.err"
printf '%s\n' \
    'Usage: zpx check INPUT [--contaminants PATH]... [--entrapment PATH]... [--decoy-input PATH]... [--tag TEXT]... [--definition PATH]' \
    '' \
    'Reads every input to the end and writes a zpx.check-report.v1 JSON report: records per input and role, the residue census and the records holding B, J, O, U, X, or Z, malformed records with their locations, duplicate identifiers and sequences, and records carrying decoy tags.' \
    'INPUT holds the targets; --contaminants, --entrapment, and --decoy-input add inputs with those roles. Each may repeat. One input may be - for standard input.' \
    'Malformed records are logged, not fatal: a non-blank line before the first header is skipped, a blank or control-byte identifier is kept as read, and a byte that is not a letter in a sequence is dropped. All are counted; the first 100 are listed with input, line, column, and byte.' \
    'Common decoy tags are rev_, REV_, DECOY_, decoy_, XXX_, ##, shuffled_, and random_; --tag adds one.' \
    '--definition PATH digests every record under a zpx.definition.v2 file (v1 is also read) and adds peptide counts per role (occurrences, distinct, shared by two or more records, unique) and the target-decoy comparison; records with a decoy tag count as decoys there.' \
    'Exit status: 0 when no record is malformed, 3 when the report is complete but some record is malformed, 1 when the check fails, 2 for usage errors.' \
    >"$check_dir/check-help.expected"
cmp -- "$check_dir/check-help.expected" "$check_dir/check-help.out"
[[ ! -s $check_dir/check-help.err ]]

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
[[ $profile_header == $'name\tstatus\tshape\tsummary\tevidence' ]]
grep -Fq $'trypsin\tsupported\tfixed_context\t' "$check_dir/profiles.out"
grep -Fq 'OpenMS Enzymes.xml:Trypsin' "$check_dir/profiles.out"

"$binary" rules --explain trypsin-no-proline >"$check_dir/explain.out" 2>"$check_dir/explain.err"
[[ ! -s $check_dir/explain.err ]]
grep -Fqx 'profile: trypsin-no-proline' "$check_dir/explain.out"
grep -Fqx 'shape: residue_set' "$check_dir/explain.out"
grep -Fqx '  cut: [KR]' "$check_dir/explain.out"
grep -Fqx '  coordinates: zero-based half-open [start,end)' "$check_dir/explain.out"
grep -Fqx '    source: Pyteomics psims_rules' "$check_dir/explain.out"
grep -Fqx '    expression: (?<=[KR])' "$check_dir/explain.out"

"$binary" digest tests/data/digest.fa --digest trypsin-no-proline --missed 1 --format count \
    >"$check_dir/count-path.out" 2>"$check_dir/count-path.err"
printf '%s\n' 'records=4	residues=19	sites=7	peptides=17' >"$check_dir/count.expected"
cmp -- "$check_dir/count.expected" "$check_dir/count-path.out"
[[ ! -s $check_dir/count-path.err ]]

"$binary" digest tests/data/digest.fa --cut-after K --format count \
    >"$check_dir/custom-count.out" 2>"$check_dir/custom-count.err"
printf '%s\n' 'records=4	residues=19	sites=4	peptides=7' >"$check_dir/custom-count.expected"
cmp -- "$check_dir/custom-count.expected" "$check_dir/custom-count.out"
[[ ! -s $check_dir/custom-count.err ]]

"$binary" digest tests/data/digest.fa --cut-after K --specificity semi --missed 1 --length 2:5 \
    >"$check_dir/semi.out" 2>"$check_dir/semi.err"
cmp -- tests/golden/digest/semi.tsv "$check_dir/semi.out"
[[ ! -s $check_dir/semi.err ]]
"$binary" digest tests/data/digest.fa --cut-after K --specificity none --length 3:4 \
    >"$check_dir/none.out" 2>"$check_dir/none.err"
cmp -- tests/golden/digest/none.tsv "$check_dir/none.out"
[[ ! -s $check_dir/none.err ]]
"$binary" digest tests/data/digest.fa --cut-after K --missed 1 --initiator-met \
    >"$check_dir/initiator.out" 2>"$check_dir/initiator.err"
cmp -- tests/golden/digest/initiator.tsv "$check_dir/initiator.out"
[[ ! -s $check_dir/initiator.err ]]

"$binary" rules --explain --definition tests/data/digest-definition.json >"$check_dir/definition-explain.out" 2>"$check_dir/definition-explain.err"
[[ ! -s $check_dir/definition-explain.err ]]
grep -Fqx 'profile: trypsin' "$check_dir/definition-explain.out"
grep -Fqx '  specificity: semi' "$check_dir/definition-explain.out"
grep -Fqx '  initiator_met: true' "$check_dir/definition-explain.out"
"$binary" digest tests/data/digest.fa --definition tests/data/digest-definition.json --format count \
    >"$check_dir/definition-count.out" 2>"$check_dir/definition-count.err"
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
    printf 'error: %s\n' "$message" > "$check_dir/error.expected"
    cmp -- "$check_dir/error.expected" "$check_dir/error.err"
}

# --- Digest validation and profile checks ---

expect_error 1 $'sequence before FASTA header\n  source: "tests/data/digest-invalid.fa":1:1' digest tests/data/digest-invalid.fa --digest trypsin-no-proline
expect_error 2 'missing FASTA input' digest
expect_error 2 'unknown digest profile: "openms:Trypsin"' digest "$check_dir/missing.fa" --digest 'openms:Trypsin'
expect_error 1 "cannot open FASTA input
  source: \"$check_dir/missing.fa\"
  cause: FileNotFound" digest "$check_dir/missing.fa" --digest trypsin
expect_error 2 'unexpected argument' digest --help extra
expect_error 2 'unknown option' digest tests/data/digest.fa --digest=trypsin
for option in --digest --specificity --missed --length --format --cut-after --cut-before --restrict; do
    expect_error 2 'missing option value' digest tests/data/digest.fa "$option"
done
expect_error 2 'missing option value' rules --explain
expect_error 2 'unknown option' digest --list-profiles
expect_error 2 'missing FASTA input' rules --compare trypsin trypsin-low
for value in '' -1 +1 ' 1' '1 ' 1x 18446744073709551616; do
    expect_error 2 'invalid numeric value' digest "$check_dir/missing.fa" --digest trypsin --missed "$value"
done
for value in '' :4 4 0:4 5:4 1:-1 1:2:3 1:18446744073709551616; do
    expect_error 2 'invalid length range' digest "$check_dir/missing.fa" --digest trypsin --length "$value"
done
expect_error 2 'repeated option' digest tests/data/digest.fa --digest trypsin --digest lys-c
expect_error 2 'repeated option' digest tests/data/digest.fa --digest trypsin --length 1: --length 2:
expect_error 2 'repeated option' digest tests/data/digest.fa --digest trypsin --format count --format tsv
expect_error 2 'repeated option' digest tests/data/digest.fa --digest trypsin --initiator-met --initiator-met
expect_error 2 'definition file and digest options are both specified' digest tests/data/digest.fa --definition tests/data/digest-definition.json --digest trypsin
expect_error 1 "cannot open definition file
  source: \"$check_dir/missing.json\"
  cause: FileNotFound" digest tests/data/digest.fa --definition "$check_dir/missing.json"
expect_error 2 'profile and custom rule are both specified' digest tests/data/digest.fa --digest trypsin --cut-after K
expect_error 2 'custom rule has invalid residue set' digest tests/data/digest.fa --cut-after k
expect_error 2 'empty custom rule' digest tests/data/digest.fa --restrict P
expect_error 2 'invalid output format' digest "$check_dir/missing.fa" --digest trypsin --format invalid
expect_error 2 'invalid specificity' digest "$check_dir/missing.fa" --digest trypsin --specificity partial
expect_error 2 'missed cleavages do not apply to non-specific digestion' digest "$check_dir/missing.fa" --digest trypsin --specificity none --missed 1

printf '>dense\r\nKKKK\r\n> \t\r\nKKKK\r\n' > "$check_dir/empty-id.fa"
printf '>dense\nKKKK\n' > "$check_dir/dense.fa"
printf 'records=1\tresidues=4\tsites=3\tpeptides=6\n' > "$check_dir/max-missed.expected"
core_profiles=(
    trypsin trypsin-with-exceptions trypsin-no-proline
    trypsin-with-x trypsin-with-x-no-proline
    lys-c lys-c-with-x lys-c-with-x-no-proline
)
for profile in "${core_profiles[@]}"; do
    expect_error 1 "empty FASTA identifier
  source: \"$check_dir/empty-id.fa\":3:4" digest "$check_dir/empty-id.fa" --digest "$profile" --format count
    expect_error 1 $'empty FASTA identifier\n  source: "-":3:4' digest - --digest "$profile" --format tsv < "$check_dir/empty-id.fa"
    "$binary" digest "$check_dir/dense.fa" --digest "$profile" --missed 18446744073709551615 --length 2: --format count \
        > "$check_dir/max-missed.out" 2> "$check_dir/max-missed.err"
    cmp -- "$check_dir/max-missed.expected" "$check_dir/max-missed.out"
    [[ ! -s $check_dir/max-missed.err ]]
done

while IFS=$'\t' read -r profile status _; do
    [[ $profile == name ]] && continue
    [[ -n $profile && -n $status ]] || {
        printf 'error: malformed profile listing row\n' >&2
        exit 1
    }
    [[ $status == supported ]] || continue
    expect_error 1 "empty FASTA identifier
  source: \"$check_dir/empty-id.fa\":3:4" digest "$check_dir/empty-id.fa" --digest "$profile" --format count
done < "$check_dir/profiles.out"

# --- Search space checks ---

"$binary" space tests/data/digest.fa --digest trypsin --format count > "$check_dir/space-count.out"
printf '%s\n' $'records=4\tresidues=19\tspans=7\tskipped=0\tforms=7\tslices=1\tlargest=7\ttargets=5\tdecoys=5\tcollisions=4' \
    > "$check_dir/space-count.expected"
cmp -- "$check_dir/space-count.expected" "$check_dir/space-count.out"

# A space larger than one slice: the rows agree with the counts.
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
space_plan=$("$binary" "${space_args[@]}" --format plan)
[[ $space_plan =~ slices=([0-9]+) ]]
(( BASH_REMATCH[1] > 1 ))
space_count=$("$binary" "${space_args[@]}" --format count)
[[ $space_count =~ targets=([0-9]+).decoys=([0-9]+) ]]
space_targets=${BASH_REMATCH[1]}
space_decoys=${BASH_REMATCH[2]}
"$binary" "${space_args[@]}" > "$check_dir/space.tsv"
[[ $(awk -F '\t' '$2 == "target"' "$check_dir/space.tsv" | wc -l) -eq $space_targets ]]
[[ $(awk -F '\t' '$2 == "decoy"' "$check_dir/space.tsv" | wc -l) -eq $space_decoys ]]

awk 'BEGIN { printf ">r\n"; for (i = 0; i < 1600000; i++) printf "A"; printf "\n" }' > "$check_dir/poly-a.fa"
expect_error 1 $'one peptide mass occurs more often than the build holds at once\n  detail: peptide mass 515.270361164 Da occurs 1599994 times; a slice holds 1572864' \
    space "$check_dir/poly-a.fa" --digest no-cleavage --specificity none --length 7:7 --format plan
expect_error 2 'rule has no single cleavage side' space tests/data/digest.fa --digest formic-acid
expect_error 2 'invalid decoy method' space tests/data/digest.fa --digest trypsin --decoys shuffle

# --- Output failure checks ---

printf 'error: output write failed\n' > "$check_dir/write-error.expected"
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
    [[ $status -eq 1 ]]
    cmp -- "$check_dir/write-error.expected" "$check_dir/pipe.err"
done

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
    "$binary" --unknown > "$check_dir/stderr-full.out" 2> /dev/full || status=$?
    [[ $status -eq 1 ]]
    [[ ! -s $check_dir/stderr-full.out ]]
else
    printf '%s\n' 'skipped: final-flush failure check requires /dev/full' >&2
fi

printf '%s\n' 'root checks passed'
