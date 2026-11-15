#!/usr/bin/env bash
# Checks the shape generator on small tiers: every truth it writes against an
# independent count of the file, the tier sizes, reuse and repeatable bytes,
# and the property each shape exists for.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bench="$(dirname -- "$here")"
make="$bench/lib/shapes/make.sh"
work="$(mktemp -d /var/tmp/zpx-bench-shapes.XXXXXX)"
names="uniform long repeats ambiguous duplicates decoys crlf lowercase unwrapped"
cleanup() {
    local n
    for n in $names; do
        rm -f -- "$work/data/shapes/$n"/{manifest.tsv,tiny.fasta,tiny.truth.tsv,tiny.key,xsmall.fasta,xsmall.truth.tsv,xsmall.key,whole.fasta,whole.truth.tsv,whole.key}
        rmdir -- "$work/data/shapes/$n" 2>/dev/null || true
    done
    rm -f -- "$work/data/shapes/.make.lock" "$work/data/real/human/whole.fasta" "$work"/{catalog.tsv,out,err,keep.fasta,want,got}
    rmdir -- "$work/data/shapes" "$work/data/real/human" "$work/data/real" "$work/data" "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}

mkdir -p -- "$work/data/real/human"
printf '>sp|P1|A one\nMKRAPEPTIDEKAAAAAAAAAA\nMKKRRPPA\n>sp|P2|B two\nMAAK\n>sp|P3|C\nMWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW\nWK\n' >"$work/data/real/human/whole.fasta"
{
    printf 'id\tengine\tlength\ttiers\toptions\tdescription\n'
    printf '%s\n' \
    "uniform	random	40	tiny,xsmall	-	short proteins" \
    "long	random	500	tiny,xsmall	-	long proteins" \
    "repeats	repeats	60	tiny	-	low complexity" \
    "ambiguous	random	80	tiny	ambiguous=0.05	ambiguity codes" \
    "duplicates	random	30	tiny	dupseq=0.3,dupid=0.2	repeats" \
    "decoys	random	40	tiny	decoys=rev_	decoys" \
    "crlf	derive	-	whole	source=human,form=crlf	crlf" \
    "lowercase	derive	-	whole	source=human,form=lowercase	lowercase" \
    "unwrapped	derive	-	whole	source=human,form=unwrapped	unwrapped"
} >"$work/catalog.tsv"
export BENCH_DATA="$work/data" SHAPES_CATALOG="$work/catalog.tsv" TIER_CAPS="tiny=3000,xsmall=9000"

bash "$make" all >"$work/out" || fail 'the build failed'

# Records, residues, distinct sequences and identifiers, and letters counted
# again from the file after the reading rules: CR dropped, letters uppercased.
recount() {
    awk '/^>/ { if (h != "") done(); h = $0; id = substr($0, 2); sub(/[ \t].*/, "", id); s = ""; next }
        { l = $0; gsub(/[ \t\r]/, "", l); s = s toupper(l) }
        function done(  i) { n++; r += length(s); if (!(s in ss)) { ss[s]; ds++ } if (!(id in si)) { si[id]; di++ } if (id ~ /^rev_/) t++; for (i = 1; i <= length(s); i++) c[substr(s, i, 1)]++ }
        END { if (h != "") done(); printf "records\t%d\nresidues\t%d\ndistinct_sequences\t%d\ndistinct_identifiers\t%d\ntagged\t%d\n", n, r, ds, di, t
            for (i = 65; i <= 90; i++) printf "letter_%c\t%d\n", i, c[sprintf("%c", i)] + 0 }' "$1"
}
for n in $names; do
    dir="$work/data/shapes/$n"
    while IFS=$'\t' read -r tier file records residues bytes; do
        [[ "$tier" != tier ]] || continue
        recount "$dir/$file" >"$work/want"
        cmp -s "$work/want" "$dir/$tier.truth.tsv" || fail "$n $tier: truth differs from a recount: $(diff "$work/want" "$dir/$tier.truth.tsv" | head -4)"
        [[ "$bytes" == "$(stat -c %s "$dir/$file")" ]] || fail "$n $tier: manifest bytes"
        [[ "$records $residues" == "$(awk -F'\t' '$1 == "records" { r = $2 } $1 == "residues" { s = $2 } END { print r, s }' "$work/want")" ]] || fail "$n $tier: manifest counts"
        case "$tier" in tiny) ((bytes <= 3000)) || fail "$n tiny passes its cap" ;; xsmall) ((bytes <= 9000)) || fail "$n xsmall passes its cap" ;; esac
    done <"$dir/manifest.tsv"
done

# Each shape's property.
grep -q '[BJXZUO]' "$work/data/shapes/ambiguous/tiny.fasta" || fail 'ambiguous holds no ambiguity code'
grep -q 'KKKKK' "$work/data/shapes/repeats/tiny.fasta" || fail 'repeats holds no poly-K run'
awk -F'\t' '$1 == "records" { r = $2 } $1 == "distinct_sequences" { s = $2 } $1 == "distinct_identifiers" { i = $2 } END { exit !(s < r && i < r) }' \
    "$work/data/shapes/duplicates/tiny.truth.tsv" || fail 'duplicates repeats no sequence or identifier'
awk 'BEGIN { RS = ">"; FS = "\n" } NR > 1 { s = ""; for (i = 2; i <= NF; i++) s = s $i; if ($1 ~ /^rev_/) { r = ""; for (i = length(p); i >= 1; i--) r = r substr(p, i, 1); if (r != s) exit 1; d++ } p = s; n++ }
    END { exit !(d == int(n / 2)) }' "$work/data/shapes/decoys/tiny.fasta" || fail 'decoys: a tagged record is not the previous one reversed'
(($(awk -F'\t' '$1 == "long" || $1 == "residues" { print $2 }' "$work/data/shapes/long/xsmall.truth.tsv") > 4000)) || fail 'long xsmall is too small'
if grep -qv $'\r$' "$work/data/shapes/crlf/whole.fasta"; then fail 'crlf has a line without CR'; fi
if awk '!/^>/ && /[A-Z]/' "$work/data/shapes/lowercase/whole.fasta" | grep -q .; then fail 'lowercase has an uppercase residue'; fi
[[ "$(grep -vc '^>' "$work/data/shapes/unwrapped/whole.fasta")" == 3 ]] || fail 'unwrapped holds more than one line per sequence'
recount "$work/data/real/human/whole.fasta" | cut -f2 >"$work/want"
for n in crlf lowercase unwrapped; do cut -f2 "$work/data/shapes/$n/whole.truth.tsv" | cmp -s - "$work/want" || fail "$n counts differ from its source"; done

# A second build keeps every tier; a tier written again has the same bytes.
bash "$make" all >"$work/out"
if grep -q writing "$work/out"; then fail 'a tier was written again with nothing changed'; fi
cp -- "$work/data/shapes/uniform/tiny.fasta" "$work/keep.fasta"
rm -- "$work/data/shapes/uniform/tiny.key"
bash "$make" uniform >"$work/out"
cmp -s "$work/keep.fasta" "$work/data/shapes/uniform/tiny.fasta" || fail 'the same recipe wrote other bytes'

# A derived shape without its source stops.
rm -- "$work/data/real/human/whole.fasta" "$work/data/shapes/crlf/whole.key"
if bash "$make" crlf >/dev/null 2>"$work/err"; then fail 'a derived shape without its source was built'; fi
grep -q 'build the real corpus first' "$work/err" || fail "missing source message: $(cat "$work/err")"

printf 'bench shapes: ok\n'
