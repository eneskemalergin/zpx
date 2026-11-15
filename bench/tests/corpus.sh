#!/usr/bin/env bash
# Checks the corpus builder on a fixture source served from a file URL:
# download and pin checks, nested tiers spread over the file, the manifest,
# reuse without refetching or recutting, copies, and verification.
set -euo pipefail
export LC_ALL=C
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bench="$(dirname -- "$here")"
make="$bench/lib/corpus/make.sh"
work="$(mktemp -d /var/tmp/zpx-bench-corpus.XXXXXX)"
data="$work/data/real/fx"
cleanup() {
    rm -f -- "$data"/{whole.fasta,whole.fasta.part,tiny.fasta,xsmall.fasta,manifest.tsv,tiers.key} "$work/data/real/.make.lock" \
        "$work"/{fx.fasta,fx.fasta.gz,catalog.tsv,bad.tsv,out,err} "$work/copy/fx.fasta"
    rmdir -- "$data" "$work/data/real" "$work/data" "$work/copy" "$work" 2>/dev/null || true
}
trap cleanup EXIT
fail() {
    printf 'fail: %s\n' "$*" >&2
    exit 1
}

# Forty records of growing length, wrapped at 60 residues.
awk 'BEGIN { for (i = 1; i <= 40; i++) { printf ">sp|P%05d|R%d\n", i, i; s = ""; for (j = 0; j < 10 + i * 3; j++) s = s substr("ACDEFGHIKLMNPQRSTVWY", (i + j) % 20 + 1, 1); while (length(s) > 60) { print substr(s, 1, 60); s = substr(s, 61) } print s } }' >"$work/fx.fasta"
gzip -c "$work/fx.fasta" >"$work/fx.fasta.gz"
size="$(stat -c %s "$work/fx.fasta")" sha="$(sha256sum <"$work/fx.fasta" | cut -d' ' -f1)"
read -r recs res < <(awk '/^>/ { n++; next } { r += length($0) } END { print n, r }' "$work/fx.fasta")
catalog() { # sha records -> catalog file
    printf 'id\trelease\tbytes\trecords\tresidues\tsha256\ttiers\turl\nfx\t2026_03\t%s\t%s\t%s\t%s\ttiny,xsmall\tfile://%s\n' \
        "$size" "$2" "$res" "$1" "$work/fx.fasta.gz"
}
catalog "$sha" "$recs" >"$work/catalog.tsv"
export BENCH_DATA="$work/data" CORPUS_CATALOG="$work/catalog.tsv" TIER_CAPS="tiny=600,xsmall=1800"

bash "$make" fx >"$work/out" || fail 'the build failed'
cmp -s "$work/fx.fasta" "$data/whole.fasta" || fail 'whole.fasta differs from the source'
[[ "$(sed -n 1p "$data/manifest.tsv")" == $'tier\tfile\trecords\tresidues\tbytes' ]] || fail 'manifest header'
[[ "$(awk -F'\t' '$1 == "whole" { print $3, $4, $5 }' "$data/manifest.tsv")" == "$recs $res $size" ]] || fail 'manifest whole row'
for t in tiny xsmall; do
    [[ "$(awk -F'\t' -v t="$t" '$1 == t { print $3 }' "$data/manifest.tsv")" == "$(grep -c '^>' "$data/$t.fasta")" ]] || fail "manifest $t records"
done
(($(stat -c %s "$data/tiny.fasta") <= 600 && $(stat -c %s "$data/xsmall.fasta") <= 1800)) || fail 'a tier passes its cap'
head -c "$(stat -c %s "$data/tiny.fasta")" "$data/xsmall.fasta" | cmp -s - "$data/tiny.fasta" || fail 'tiny is not a prefix of xsmall'
(($(grep -c '^>' "$data/xsmall.fasta") > $(grep -c '^>' "$data/tiny.fasta"))) || fail 'xsmall holds no more records than tiny'
grep -qE '^>sp\|P000(2[1-9]|3[0-9]|40)\|' "$data/tiny.fasta" || fail 'tiny holds only records from the first half of the file'
# Each tier record keeps its own bytes: every tier line is a line of the source.
awk 'NR == FNR { seen[$0] = 1; next } !($0 in seen) { exit 1 }' "$work/fx.fasta" "$data/xsmall.fasta" || fail 'a tier changed a record'

# A second build keeps the file and the tiers; a new tier size recuts them.
bash "$make" fx >"$work/out"
grep -q '^fx: kept$' "$work/out" || fail 'the whole file was fetched again'
if grep -q cutting "$work/out"; then fail 'tiers were recut with nothing changed'; fi
TIER_CAPS="tiny=300,xsmall=1800" bash "$make" fx >"$work/out"
grep -q 'cutting' "$work/out" || fail 'a new tier size did not recut'
(($(stat -c %s "$data/tiny.fasta") <= 300)) || fail 'the recut tiny passes its new cap'

# Verification, then a same-size change that only the checksum catches.
bash "$make" --verify fx >/dev/null || fail 'verify failed on the pinned file'
sed -i '2s/^./W/' "$data/whole.fasta"
if bash "$make" --verify fx >/dev/null 2>&1; then fail 'verify passed a changed file'; fi

# A source that does not match its pins is refused and leaves nothing behind.
rm -f -- "$data/whole.fasta"
catalog 0000 "$recs" >"$work/bad.tsv"
if CORPUS_CATALOG="$work/bad.tsv" bash "$make" fx >/dev/null 2>"$work/err"; then fail 'a wrong checksum was accepted'; fi
grep -q 'do not match the pinned UniProt 2026_03 file' "$work/err" || fail "mismatch message: $(cat "$work/err")"
[[ ! -e "$data/whole.fasta" && ! -e "$data/whole.fasta.part" ]] || fail 'a refused source left a file'

# A copy from a directory, and a record count that disagrees with the pin.
mkdir -p -- "$work/copy"
cp -- "$work/fx.fasta" "$work/copy/fx.fasta"
bash "$make" --from "$work/copy" fx >"$work/out" || fail 'the copy failed'
grep -q 'copying' "$work/out" || fail 'the copy was not taken'
catalog "$sha" 41 >"$work/bad.tsv"
if CORPUS_CATALOG="$work/bad.tsv" bash "$make" fx >/dev/null 2>"$work/err"; then fail 'a wrong record count was accepted'; fi
grep -q 'pinned 41' "$work/err" || fail "count message: $(cat "$work/err")"

printf 'bench corpus: ok\n'
