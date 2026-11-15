#!/usr/bin/env bash
# Builds the synthetic shapes of shapes.tsv under bench/data/shapes/ID/: one
# FASTA file per tier, its truth counted by the generator (TIER.truth.tsv), and
# a manifest.tsv of records, residues, and bytes.
#
#   bench/lib/shapes/make.sh ID... | all
#   bench/lib/shapes/make.sh --list
#
# Each shape changes one property a reader or a job depends on. A tier is
# rewritten when the generator, its recipe, its size, or the file it derives
# from changes, and kept otherwise. Derived shapes need their source in the
# real corpus (bench/lib/corpus/make.sh).
set -euo pipefail
export LC_ALL=C

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bench="$(dirname -- "$(dirname -- "$here")")"
catalog="${SHAPES_CATALOG:-$here/shapes.tsv}"
data="${BENCH_DATA:-$bench/data}"
# Tier sizes in plain bytes, the same as the real corpus's.
caps="${TIER_CAPS:-tiny=1048576,xsmall=10485760,small=104857600}"

die() {
    printf 'shapes: %s\n' "$*" >&2
    exit 1
}
ids() { awk -F'\t' 'NR > 1 { print $1 }' "$catalog"; }
option() { tr ',' '\n' <<<"$1" | awk -F= -v k="$2" '$1 == k { print $2 }'; } # options key

case "${1:-}" in
    --list) ids; exit 0 ;;
    "" | -h | --help) sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
esac
[[ "$1" != all ]] || mapfile -t argv < <(ids)
[[ "$1" == all ]] || argv=("$@")

mkdir -p -- "$data/shapes"
exec 8>"$data/shapes/.make.lock"
flock -n 8 || die "another shapes build holds $data/shapes/.make.lock"

for id in "${argv[@]}"; do
    recipe="$(awk -F'\t' -v id="$id" 'NR > 1 && $1 == id { print; found = 1 } END { exit !found }' "$catalog")" ||
        die "no shape $id in ${catalog#"$bench"/}"
    IFS=$'\t' read -r _ engine len tiers options _ <<<"$recipe"
    dir="$data/shapes/$id"
    mkdir -p -- "$dir"
    seed="$(printf '%s' "$id" | cksum | cut -d' ' -f1)"
    manifest="tier\tfile\trecords\tresidues\tbytes\n"
    for tier in ${tiers//,/ }; do
        source_file="" cap=0
        if [[ "$engine" == derive ]]; then
            source_file="$data/real/$(option "$options" source)/whole.fasta"
            [[ -f "$source_file" ]] || die "$id: $source_file is missing; build the real corpus first"
            from="$(stat -c %s -- "$source_file")"
        else
            cap="$(tr ',' '\n' <<<"$caps" | awk -F= -v t="$tier" '$1 == t { print $2 }')"
            [[ -n "$cap" ]] || die "$id: tier $tier has no size"
            from=-
        fi
        key="$(printf '%s\n%s\n%s\n%s\n' "$recipe" "$cap" "$seed" "$from" | cat - "$here/shapes.awk" | cksum | cut -d' ' -f1)"
        if [[ "$(cat "$dir/$tier.key" 2>/dev/null)" == "$key" && -f "$dir/$tier.fasta" && -f "$dir/$tier.truth.tsv" ]]; then
            printf '%s %s: kept\n' "$id" "$tier"
        else
            printf '%s %s: writing\n' "$id" "$tier"
            rm -f -- "$dir/$tier.key"
            awk -v engine="$engine" -v len="$len" -v cap="$cap" -v seed="$seed" -v name="$id" -v options="$options" \
                -v form="$(option "$options" form)" -v out="$dir/$tier.fasta.part" -v truth="$dir/$tier.truth.tsv.part" \
                -f "$here/shapes.awk" ${source_file:+"$source_file"} </dev/null
            mv -- "$dir/$tier.fasta.part" "$dir/$tier.fasta"
            mv -- "$dir/$tier.truth.tsv.part" "$dir/$tier.truth.tsv"
            printf '%s\n' "$key" >"$dir/$tier.key"
        fi
        read -r records residues < <(awk -F'\t' '$1 == "records" { r = $2 } $1 == "residues" { s = $2 } END { print r, s }' "$dir/$tier.truth.tsv")
        ((records > 0)) || die "$id $tier: no record fits the tier"
        manifest+="$tier\t$tier.fasta\t$records\t$residues\t$(stat -c %s -- "$dir/$tier.fasta")\n"
    done
    printf '%b' "$manifest" >"$dir/manifest.tsv.part"
    mv -- "$dir/manifest.tsv.part" "$dir/manifest.tsv"
done
