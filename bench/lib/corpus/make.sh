#!/usr/bin/env bash
# Builds the real corpus of sources.tsv under bench/data/real/ID/: the whole
# FASTA file of each source, its nested size tiers, and a manifest.tsv with the
# records, residues, and bytes of every file.
#
#   bench/lib/corpus/make.sh [--from DIR] ID... | all
#   bench/lib/corpus/make.sh --verify ID... | all
#   bench/lib/corpus/make.sh --list
#
# A source is downloaded and decompressed, or copied from DIR/ID.fasta with
# --from, and kept only when its size and SHA-256 match the pins, so a run never
# mixes UniProt releases. The downloads are UniProt's own files, unchanged and
# under CC BY 4.0, on the page of a zpx release: UniProt replaces its current
# files in place at each release and archives no reference proteomes. A whole
# file already present with its pinned size is kept; --verify checks its SHA-256
# again. Tiers are rebuilt when the whole file, tiers.awk, or the tier sizes
# change.
set -euo pipefail
export LC_ALL=C

here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
bench="$(dirname -- "$(dirname -- "$here")")"
catalog="${CORPUS_CATALOG:-$here/sources.tsv}"
real="${BENCH_DATA:-$bench/data}/real"
# Tier sizes in plain bytes, smallest first; every tier is a prefix of the next.
caps="${TIER_CAPS:-tiny=1048576,xsmall=10485760,small=104857600}"

die() {
    printf 'corpus: %s\n' "$*" >&2
    exit 1
}
row() { awk -F'\t' -v id="$1" 'NR > 1 && $1 == id { print; found = 1 } END { exit !found }' "$catalog"; }
ids() { awk -F'\t' 'NR > 1 { print $1 }' "$catalog"; }
# Records, residues, and bytes of one FASTA file, residues without spaces,
# tabs, or carriage returns.
counts() {
    awk '/^>/ { n++; next } { gsub(/[ \t\r]/, ""); r += length($0) } END { printf "%d\t%d\t", n, r }' "$1"
    stat -c %s -- "$1"
}

from="" mode=build
case "${1:-}" in
    --list) ids; exit 0 ;;
    --verify) mode=verify; shift ;;
    --from) from="${2:?--from needs a directory}"; shift 2 ;;
    "" | -h | --help) sed -n '2,/^set -euo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
esac
(($#)) || die "name a source or all"
[[ "$1" != all ]] || mapfile -t argv < <(ids)
[[ "$1" == all ]] || argv=("$@")

mkdir -p -- "$real"
exec 8>"$real/.make.lock"
flock -n 8 || die "another corpus build holds $real/.make.lock"
work="$(mktemp -d /var/tmp/zpx-corpus.XXXXXX)"
part=""
cleanup() {
    rm -f -- "$work/keyed.tsv" "$work/sorted.tsv" ${part:+"$part"}
    rmdir -- "$work"
}
trap cleanup EXIT

for id in "${argv[@]}"; do
    line="$(row "$id")" || die "no source $id in ${catalog#"$bench"/}"
    IFS=$'\t' read -r _ release bytes records residues sha tiers url <<<"$line"
    dir="$real/$id" whole="$real/$id/whole.fasta"
    mkdir -p -- "$dir"
    if [[ "$mode" == verify ]]; then
        [[ -f "$whole" ]] || die "$id: $whole is missing"
        [[ "$(sha256sum <"$whole" | cut -d' ' -f1)" == "$sha" ]] || die "$id: whole.fasta does not match its pinned SHA-256"
        printf '%s: verified, UniProt %s\n' "$id" "$release"
        continue
    fi
    if [[ -f "$whole" && "$(stat -c %s -- "$whole")" == "$bytes" ]]; then
        printf '%s: kept\n' "$id"
    else
        part="$whole.part"
        if [[ -n "$from" ]]; then
            [[ -f "$from/$id.fasta" ]] || die "$id: $from/$id.fasta is missing"
            printf '%s: copying %s\n' "$id" "$from/$id.fasta"
            cp -- "$from/$id.fasta" "$part"
        else
            printf '%s: downloading %s\n' "$id" "$url"
            curl -fsSL --retry 2 -- "$url" | gzip -dc >"$part"
        fi
        got_bytes="$(stat -c %s -- "$part")" got_sha="$(sha256sum <"$part" | cut -d' ' -f1)"
        if [[ "$got_bytes" != "$bytes" || "$got_sha" != "$sha" ]]; then
            die "$id: $got_bytes bytes do not match the pinned UniProt $release file ($bytes bytes and its SHA-256)"
        fi
        mv -- "$part" "$whole"
        part=""
    fi
    read -r got_records got_residues _ < <(counts "$whole")
    [[ "$got_records" == "$records" && "$got_residues" == "$residues" ]] ||
        die "$id: $got_records records and $got_residues residues, pinned $records and $residues"

    manifest="tier\tfile\trecords\tresidues\tbytes\nwhole\twhole.fasta\t$(counts "$whole")\n"
    if [[ "$tiers" != - ]]; then
        tier_caps=""
        for t in ${tiers//,/ }; do
            cap="$(tr ',' '\n' <<<"$caps" | awk -F= -v t="$t" '$1 == t { print $2 }')"
            [[ -n "$cap" ]] || die "$id: tier $t has no size"
            tier_caps+="${tier_caps:+,}$t=$cap"
        done
        key="$(printf '%s\n%s\n' "$sha" "$tier_caps" | cat - "$here/tiers.awk" | cksum | cut -d' ' -f1)"
        if [[ "$(cat "$dir/tiers.key" 2>/dev/null)" != "$key" ]]; then
            printf '%s: cutting tiers %s\n' "$id" "$tier_caps"
            for t in ${tiers//,/ }; do rm -f -- "$dir/$t.fasta"; done
            awk -v mode=key -f "$here/tiers.awk" "$whole" >"$work/keyed.tsv"
            sort -t $'\t' -k1,1n -S 256M -T "$work" "$work/keyed.tsv" >"$work/sorted.tsv"
            awk -v mode=cut -v caps="$tier_caps" -v dir="$dir" -f "$here/tiers.awk" "$work/sorted.tsv"
            rm -f -- "$work/keyed.tsv" "$work/sorted.tsv"
            printf '%s\n' "$key" >"$dir/tiers.key"
        fi
        for t in ${tiers//,/ }; do
            [[ -f "$dir/$t.fasta" ]] || die "$id: tier $t holds no record; its size is below the first record"
            manifest+="$t\t$t.fasta\t$(counts "$dir/$t.fasta")\n"
        done
    fi
    printf '%b' "$manifest" >"$dir/manifest.tsv.part"
    mv -- "$dir/manifest.tsv.part" "$dir/manifest.tsv"
    printf '%s: UniProt %s, manifest written\n' "$id" "$release"
done
