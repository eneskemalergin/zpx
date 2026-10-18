#!/usr/bin/env bash
# Fetches the protein FASTA inputs of datasets.manifest into bench/shared/data/ and records each
# one's identity in data/IDENTITY.tsv: bytes, records, residues, SHA-256, and UniProt release.
#
#   bash bench/shared/download_data.sh [ID...]      default: every dataset but swissprot
#   bash bench/shared/download_data.sh --all        every dataset
#
# A file already present is kept, with its recorded identity. BENCH_FASTA_DIR names a directory to copy a file from instead
# of downloading it, when it holds one of the same name.

set -euo pipefail

shared=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
data=$shared/data
mkdir -p "$data"
ids=()
case ${1:-} in
    -h|--help) sed -n '2,/^set -euo pipefail$/p' "$0" | head -n -1; exit 0 ;;
    --all) mapfile -t ids < <(awk -F'\t' '!/^#/ && NF { print $1 }' "$shared/datasets.manifest") ;;
    '') mapfile -t ids < <(awk -F'\t' '!/^#/ && NF && $1 != "swissprot" { print $1 }' "$shared/datasets.manifest") ;;
    *) ids=("$@") ;;
esac

release=$(curl -fsS https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt |
    awk 'NR == 1 { print $4 }') || release=unknown
identity=$data/IDENTITY.tsv
[[ -f $identity ]] || printf 'id\tfilename\tbytes\trecords\tresidues\tsha256\trelease\n' > "$identity"

for id in "${ids[@]}"; do
    row=$(awk -F'\t' -v id="$id" '!/^#/ && $1 == id' "$shared/datasets.manifest")
    [[ -n $row ]] || { printf 'error: no dataset %s in datasets.manifest\n' "$id" >&2; exit 2; }
    IFS=$'\t' read -r _ filename url _ <<< "$row"
    target=$data/$filename
    file_release=$release
    if [[ ! -s $target ]]; then
        if [[ -n ${BENCH_FASTA_DIR:-} && -s $BENCH_FASTA_DIR/$filename ]]; then
            printf 'copying %s from BENCH_FASTA_DIR\n' "$filename"
            cp -- "$BENCH_FASTA_DIR/$filename" "$target.part"
            # A copy's release is not known from here.
            file_release="local copy"
        else
            printf 'downloading %s\n' "$url"
            curl -fsSL --retry 2 "$url" | gunzip > "$target.part"
        fi
        mv -- "$target.part" "$target"
    fi
    if ! awk -F'\t' -v id="$id" '$1 == id { found = 1 } END { exit !found }' "$identity"; then
        read -r records residues < <(awk '/^>/ { n++; next } { gsub(/[ \t\r]/, ""); r += length($0) } END { print n, r }' "$target")
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$filename" "$(stat -c %s "$target")" "$records" "$residues" \
            "$(sha256sum "$target" | cut -d' ' -f1)" "$file_release" >> "$identity"
    fi
    awk -F'\t' -v id="$id" '$1 == id { printf "%s: %s bytes, %s records, %s residues, UniProt %s\n", $1, $3, $4, $5, $7 }' "$identity"
done
