#!/usr/bin/env bash

set -euo pipefail

tools_dir=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# shellcheck source=versions.sh
source "$tools_dir/versions.sh"

usage() {
    printf '%s\n' 'Usage: tools/install.sh [all|python|sage|openms]' \
        '       tools/install.sh --check [all|python|sage|openms]' \
        'Builds local peers; --check runs version and digestion checks without installing.'
}

fail() {
    printf 'error: %s\n' "$*" >&2
    exit 1
}

check_only=false
if [[ ${1:-} == --help ]]; then usage; exit 0; fi
if [[ ${1:-} == --check ]]; then check_only=true; shift; fi
peer=${1:-all}
[[ $# -le 1 ]] || { usage >&2; exit 2; }
case $peer in all|python|sage|openms) ;; *) usage >&2; exit 2 ;; esac
jobs=${TOOL_JOBS:-8}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || fail 'TOOL_JOBS must be a positive integer'

check_dir=$(mktemp -d "${TMPDIR:-/var/tmp}/zpx-peers.XXXXXX")
# The scratch directory is flat: every file is written directly into it.
trap 'rm -f -- "$check_dir"/* && rmdir -- "$check_dir"' EXIT
printf '>one\nAKAKR\n>rev_two\nAK\n' > "$check_dir/input.fa"

source_tree() {
    local name=$1 url=$2
    local archive=$tools_dir/build/downloads/$name.tar.gz
    if [[ ! -s $archive ]]; then
        curl --fail --location --retry 2 "$url" --output "$archive.part"
        mv -- "$archive.part" "$archive"
    fi
    if [[ ! -d $tools_dir/src/$name ]]; then
        # Unpacked beside its destination and moved there whole; a failed unpack stays for the
        # user to inspect and remove.
        local unpack=$tools_dir/src/$name.part
        [[ ! -e $unpack ]] || fail "an earlier unpack failed; remove $unpack and run again"
        mkdir "$unpack"
        tar -xzf "$archive" -C "$unpack" --strip-components=1
        mv -- "$unpack" "$tools_dir/src/$name"
    fi
}

publish() {
    local source=$1 name=$2
    [[ ! -e $tools_dir/bin/$name || -L $tools_dir/bin/$name ]] ||
        fail "will not replace a non-symlink: $tools_dir/bin/$name"
    # Relative links stay valid when the repository directory is moved or renamed.
    ln -sfn -- "$(realpath --relative-to="$tools_dir/bin" "$source")" "$tools_dir/bin/$name"
}

check_python() {
    "$tools_dir/venv/bin/python" -I - "$tools_dir/requirements.txt" <<'PY'
from importlib.metadata import version
from pathlib import Path
import sys
from pyteomics import parser
import pyopenms

for requirement in Path(sys.argv[1]).read_text().splitlines():
    name, expected = requirement.split("==")
    assert version(name) == expected, (name, version(name), expected)
assert sys.prefix != sys.base_prefix
assert list(parser.icleave("AKAKR", "[KR]", regex=True)) == [(0, "AK"), (2, "AK"), (4, "R")]
assert list(parser.icleave("WKPA", parser.expasy_rules["trypsin"], regex=True)) == [(0, "WK"), (2, "PA")]
for name, expected in (("Trypsin", ["AKPAK", "X", "R"]),
                       ("Trypsin/P", ["AK", "PAK", "X", "R"]),
                       ("Lys-C", ["AKPAK", "X", "R"]),
                       ("Lys-C/P", ["AK", "PAK", "X", "R"])):
    digest = pyopenms.ProteaseDigestion()
    digest.setEnzyme(name)
    digest.setMissedCleavages(0)
    peptides = []
    digest.digest(pyopenms.AASequence.fromString("AKPAKXR"), peptides, 1, 100)
    assert [p.toUnmodifiedString() for p in peptides] == expected, name
print("Python peers: pinned versions and digestion checks passed")
PY
}

check_sage() {
    local sage=$1 adapter=$2 space=$3
    [[ $("$sage" --version) == "sage $SAGE_VERSION" ]] || fail 'unexpected Sage version'
    "$adapter" "$check_dir/input.fa" sage:trypsin_p 1 1 100 count > "$check_dir/sage.out"
    printf 'records=2\tresidues=7\tpeptides=5\n' > "$check_dir/sage.expected"
    cmp -- "$check_dir/sage.expected" "$check_dir/sage.out"
    "$adapter" "$check_dir/input.fa" sage:trypsin_p 1 1 100 tsv > "$check_dir/sage.tsv"
    printf 'identifier\tmissed\tpeptide\none\t0\tAK\none\t0\tR\none\t1\tAKAK\none\t1\tAKR\nrev_two\t0\tAK\n' > "$check_dir/sage-tsv.expected"
    cmp -- "$check_dir/sage-tsv.expected" "$check_dir/sage.tsv"
    if "$adapter" "$check_dir/input.fa" sage:unknown 0 1 100 count > /dev/null 2>&1; then
        fail 'Sage adapter accepts an unknown profile'
    fi
    if "$adapter" "$check_dir/input.fa" sage:trypsin 255 1 100 count > /dev/null 2>&1; then
        fail 'Sage adapter accepts an overflowing missed-cleavage limit'
    fi
    printf '>rules\nAKPARPKAXA\n' > "$check_dir/rules.fa"
    local profile peptides
    for profile in sage:trypsin sage:trypsin_p sage:lysc sage:lysc_p; do
        case $profile in
            sage:trypsin|sage:lysc) peptides=$'rules\t0\tAKPARPK\nrules\t0\tAXA' ;;
            sage:trypsin_p) peptides=$'rules\t0\tAK\nrules\t0\tPAR\nrules\t0\tPK\nrules\t0\tAXA' ;;
            sage:lysc_p) peptides=$'rules\t0\tAK\nrules\t0\tPARPK\nrules\t0\tAXA' ;;
        esac
        printf 'identifier\tmissed\tpeptide\n%s\n' "$peptides" > "$check_dir/sage-rules.expected"
        "$adapter" "$check_dir/rules.fa" "$profile" 0 1 100 tsv > "$check_dir/sage-rules.tsv"
        cmp -- "$check_dir/sage-rules.expected" "$check_dir/sage-rules.tsv"
    done
    # The database build: a fixed modification, reversed decoys, and the decoys equal to their
    # targets (MAK, CDK) dropped.
    printf '>one\nMAKCDKR\n' > "$check_dir/space.fa"
    printf '{"enzyme":{"missed_cleavages":1,"min_len":2,"max_len":50},"peptide_min_mass":0,"peptide_max_mass":5000,"static_mods":{"C":57.0216},"generate_decoys":true,"decoy_tag":"rev_","fasta":"%s"}' \
        "$check_dir/space.fa" > "$check_dir/space.json"
    [[ $("$space" "$check_dir/space.json" count) == $'peptides=6\ttargets=4\tdecoys=2' ]] ||
        fail 'unexpected Sage database build'
    printf '%s\n' 'Sage: version, per-protein duplicates, decoy-tag records, database build, and output checks passed'
}

# The OpenMS tools zpx is compared with: digestion, decoys, and FASTA statistics.
openms_tools=(Digestor DecoyDatabase FileInfo)

check_openms() {
    local bin=$1
    local digestor=$bin/Digestor
    # OpenMS reads its shared data from the source tree, not from a path beside the binary.
    export OPENMS_DATA_PATH=$tools_dir/src/openms-3.5.0/share/OpenMS
    OPENMS_HOME_PATH=$check_dir "$digestor" --help > "$check_dir/openms-help" 2>&1
    [[ $(awk '$1 == "Version:" { print $2; exit }' "$check_dir/openms-help") == "$OPENMS_VERSION" ]] ||
        fail 'unexpected OpenMS version'
    OPENMS_HOME_PATH=$check_dir "$digestor" -in "$check_dir/input.fa" -out "$check_dir/openms.fasta" \
        -enzyme Trypsin/P -missed_cleavages 1 -min_length 1 -max_length 100 \
        -threads 1 -no_progress > "$check_dir/openms.log" 2>&1 || {
            cat "$check_dir/openms.log" >&2
            fail 'OpenMS digestion check failed'
        }
    awk '!/^>/ { print }' "$check_dir/openms.fasta" | LC_ALL=C sort > "$check_dir/openms.out"
    printf 'AK\nAK\nAK\nAKAK\nAKR\nR\n' > "$check_dir/openms.expected"
    cmp -- "$check_dir/openms.expected" "$check_dir/openms.out"
    # Peptide-level reversal between Trypsin/P sites, the cleavage residue kept in place:
    # MAK PCK R becomes AMK CPK R. DecoyDatabase refuses input that already holds decoys.
    printf '>one\nMAKPCKR\n' > "$check_dir/targets.fa"
    OPENMS_HOME_PATH=$check_dir "$bin/DecoyDatabase" -in "$check_dir/targets.fa" -out "$check_dir/decoys.fasta" \
        -enzyme Trypsin/P -decoy_string rev_ -Decoy:keepPeptideNTerm false -threads 1 -no_progress > "$check_dir/decoys.log" 2>&1 || {
            cat "$check_dir/decoys.log" >&2
            fail 'OpenMS decoy check failed'
        }
    [[ $(awk '/^>/ { name = $1; next } name == ">rev_one" { print }' "$check_dir/decoys.fasta") == AMKCPKR ]] ||
        fail 'unexpected OpenMS decoy'
    OPENMS_HOME_PATH=$check_dir "$bin/FileInfo" -in "$check_dir/input.fa" -threads 1 -no_progress \
        > "$check_dir/info.log" 2>&1 || { cat "$check_dir/info.log" >&2; fail 'OpenMS FileInfo check failed'; }
    grep -q '^Number of sequences   : 2$' "$check_dir/info.log" || fail 'unexpected OpenMS FileInfo report'
    printf '%s\n' 'OpenMS: version, Digestor occurrences, DecoyDatabase, and FileInfo checks passed'
}

install_python() {
    if [[ ! -f $tools_dir/venv/pyvenv.cfg ]]; then
        [[ ! -e $tools_dir/venv ]] || fail 'tools/venv exists but is not a virtual environment'
        uv --no-cache --no-python-downloads venv --no-project --no-config \
            --python "${PYTHON:-python3}" "$tools_dir/venv"
    fi
    uv --no-cache pip sync --link-mode=copy --python "$tools_dir/venv/bin/python" "$tools_dir/requirements.txt"
    check_python
}

install_sage() {
    source_tree sage-0.14.7 "$SAGE_SOURCE"
    local manifest=$tools_dir/src/sage-0.14.7/Cargo.toml
    export CARGO_HOME=$tools_dir/build/cargo
    cargo update --manifest-path "$manifest" -p time --precise "$SAGE_TIME_VERSION"
    cargo build --locked --release --manifest-path "$manifest" \
        --target-dir "$tools_dir/build/sage-0.14.7" -p sage-cli -j "$jobs"
    cargo build --locked --release --manifest-path "$tools_dir/adapters/sage/Cargo.toml" \
        --target-dir "$tools_dir/build/sage-adapter" -j "$jobs"
    local sage=$tools_dir/build/sage-0.14.7/release/sage
    local adapter=$tools_dir/build/sage-adapter/release/sage-digest
    local space=$tools_dir/build/sage-adapter/release/sage-space
    strip "$sage"
    printf 'Sage source: %s (%s)\n' "$SAGE_TAG" "$SAGE_COMMIT"
    check_sage "$sage" "$adapter" "$space"
    publish "$sage" sage
    publish "$adapter" sage-digest
    publish "$space" sage-space
}

install_openms() {
    command -v patchelf >/dev/null || fail 'native OpenMS install needs patchelf'
    source_tree openms-3.5.0 "$OPENMS_SOURCE"
    local prefix=${OPENMS_PREFIX:-$tools_dir/build/openms-deps/usr}
    if [[ -z ${OPENMS_PREFIX:-} ]]; then
        [[ $(rpm -E '%fedora') == 44 && $(uname -m) == x86_64 ]] ||
            fail 'local RPM dependencies require Fedora 44 x86_64; otherwise set OPENMS_PREFIX to your development dependencies'
        local rpm_dir=$tools_dir/build/downloads/openms-rpms
        mkdir -p "$rpm_dir" "$tools_dir/build/openms-deps"
        local missing=() package
        for package in "${OPENMS_RPMS[@]}"; do
            [[ -s $rpm_dir/$package.rpm ]] || missing+=("$package")
        done
        if [[ ${#missing[@]} -ne 0 ]]; then
            dnf --setopt="cachedir=$tools_dir/build/dnf/cache" \
                --setopt="persistdir=$tools_dir/build/dnf/state" \
                --setopt="logdir=$tools_dir/build/dnf/log" \
                --repo=fedora --repo=updates --exclude='*.i686' \
                download --destdir="$rpm_dir" "${missing[@]}"
        fi
        for package in "${OPENMS_RPMS[@]}"; do
            rpmkeys --checksig "$rpm_dir/$package.rpm"
            rpm2cpio "$rpm_dir/$package.rpm" | (cd "$tools_dir/build/openms-deps" && cpio -idmu --quiet)
        done
    fi
    local build=$tools_dir/build/openms-3.5.0
    cmake -S "$tools_dir/src/openms-3.5.0" -B "$build" -G Ninja \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$prefix" \
        -DCMAKE_EXE_LINKER_FLAGS=-Wl,--disable-new-dtags \
        -DBOOST_USE_STATIC=OFF -DWITH_GUI=OFF -DENABLE_DOCS=OFF \
        -DENABLE_TDL=OFF -DENABLE_UPDATE_CHECK=OFF -DHAS_XSERVER=OFF \
        -DGIT_TRACKING=OFF -DOPENMS_GIT_SHORT_REFSPEC="$OPENMS_TAG" \
        -DOPENMS_GIT_SHORT_SHA1="${OPENMS_COMMIT:0:7}"
    cmake --build "$build" --target "${openms_tools[@]}" --parallel "$jobs"
    # The build writes its absolute build path into the RPATH. A path relative to the executable
    # keeps it working after the checkout moves; the libraries it loads inherit that path.
    local tool
    for tool in "${openms_tools[@]}"; do
        patchelf --force-rpath --set-rpath "\$ORIGIN/../lib:\$ORIGIN/$(realpath --relative-to="$build/bin" "$prefix/lib64")" \
            "$build/bin/$tool"
    done
    check_openms "$build/bin"
    for tool in "${openms_tools[@]}"; do publish "$build/bin/$tool" "$tool"; done
}

if ! $check_only; then
    mkdir -p "$tools_dir/bin" "$tools_dir/src" "$tools_dir/build/downloads"
    exec 9> "$tools_dir/build/install.lock"
    flock -n 9 || fail 'another tool installation is running'
fi

peers=("$peer")
if [[ $peer == all ]]; then peers=(python sage openms); fi
for peer in "${peers[@]}"; do
    if $check_only; then
        case $peer in
            python) check_python ;;
            sage) check_sage "$tools_dir/bin/sage" "$tools_dir/bin/sage-digest" "$tools_dir/bin/sage-space" ;;
            openms) check_openms "$tools_dir/bin" ;;
        esac
    else
        "install_$peer"
    fi
done
