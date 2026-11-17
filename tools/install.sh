#!/usr/bin/env bash

set -euo pipefail

tools_dir=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# shellcheck source=versions.sh
source "$tools_dir/versions.sh"

usage() {
    printf '%s\n' 'Usage: tools/install.sh [all|python|sage|openms|crux|seqkit|decoypyrat|cleaver]' \
        '       tools/install.sh --check [all|python|sage|openms|crux|seqkit|decoypyrat|cleaver]' \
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
case $peer in all|python|sage|openms|crux|seqkit|decoypyrat|cleaver) ;; *) usage >&2; exit 2 ;; esac
jobs=${TOOL_JOBS:-4}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || fail 'TOOL_JOBS must be a positive integer'

check_dir=$(mktemp -d "${TMPDIR:-/var/tmp}/zpx-peers.XXXXXX")
# The scratch directory is flat: every file is written directly into it.
trap 'rm -f -- "$check_dir"/* && rmdir -- "$check_dir"' EXIT
printf '>one\nAKAKR\n>rev_two\nAK\n' > "$check_dir/input.fa"

# A source archive is pinned by its SHA-256 like any other download, then unpacked once.
source_tree() {
    local name=$1 url=$2 sha=$3
    local archive=$tools_dir/build/downloads/$name/$name.tar.gz
    fetch_pinned "$url" "$sha" "${archive%/*}" "${archive##*/}"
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

# A download goes into its own directory, which must not exist yet; a file already there is kept
# only while its SHA-256 matches the pin.
fetch_pinned() {
    local url=$1 sha=$2 dir=$3 file=$4
    if [[ ! -s $dir/$file ]]; then
        [[ ! -e $dir ]] || fail "$dir exists without $file; remove it and run again"
        mkdir -p -- "$dir"
        curl --fail --location --retry 2 "$url" --output "$dir/$file.part"
        mv -- "$dir/$file.part" "$dir/$file"
    fi
    printf '%s  %s\n' "$sha" "$dir/$file" | sha256sum --check --status ||
        fail "SHA-256 does not match the pin: $dir/$file"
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
from alphabase.protein.fasta import Digest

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
assert Digest("trypsin_full", 0, 1, 100).cleave_sequence("AKPAKR")[0] == ["AKPAK", "R"]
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
    export OPENMS_DATA_PATH=$tools_dir/src/$OPENMS_DIR/share/OpenMS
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
    check_rpg "$tools_dir/venv/bin/rpg"
    publish "$tools_dir/venv/bin/rpg" rpg
}

install_sage() {
    source_tree "$SAGE_DIR" "$SAGE_SOURCE" "$SAGE_SHA256"
    local manifest=$tools_dir/src/$SAGE_DIR/Cargo.toml
    export CARGO_HOME=$tools_dir/build/cargo
    cargo build --locked --release --manifest-path "$manifest" \
        --target-dir "$tools_dir/build/$SAGE_DIR" -p sage-cli -j "$jobs"
    cargo build --locked --release --manifest-path "$tools_dir/adapters/sage/Cargo.toml" \
        --target-dir "$tools_dir/build/sage-adapter" -j "$jobs"
    local sage=$tools_dir/build/$SAGE_DIR/release/sage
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
    source_tree "$OPENMS_DIR" "$OPENMS_SOURCE" "$OPENMS_SHA256"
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
    local build=$tools_dir/build/$OPENMS_DIR
    cmake -S "$tools_dir/src/$OPENMS_DIR" -B "$build" -G Ninja \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$prefix" \
        -DCMAKE_EXE_LINKER_FLAGS=-Wl,--disable-new-dtags \
        -DBOOST_USE_STATIC=OFF -DARROW_USE_STATIC=OFF -DWITH_GUI=OFF -DENABLE_DOCS=OFF \
        -DENABLE_TDL=OFF -DENABLE_UPDATE_CHECK=OFF -DHAS_XSERVER=OFF \
        -DWITH_OPENTIMS=OFF -DWITH_THERMO_RAW=OFF \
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

check_rpg() {
    local rpg=$1
    "$rpg" -s AKPAKR -e Trypsin -t 0 -f tsv -n -o "$check_dir/rpg.tsv" > /dev/null 2>&1 ||
        fail 'RPG digestion check failed'
    [[ $(awk -F'\t' 'NR > 1 { print $8 }' "$check_dir/rpg.tsv" | paste -sd' ') == 'AKPAK R' ]] ||
        fail 'unexpected RPG digestion'
    printf '%s\n' 'RPG: digestion check passed'
}

check_crux() {
    local crux=$1
    [[ $("$crux" version 2>/dev/null | awk '$1 == "Crux" && $2 == "version" { print $3; exit }') == "$CRUX_VERSION"-* ]] ||
        fail 'unexpected Crux version'
    printf '>one\nMAKAGDLLA\n' > "$check_dir/crux-input.fa"
    "$crux" generate-peptides --enzyme trypsin --digestion full-digest --missed-cleavages 0 \
        --min-length 1 --max-length 50 --min-mass 0 --max-mass 100000 --decoy-format peptide-reverse \
        --keep-terminal-aminos C --overwrite T --output-dir "$check_dir" "$check_dir/crux-input.fa" \
        > "$check_dir/crux.log" 2>&1 || { cat "$check_dir/crux.log" >&2; fail 'Crux generate-peptides check failed'; }
    cut -f1 "$check_dir/generate-peptides.target.txt" | LC_ALL=C sort > "$check_dir/crux-targets.out"
    printf 'AGDLLA\nMAK\n' > "$check_dir/crux-targets.expected"
    cmp -- "$check_dir/crux-targets.expected" "$check_dir/crux-targets.out"
    cut -f1 "$check_dir/generate-peptides.decoy.txt" | LC_ALL=C sort > "$check_dir/crux-decoys.out"
    printf 'AMK\nLLDGAA\n' > "$check_dir/crux-decoys.expected"
    cmp -- "$check_dir/crux-decoys.expected" "$check_dir/crux-decoys.out"
    printf '%s\n' 'Crux: version, digestion, and peptide-reverse decoy checks passed'
}

check_seqkit() {
    local seqkit=$1
    [[ $("$seqkit" version) == "seqkit v$SEQKIT_VERSION" ]] || fail 'unexpected seqkit version'
    [[ $("$seqkit" stats -T "$check_dir/input.fa" | awk -F'\t' 'NR == 2 { print $4 "\t" $5 }') == $'2\t7' ]] ||
        fail 'unexpected seqkit stats'
    printf '>a\nAK\n>b\nAK\n' > "$check_dir/seqkit-dup.fa"
    [[ $("$seqkit" rmdup -s "$check_dir/seqkit-dup.fa" 2> /dev/null | grep -c '^>') == 1 ]] ||
        fail 'unexpected seqkit rmdup'
    printf '%s\n' 'seqkit: version, stats, and duplicate-sequence checks passed'
}

check_decoypyrat() {
    local wrapper=$1
    "$wrapper" -h > /dev/null || fail 'DecoyPyrat does not run'
    printf '>one\nMAKAGDLLA\n' > "$check_dir/decoypyrat-input.fa"
    "$wrapper" "$check_dir/decoypyrat-input.fa" -x -i -l 1 -t "$check_dir/decoypyrat.tmp" \
        -o "$check_dir/decoypyrat.fa" > "$check_dir/decoypyrat.log" 2>&1 || {
            cat "$check_dir/decoypyrat.log" >&2
            fail 'DecoyPyrat check failed'
        }
    printf '>XXX_1\nALLDGKAAM\n' > "$check_dir/decoypyrat.expected"
    cmp -- "$check_dir/decoypyrat.expected" "$check_dir/decoypyrat.fa"
    printf '%s\n' 'DecoyPyrat: help and reverse-switch fixture checks passed'
}

install_crux() {
    local archive_dir=$tools_dir/build/downloads/crux-$CRUX_VERSION file=${CRUX_URL##*/}
    fetch_pinned "$CRUX_URL" "$CRUX_SHA256" "$archive_dir" "$file"
    local dest=$tools_dir/build/crux-$CRUX_VERSION
    local crux=$dest/crux-$CRUX_VERSION.Linux.x86_64/bin/crux
    if [[ ! -x $crux ]]; then
        # Unpacked beside its destination and moved there whole; a failed unpack stays for the
        # user to inspect and remove.
        local unpack=$dest.part
        [[ ! -e $dest ]] || fail "$dest exists without a Crux binary; remove it and run again"
        [[ ! -e $unpack ]] || fail "an earlier unpack failed; remove $unpack and run again"
        mkdir "$unpack"
        unzip -q "$archive_dir/$file" -d "$unpack"
        mv -- "$unpack" "$dest"
    fi
    check_crux "$crux"
    publish "$crux" crux
}

install_seqkit() {
    local archive_dir=$tools_dir/build/downloads/seqkit-$SEQKIT_VERSION file=${SEQKIT_URL##*/}
    fetch_pinned "$SEQKIT_URL" "$SEQKIT_SHA256" "$archive_dir" "$file"
    local dest=$tools_dir/build/seqkit-$SEQKIT_VERSION
    if [[ ! -x $dest/seqkit ]]; then
        [[ ! -e $dest ]] || fail "$dest exists without seqkit; remove it and run again"
        mkdir "$dest"
        tar -xzf "$archive_dir/$file" -C "$dest" seqkit
    fi
    check_seqkit "$dest/seqkit"
    publish "$dest/seqkit" seqkit
}

install_decoypyrat() {
    local archive_dir=$tools_dir/build/downloads/decoypyrat-$DECOYPYRAT_VERSION
    local file=DecoyPYrat-${DECOYPYRAT_COMMIT:0:8}.tar.gz
    fetch_pinned "$DECOYPYRAT_URL" "$DECOYPYRAT_SHA256" "$archive_dir" "$file"
    local src=$tools_dir/src/decoypyrat-$DECOYPYRAT_VERSION
    if [[ ! -d $src ]]; then
        local unpack=$src.part
        [[ ! -e $unpack ]] || fail "an earlier unpack failed; remove $unpack and run again"
        mkdir "$unpack"
        tar -xzf "$archive_dir/$file" -C "$unpack" --strip-components=1
        mv -- "$unpack" "$src"
    fi
    grep -qx "version = '$DECOYPYRAT_VERSION'" "$src/setup.py" || fail 'unexpected DecoyPyrat source'
    # DecoyPyrat's script has no interpreter line and imports nothing beyond the standard library,
    # so the wrapper runs it with the tools Python in isolated mode. It finds the tree from its own
    # location, which is reached through the link in tools/bin.
    local dest=$tools_dir/build/decoypyrat-$DECOYPYRAT_VERSION
    mkdir -p "$dest"
    {
        printf '%s\n' '#!/usr/bin/env bash' \
            'here=$(CDPATH= cd -- "$(dirname -- "$(realpath -- "${BASH_SOURCE[0]}")")" && pwd -P)'
        printf 'exec "$here/../../venv/bin/python" -I -B "$here/../../src/decoypyrat-%s/decoypyrat/decoyPYrat.py" "$@"\n' \
            "$DECOYPYRAT_VERSION"
    } > "$dest/decoypyrat.part"
    chmod +x -- "$dest/decoypyrat.part"
    mv -f -- "$dest/decoypyrat.part" "$dest/decoypyrat"
    check_decoypyrat "$dest/decoypyrat"
    publish "$dest/decoypyrat" decoypyrat
}

# cleaver is an R package. Only its rule table and site finder are used, read from its sources by
# tools/adapters/r/cleaver.R, so nothing is built or installed into R.
check_cleaver() {
    local src=$tools_dir/src/cleaver-$CLEAVER_VERSION
    grep -qx "Version: $CLEAVER_VERSION" "$src/DESCRIPTION" || fail 'unexpected cleaver source'
    grep -qx "git_last_commit: $CLEAVER_COMMIT" "$src/DESCRIPTION" || fail 'unexpected cleaver revision'
    command -v Rscript > /dev/null || fail 'cleaver needs Rscript'
    printf 'trypsin\n' > "$check_dir/cleaver-rules"
    printf 'AKAKRPA\n' > "$check_dir/cleaver-sequences"
    Rscript --vanilla "$tools_dir/adapters/r/cleaver.R" "$src/R" "$check_dir/cleaver-rules" \
        "$check_dir/cleaver-sequences" > "$check_dir/cleaver.out"
    [[ $(tail -n 1 "$check_dir/cleaver.out") == $'sites\tcleaver\ttrypsin\t0\t2,4' ]] || fail 'unexpected cleaver sites'
    printf '%s\n' 'cleaver: version, revision, and trypsin site checks passed'
}

install_cleaver() {
    local archive_dir=$tools_dir/build/downloads/cleaver-$CLEAVER_VERSION file=${CLEAVER_URL##*/}
    fetch_pinned "$CLEAVER_URL" "$CLEAVER_SHA256" "$archive_dir" "$file"
    local src=$tools_dir/src/cleaver-$CLEAVER_VERSION
    if [[ ! -d $src ]]; then
        local unpack=$src.part
        [[ ! -e $unpack ]] || fail "an earlier unpack failed; remove $unpack and run again"
        mkdir "$unpack"
        tar -xzf "$archive_dir/$file" -C "$unpack" --strip-components=1 cleaver/DESCRIPTION cleaver/R
        mv -- "$unpack" "$src"
    fi
    check_cleaver
}

if ! $check_only; then
    mkdir -p "$tools_dir/bin" "$tools_dir/src" "$tools_dir/build/downloads"
    exec 9> "$tools_dir/build/install.lock"
    flock -n 9 || fail 'another tool installation is running'
fi

peers=("$peer")
if [[ $peer == all ]]; then peers=(python sage openms crux seqkit decoypyrat cleaver); fi
for peer in "${peers[@]}"; do
    if $check_only; then
        case $peer in
            python) check_python; check_rpg "$tools_dir/bin/rpg" ;;
            sage) check_sage "$tools_dir/bin/sage" "$tools_dir/bin/sage-digest" "$tools_dir/bin/sage-space" ;;
            openms) check_openms "$tools_dir/bin" ;;
            crux) check_crux "$tools_dir/bin/crux" ;;
            seqkit) check_seqkit "$tools_dir/bin/seqkit" ;;
            decoypyrat) check_decoypyrat "$tools_dir/bin/decoypyrat" ;;
            cleaver) check_cleaver ;;
        esac
    else
        "install_$peer"
    fi
done
