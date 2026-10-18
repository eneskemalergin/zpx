#!/usr/bin/env bash
# Paths and the zebrac batch helper that every bench/<suite>/run.sh sources.
#
# Peers come from tools/: tools/install.sh builds Sage and OpenMS into tools/bin and the Python
# peers into tools/venv; tools/adapters/python holds the Python lanes. Set a variable below to
# time a different executable on purpose.

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
    echo "tools.sh is a library; source it from a bench suite." >&2
    exit 1
fi

BENCH_SHARED=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
BENCH_ROOT=$(dirname -- "$BENCH_SHARED")
PROJECT_ROOT=$(dirname -- "$BENCH_ROOT")
BENCH_DATA=$BENCH_SHARED/data
TOOLS=$PROJECT_ROOT/tools
# shellcheck source=../../tools/versions.sh
source "$TOOLS/versions.sh"

ZPX=${ZPX:-$PROJECT_ROOT/zig-out/bin/zpx}
ZEBRAC=${ZEBRAC:-$(command -v zebrac || true)}
PYTHON=${PYTHON:-$TOOLS/venv/bin/python}
ADAPTERS=$TOOLS/adapters/python
SAGE_DIGEST=${SAGE_DIGEST:-$TOOLS/bin/sage-digest}
SAGE_SPACE=${SAGE_SPACE:-$TOOLS/bin/sage-space}
DIGESTOR=${DIGESTOR:-$TOOLS/bin/Digestor}
DECOYDATABASE=${DECOYDATABASE:-$TOOLS/bin/DecoyDatabase}
FILEINFO=${FILEINFO:-$TOOLS/bin/FileInfo}

# OpenMS reads its shared data from the source tree and writes settings under its home path.
export OPENMS_DATA_PATH=$TOOLS/src/openms-3.5.0/share/OpenMS

# Sampling: every command of one workload runs in the same zebrac batch, in rotating order, so
# they all see the same machine load.
BENCH_RUNS=${BENCH_RUNS:-10}
BENCH_WARMUP=${BENCH_WARMUP:-2}
BENCH_DURATION_MS=${BENCH_DURATION_MS:-5000}
# Every timed command runs pinned to this one CPU, children included: zpx is single-threaded,
# and a peer's helper threads share the core instead of using idle ones.
BENCH_CPU=${BENCH_CPU:-4}

bench_fail() {
    printf 'error: %s\n' "$*" >&2
    exit 1
}

# The dataset's path, after checking download_data.sh recorded it.
bench_dataset() {
    local id=$1 filename
    filename=$(awk -F'\t' -v id="$id" '$1 == id { print $2 }' "$BENCH_DATA/IDENTITY.tsv" 2>/dev/null)
    [[ -n $filename && -s $BENCH_DATA/$filename ]] || bench_fail "dataset $id is missing; run bash bench/shared/download_data.sh $id"
    printf '%s\n' "$BENCH_DATA/$filename"
}

bench_require() {
    local path
    for path in "$@"; do
        [[ -x $path ]] || bench_fail "$path is not executable; see tools/README.md"
    done
}

# Builds the stripped ReleaseFast zpx the suites time, unless ZPX names another.
bench_build_zpx() {
    if [[ $ZPX == "$PROJECT_ROOT/zig-out/bin/zpx" ]]; then
        (cd "$PROJECT_ROOT" && zig build -Doptimize=ReleaseFast)
    fi
    bench_require "$ZPX"
}

# A results directory for one run of a suite: results/<timestamp>/, and results/LATEST naming it.
# The caller exports OPENMS_HOME_PATH=<results>/openms-home, where OpenMS keeps its settings.
bench_results() {
    local suite_dir=$1 stamp
    stamp=$(date +%Y%m%d_%H%M%S)
    mkdir -p "$suite_dir/results/$stamp/openms-home"
    printf '%s\n' "$stamp" > "$suite_dir/results/LATEST"
    printf '%s\n' "$suite_dir/results/$stamp"
}

# The latest run's results directory, for a run that only rewrites the report.
bench_latest() {
    local suite_dir=$1
    [[ -s $suite_dir/results/LATEST ]] || bench_fail "no earlier run in $suite_dir/results"
    printf '%s\n' "$suite_dir/results/$(cat "$suite_dir/results/LATEST")"
}

# Writes the run's provenance: the zpx build, peer versions, the host, the sampling, the inputs,
# and whether the run was a --quick bring-up run.
#   bench_provenance OUT quick|full INPUT...
bench_provenance() {
    local out=$1 mode=$2
    shift 2
    local commit dirty
    commit=$(git -C "$PROJECT_ROOT" rev-parse --short HEAD)
    dirty=$(git -C "$PROJECT_ROOT" diff --quiet HEAD -- src build.zig || echo yes)
    {
        printf 'zpx\t%s\n' "$("$ZPX" --version)"
        printf 'commit\t%s%s\n' "$commit" "${dirty:+ (modified)}"
        printf 'zig\t%s\n' "$(zig version)"
        printf 'zebrac\t%s\n' "$("$ZEBRAC" --version | awk '{ print $2 }')"
        # The pinned source tags print other versions: Sage v0.14.7 prints 0.14.6, OpenMS
        # release/3.5.0 prints 3.6.0 (tools/versions.sh).
        [[ -x $TOOLS/bin/sage ]] && printf 'sage\t%s (prints %s)\n' "$SAGE_TAG" "$("$TOOLS/bin/sage" --version | awk '{ print $2 }')"
        [[ -x $DIGESTOR ]] && printf 'openms\t%s (prints %s)\n' "$OPENMS_TAG" "$("$DIGESTOR" --help 2>&1 | awk '$1 == "Version:" { print $2; exit }')"
        [[ -x $PYTHON ]] && printf 'python\t%s\n' "$("$PYTHON" -I -c 'import platform; print(platform.python_version())')"
        [[ -x $PYTHON ]] && printf 'pyteomics\t%s\n' "$("$PYTHON" -I -c 'from importlib.metadata import version; print(version("pyteomics"))')"
        [[ -x $PYTHON ]] && printf 'pyopenms\t%s\n' "$("$PYTHON" -I -c 'from importlib.metadata import version; print(version("pyopenms"))')"
        printf 'cpu\t%s\n' "$(awk -F': ' '/^model name/ { print $2; exit }' /proc/cpuinfo)"
        printf 'kernel\t%s\n' "$(uname -r)"
        printf 'pinned_cpu\t%s\n' "$BENCH_CPU"
        printf 'runs\t%s\n' "$BENCH_RUNS"
        printf 'warmup\t%s\n' "$BENCH_WARMUP"
        printf 'duration_ms\t%s\n' "$BENCH_DURATION_MS"
        printf 'date\t%s\n' "$(date -u +%Y-%m-%dT%H:%MZ)"
        printf 'mode\t%s\n' "$mode"
        printf 'inputs\t%s\n' "$(for input in "$@"; do basename "$input"; done | paste -sd, - | sed 's/,/, /g')"
    } > "$out"
}

# Times one workload: every command in one zebrac batch, pinned to BENCH_CPU.
#   bench_batch RESULTS WORKLOAD LABEL=COMMAND...
# Writes RESULTS/WORKLOAD.json (zebrac's) and RESULTS/WORKLOAD.labels (one label per command, in
# order). A command is one string zebrac splits itself: no shell, pipes, or redirects.
bench_batch() {
    local results=$1 workload=$2
    shift 2
    local labels=() commands=() pair
    for pair in "$@"; do
        labels+=("${pair%%=*}")
        commands+=("${pair#*=}")
    done
    printf '%s\n' "${labels[@]}" > "$results/$workload.labels"
    printf '  timing %s: %s\n' "$workload" "${labels[*]}"
    taskset -c "$BENCH_CPU" "$ZEBRAC" --quiet --json "$results/$workload.json" \
        --duration "$BENCH_DURATION_MS" --min-samples "$BENCH_RUNS" --warmup "$BENCH_WARMUP" \
        -- "${commands[@]}" || bench_fail "zebrac failed on $workload"
}
