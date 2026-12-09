#!/usr/bin/env bash
# Writes the summary across the bench suites: the tables under
# bench/cache/summary/, the figures under bench/summary/, and bench/README.md.
# Every number comes from the suites' report tables (SUITE/results/report/);
# a suite without them is left out. Nothing here checks or times anything.
#
#   bash bench/lib/summary.sh        (or: bash bench/SUITE/run.sh summary)
set -euo pipefail
export LC_ALL=C

BENCH="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
REPO="$(dirname -- "$BENCH")"
T="$BENCH/cache/summary"
FIGURES="$BENCH/summary"
OUT="$BENCH/README.md"
die() {
    printf 'summary: %s\n' "$*" >&2
    exit 1
}
trap 'printf "summary: failed at line %s\n" "$LINENO" >&2' ERR

SUITES=()
for s in digest decoy check space; do
    [[ -f "$BENCH/$s/results/report/summary.tsv" ]] && SUITES+=("$s")
done
((${#SUITES[@]} > 0)) || die "no suite has report tables; run a suite's release first"
mkdir -p -- "$T" "$FIGURES"

# The jobs of the first figure and table: suite, family, and what a reader
# calls the job. A job whose family has no timings is left out.
JOBS=$'digest\tfull\tDigest a proteome
digest\tsemi\tDigest, semi-specific
digest\tforms\tPeptidoforms with masses
decoy\treverse\tTarget-decoy database
decoy\toverlap\tTarget-decoy peptide overlap
decoy\tentrapment\tEntrapment proteins
check\tproteome\tCheck a database
space\tproteome\tBuild the search space'
# The panels of the memory figure: suite, family, panel title.
SCALING=$'digest\tscaling\tDigest
decoy\tscaling\tDecoy database
check\tscaling\tCheck
decoy\toverlap-scaling\tPeptide overlap
space\tscaling\tSearch space'

# Tables are read by their header names. H[file, name] is a column's number.
# shellcheck disable=SC2016
AWK_LIB='
function head_of(line,   n, i, f) { n = split(line, f, "\t"); for (i = 1; i <= n; i++) H[FILENAME, f[i]] = i }
function v(name) { return (FILENAME, name) in H ? $(H[FILENAME, name]) : "-" }
function times(x,   s) { if (x >= 100) return commas(x + 0.5) "x"; if (x >= 10) return sprintf("%.0fx", x); s = sprintf("%.2f", x); if (x >= 1.995) s = sprintf("%.1f", x); sub(/\.0+$/, "", s); return s "x" }
function secs(ns) { if (ns >= 1e9) return sprintf("%.2f s", ns / 1e9); if (ns >= 1e8) return sprintf("%.0f ms", ns / 1e6); return sprintf("%.1f ms", ns / 1e6) }
function commas(n,   s, r) { s = sprintf("%d", n); r = ""; while (length(s) > 3) { r = "," substr(s, length(s) - 2) r; s = substr(s, 1, length(s) - 3) } return s r }
function mib(kib) { if (kib >= 102400) return commas(kib / 1024 + 0.5) " MiB"; return sprintf("%.1f MiB", kib / 1024) }
function tier_size(t) { return t == "tiny" ? "1 MiB" : t == "xsmall" ? "10 MiB" : t == "small" ? "100 MiB" : "all" }
function source_name(s) { return s == "swissprot" ? "Swiss-Prot" : toupper(substr(s, 1, 1)) substr(s, 2) }
function pretty(c,   p, n, s, kv, name) { n = split(c, p, ":"); name = p[1]; gsub(/-/, " ", name)
    s = (p[1] == "swissprot") ? "Swiss-Prot, " tier_size(p[2]) : (p[1] ~ /^(human|mouse|yeast|ecoli)$/) ? source_name(p[1]) " proteome" : source_name(name)
    if (n > 2) { split(p[3], kv, "="); s = s ", " kv[2] " " kv[1] } return s }
FNR == 1 { head_of($0); next }
'
q() { # PROGRAM FILE..., with -v NAME=VALUE pairs anywhere
    local opts=() args=()
    while (($#)); do
        if [[ "$1" == -v ]]; then opts+=("$1" "$2"); shift 2; else args+=("$1"); shift; fi
    done
    awk -F'\t' -v OFS='\t' "${opts[@]}" "$AWK_LIB${args[0]}" "${args[@]:1}"
}
meta() { awk -F'\t' -v k="$2" '$1 == k { print $2 }' "$BENCH/$1/results/report/meta.tsv"; }
# Aligns a TSV (header, an alignment row of l and r, rows) into a Markdown table.
mdtable() {
    awk -F'\t' '
        NR == 1 { n = NF; for (i = 1; i <= NF; i++) { h[i] = $i; w[i] = length($i) } next }
        NR == 2 { for (i = 1; i <= NF; i++) a[i] = $i; next }
        { r++; for (i = 1; i <= n; i++) { c[r, i] = $i; if (length($i) > w[i]) w[i] = length($i) } }
        END {
            for (i = 1; i <= n; i++) if (w[i] < 3) w[i] = 3
            line = "|"; for (i = 1; i <= n; i++) line = line " " pad(h[i], w[i], a[i]) " |"; print line
            line = "|"; for (i = 1; i <= n; i++) line = line " " (a[i] == "r" ? dashes(w[i] - 1) ":" : dashes(w[i])) " |"; print line
            for (j = 1; j <= r; j++) { line = "|"; for (i = 1; i <= n; i++) line = line " " pad(c[j, i], w[i], a[i]) " |"; print line }
        }
        function dashes(k,   s) { s = ""; while (k-- > 0) s = s "-"; return s }
        function pad(s, k, al,   g) { g = k - length(s); while (g-- > 0) s = (al == "r") ? " " s : s " "; return s }'
}
picture() { # stem alt
    [[ -e "$FIGURES/$1-light.png" ]] || die "figure $1 was not drawn"
    cat <<EOF
<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="summary/$1-dark.png">
    <source media="(prefers-color-scheme: light)" srcset="summary/$1-light.png">
    <img src="summary/$1-light.png" alt="$2" width="100%">
  </picture>
</p>

EOF
}

# --- tables -------------------------------------------------------------------
# points.tsv: every timed input of every suite, each other tool's time and
# memory as multiples of zpx's in the same batch. Everything else reads it.
{
    printf 'suite\tfamily\tlook\tcase\tlane\tlabel\tclass\ttime\tmemory\tzpx_ns\tzpx_kib\n'
    for s in "${SUITES[@]}"; do
        R="$BENCH/$s/results/report"
        q -v suite="$s" '
            FILENAME ~ /lanes\.tsv$/ { label[v("lane")] = v("label"); class[v("lane")] = v("class"); next }
            FILENAME ~ /families\.tsv$/ { look[v("family")] = v("look"); next }
            v("failed") != "0" { next }
            { k = v("family") SUBSEP v("case"); wall[k, v("lane")] = v("wall_ns"); rss[k, v("lane")] = v("rss_kib")
              if (!(k in seen)) { seen[k] = 1; order[++n] = k } lanes[k] = lanes[k] " " v("lane") }
            END {
                for (i = 1; i <= n; i++) { k = order[i]; if (!((k, "zpx") in wall)) continue
                    split(k, p, SUBSEP); m = split(lanes[k], l, " ")
                    for (j = 1; j <= m; j++) if (l[j] != "zpx")
                        print suite, p[1], look[p[1]], p[2], l[j], label[l[j]], class[l[j]], wall[k, l[j]] / wall[k, "zpx"], rss[k, l[j]] / rss[k, "zpx"], wall[k, "zpx"], rss[k, "zpx"]
                }
            }' "$R/lanes.tsv" "$R/families.tsv" "$R/summary.tsv"
    done
} >"$T/points.tsv"

# jobs.tsv: per job, zpx's own time and memory, then the fastest tool that does
# the whole job and the fastest that does part of it, as geometric means of the
# per-input ratios.
{
    printf 'job\tsuite\tfamily\tzpx_ns\tzpx_kib\tkind\tlane\ttool\ttime\tmemory\tinputs\n'
    q -v jobs="$JOBS" '
        BEGIN { n = split(jobs, row, "\n"); for (i = 1; i <= n; i++) { split(row[i], f, "\t"); name[f[1], f[2]] = f[3]; at[f[1], f[2]] = i } }
        !((v("suite"), v("family")) in name) { next }
        { j = at[v("suite"), v("family")]; k = j SUBSEP v("lane")
          lt[k] += log(v("time")); lm[k] += log(v("memory")); cnt[k]++; label[k] = v("label"); class[k] = v("class")
          if (!((j, v("case")) in zseen)) { zseen[j, v("case")] = 1; zt[j] += log(v("zpx_ns")); zm[j] += log(v("zpx_kib")); zn[j]++ }
          if (!(k in seen)) { seen[k] = 1; lanes[j] = lanes[j] " " v("lane") } suite[j] = v("suite"); family[j] = v("family") }
        END {
            for (j = 1; j <= n; j++) { if (!(j in zn)) continue
                m = split(lanes[j], l, " "); split("equal descriptive", kinds, " ")
                for (c = 1; c <= 2; c++) { best = ""
                    for (i = 1; i <= m; i++) { k = j SUBSEP l[i]; if (class[k] != kinds[c]) continue
                        t = exp(lt[k] / cnt[k]); if (best == "" || t < bt) { best = k; bt = t } }
                    if (best != "") { split(best, b, SUBSEP)
                        print name[suite[j], family[j]], suite[j], family[j], exp(zt[j] / zn[j]), exp(zm[j] / zn[j]), kinds[c], b[2], label[best], exp(lt[best] / cnt[best]), exp(lm[best] / cnt[best]), cnt[best] }
                }
            }
        }' "$T/points.tsv"
} >"$T/jobs.tsv"

# tools.tsv: per suite and tool, the geometric mean over every timed input of
# the suite's speed, parameter, and scaling families: the iso-cost view.
{
    printf 'suite\tlane\tlabel\tclass\tlight\tdark\tshape\ttime\tmemory\tinputs\n'
    for s in "${SUITES[@]}"; do
        q -v suite="$s" '
            FILENAME ~ /lanes\.tsv$/ { light[v("lane")] = v("light"); dark[v("lane")] = v("dark"); shape[v("lane")] = v("shape"); order[v("lane")] = v("order") + 0; next }
            v("suite") != suite || v("look") !~ /^(main|param|scaling)$/ { next }
            { l = v("lane"); lt[l] += log(v("time")); lm[l] += log(v("memory")); n[l]++; label[l] = v("label"); class[l] = v("class") }
            END { for (l in n) print order[l], suite, l, label[l], class[l], light[l], dark[l], shape[l], exp(lt[l] / n[l]), exp(lm[l] / n[l]), n[l] }' \
            "$BENCH/$s/results/report/lanes.tsv" "$T/points.tsv" | sort -n | cut -f2-
    done
} >"$T/tools.tsv"

# memory.tsv: peak memory of every tool at every size of the scaling families.
{
    printf 'panel\tsuite\tlane\tlabel\tbytes\tkib\n'
    while IFS=$'\t' read -r s family title; do
        R="$BENCH/$s/results/report"
        [[ -f "$R/summary.tsv" ]] || continue
        q -v suite="$s" -v family="$family" -v title="$title" '
            FILENAME ~ /lanes\.tsv$/ { label[v("lane")] = v("label"); next }
            FILENAME ~ /cases\.tsv$/ { if (v("family") == family) bytes[v("case")] = v("bytes"); next }
            v("family") == family && v("failed") == "0" { print title, suite, v("lane"), label[v("lane")], bytes[v("case")], v("rss_kib") }' \
            "$R/lanes.tsv" "$R/cases.tsv" "$R/summary.tsv"
    done <<<"$SCALING"
} >"$T/memory.tsv"

# malformed.tsv: what each tool did with the malformed edge inputs, over every
# suite it is in.
{
    printf 'tool\tgiven\trefused\tpassed\tcrashed\n'
    for s in "${SUITES[@]}"; do
        R="$BENCH/$s/results/report"
        [[ -f "$R/edges.tsv" ]] || continue
        q 'FILENAME ~ /lanes\.tsv$/ { label[v("lane")] = v("label"); next }
           v("kind") == "malformed" && (v("lane") in label) { print label[v("lane")], v("verdict") }' "$R/lanes.tsv" "$R/edges.tsv"
    done | awk -F'\t' -v OFS='\t' '
        { given[$1]++; got[$1, $2]++ }
        END { for (t in given) print (t == "zpx" ? 0 : 1), 1 - got[t, "right"] / given[t], t, given[t], got[t, "right"] + 0, got[t, "wrong"] + 0, got[t, "crash"] + 0 }' |
        sort -t$'\t' -k1,1n -k2,2n -k3,3 | cut -f3-
} >"$T/malformed.tsv"

# losses.tsv: every timed input where another tool takes less time or holds
# less memory than zpx.
{
    printf 'suite\tfamily\tcase\ttool\tclass\ttime\tmemory\n'
    q 'v("time") < 1 || v("memory") < 1 { print v("suite"), v("family"), v("case"), v("label"), v("class"), v("time"), v("memory") }' "$T/points.tsv"
} >"$T/losses.tsv"

(cd -- "$REPO" && tools/venv/bin/python -I -B bench/lib/summary.py "$T" "$FIGURES") >/dev/null || die "the figures were not drawn"

# --- the page -----------------------------------------------------------------
inputs_checked="$(for s in "${SUITES[@]}"; do awk 'NR > 1' "$BENCH/$s/results/report/checks.tsv"; done | wc -l)"
losses="$(($(wc -l <"$T/losses.tsv") - 1))"
timed="$(($(awk -F'\t' 'NR > 1 && $3 != "screen"' "$T/points.tsv" | wc -l)))"
{
    cat <<'EOF'
<!-- markdownlint-disable MD013 MD033 MD041 -->

# Benchmarks

How zpx compares with the tools that do the same jobs in other proteomics software, at a glance. Each suite report below holds the detail: every input and size, the edge cases, scaling, and the commands. This page is written by `bench/lib/summary.sh` from the suites' stored results.

EOF
    picture 01-jobs "Each job: the fastest tool that does the whole job and the fastest that does part of it, as multiples of zpx's wall time and peak memory, with every input shown"
    {
        printf 'Job\tzpx time\tzpx memory\tWhole-job tool\tIts time\tIts memory\tPartial tool\tIts time\tIts memory\n'
        printf 'l\tr\tr\tl\tr\tr\tl\tr\tr\n'
        q '{ j = v("job"); if (!(j in seen)) { seen[j] = 1; order[++n] = j; zt[j] = secs(v("zpx_ns")); zm[j] = mib(v("zpx_kib")) }
             k = j SUBSEP v("kind"); tool[k] = v("tool"); t[k] = times(v("time")); m[k] = times(v("memory")) }
           END { for (i = 1; i <= n; i++) { j = order[i]; e = j SUBSEP "equal"; d = j SUBSEP "descriptive"
                 print j, zt[j], zm[j], (e in tool ? tool[e] : "-"), (e in tool ? t[e] : "-"), (e in tool ? m[e] : "-"), (d in tool ? tool[d] : "-"), (d in tool ? t[d] : "-"), (d in tool ? m[d] : "-") } }' "$T/jobs.tsv"
    } | mdtable
    cat <<'EOF'

- A *whole-job* tool writes what zpx writes, and its output passed the check against zpx's. A *partial* tool does part of the job, or writes another format; it is shown and never ranked with the others.
- zpx's own time and memory first, then each tool's as a multiple of zpx's, every tool on one CPU: geometric means over every timed input of the job. A suite report gives each input on its own, so its figures can differ from these.
- In the figure, a faint mark is one input and the large mark the mean, so an input where a tool does better than its mean stays visible.

## How the numbers are taken

Every tool's output is compared with zpx's on the facts they share before any timing, and every row that differs must have a named cause; a tool is timed only where it passed. Each case runs every tool in one batch, on one CPU each, under a memory cap, so all of them see the same machine load. Read the ratios: absolute times move with the machine. zebrac starts each command without a shell, and a tool that only writes files writes them to scratch.

## Time against memory

EOF
    picture 02-isocost "Every tool of every suite on one plane: wall time and peak memory as multiples of zpx's, with each tool's spread over its inputs and curves of equal cost"
    {
        printf 'Suite\tTool\tDoes\tInputs\tTime\tMemory\n'
        printf 'l\tl\tl\tr\tr\tr\n'
        q '{ print v("suite"), v("label"), (v("class") == "equal" ? "the whole job" : "part of it"), v("inputs"), times(v("time")), times(v("memory")) }' "$T/tools.tsv"
    } | mdtable
    cat <<'EOF'

Each large mark is one tool in one suite, at the geometric mean of its time and memory ratios to zpx over every timed input of that suite: the reference proteomes, the parameter sweeps, and the size tiers. The faint marks are those inputs one by one, the whiskers the 95% interval of the mean, and the ellipse the region where about half the inputs fall, drawn for a tool with four inputs or more. The dashed curves join points of equal cost, C = (time + memory) / 2 in multiples of zpx's; they are a reading aid, not a verdict, and the numbers rank the tools by it. The tinted corner is where a tool would be both faster and smaller than zpx.

## Memory as the database grows

EOF
    picture 03-memory "Peak memory against database size per job: zpx beside every other tool, from 1 MiB to all of Swiss-Prot"
    {
        printf 'Job\tTool\tSmallest\tIts memory\tLargest\tIts memory\n'
        printf 'l\tl\tr\tr\tr\tr\n'
        q '{ k = v("panel") SUBSEP v("label"); b = v("bytes") + 0
             if (!(k in lo) || b < lo[k]) { lo[k] = b; lom[k] = v("kib") } if (!(k in hi) || b > hi[k]) { hi[k] = b; him[k] = v("kib") }
             if (!(k in seen)) { seen[k] = 1; order[++n] = k } }
           END { for (i = 1; i <= n; i++) { k = order[i]; split(k, p, SUBSEP)
                 print p[1], p[2], sprintf("%.0f MiB", lo[k] / 1048576), mib(lom[k]), sprintf("%.0f MiB", hi[k] / 1048576), mib(him[k]) } }' "$T/memory.tsv"
    } | mdtable
    cat <<'EOF'

Swiss-Prot in nested tiers, each holding the one below it. A level line is a tool whose memory does not depend on the size of the database. zpx streams, and where a job's answer spans the whole database it sorts on scratch disk in memory set by constants.

## Malformed input

EOF
    picture 04-malformed "Of the malformed FASTA inputs each tool was given, the share it refused, passed on with exit status 0, or crashed on"
    {
        printf 'Tool\tGiven\tRefused\tPassed on, exit 0\tCrashed\n'
        printf 'l\tr\tr\tr\tr\n'
        awk 'NR > 1' "$T/malformed.tsv"
    } | mdtable
    cat <<'EOF'

Small files a FASTA reader must refuse: text before the first header, an empty identifier, a control byte, a byte that is not a letter in a sequence. A tool counts on every suite it is in. A tool that passes such a file on with exit status 0 leaves a script no way to tell; zpx stops with the line and column.

## Where zpx is not fastest or smallest

EOF
    if ((losses == 0)); then
        printf 'Nowhere, on these inputs: on each of the %s timed comparisons, the other tool takes longer and peaks higher than zpx. That is a statement about these suites, on one CPU; a tool built for many cores may do better with them, and none of the suites times one.\n' "$(awk -v n="$timed" 'BEGIN { printf "%d", n }')"
    else
        q '{ printf "- **%s, %s:** %s%s takes %s of zpx'"'"'s time, with %s of its memory.\n", v("suite"), pretty(v("case")), v("tool"), (v("class") == "equal" ? "" : " (partial)"), times(v("time")), times(v("memory")) }' "$T/losses.tsv"
    fi
    cat <<'EOF'

## Agreement

EOF
    printf 'Before any timing, %s comparisons of a tool'"'"'s output with zpx'"'"'s were made across the suites, the screening runs included, and all passed. Rows that differ by a declared cause, which a check accepts, summed over those comparisons, so a suite report, which leaves out its screening, can show fewer:\n\n' "$inputs_checked"
    {
        printf 'Suite\tTool\tCause\tRows\n'
        printf 'l\tl\tl\tr\n'
        for s in "${SUITES[@]}"; do
            R="$BENCH/$s/results/report"
            [[ -f "$R/causes.tsv" ]] || continue
            q -v suite="$s" 'FILENAME ~ /lanes\.tsv$/ { label[v("lane")] = v("label"); next }
                { k = label[v("lane")] SUBSEP v("cause"); rows[k] += v("rows"); if (!(k in seen)) { seen[k] = 1; order[++n] = k } }
                END { for (i = 1; i <= n; i++) { split(order[i], p, SUBSEP); print suite, p[1], "`" p[2] "`", commas(rows[order[i]]) } }' "$R/lanes.tsv" "$R/causes.tsv"
        done
    } | mdtable
    cat <<'EOF'

Each suite report says what its causes mean and which inputs they come from.

## Suite reports

EOF
    for s in "${SUITES[@]}"; do
        printf -- '- [%s](%s/README.md): %s; zpx %s at `%s`, %s.\n' "$s" "$s" "$(meta "$s" title)" "$(meta "$s" zpx_version)" "$(meta "$s" zpx_revision)" "$(meta "$s" date)"
    done
    cat <<'EOF'

`zpx mods` and `zpx rules` have no suite yet.

## Levels

- **Routine** (the default): the families run on every version or feature, a few minutes a suite.
- **Heavy** (`BENCH_LEVEL=heavy`): the search-space suite adds the spaces of whole Swiss-Prot and of semi-specific digestion, where a peer needs tens of GiB, and of HLA class II lengths without an enzyme. The other suites have no heavy families and run whole Swiss-Prot at the routine level.

## Limits

- One CPU per tool in every comparison. zpx is single-threaded; a tool built for many cores may do better with them.
- The reference proteomes are human and mouse, and the size tiers are cut from Swiss-Prot; other databases may behave differently.
- A partial tool's time is not comparable with a whole-job tool's, since it does less.
- Absolute times are one machine's, under whatever else it was running; the ratios within a batch are what compares.

## Reproduce

```bash
tools/install.sh all                 # the peers and the Python packages
bench/lib/corpus/make.sh all         # the real inputs, pinned by size and SHA-256
bench/lib/shapes/make.sh all         # the synthetic shapes
bash bench/check/run.sh release      # one suite: checks, timing, its README; repeat for decoy, digest, space
bash bench/check/run.sh summary      # this page and its figures, from every suite's stored results
```

Each `run.sh` takes a mode: `list` lists the cases; `init` checks the tools, inputs, and machine; `check` compares every tool's output; `release` checks, times what is not timed yet, and writes the report; `report` writes it from stored results; `ab REV` times zpx at another commit; `summary` writes this page; `help` lists them. Checks and timings are kept under `bench/SUITE/results/` (ignored by git) and reused until a tool, zpx, the input, or the checking code changes. `CASES=REGEX` keeps some cases, `ZPX=PATH` times another build, and `BENCH_RUNS=N` makes a smoke run that the report names as such.
EOF
} >"$OUT.part"
mv -- "$OUT.part" "$OUT"
printf 'summary: wrote %s and %s figures\n' "$OUT" "$(find "$FIGURES" -name '*-light.png' | wc -l)"
