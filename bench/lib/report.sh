#!/usr/bin/env bash
# Writes a suite's README.md from its report tables (results/report/) and its
# figures (results/figures/). Every number in the text comes from the tables;
# a section appears when its tables exist, and a figure it names must exist.
#
#   bash bench/lib/report.sh SUITE_DIR
set -euo pipefail
export LC_ALL=C

S="${1:?usage: report.sh SUITE_DIR}"
R="$S/results/report"
F="$S/results/figures"
OUT="$S/README.md"
die() {
    printf 'report: %s\n' "$*" >&2
    exit 1
}
trap 'printf "report: failed at line %s\n" "$LINENO" >&2' ERR
for t in meta lanes cases checks; do [[ -f "$R/$t.tsv" ]] || die "$R/$t.tsv is missing"; done

# One awk program per question, each reading tables by their header names.
# Screening families (screen, screen-*) hold every candidate; the rest of the
# page compares the lanes that appear outside them.
# shellcheck disable=SC2016
AWK_LIB='
function head_of(line,   n, i, f) { n = split(line, f, "\t"); for (i = 1; i <= n; i++) H[FILENAME, f[i]] = i }
function v(name) { return (FILENAME, name) in H ? $(H[FILENAME, name]) : "-" }
function times(x,   s) { if (x >= 100) return commas(x + 0.5) "x"; if (x >= 10) return sprintf("%.0fx", x); s = sprintf("%.1f", x); sub(/\.0$/, "", s); return s "x" }
function secs(ns) { if (ns >= 1e9) return sprintf("%.2f s", ns / 1e9); if (ns >= 1e8) return sprintf("%.0f ms", ns / 1e6); return sprintf("%.1f ms", ns / 1e6) }
function commas(n,   s, r) { s = sprintf("%d", n); r = ""; while (length(s) > 3) { r = "," substr(s, length(s) - 2) r; s = substr(s, 1, length(s) - 3) } return s r }
function size(bytes) { return sprintf("%.0f MiB", bytes / 1048576) }
function source_name(s) { return s == "swissprot" ? "Swiss-Prot" : toupper(substr(s, 1, 1)) substr(s, 2) }
function tier_size(t) { return t == "tiny" ? "1 MiB" : t == "xsmall" ? "10 MiB" : t == "small" ? "100 MiB" : "all" }
function pretty(c,   p, n, s, kv, name) { n = split(c, p, ":"); name = p[1]; gsub(/-/, " ", name)
    s = (p[1] == "swissprot") ? "Swiss-Prot, " tier_size(p[2]) : (p[1] ~ /^(human|mouse|yeast|ecoli)$/) ? source_name(p[1]) " proteome" : source_name(name) (p[2] == "whole" ? "" : ", " tier_size(p[2]))
    if (n > 2) { split(p[3], kv, "="); s = s ", " kv[2] " " kv[1] } return s }
function param_of(c,   p, kv) { split(c, p, ":"); split(p[3], kv, "="); return kv[2] + 0 }
function mib(kib) { if (kib >= 102400) return commas(kib / 1024 + 0.5) " MiB"; return sprintf("%.1f MiB", kib / 1024) }
function screen(f) { return f ~ /^screen/ }
FNR == 1 { pass++; head_of($0); split($0, COLNAME, "\t"); next }
'
q() { # PROGRAM FILE..., with -v NAME=VALUE pairs anywhere
    local opts=() args=()
    while (($#)); do
        if [[ "$1" == -v ]]; then opts+=("$1" "$2"); shift 2; else args+=("$1"); shift; fi
    done
    awk -F'\t' -v OFS='\t' "${opts[@]}" "$AWK_LIB${args[0]}" "${args[@]:1}"
}
meta() { awk -F'\t' -v k="$1" '$1 == k { print $2 }' "$R/meta.tsv"; }
word() { [[ -f "$R/words.tsv" ]] && awk -F'\t' -v k="$1" '$1 == k { print $2 }' "$R/words.tsv"; }
has() { [[ -f "$R/$1.tsv" ]]; }
# The families of a look, in declaration order, that have timings.
families_of() { # look
    has summary || return 0
    q -v look="$1" 'pass == 1 { t[v("family")] = 1; next } v("look") == look && (v("family") in t) { print v("family") }' "$R/summary.tsv" "$R/families.tsv"
}
fam() { q -v f="$1" -v k="$2" 'v("family") == f { print v(k) }' "$R/families.tsv"; } # family field
anchor() { tr 'A-Z ' 'a-z-' <<<"$1" | tr -cd 'a-z0-9-'; }
has_family() { has summary && awk -F'\t' -v f="$1" '$1 == f { found = 1 } END { exit !found }' "$R/summary.tsv"; }
label() { awk -F'\t' -v l="$1" 'NR > 1 && $1 == l { print $2; found = 1 } END { if (!found) exit 1 }' "$R/lanes.tsv" || die "lane $1 has no lanes.tsv row"; }
lead() { printf '> <sub>%s</sub>\n\n' "$*"; }
callout() { printf '> [!%s]\n> %s\n\n' "$1" "$2"; }
figure() { # stem "alt text"
    local stem="$1" alt="$2"
    [[ -f "$F/$stem-light.png" && -f "$F/$stem-dark.png" ]] || die "figure $stem is missing from $F"
    printf '<picture>\n  <source media="(prefers-color-scheme: dark)" srcset="results/figures/%s-dark.png">\n  <source media="(prefers-color-scheme: light)" srcset="results/figures/%s-light.png">\n  <img src="results/figures/%s-light.png" alt="%s" width="100%%">\n</picture>\n\n' \
        "$stem" "$stem" "$stem" "$alt"
}

# Every lane named in summary.tsv or checks.tsv must have its row in lanes.tsv.
check_names() {
    local lane
    for lane in $( { has summary && cut -f3 "$R/summary.tsv" | tail -n +2; cut -f3 "$R/checks.tsv" | tail -n +2; } | sort -u); do
        label "$lane" >/dev/null
    done
}

# Lane ids to labels in text that awk wrote with ids.
sed_labels() {
    local args=() lane lab
    while IFS=$'\t' read -r lane lab; do args+=(-e "s/\\b$lane\\b/$lab/g"); done < <(tail -n +2 "$R/lanes.tsv" | cut -f1,2)
    sed "${args[@]}"
}

# The lanes the page compares (outside screening), in legend order.
compared_lanes() {
    q 'pass == 1 { if (!screen(v("family"))) on[v("lane")] = 1; next } v("lane") in on { print v("lane") }' "$R/checks.tsv" "$R/lanes.tsv"
}

# Ratio rows: family case lane time-ratio memory-ratio, from one batch each,
# for the ranked tools: a descriptive tool is shown, never ranked.
ratios() {
    q 'pass == 1 { if (v("class") == "descriptive") skip[v("lane")]; next }
       pass == 2 { if (v("lane") == "zpx") { zt[v("family"), v("case")] = v("wall_ns"); zm[v("family"), v("case")] = v("rss_kib") }; next }
       v("lane") != "zpx" && !(v("lane") in skip) { k = v("family") SUBSEP v("case"); if (k in zt) print v("family"), v("case"), v("lane"), v("wall_ns") / zt[k], v("rss_kib") / zm[k] }' \
        "$R/lanes.tsv" "$R/summary.tsv" "$R/summary.tsv"
}

head_section() {
    local others candidates
    others="$(compared_lanes | grep -vxc zpx || true)"
    candidates="$(cut -f1 "$R/lanes.tsv" | tail -n +2 | grep -vxc zpx || true)"
    printf '<!-- markdownlint-disable MD013 MD033 MD041 -->\n\n# %s\n' "$(meta title)"
    lead "\`zpx $(word noun)\` against other tools that $(word peers): $others of $candidates candidates, kept after a screening run. A tool is timed only where its output passes the check: $(meta truth). Time and memory come from the same run, on one CPU."
    printf -- '- `zpx`: *%s, source at %s%s*\n' "$(meta zpx_version)" "$(meta zpx_revision)" "$([[ "$(meta zpx_modified)" == yes ]] && printf ' with uncommitted changes')"
    printf -- '- `machine`: *%s, Linux %s; one CPU per run*\n' "$(meta cpu_model)" "$(meta kernel)"
    printf -- '- `runner`: *zebrac %s with zexec*\n' "$(meta zebrac_version)"
    local level_text="routine: every family runs on every version; the suite has no heavy families"
    [[ "$(word has_heavy)" != yes ]] || level_text="routine: the families run on every version; the large inputs run with BENCH_LEVEL=heavy"
    [[ "$(meta level)" != heavy ]] || level_text="heavy: every family, the large inputs included"
    printf -- '- `level`: *%s*\n' "$level_text"
    printf -- '- `data`:\n'
    q 'pass == 1 && screen(v("family")) { next } pass == 2 && !screen(v("family")) { next }
       { g = v("group"); s = v("source"); if (!(g in seen)) { seen[g]; groups[++ng] = g }
         if (!((g, s) in has)) { has[g, s]; src[g, ++ns[g]] = s; lab[s] = v("label") }
         b = v("bytes") + 0; if (!((s, b) in sz)) { sz[s, b]; sizes[s] = sizes[s] " " b }
         if (b > big[s]) { big[s] = b; rec[s] = v("records") } }
       END { for (i = 1; i <= ng; i++) { g = groups[i]; printf "  - **%s**\n", g
               for (j = 1; j <= ns[g]; j++) { s = src[g, j]; n = split(sizes[s], bs, " ")
                 for (x = 1; x <= n; x++) for (y = x + 1; y <= n; y++) if (bs[y] + 0 < bs[x] + 0) { t = bs[x]; bs[x] = bs[y]; bs[y] = t }
                 if (n == 1) span = commas(rec[s]) " proteins, " size(bs[1])
                 else { span = "nested tiers of "; for (x = 1; x <= n; x++) span = span (x > 1 ? (x == n ? " and " : ", ") : "") size(bs[x]); span = span ", " commas(rec[s]) " proteins in all" }
                 printf "    - `%s`: *%s; %s*\n", s, lab[s], span } } }' "$R/cases.tsv" "$R/cases.tsv"
    printf -- '- `date`: *%s*\n\n' "$(meta date)"
}

findings() {
    printf '## Findings\n\n'
    q 'pass == 1 { if (!screen(v("family"))) on[v("lane")] = 1; next }
       !(v("lane") in on) { next }
       v("status") == "pass" { p++ } v("status") != "pass" { f++ } { n++ }
       END { if (f) printf "- **Right answers:** %d of %d checks pass; %d do not ([Right answers](#right-answers)).\n", p, n, f
             else printf "- **Right answers:** every compared tool writes the %s zpx writes under the matching settings, on all %d checks ([Right answers](#right-answers)).\n", output, n }' \
        -v output="$(word output)" "$R/checks.tsv" "$R/checks.tsv"
    local mains f
    mains="$(families_of main | paste -sd' ' -)"
    if [[ -n "$mains" ]]; then
        # The fastest other tool on the first main family, by its geometric
        # mean over that family's inputs; memory multiples over every main family.
        local first="${mains%% *}" fast fast_t closest lo hi
        read -r fast fast_t < <(ratios | awk -F'\t' -v m="$first" '$1 == m { t[$3] += log($4); n[$3]++ }
            END { for (l in t) printf "%s\t%f\n", l, exp(t[l] / n[l]) }' | sort -t $'\t' -k2,2g | head -1)
        read -r closest lo hi < <(ratios | awk -F'\t' -v m=" $mains " 'index(m, " " $1 " ") { if (!c || $4 < c) c = $4; if (!lo || $5 < lo) lo = $5; if ($5 > hi) hi = $5 }
            END { print c, lo, hi }')
        q -v f="$first" -v fast="$(label "$fast")" -v ft="$fast_t" -v closest="$closest" -v lo="$lo" -v hi="$hi" -v verb="$(word verb)" -v whole="$(word whole)" \
            -v many="$(wc -w <<<"$mains")" -v method="$(word method)" -v anchor="$(anchor "$(fam "$first" heading)")" -v heading="$(fam "$first" heading)" \
            'v("family") == f && v("lane") == "zpx" { c = v("case"); sub(/:.*/, "", c); w[++n] = "the " c " proteome in " secs(v("wall_ns")); r = v("rss_kib") }
             END { printf "- **Speed:** zpx %s %s, %s. The fastest other tool, %s, takes %s as long ([%s](#%s))", verb, w[1] (n > 1 ? " and " w[2] : ""), whole, fast, times(ft), heading, anchor
                   if (many > 1) printf "; over every %s, the closest any other tool comes is %s", method, times(closest)
                   print "."
                   printf "- **Memory:** zpx peaks at %s; the other tools peak at %s to %s as much.\n", mib(r), times(lo), times(hi) }' "$R/summary.tsv"
    fi
    for f in $(families_of param); do
        # zpx's rows at each end, from the last check of that input, as the section states them.
        q -v f="$f" -v heading="$(fam "$f" heading)" -v anchor="$(anchor "$(fam "$f" heading)")" -v output="$(word output)" \
           'pass == 1 { if (v("family") == f && v("lane") != "zpx") rows[param_of(v("case"))] = v("zpx_rows") + 0; next }
           v("family") != f { next } { m = param_of(v("case")); l = v("lane")
             if (!(l in lo) || m < lo[l]) { lo[l] = m; t0[l] = v("wall_ns"); r0[l] = v("rss_kib") }
             if (!(l in hi) || m > hi[l]) { hi[l] = m; t1[l] = v("wall_ns"); r1[l] = v("rss_kib") } }
           END { printf "- **%s:** from %d to %d, zpx'"'"'s time grows %s%s, and its memory %s", heading, lo["zpx"], hi["zpx"], times(t1["zpx"] / t0["zpx"]),
                   (rows[lo["zpx"]] > 0 ? " for " times(rows[hi["zpx"]] / rows[lo["zpx"]]) " as many " output : ""),
                   (mib(r0["zpx"]) == mib(r1["zpx"]) ? "stays at " mib(r0["zpx"]) : "goes from " mib(r0["zpx"]) " to " mib(r1["zpx"]))
                 for (l in lo) if (l != "zpx" && r1[l] > 1.5 * r0[l]) { g = g sep l " " times(r1[l] / r0[l]); sep = ", " }
                 printf "%s ([%s](#%s)).\n", g == "" ? "" : "; memory grows for " g, heading, anchor }' "$R/checks.tsv" "$R/summary.tsv" | sed_labels
    done
    for f in $(families_of scaling); do
        q -v f="$f" -v heading="$(fam "$f" heading)" -v anchor="$(anchor "$(fam "$f" heading)")" \
           'pass == 1 { if (v("family") == f) { bytes_of[v("case")] = v("bytes") + 0; src = source_name(v("source")) } next }
           v("family") == f { l = v("lane"); b = bytes_of[v("case")]; if (!(l in lo) || b < lo[l]) { lo[l] = b; rl[l] = v("rss_kib") } if (b > hi[l]) { hi[l] = b; rh[l] = v("rss_kib") } if (l == "zpx") { if (v("rss_kib") > zmax) zmax = v("rss_kib"); if (!zmin || v("rss_kib") < zmin) zmin = v("rss_kib") } }
           END { printf "- **%s:** from %s to %s of %s, zpx peaks at %s", heading, size(lo["zpx"]), size(hi["zpx"]), src, (mib(zmin) == mib(zmax) ? mib(zmin) " at every size" : mib(zmin) " to " mib(zmax))
                 for (l in lo) if (l != "zpx" && rh[l] > 2 * rl[l]) printf "; %s grows from %s to %s", l, mib(rl[l]), mib(rh[l])
                 printf " ([%s](#%s)).\n", heading, anchor }' "$R/cases.tsv" "$R/summary.tsv" | sed_labels
    done
    for f in $(families_of table); do
        ratios | q -v f="$f" -v heading="$(fam "$f" heading)" -v anchor="$(anchor "$(fam "$f" heading)")" \
           'pass == 1 { lab[v("lane")] = v("label"); next }
            pass == 2 { if (v("family") == f && v("lane") == "zpx" && !n++) { c = v("case"); t = v("wall_ns"); r = v("rss_kib") }
                        if (v("family") == f && v("lane") != "zpx") { dl[v("lane"), v("case")] = v("wall_ns") } next }
            FNR == 1 && pass == 3 { next }
            { split($0, x, "\t") } x[1] == f && x[2] == c && (best == "" || x[4] < bt) { best = x[3]; bt = x[4] }
            END { if (!n) exit
                  for (k in dl) { split(k, kk, SUBSEP); if (kk[2] == c && d == "") { d = kk[1]; dt = dl[k] } }
                  printf "- **%s:** zpx takes %s and %s on the %s", heading, secs(t), mib(r), pretty(c)
                  if (best != "") printf "; the fastest other tool, %s, takes %s as long", lab[best], times(bt)
                  else if (d != "") printf "; %s, descriptive, takes %s as long", lab[d], times(dt / t)
                  else printf "; no other tool is timed there"
                  printf " ([%s](#%s)).\n", heading, anchor }' "$R/lanes.tsv" "$R/summary.tsv" <(printf 'family\tcase\tlane\ttime\tmemory\n'; cat)
    done
    if has edges; then
        q 'pass == 1 { lab[v("lane")] = v("label"); next }
           v("lane") == "zpx" { zn++; if (v("verdict") == "right") zr++; next }
           v("verdict") == "wrong" { w[v("lane")]++ } v("verdict") == "crash" { c[v("lane")]++ }
           END { printf "- **Malformed input:** zpx is right on %d of %d edge inputs.", zr, zn
                 PROCINFO["sorted_in"] = "@val_num_desc"
                 sep = " Other tools accept malformed inputs and exit 0: "; for (l in w) { printf "%s%s %d", sep, lab[l], w[l]; sep = ", " }
                 sep = (sep == ", " ? ". " : " "); for (l in c) { printf "%s%s crashes on %d", sep, lab[l], c[l]; sep = ", " }
                 print "." }' "$R/lanes.tsv" "$R/edges.tsv"
    fi
    if has summary; then
        local below
        below="$(ratios | q 'pass == 1 { lab[v("lane")] = v("label"); next } pass == 2 { head[v("family")] = v("heading"); next }
            FNR == 1 && pass == 3 { next }
            { split($0, r, "\t") } !screen(r[1]) && (r[4] < 1 || r[5] < 1) { printf "%s on %s (%s), %s the time and %s the memory; ", lab[r[3]], pretty(r[2]), head[r[1]], times(r[4]), times(r[5]) }' \
            "$R/lanes.tsv" "$R/families.tsv" <(printf 'family\tcase\tlane\ttime\tmemory\n'; cat))"
        if [[ -z "$below" ]]; then
            printf -- '- **Where zpx is not fastest or smallest:** nowhere. On every timed input, every other tool takes longer and peaks higher.\n'
        else
            printf -- '- **Where zpx is not fastest or smallest:** %s\n' "${below%; }"
        fi
    fi
    printf '\n'
}

screening() {
    has_family screen || return 0
    local tier
    tier="$(q '$1 == "screen" && !n++ { print v("tier") }' "$R/cases.tsv")"
    printf '## Screening\n'
    lead "Every candidate on one small input before the comparison proper: $(q '$1 == "screen" && !n++ { print tier_size(v("tier")) " of " source_name(v("source")) }' "$R/cases.tsv"). The rest of the page keeps the tools close enough to be worth timing on large inputs. Screening is timed again only when a candidate changes, so zpx's row may come from an earlier zpx build than the rest of the page."
    figure screening "Each candidate's time and memory as multiples of zpx's"
    printf '| Tool | Time | Memory | Kept |\n| --- | ---: | ---: | --- |\n'
    q -v tier="$tier" 'pass == 1 { if (v("tier") == tier && screen(v("family"))) keep[v("family"), v("case")] = 1; next }
       pass == 2 { lab[v("lane")] = v("label"); next }
       pass == 3 { if (!screen(v("family"))) on[v("lane")] = 1; next }
       (v("family") SUBSEP v("case")) in keep { if (v("lane") == "zpx") { zt[v("family")] = v("wall_ns"); zm[v("family")] = v("rss_kib") } row[++n] = v("family") "\t" v("lane") "\t" v("wall_ns") "\t" v("rss_kib") }
       END { for (i = 1; i <= n; i++) { split(row[i], r, "\t"); if (r[2] == "zpx" && r[1] != "screen") continue
             t = r[2] == "zpx" ? secs(r[3]) : times(r[3] / zt[r[1]]); m = r[2] == "zpx" ? mib(r[4]) : times(r[4] / zm[r[1]])
             x[sprintf("%012.3f %d", r[3] / zt[r[1]], i)] = sprintf("| %s | %s | %s | %s |", lab[r[2]], t, m, (r[2] == "zpx" || r[2] in on ? "yes" : "**no**")) }
             PROCINFO["sorted_in"] = "@ind_str_asc"; for (k in x) print x[k] }' \
        "$R/cases.tsv" "$R/lanes.tsv" "$R/checks.tsv" "$R/summary.tsv"
    printf '\nzpx'"'"'s row is its own time and peak memory; every other row is a multiple of it, from the same batch. '
    q 'screen(v("family")) { n++; if (v("status") == "pass") p++ }
       END { if (p == n) printf "Every candidate'"'"'s %s were checked against zpx'"'"'s on this input first, and all %d match.\n\n", output, n
             else printf "%d of %d candidates'"'"' %s match zpx'"'"'s on this input.\n\n", p, n, output }' -v output="$(word output)" "$R/checks.tsv"
    local note
    note="$(word screening_note)"
    [[ -z "$note" ]] || callout NOTE "$note"
}

compared() {
    printf '## Compared tools\n'
    lead "$(word compared_lead)"
    printf -- '- `zpx %s` **(subject)**; *%s*\n' "$(meta zpx_version)" "$(word subject)"
    q -v flag="$(word profile_flag)" 'pass == 1 { l = v("lane"); p = v("profile"); if (!screen(v("family")) && !((l, p) in seen)) { seen[l, p]; x = "zpx " flag p; prof[l] = (l in prof) ? prof[l] "`, `" x : x } next }
       v("lane") != "zpx" && (v("lane") in prof) { printf "- `%s %s` **(%s)**; *compared with `%s`*%s\n", v("label"), v("version"),
           (v("class") == "descriptive" ? "descriptive" : "same output"), prof[v("lane")], (v("note") == "-" ? "" : "; *" v("note") "*") }' \
        "$R/checks.tsv" "$R/lanes.tsv"
    printf '\n'
    q 'pass == 1 { if (!screen(v("family"))) on[v("lane")] = 1; next } v("lane") in on && v("class") == "descriptive" { found = 1 } END { exit !found }' "$R/checks.tsv" "$R/lanes.tsv" &&
        callout IMPORTANT "A *descriptive* tool does the job its own way, as its note says: it writes another format that is turned into the same rows, or it does less of the work. Its time is shown, with hollow marks in the figures, and never ranked."
    return 0
}

right_answers() {
    printf '## Right answers\n'
    lead "$(word right_lead) The edge inputs are small files where FASTA readers disagree: each cell is what the tool did, its tint whether that was right."
    q 'pass == 1 { if (!screen(v("family"))) on[v("lane")] = 1; next }
       !(v("lane") in on) { next }
       { n++; if (v("status") == "pass") p++; if (v("zpx_rows") + 0 > big) big = v("zpx_rows") + 0 }
       END { if (p == n) printf "Every compared tool wrote zpx'"'"'s %s on all %d checks, up to %s rows on the largest input.\n\n", output, n, commas(big)
             else printf "%d of %d checks pass; the table below lists the rest, which are not timed.\n\n", p, n }' -v output="$(word output)" "$R/checks.tsv" "$R/checks.tsv"
    q 'pass == 1 { lab[v("lane")] = v("label"); next } v("status") != "pass" { if (!h++) print "| Tool | Input | Rows that differ | Note |\n| --- | --- | ---: | --- |"
         printf "| %s | %s | %s | %s |\n", lab[v("lane")], pretty(v("case")), commas(v("differing")), v("note") } END { if (h) print "" }' "$R/lanes.tsv" "$R/checks.tsv"
    if has causes; then
        q 'pass == 1 { lab[v("lane")] = v("label"); next } pass == 2 { head[v("family")] = v("heading"); next } screen(v("family")) { next }
             { if (!h++) print "Rows that differ by a declared cause, which the check accepts, summed over each section'"'"'s inputs:\n\n| Tool | Section | Cause | Rows |\n| --- | --- | --- | ---: |"
               printf "| %s | %s | `%s` | %s |\n", lab[v("lane")], head[v("family")], v("cause"), commas(v("rows")) } END { if (h) print "" }' "$R/lanes.tsv" "$R/families.tsv" "$R/causes.tsv"
    fi
    if has edges; then
        local caution
        caution="$(q 'function list(set,   i, n, k, out) { for (i = 1; i <= nl; i++) if (order[i] in set) k[++n] = lab[order[i]]
                for (i = 1; i <= n; i++) out = out (i > 1 ? (i == n ? " and " : ", ") : "") k[i]; return out }
            pass == 1 { lab[v("lane")] = v("label"); order[++nl] = v("lane"); next } v("verdict") == "wrong" { w[v("lane")] = 1; nw++ } v("verdict") == "crash" { c[v("lane")] = 1; nc++ }
            END { if (nw) printf "On the edge inputs below, %s accept%s malformed FASTA and exit%s 0, so a pipeline cannot tell its output came from a broken file.", list(w), (length(w) == 1 ? "s" : ""), (length(w) == 1 ? "s" : "")
                  if (nc) printf " %s crash%s on some inputs.", list(c), (length(c) == 1 ? "es" : "") }' "$R/lanes.tsv" "$R/edges.tsv")"
        [[ -z "$caution" ]] || callout CAUTION "$caution"
        figure edges "What each tool does on small edge-case inputs"
        printf '| Tool | Right | Refused valid | Passed malformed | Crashed | Tool'"'"'s choice |\n| --- | ---: | ---: | ---: | ---: | ---: |\n'
        q 'pass == 1 { lab[v("lane")] = v("label"); order[++n] = v("lane"); next } { c[v("lane"), v("verdict")]++ }
           END { for (i = 1; i <= n; i++) { l = order[i]; if (!((l, "right") in c) && !((l, "wrong") in c)) continue
                 printf "| %s | %d | %d | %d | %d | %d |\n", lab[l], c[l, "right"], c[l, "refused"], c[l, "wrong"], c[l, "crash"], c[l, "policy"] } }' \
            "$R/lanes.tsv" "$R/edges.tsv"
        printf '\n'
        callout NOTE 'A cell is `accept` or `reject` (the exit status), `wrong: accept` (a malformed input passed with exit 0), or `crash (signal N)`. The last rows have no single right answer: FASTA leaves them to the tool, and zpx'"'"'s choice is shown beside the others'"'"'.'
    fi
    printf '<details><summary>Every check</summary>\n\nEach tool is compared with zpx under the settings that match its own, so the row counts differ between tools.\n\n| Tool | Input | Compared with | Rows | Differing | Check |\n| --- | --- | --- | ---: | ---: | --- |\n'
    q -v flag="$(word profile_flag)" 'pass == 1 { lab[v("lane")] = v("label"); next }
       pass == 2 { look[v("family")] = v("look"); short[v("family")] = v("short"); next }
       !screen(v("family")) { f = v("family"); printf "| %s | %s | `%s` | %s | %s | %s |\n", lab[v("lane")], pretty(v("case")) (look[f] == "table" || length(look) > 0 && look[f] == "main" && nmain > 1 ? ", " short[f] : ""), "zpx " flag v("profile"), commas(v("lane_rows")), commas(v("differing")), v("status") }' \
        -v nmain="$(families_of main | wc -l)" "$R/lanes.tsv" "$R/families.tsv" "$R/checks.tsv"
    printf '\n</details>\n\n'
}

# Every timed lane and input of a family, absolute and as multiples of zpx.
timed_table() { # family
    printf '| Tool | Input | Time | q1 to q3 | x zpx | Memory | x zpx | Runs |\n| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |\n'
    q -v f="$1" 'pass == 1 { lab[v("lane")] = v("label"); next }
       pass == 2 { if (v("family") == f && v("lane") == "zpx") { zt[v("case")] = v("wall_ns"); zm[v("case")] = v("rss_kib") }; next }
       v("family") == f { printf "| %s | %s | %s | %s to %s | %s | %s | %s | %d |\n", lab[v("lane")], pretty(v("case")), secs(v("wall_ns")), secs(v("wall_q1_ns")), secs(v("wall_q3_ns")),
                         times(v("wall_ns") / zt[v("case")]), mib(v("rss_kib")), times(v("rss_kib") / zm[v("case")]), v("runs") }' \
        "$R/lanes.tsv" "$R/summary.tsv" "$R/summary.tsv"
    printf '\n'
}

# zpx's own time and memory on each case of a family, the other tools as multiples.
multiples_table() { # family
    q -v f="$1" 'pass == 1 { lab[v("lane")] = v("label"); order[++nl] = v("lane"); next }
       v("family") != f { next }
       { c = v("case"); if (!(c in seen)) { seen[c]; cs[++nc] = c } t[v("lane"), c] = v("wall_ns"); m[v("lane"), c] = v("rss_kib") }
       END { printf "| Tool |"; for (i = 1; i <= nc; i++) { split(cs[i], p, ":"); printf " %s time | %s memory |", source_name(p[1]), source_name(p[1]) } print ""
             printf "| --- |"; for (i = 1; i <= nc; i++) printf " ---: | ---: |"; print ""
             for (j = 1; j <= nl; j++) { l = order[j]; if (!((l, cs[1]) in t)) continue; printf "| %s |", lab[l]
               for (i = 1; i <= nc; i++) { c = cs[i]; if (l == "zpx") printf " %s | %s |", secs(t[l, c]), mib(m[l, c]); else printf " %s | %s |", times(t[l, c] / t["zpx", c]), times(m[l, c] / m["zpx", c]) }
               print "" } }' "$R/lanes.tsv" "$R/summary.tsv"
    printf '\n'
}

# Every main family: the overview of every timed input first, then each
# family's zpx time and memory and the others as multiples.
speed() {
    local mains f n
    mains="$(families_of main)"
    [[ -n "$mains" ]] || return 0
    n="$(wc -l <<<"$mains")"
    printf '## Speed and memory\n'
    if ((n == 1)); then lead "$(fam "$mains" lead) Every tool runs on one CPU with the input in the page cache. The overview pools every timed input of this job; the sections after it that do other work have their own tables."
    else lead "Every tool runs on one CPU with the input in the page cache. The overview pools every timed input of this job; each section below is one $(word method), and the sections after them that do other work have their own tables."; fi
    figure overview "Time and memory relative to zpx"
    for f in $mains; do
        if ((n > 1)); then printf '### %s\n' "$(fam "$f" heading)"; lead "$(fam "$f" lead)"; fi
        q -v f="$f" 'v("family") == f && v("lane") == "zpx" { c = v("case"); sub(/:.*/, "", c); s = s sep secs(v("wall_ns")) " and " mib(v("rss_kib")) " on " c; sep = ", "; cpu = cpu csep sprintf("%.1f ms", v("cpu_us") / 1000) " on " c; csep = ", " }
           END { printf "zpx itself takes %s; the table gives every other tool as a multiple of that, from the same batch. Its process CPU time is %s; wall time also holds starting the process and writing the output.\n\n", s, cpu }' "$R/summary.tsv"
        multiples_table "$f"
    done
    figure ratios "Time and memory multiples of zpx on every input"
    printf '<details><summary>Every timed tool and input</summary>\n\n'
    for f in $mains; do timed_table "$f"; done
    printf '</details>\n\n'
}

# A family over its varied parameter: the figure, the rows zpx writes at both
# ends, and each tool's growth between them.
param_section() { # family
    local f="$1"
    printf '## %s\n' "$(fam "$f" heading)"
    lead "$(fam "$f" lead)"
    figure "$f" "Time and memory by $(fam "$f" heading | tr 'A-Z' 'a-z')"
    q -v f="$f" -v output="$(word output)" -v name="$(fam "$f" heading | tr 'A-Z' 'a-z')" 'v("family") == f && v("lane") != "zpx" { k = param_of(v("case")); r[k] = v("zpx_rows") + 0 }
       END { lo = 1e9; for (k in r) { if (k + 0 < lo) lo = k + 0; if (k + 0 > hi) hi = k + 0 }
             if (r[lo] > 0) printf "zpx writes %s %s at %d %s and %s at %d, %s as many. ", commas(r[lo]), output, lo, name, commas(r[hi]), hi, times(r[hi] / r[lo])
             print "Each tool'"'"'s time and memory at both ends:\n" }' "$R/checks.tsv"
    printf '| Tool | Time, fewest | Time, most | Growth | Memory, fewest | Memory, most | Growth |\n| --- | ---: | ---: | ---: | ---: | ---: | ---: |\n'
    q -v f="$f" 'pass == 1 { lab[v("lane")] = v("label"); order[++nl] = v("lane"); next }
       v("family") != f { next }
       { k = param_of(v("case")); l = v("lane"); if (!(l in lo) || k < lo[l]) { lo[l] = k; t0[l] = v("wall_ns"); m0[l] = v("rss_kib") } if (!(l in hi) || k > hi[l]) { hi[l] = k; t1[l] = v("wall_ns"); m1[l] = v("rss_kib") } }
       END { for (j = 1; j <= nl; j++) { l = order[j]; if (!(l in lo)) continue
             printf "| %s | %s | %s | %s | %s | %s | %s |\n", lab[l], secs(t0[l]), secs(t1[l]), times(t1[l] / t0[l]), mib(m0[l]), mib(m1[l]), times(m1[l] / m0[l]) } }' \
        "$R/lanes.tsv" "$R/summary.tsv"
    printf '\n<details><summary>Every timed tool and value</summary>\n\n'
    timed_table "$f"
    printf '</details>\n\n'
}

# A family over input sizes: throughput and memory at both ends.
scaling_section() { # family
    local f="$1" unswept
    printf '## %s\n' "$(fam "$f" heading)"
    lead "$(fam "$f" lead)"
    figure "$f" "Throughput and memory by input size"
    printf '| Tool | Throughput, smallest | Throughput, largest | Memory, smallest | Memory, largest |\n| --- | ---: | ---: | ---: | ---: |\n'
    q -v f="$f" 'pass == 1 { lab[v("lane")] = v("label"); order[++nl] = v("lane"); next }
       pass == 2 { if (v("family") == f) bytes_of[v("case")] = v("bytes") + 0; next }
       v("family") != f { next }
       { b = bytes_of[v("case")]; l = v("lane"); tp = b / 1048576 / (v("wall_ns") / 1e9)
         if (!(l in lo) || b < lo[l]) { lo[l] = b; s0[l] = tp; m0[l] = v("rss_kib") } if (b > hi[l]) { hi[l] = b; s1[l] = tp; m1[l] = v("rss_kib") } }
       END { for (j = 1; j <= nl; j++) { l = order[j]; if (!(l in lo)) continue
             printf "| %s | %.0f MiB/s | %.0f MiB/s | %s | %s |\n", lab[l], s0[l], s1[l], mib(m0[l]), mib(m1[l]) } }' \
        "$R/lanes.tsv" "$R/cases.tsv" "$R/summary.tsv"
    printf '\n'
    # Tools of the same method (a main family with the same short name) that
    # the sweep leaves out.
    unswept="$(q -v f="$f" 'pass == 1 { if (v("family") == f) short = v("short"); else if (v("look") == "main") main[v("family")] = v("short"); next }
        pass == 2 { if (v("family") == f) on[v("lane")] = 1; else if (main[v("family")] == short) same[v("lane")] = 1; next }
        (v("lane") in same) && !(v("lane") in on) { s = s sep v("label"); sep = " and "; n++ } END { if (n) print s (n == 1 ? " would spend most of the run on the largest tier, so it is" : " would spend most of the run on the largest tier, so they are") }' \
        "$R/families.tsv" "$R/summary.tsv" "$R/lanes.tsv")"
    [[ -z "$unswept" ]] || callout NOTE "Only the fastest tools are swept through every size. $unswept timed on the other inputs only."
    printf '<details><summary>Every timed tool and size</summary>\n\n'
    timed_table "$f"
    printf '</details>\n\n'
}

# A family shown as its multiples alone, beside the rows zpx writes.
table_section() { # family
    local f="$1" main
    main="$(families_of main | head -1)"
    printf '## %s\n' "$(fam "$f" heading)"
    lead "$(fam "$f" lead)"
    # How much zpx writes, beside the main run of the same input, only where the
    # family writes what the main families write; another job's rows are facts.
    if [[ "$(fam "$f" work_text)" == "$(fam "$main" work_text)" ]]; then
        q -v f="$f" -v main="$main" -v output="$(word output)" -v short="$(fam "$main" short)" \
           'v("family") == f && !b++ { rows = v("zpx_rows"); prof = v("profile"); src = v("case"); sub(/:.*/, "", src) }
            { all[v("family"), v("case"), v("profile")] = v("zpx_rows") }
            END { printf "zpx writes %s %s here", commas(rows), output
                  for (k in all) { split(k, p, SUBSEP); if (p[1] == main && p[2] ~ ("^" src ":") && p[3] == prof && all[k] > 0) { printf ", %s as many as the %s run of the same input under the same settings", times(rows / all[k]), short; break } }
                  printf ". " }' "$R/checks.tsv"
    fi
    q -v f="$f" 'v("family") == f && v("lane") != "zpx" { n++ }
       END { print "The table gives zpx'"'"'s own time and memory" (n ? " and every other tool as a multiple" : "; no other tool is timed here") ".\n" }' "$R/summary.tsv"
    multiples_table "$f"
    printf '<details><summary>Every timed tool</summary>\n\n'
    timed_table "$f"
    printf '</details>\n\n'
}

# A suite's own tables (results/report/extra-NAME.tsv): a section each, with
# the suite's heading, lead, and column names (words extra_NAME_heading,
# extra_NAME_lead, extra_NAME_columns), its figure when one was drawn, and the
# rows with lanes and methods by their labels, shares as percents, and text as
# it is.
extra_sections() {
    local t name heading
    for t in "$R"/extra-*.tsv; do
        [[ -f "$t" ]] || continue
        name="${t##*/extra-}" name="${name%.tsv}"
        heading="$(word "extra_${name}_heading")"
        printf '## %s\n' "${heading:-$name}"
        [[ -z "$(word "extra_${name}_lead")" ]] || lead "$(word "extra_${name}_lead")"
        [[ ! -f "$F/extra-$name-light.png" ]] || figure "extra-$name" "${heading:-$name}"
        q -v cols="$(word "extra_${name}_columns")" \
           'pass == 1 { lab[v("lane")] = v("label"); next }
            pass == 2 { meth[v("family")] = v("heading"); next }
            FNR == 1 { next }
            { if (!h++) { n = split(cols, c, "|"); if (n != NF) { n = NF; for (i = 1; i <= NF; i++) { c[i] = COLNAME[i]; gsub(/_/, " ", c[i]); c[i] = toupper(substr(c[i], 1, 1)) substr(c[i], 2) } }
                          printf "|"; for (i = 1; i <= n; i++) printf " %s |", c[i]; print ""
                          printf "|"; for (i = 1; i <= n; i++) printf " %s |", (COLNAME[i] ~ /^(lane|method|input)$/ || $i !~ /^[-0-9.]+$/ ? "---" : "---:"); print "" }
              printf "|"
              for (i = 1; i <= NF; i++) {
                  x = $i
                  if (COLNAME[i] == "lane") x = lab[x]; else if (COLNAME[i] == "method") x = meth[x]; else if (COLNAME[i] == "input") x = pretty(x)
                  else if (COLNAME[i] ~ /_share$/) x = sprintf("%.2f%%", 100 * x); else if (COLNAME[i] ~ /_ratio$/) x = sprintf("%.3f", x); else if (x ~ /^[0-9]+$/) x = commas(x)
                  printf " %s |", x }
              print "" }
            END { print "" }' "$R/lanes.tsv" "$R/families.tsv" "$t" | awk 'NR == 1 && !/./ { next } { print }'
    done
}

# The families after the speed section, in declaration order, by their look.
other_sections() {
    local f look
    while IFS=$'\t' read -r f look; do
        has_family "$f" || continue
        case "$look" in param) param_section "$f" ;; scaling) scaling_section "$f" ;; table) table_section "$f" ;; esac
    done < <(q '{ print v("family") "\t" v("look") }' "$R/families.tsv")
}

limits() {
    printf '## What this does not show\n\n'
    printf -- '- Every tool runs on one CPU core. Tools that can use more threads are compared at one.\n'
    q 'pass == 1 { if (!screen(v("family"))) on[v("lane")] = 1; next }
       v("note") != "-" && v("lane") in on && v("lane") != "zpx" { printf "- %s %s.\n", v("label"), v("note") }' "$R/checks.tsv" "$R/lanes.tsv"
    printf -- '- Times are of one machine at the load recorded below. Each multiple comes from one batch, where every tool of the case saw the same load.\n\n'
}

reproduce() {
    printf '## Reproducibility\n\n'
    printf '<details><summary>How it was measured</summary>\n\n'
    printf 'Every tool runs through `zexec` inside one zebrac batch per case, in rotating order after one warmup, pinned to one CPU and held by a systemd scope with a CPU quota and a memory cap. The input is read once before the batch, so every run reads it from the page cache, and every tool writes its output to a file on disk. zebrac gives wall time; zexec records each run'"'"'s peak memory, CPU time, and page faults for the tool alone. %s\n\n</details>\n\n' "$(meta runs_rule)"
    printf '<details><summary>Identity</summary>\n\n'
    printf -- '- `zpx`: *%s, source at %s*\n- `zig`: *%s*\n- `zebrac`: *%s*\n- `cpu`: *%s*\n- `kernel`: *Linux %s*\n- `load at batch start`: *%s to %s*\n' \
        "$(meta zpx_version)" "$(meta zpx_revision)" "$(meta zig_version)" "$(meta zebrac_version)" "$(meta cpu_model)" "$(meta kernel)" "$(meta load_min)" "$(meta load_max)"
    q '$1 != "zpx" { printf "- `%s`: *%s*\n", v("label"), v("version") }' "$R/lanes.tsv"
    printf '\n</details>\n\n'
    if q 'END { exit !((FILENAME, "command") in H) }' "$R/lanes.tsv"; then
        printf '<details><summary>Commands</summary>\n\n'
        printf '`{in}` is the input FASTA and `{run}` the run'"'"'s output path; the other fields are the case'"'"'s settings.\n\n'
        q '{ printf "- `%s`: `%s`\n", v("label"), v("command") }' "$R/lanes.tsv"
        printf '\n</details>\n\n'
    fi
    printf '<details><summary>Inputs</summary>\n\n| Input | Size | Proteins | Residues | Bytes |\n| --- | --- | ---: | ---: | ---: |\n'
    q '{ k = v("source") "\t" v("tier"); if (!(k in seen)) { seen[k]; row[sprintf("%s %015d", v("source"), v("bytes"))] = sprintf("| %s | %s | %s | %s | %s |", source_name(v("source")), (v("tier") == "whole" ? "whole" : tier_size(v("tier"))), commas(v("records")), commas(v("residues")), commas(v("bytes"))) } }
       END { PROCINFO["sorted_in"] = "@ind_str_asc"; for (k in row) print row[k] }' "$R/cases.tsv"
    printf '\n</details>\n'
    local main
    main="$(families_of main | head -1)"
    if [[ -n "$main" ]] && q -v f="$main" 'v("family") == f && v("instructions") + 0 > 0 { found = 1 } END { exit !found }' "$R/summary.tsv"; then
        printf '\n<details><summary>Hardware counters (user space, the inputs of the first speed table, geometric means)</summary>\n\n'
        printf '| Tool | Instructions per residue | Instructions per cycle | Cache misses per MiB | Branch misses per MiB |\n| --- | ---: | ---: | ---: | ---: |\n'
        q -v f="$main" 'pass == 1 { lab[v("lane")] = v("label"); order[++nl] = v("lane"); next }
           pass == 2 { if (v("family") == f) { res[v("case")] = v("residues"); by[v("case")] = v("bytes") }; next }
           v("family") == f && v("instructions") + 0 > 0 { l = v("lane"); c = v("case"); n[l]++
             a[l] += log(v("instructions") / res[c]); b[l] += log(v("instructions") / v("cycles"))
             d[l] += log((v("cache_misses") + 1) / (by[c] / 1048576)); e[l] += log((v("branch_misses") + 1) / (by[c] / 1048576)) }
           END { for (j = 1; j <= nl; j++) { l = order[j]; if (!(l in n)) continue
                 printf "| %s | %.1f | %.2f | %s | %s |\n", lab[l], exp(a[l] / n[l]), exp(b[l] / n[l]), commas(exp(d[l] / n[l])), commas(exp(e[l] / n[l])) } }' \
            "$R/lanes.tsv" "$R/cases.tsv" "$R/summary.tsv"
        printf '\n</details>\n'
    fi
}

check_names
{
    head_section
    findings
    screening
    compared
    right_answers
    speed
    other_sections
    extra_sections
    limits
    reproduce
} >"$OUT.part"
mv -- "$OUT.part" "$OUT"
