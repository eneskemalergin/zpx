#!/usr/bin/env python3
"""Figures of a bench suite's report, in light and dark.

    plot.py REPORT_DIR FIGURE_DIR

REPORT_DIR holds the suite's report tables (results/report/). Each figure whose
tables exist is drawn as STEM-light.png, STEM-dark.png (tracked; 200 dpi, 256
colors, no timestamps, so unchanged numbers give unchanged bytes) and
STEM-light.svg, STEM-dark.svg (real text). The stems drawn are printed one
per line. Python only draws:
every number in the report text comes from report.sh.
"""

import csv
import math
import os
import sys
import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from PIL import Image  # noqa: E402

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "svg.fonttype": "none",
    "svg.hashsalt": "zpx-bench",
    "axes.unicode_minus": False,
})

THEMES = {
    "light": dict(page="#ffffff", ink="#1f2328", ink2="#59636e", muted="#818b98", grid="#d1d9e0", region="#fff4e0"),
    "dark": dict(page="#0d1117", ink="#f0f6fc", ink2="#9198a1", muted="#656c76", grid="#3d444d", region="#2a1f0c"),
}
VERDICT = {"right": "#0ca30c", "refused": "#fab219", "crash": "#ec835a", "wrong": "#d03b3b"}
VERDICT_LABEL = {"right": "right", "refused": "refused a valid input", "crash": "crashed",
                 "wrong": "passed a malformed input, exit 0", "over-budget": "over budget", "policy": "tool's choice"}
MARKERS = {"circle": "o", "square": "s", "diamond": "D", "triangle": "^", "triangle-down": "v",
           "plus": "P", "star": "*", "cross": "X"}
WIDTH, DPI = 9.0, 200
TITLE, SUB, TICK, LABEL, NOTE = 13.0, 9.0, 8.5, 9.0, 8.0


# --- tables -------------------------------------------------------------------

def table(report, name):
    path = os.path.join(report, name)
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Suite:
    def __init__(self, report):
        self.lanes = {r["lane"]: r for r in table(report, "lanes.tsv")}
        self.order = sorted(self.lanes, key=lambda lane: int(self.lanes[lane]["order"]))
        self.cases = {(r["family"], r["case"]): r for r in table(report, "cases.tsv")}
        self.summary = {(r["family"], r["case"], r["lane"]): r for r in table(report, "summary.tsv")}
        self.checks = table(report, "checks.tsv")
        self.edges = table(report, "edges.tsv")
        self.meta = {r["key"]: r["value"] for r in table(report, "meta.tsv")}
        self.families = {r["family"]: r for r in table(report, "families.tsv")}
        self.quality = table(report, "extra-quality.tsv")

    def looks(self, *kinds):
        """The families of these looks that have timings, in declaration order."""
        timed = {fam for fam, _, _ in self.summary}
        return [f for f, r in self.families.items() if r.get("look") in kinds and f in timed]

    def own_job(self, *kinds):
        """The families of these looks doing the main families' work: the suite's own job. A family of
        another work, and every table family, is a separate job with its own section and table."""
        mains = self.looks("main")
        work = self.families[mains[0]]["work"] if mains else None
        return [f for f in self.looks(*kinds) if self.families[f]["work"] == work]

    def label(self, lane):
        return self.lanes[lane]["label"]

    def cases_of(self, family):
        return [case for (fam, case) in self.cases if fam == family]

    def lanes_of(self, family, case):
        return [lane for lane in self.order if (family, case, lane) in self.summary]

    def value(self, family, case, lane, key):
        return float(self.summary[(family, case, lane)][key])

    def ratio(self, family, case, lane, key):
        """The lane's median over zpx's, both from the batch of one case."""
        return self.value(family, case, lane, key) / self.value(family, case, "zpx", key)

    def rows_written(self, family, case):
        for r in self.checks:
            if r["family"] == family and r["case"] == case and r["zpx_rows"] not in ("-", ""):
                return int(r["zpx_rows"])
        return None


def gmean(values):
    return math.exp(sum(math.log(v) for v in values) / len(values))


def times(value):
    """A multiple as a reader says it: 1.4x, 24x, 310x, 1,460x."""
    if value >= 100:
        return f"{value:,.0f}x"
    if value >= 10:
        return f"{value:.0f}x"
    return f"{value:.1f}".rstrip("0").rstrip(".") + "x"


# --- drawing ------------------------------------------------------------------

class Theme:
    def __init__(self, name, suite):
        self.name = name
        self.t = THEMES[name]
        self.suite = suite

    def color(self, lane):
        return self.suite.lanes[lane]["light" if self.name == "light" else "dark"]

    def marker(self, lane):
        return MARKERS.get(self.suite.lanes[lane]["shape"], "o")

    def hollow(self, lane):
        return self.suite.lanes[lane]["class"] == "descriptive"

    def mark(self, ax, x, y, lane, size=8, alpha=1.0, zorder=3):
        c = self.color(lane)
        subject = lane == "zpx"
        ax.plot([x], [y], linestyle="none", marker=self.marker(lane), markersize=size * (1.3 if subject else 1),
                markerfacecolor=self.t["page"] if self.hollow(lane) else c, markeredgecolor=self.t["ink"] if subject else c,
                markeredgewidth=1.0 if subject else 1.4, alpha=alpha, zorder=zorder + (1 if subject else 0))

    def axes(self, ax, xlabel=None, ylabel=None):
        t = self.t
        ax.set_facecolor(t["page"])
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(t["muted"])
            ax.spines[side].set_linewidth(0.8)
        ax.tick_params(colors=t["ink2"], labelsize=TICK, length=3, width=0.7)
        ax.grid(True, color=t["grid"], linewidth=0.6, zorder=0)
        ax.set_axisbelow(True)
        if xlabel:
            ax.set_xlabel(xlabel, color=t["ink2"], fontsize=LABEL)
        if ylabel:
            ax.set_ylabel(ylabel, color=t["ink2"], fontsize=LABEL)

    def head(self, fig, title, subtitle, top=0.985):
        t = self.t
        fig.patch.set_facecolor(t["page"])
        fig.text(0.5, top, title, ha="center", va="top", fontsize=TITLE, fontweight="bold", color=t["ink"])
        fig.text(0.5, top - 0.055, "\n".join(textwrap.wrap(subtitle, 118)), ha="center", va="top", fontsize=SUB,
                 style="italic", color=t["ink2"])

    def legend(self, fig, lanes, y=0.01, notes=None):
        """One row of marker and name per lane; a lane's note follows its name, smaller, italic, in parentheses."""
        t = self.t
        notes = notes or {}
        entries = []
        for lane in lanes:
            mark = DrawingArea(11, 10, 0, 0)
            mark.add_artist(Line2D([5.5], [5], linestyle="none", marker=self.marker(lane), markersize=7,
                                   markerfacecolor=t["page"] if self.hollow(lane) else self.color(lane),
                                   markeredgecolor=t["ink"] if lane == "zpx" else self.color(lane)))
            parts = [mark, TextArea(self.suite.label(lane), textprops=dict(color=t["ink"], fontsize=LABEL))]
            if lane in notes:
                parts.append(TextArea(f"({notes[lane]})", textprops=dict(color=t["ink2"], fontsize=LABEL - 2,
                                                                       style="italic")))
            entries.append(HPacker(children=parts, align="baseline", pad=0, sep=4))
        per = 3 if notes else 7
        rows = [HPacker(children=entries[i:i + per], align="center", pad=0, sep=16) for i in range(0, len(entries), per)]
        box = VPacker(children=rows, align="center", pad=0, sep=6)
        fig.add_artist(AnchoredOffsetbox(loc="lower center", child=box, bbox_to_anchor=(0.5, y),
                                         bbox_transform=fig.transFigure, frameon=False, pad=0, borderpad=0))


def log_ticks(ax, axis, lo, hi):
    """Ticks at 1, 2, 5 times powers of ten, written as multiples or plain numbers."""
    ticks = []
    e = math.floor(math.log10(lo))
    while 10 ** e <= hi * 1.0001:
        for m in (1, 2, 5):
            v = m * 10 ** e
            if lo * 0.999 <= v <= hi * 1.001:
                ticks.append(v)
        e += 1
    if len(ticks) > 8:
        ticks = [v for v in ticks if math.log10(v) == round(math.log10(v))]
    (ax.set_xticks if axis == "x" else ax.set_yticks)(ticks)
    return ticks


def plain_log(ax, axis, lo, hi, unit=""):
    """Log ticks at 1, 2, 5 times powers of ten, written as plain numbers."""
    ticks = log_ticks(ax, axis, lo, hi)
    (ax.set_xticklabels if axis == "x" else ax.set_yticklabels)([fmt(v, unit) for v in ticks])
    (ax.set_xlim if axis == "x" else ax.set_ylim)(lo, hi)
    ax.minorticks_off()


def fmt(v, unit=""):
    if v >= 1000:
        s = f"{v:,.0f}"
    elif v >= 10:
        s = f"{v:.0f}"
    elif v >= 1:
        s = f"{v:g}"
    else:
        s = f"{v:.2g}"
    return s + unit


def save(fig, figures, stem, theme):
    base = os.path.join(figures, f"{stem}-{theme}")
    fig.savefig(base + ".svg.part", format="svg", facecolor=fig.get_facecolor(), metadata={"Date": None})
    os.replace(base + ".svg.part", base + ".svg")
    fig.savefig(base + ".tmp.png", format="png", dpi=DPI, facecolor=fig.get_facecolor(), metadata={"Software": None})
    plt.close(fig)
    with Image.open(base + ".tmp.png") as image:
        image.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) \
            .save(base + ".png.part", format="PNG", optimize=True)
    os.remove(base + ".tmp.png")
    os.replace(base + ".png.part", base + ".png")


# --- figures ------------------------------------------------------------------


def screening(suite, th):
    """Each candidate's time and memory as multiples of zpx's on one small input."""
    case = next(iter(suite.cases_of("screen")), None)
    if case is None:
        return None
    rows = [(lane, "screen", case) for lane in suite.lanes_of("screen", case) if lane != "zpx"]
    for fam, c in suite.cases:
        if fam.startswith("screen-") and suite.cases[(fam, c)]["tier"] == suite.cases[("screen", case)]["tier"] \
                and suite.cases[(fam, c)]["source"] == suite.cases[("screen", case)]["source"]:
            rows += [(lane, fam, c) for lane in suite.lanes_of(fam, c) if lane != "zpx"]
    rows.sort(key=lambda r: suite.ratio(r[1], r[2], r[0], "wall_ns"))
    kept = {lane for fam, _, lane in suite.summary if not fam.startswith("screen")}
    t = th.t
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 0.42 * len(rows) + 1.9), sharey=True)
    fig.subplots_adjust(left=0.17, right=0.97, top=1 - 1.05 / (0.42 * len(rows) + 1.9), bottom=0.75 / (0.42 * len(rows) + 1.9),
                        wspace=0.12)
    names = []
    for ax, key, title in ((axes[0], "wall_ns", "wall time, as a multiple of zpx's"),
                           (axes[1], "rss_kib", "peak memory, as a multiple of zpx's")):
        th.axes(ax)
        values = [suite.ratio(f, c, lane, key) for lane, f, c in rows]
        for i, ((lane, f, c), v) in enumerate(zip(rows, values)):
            ax.plot([1, v], [i, i], color=th.color(lane), linewidth=1.6, alpha=0.55 if lane in kept else 0.35, zorder=2)
            th.mark(ax, v, i, lane, size=8)
            ax.text(v * 1.18, i, times(v), va="center", ha="left", fontsize=TICK, color=t["ink"])
        ax.set_xscale("log")
        hi = max(values) * 6
        ax.set_xlim(0.8, hi)
        ticks = log_ticks(ax, "x", 1, hi)
        ax.set_xticklabels([times(v) if v >= 1 else "" for v in ticks])
        ax.axvline(1, color=th.color("zpx"), linestyle="--", linewidth=1.0, zorder=1)
        ax.set_title(title, fontsize=LABEL, color=t["ink2"], loc="left")
        ax.grid(False, axis="y")
    for lane, f, c in rows:
        names.append(suite.label(lane) + ("" if lane in kept else "  (left out)"))
    axes[0].set_yticks(range(len(rows)))
    axes[0].set_yticklabels(names, fontsize=LABEL, color=t["ink"])
    for label, (lane, f, c) in zip(axes[0].get_yticklabels(), rows):
        if lane not in kept:
            label.set_color(t["muted"])
    axes[0].set_ylim(-0.6, len(rows) - 0.4)
    src = suite.cases[("screen", case)]
    th.head(fig, "Screening: every candidate against zpx",
            f"{src['label']}, the {int(src['bytes']) / 1048576:.0f} MiB tier. One core each; medians. Hollow marks "
            "write another format, converted before comparing; greyed names are left out of the rest of the comparison.")
    return fig


def t95(df):
    """Two-sided 95% quantile of Student's t."""
    table = {1: 12.71, 2: 4.30, 3: 3.18, 4: 2.78, 5: 2.57, 6: 2.45, 7: 2.36, 8: 2.31, 9: 2.26, 10: 2.23,
             12: 2.18, 15: 2.13, 20: 2.09, 30: 2.04}
    return (table.get(df) or table[max(k for k in table if k <= df)]) if df <= 30 else 1.96


def overview(suite, th):
    """Time ratio against memory ratio to zpx, every timed input of the comparison: a faint mark per input,
    a large mark at each tool's geometric mean, whiskers for the 95% interval of that mean, and an ellipse
    holding about half the inputs, over the families of the suite's own job. Equal-cost curves are
    C = (time ratio + memory ratio) / 2."""
    points = {}
    pooled = suite.own_job("main", "param", "scaling")
    for f in pooled:
        for c in suite.cases_of(f):
            for lane in suite.lanes_of(f, c):
                if lane != "zpx":
                    points.setdefault(lane, []).append((suite.ratio(f, c, lane, "wall_ns"),
                                                        suite.ratio(f, c, lane, "rss_kib")))
    if not points:
        return None
    t = th.t
    lanes = [lane for lane in suite.order if lane in points]
    fig, ax = plt.subplots(figsize=(WIDTH, 6.6))
    fig.subplots_adjust(left=0.1, right=0.97, top=0.85, bottom=0.17)
    th.axes(ax, "wall time, as a multiple of zpx's (log)", "peak memory, as a multiple of zpx's (log)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    means, extent = {}, [(1.0, 1.0)]
    for lane in lanes:
        lx = np.log([x for x, _ in points[lane]])
        ly = np.log([y for _, y in points[lane]])
        n = len(lx)
        gx, gy = math.exp(lx.mean()), math.exp(ly.mean())
        means[lane] = (gx, gy)
        color = th.color(lane)
        extent += list(zip(np.exp(lx), np.exp(ly)))
        for x, y in points[lane]:
            th.mark(ax, x, y, lane, size=4.5, alpha=0.35, zorder=2)
        if n >= 2:
            q = t95(n - 1) / math.sqrt(n)
            hx, hy = q * lx.std(ddof=1), q * ly.std(ddof=1)
            ax.errorbar(gx, gy, xerr=[[gx - gx * math.exp(-hx)], [gx * math.exp(hx) - gx]],
                        yerr=[[gy - gy * math.exp(-hy)], [gy * math.exp(hy) - gy]], fmt="none", ecolor=color,
                        elinewidth=1.1, capsize=2.5, capthick=1.1, alpha=0.9, zorder=3)
        if n >= 4:
            vals, vecs = np.linalg.eigh(np.cov(np.vstack([lx, ly])))
            if vals.min() > 1e-12:
                # Radius sqrt(chi2(2, 0.5)) covers about half of a normal spread.
                angle = np.linspace(0, 2 * math.pi, 120)
                ring = vecs @ (np.sqrt(vals)[:, None] * np.vstack([np.cos(angle), np.sin(angle)]) * 1.1774)
                ex, ey = np.exp(lx.mean() + ring[0]), np.exp(ly.mean() + ring[1])
                ax.fill(ex, ey, facecolor=color, alpha=0.08, edgecolor="none", zorder=1.2)
                ax.plot(ex, ey, color=color, linewidth=0.8, alpha=0.55, zorder=1.3)
                extent += [(ex.min(), ey.min()), (ex.max(), ey.max())]
        th.mark(ax, gx, gy, lane, size=10, zorder=4)
    xs, ys = [p[0] for p in extent], [p[1] for p in extent]
    x_lo, x_hi = min(min(xs), 1) / 1.6, max(xs) * 1.5
    y_lo, y_hi = min(min(ys), 1) / 1.6, max(ys) * 1.5
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.add_patch(Rectangle((x_lo, y_lo), 1 - x_lo, 1 - y_lo, facecolor=t["region"], edgecolor="none", zorder=0))
    # Equal-cost curves through readable levels between the cheapest and dearest corner.
    c_lo, c_hi = (x_lo + y_lo) / 2, (x_hi + y_hi) / 2
    levels = [c for c in (m * 10 ** e for e in range(0, 4) for m in (1, 2, 5)) if c_lo < c < c_hi / 1.2]
    if len(levels) > 6:
        levels = sorted({levels[round(i * (len(levels) - 1) / 5)] for i in range(6)})
    grid = np.exp(np.linspace(math.log(x_lo), math.log(x_hi), 400))
    for c in levels:
        gy = 2 * c - grid
        keep = (gy > y_lo) & (gy < y_hi)
        if keep.sum() < 2:
            continue
        ax.plot(grid[keep], gy[keep], color=t["muted"], linewidth=0.7, linestyle=(0, (4, 3)), alpha=0.8, zorder=1)
        room = keep & (grid > x_lo * 1.08) & (grid < x_hi / 1.6) & (gy < y_hi / 1.15)
        if room.any():
            i = np.flatnonzero(room)[0]
            ax.text(grid[i], gy[i], f"C={c:g}", fontsize=NOTE - 1, color=t["muted"], ha="left", va="center", zorder=1.4,
                    bbox=dict(boxstyle="round,pad=0.12", facecolor=t["page"], edgecolor="none"))
    ax.axvline(1, color=th.color("zpx"), linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)
    ax.axhline(1, color=th.color("zpx"), linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)
    th.mark(ax, 1, 1, "zpx", size=10, zorder=5)
    ticks = log_ticks(ax, "x", x_lo, x_hi)
    ax.set_xticklabels([times(v) for v in ticks])
    ticks = log_ticks(ax, "y", y_lo, y_hi)
    ax.set_yticklabels([times(v) for v in ticks])
    ax.minorticks_off()
    inside = sorted({suite.label(lane) for lane, v in points.items() if any(x < 1 and y < 1 for x, y in v)})
    corner = ("The tinted corner, faster and smaller than zpx, is empty." if not inside
              else f"In the tinted corner, faster and smaller than zpx: {', '.join(inside)}.")
    n_inputs = len({(f, c) for f in pooled for c in suite.cases_of(f)})
    th.head(fig, "Time and memory against zpx",
            f"Every timed input of the comparison ({n_inputs}). Faint marks: one input; large marks: the geometric "
            "mean over a tool's inputs; whiskers: 95% interval of that mean; ellipse: where about half its inputs "
            "fall. Dashed curves: equal cost C = (time + memory) / 2. " + corner)
    th.legend(fig, ["zpx"] + lanes, notes={lane: f"{times(gx)} time, {times(gy)} memory" for lane, (gx, gy) in means.items()})
    return fig


def ratios(suite, th):
    """One row per input, the time and memory multiples of every tool, so no input hides behind a mean."""
    rows = []
    for fam in suite.own_job("main", "param"):
        kind = suite.families[fam]["short"]
        for c in suite.cases_of(fam):
            case = suite.cases[(fam, c)]
            if case["tier"] != "whole":
                continue
            name, _, value = c.split(":", 2)[2].partition("=") if c.count(":") >= 2 else ("", "", "")
            rows.append((fam, c, f"{case['source'].capitalize()}, {kind}" + (f", {value} {name}" if value else "")))
    if not rows:
        return None
    t = th.t
    height = 0.36 * len(rows) + 2.0
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, height), sharey=True)
    fig.subplots_adjust(left=0.22, right=0.97, top=1 - 1.15 / height, bottom=0.95 / height, wspace=0.1)
    lanes = []
    for ax, key, title in ((axes[0], "wall_ns", "wall time, multiple of zpx's"),
                           (axes[1], "rss_kib", "peak memory, multiple of zpx's")):
        th.axes(ax)
        hi = 1
        for i, (f, c, _) in enumerate(rows):
            for lane in suite.lanes_of(f, c):
                if lane == "zpx":
                    continue
                v = suite.ratio(f, c, lane, key)
                hi = max(hi, v)
                th.mark(ax, v, i, lane, size=7)
                if lane not in lanes:
                    lanes.append(lane)
        ax.set_xscale("log")
        ax.set_xlim(0.7, hi * 2)
        ticks = log_ticks(ax, "x", 1, hi * 2)
        ax.set_xticklabels([times(v) for v in ticks])
        ax.axvline(1, color=th.color("zpx"), linestyle="--", linewidth=1.0)
        ax.set_title(title, fontsize=LABEL, color=t["ink2"], loc="left")
        ax.grid(False, axis="y")
        for i in range(1, len(rows)):
            if rows[i][0] != rows[i - 1][0]:
                ax.axhline(i - 0.5, color=t["grid"], linewidth=0.8)
    axes[0].set_yticks(range(len(rows)))
    axes[0].set_yticklabels([r[2] for r in rows], fontsize=LABEL, color=t["ink"])
    axes[0].set_ylim(len(rows) - 0.5, -0.5)
    th.head(fig, "Every input, every tool",
            "Each mark is one tool on one input: its median over zpx's from the same batch. Right of the dashed line, "
            "the tool takes longer or holds more memory than zpx.")
    th.legend(fig, [lane for lane in suite.order if lane in lanes])
    return fig


def param_figure(fam):
    """Wall time and peak memory over a family's varied parameter, with the rows zpx writes at each value."""
    def draw(suite, th):
        return param_draw(suite, th, fam)
    return draw


def param_value(case):
    return int(case.split(":", 2)[2].partition("=")[2])


def param_draw(suite, th, fam):
    cases = sorted(suite.cases_of(fam), key=param_value)
    if not cases:
        return None
    t = th.t
    heading = suite.families[fam]["heading"]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.6))
    fig.subplots_adjust(left=0.08, right=0.97, top=0.8, bottom=0.27, wspace=0.25)
    xs = [param_value(c) for c in cases]
    lanes = [lane for lane in suite.order if all(((fam, c, lane) in suite.summary) for c in cases)]
    for ax, key, scale, label in ((axes[0], "wall_ns", 1e9, "wall time (s, log)"),
                                  (axes[1], "rss_kib", 1024, "peak memory (MiB, log)")):
        th.axes(ax, heading.lower(), label)
        for lane in lanes:
            ys = [suite.value(fam, c, lane, key) / scale for c in cases]
            ax.plot(xs, ys, color=th.color(lane), linewidth=2.2 if lane == "zpx" else 1.3, zorder=2)
            for x, y in zip(xs, ys):
                th.mark(ax, x, y, lane, size=6)
        ax.set_yscale("log")
        values = [suite.value(fam, c, lane, key) / scale for c in cases for lane in lanes]
        plain_log(ax, "y", min(values) / 1.6, max(values) * 1.6)
        written = [suite.rows_written(fam, c) for c in cases]
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{x}\n{w / 1e6:.1f}M rows" if w else str(x) for x, w in zip(xs, written)])
    source = suite.cases[(fam, cases[0])]["source"].capitalize()
    th.head(fig, f"What {heading.lower()} cost",
            f"{source} input, one core each, medians. Under each value, the rows zpx writes.")
    th.legend(fig, lanes)
    return fig


def scaling_figure(fam):
    """Throughput and peak memory against input size."""
    def draw(suite, th):
        return scaling_draw(suite, th, fam)
    return draw


def scaling_draw(suite, th, fam):
    cases = sorted(suite.cases_of(fam), key=lambda c: int(suite.cases[(fam, c)]["bytes"]))
    if len(cases) < 2:
        return None
    t = th.t
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.6))
    fig.subplots_adjust(left=0.08, right=0.97, top=0.8, bottom=0.24, wspace=0.25)
    sizes = [int(suite.cases[(fam, c)]["bytes"]) / 1048576 for c in cases]
    lanes = [lane for lane in suite.order if all(((fam, c, lane) in suite.summary) for c in cases)]
    for ax, label in ((axes[0], "throughput (MiB of FASTA per s, log)"), (axes[1], "peak memory (MiB, log)")):
        th.axes(ax, "database size (MiB, log)", label)
        for lane in lanes:
            if ax is axes[0]:
                ys = [s / (suite.value(fam, c, lane, "wall_ns") / 1e9) for s, c in zip(sizes, cases)]
            else:
                ys = [suite.value(fam, c, lane, "rss_kib") / 1024 for c in cases]
            ax.plot(sizes, ys, color=th.color(lane), linewidth=2.2 if lane == "zpx" else 1.3, zorder=2)
            for x, y in zip(sizes, ys):
                th.mark(ax, x, y, lane, size=6)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ys_all = [l.get_ydata() for l in ax.get_lines()]
        lo = min(min(y) for y in ys_all)
        hi = max(max(y) for y in ys_all)
        plain_log(ax, "y", lo / 1.6, hi * 1.6)
        ax.set_xticks(sizes)
        ax.set_xticklabels([fmt(round(v)) for v in sizes])
        ax.minorticks_off()
        ax.set_xlim(sizes[0] / 1.4, sizes[-1] * 1.4)
    source = suite.cases[(fam, cases[0])]["label"]
    tiers = ", ".join(fmt(round(v)) for v in sizes[:-1]) + f" and {fmt(round(sizes[-1]))} MiB"
    th.head(fig, suite.families[fam]["heading"],
            f"{source}, nested tiers of {tiers}; one core each, medians. A flat memory line holds the same memory "
            "at every size.")
    th.legend(fig, lanes)
    return fig


def edges(suite, th):
    """Verdict grid: edge inputs by tools, each cell tinted by its verdict."""
    rows = suite.edges
    if not rows:
        return None
    tools = [lane for lane in suite.order if any(r["lane"] == lane for r in rows)]
    inputs = []
    for r in rows:
        if r["edge"] not in [e[0] for e in inputs]:
            inputs.append((r["edge"], r["label"], r["kind"]))
    by = {(r["edge"], r["lane"]): r for r in rows}
    t = th.t
    strength = 0.42 if th.name == "light" else 0.36
    height = 0.24 * len(inputs) + 2.0
    fig, ax = plt.subplots(figsize=(WIDTH, height))
    fig.subplots_adjust(left=0.36, right=0.99, top=1 - 1.25 / height, bottom=0.55 / height)
    fig.patch.set_facecolor(t["page"])
    ax.set_facecolor(t["page"])
    ax.set_xlim(0, len(tools))
    ax.set_ylim(len(inputs) - 0.5, -0.5)
    ax.set_xticks([])
    ax.set_yticks(range(len(inputs)))
    ax.set_yticklabels([label for _, label, _ in inputs], fontsize=TICK - 0.5, color=t["ink"])
    ax.tick_params(length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    for i, (edge, _, kind) in enumerate(inputs):
        if i and kind != inputs[i - 1][2]:
            ax.axhline(i - 0.5, color=t["muted"], linewidth=0.8)
        for j, lane in enumerate(tools):
            r = by.get((edge, lane))
            if r is None:
                continue
            v = r["verdict"]
            face = {**{k: VERDICT[k] for k in VERDICT}}.get(v)
            ax.add_patch(Rectangle((j + 0.04, i - 0.44), 0.92, 0.88, edgecolor="none",
                                   facecolor=(mix(face, t["page"], strength) if face else t["page"])))
            ax.text(j + 0.5, i, r["cell"], ha="center", va="center", fontsize=NOTE - 0.8, color=t["ink"],
                    fontweight="bold" if v in ("wrong", "crash") else "normal")
    for j, lane in enumerate(tools):
        ax.text(j + 0.5, -0.75, suite.label(lane), ha="center", va="bottom", fontsize=TICK, color=t["ink"],
                fontweight="bold" if lane == "zpx" else "normal")
    present = [v for v in ("right", "refused", "crash", "wrong", "policy") if any(r["verdict"] == v for r in rows)]
    handles = [Patch(facecolor=mix(VERDICT[v], t["page"], strength) if v in VERDICT else t["page"],
                     edgecolor=t["grid"] if v not in VERDICT else "none", label=VERDICT_LABEL[v]) for v in present]
    leg = fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=NOTE,
                     bbox_to_anchor=(0.6, 0.0))
    for text in leg.get_texts():
        text.set_color(t["ink"])
    fig.text(0.5, 0.995, "Malformed and unusual input", ha="center", va="top", fontsize=TITLE, fontweight="bold",
             color=t["ink"])
    fig.text(0.5, 0.995 - 0.5 / height, "\n".join(textwrap.wrap(
        "Each cell is what the tool did; its tint is whether that was right. Rows are valid inputs, then malformed "
        "ones, then cases where FASTA leaves the choice to the tool.", 118)),
             ha="center", va="top", fontsize=SUB, style="italic", color=t["ink2"])
    wrong = {}
    for r in rows:
        if r["verdict"] in ("wrong", "crash"):
            wrong[r["lane"]] = wrong.get(r["lane"], 0) + 1
    return fig


def mix(color, page, weight):
    c = [int(color[i:i + 2], 16) for i in (1, 3, 5)]
    p = [int(page[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(a * weight + b * (1 - weight)):02x}" for a, b in zip(c, p))


def quality(suite, th):
    """Decoy quality: per method, each tool's share of decoy peptides that are also target peptides, and its
    distinct decoys over distinct targets."""
    rows = suite.quality
    if not rows:
        return None
    t = th.t
    methods = list(dict.fromkeys(r["method"] for r in rows))
    lanes = [lane for lane in suite.order if any(r["lane"] == lane for r in rows)]
    height = 0.55 * len(methods) + 2.2
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, height), sharey=True)
    fig.subplots_adjust(left=0.2, right=0.97, top=1 - 1.25 / height, bottom=1.0 / height, wspace=0.12)
    for ax, key, title, form in ((axes[0], "shared_share", "decoy peptides also target peptides (%)", lambda v: 100 * v),
                                 (axes[1], "unique_ratio", "distinct decoy over distinct target peptides", lambda v: v)):
        th.axes(ax)
        # Tools side by side within a method's row, so equal values stay visible.
        for r in rows:
            offset = (lanes.index(r["lane"]) - (len(lanes) - 1) / 2) * 0.13
            th.mark(ax, form(float(r[key])), methods.index(r["method"]) + offset, r["lane"], size=8)
        ax.set_title(title, fontsize=LABEL, color=t["ink2"], loc="left")
        ax.grid(False, axis="y")
    axes[1].axvline(1, color=t["muted"], linestyle="--", linewidth=0.9)
    axes[0].set_yticks(range(len(methods)))
    axes[0].set_yticklabels([suite.families.get(m, {}).get("heading", m) for m in methods], fontsize=LABEL, color=t["ink"])
    axes[0].set_ylim(len(methods) - 0.5, -0.5)
    th.head(fig, "What each decoy method leaves behind",
            "Human proteome; every database digested under one definition (tryptic, 2 missed cleavages, length 7 to "
            "50). Left: lower is better; right: 1 means a distinct decoy peptide for each distinct target peptide.")
    th.legend(fig, lanes)
    return fig


def figures(suite):
    """Every figure of the suite: the shared ones, then one per param and scaling family, named after it."""
    return ([("screening", screening), ("overview", overview), ("ratios", ratios)]
            + [(fam, param_figure(fam)) for fam in suite.looks("param")]
            + [(fam, scaling_figure(fam)) for fam in suite.looks("scaling")]
            + [("extra-quality", quality), ("edges", edges)])


def main(argv):
    if len(argv) != 3:
        sys.exit("usage: plot.py REPORT_DIR FIGURE_DIR")
    suite = Suite(argv[1])
    os.makedirs(argv[2], exist_ok=True)
    for stem, draw in figures(suite):
        drawn = False
        for name in THEMES:
            fig = draw(suite, Theme(name, suite))
            if fig is None:
                break
            save(fig, argv[2], stem, name)
            drawn = True
        if drawn:
            print(stem)


if __name__ == "__main__":
    main(sys.argv)
