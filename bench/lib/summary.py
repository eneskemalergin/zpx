#!/usr/bin/env python3
"""Figures of the summary across the bench suites, in light and dark.

    summary.py TABLE_DIR FIGURE_DIR

TABLE_DIR holds the tables bench/lib/summary.sh computes from the suites'
report tables. Python only draws: every ratio, mean, and count comes from
those tables. The figures are the jobs strip, the iso-cost view per suite,
peak memory against database size, and what each tool does with a malformed
file.
"""

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plot  # noqa: E402
from plot import MARKERS, THEMES, table, times  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from matplotlib.text import Text  # noqa: E402

ZPX = "#f7a41d"
# What a tool did with a malformed input. The three stay apart for red-green color-blind readers too.
STATUS = {"refused": "#2f7de1", "passed": "#d03b3b", "crashed": "#b8860b"}
SUITE_TITLE = {"digest": "Digestion", "decoy": "Decoys", "check": "Database checks", "space": "Search spaces"}


def short(label):
    return label.removeprefix("OpenMS ")


def style(ax, t):
    ax.set_facecolor(t["page"])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(t["muted"])
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=t["ink2"], labelsize=plot.TICK, length=3, width=0.7)
    ax.set_axisbelow(True)


def head(fig, t, title, subtitle, top=0.975):
    fig.patch.set_facecolor(t["page"])
    fig.text(0.5, top, title, ha="center", va="top", fontsize=plot.TITLE, fontweight="bold", color=t["ink"])
    fig.text(0.5, top - 0.36 / fig.get_figheight(), subtitle, ha="center", va="top", fontsize=plot.SUB, style="italic", color=t["ink2"])


def jobs(tables, theme):
    """Each job: the fastest tool that does the whole job and the fastest that does part of it,
    a large mark at the mean of its ratios to zpx and a faint mark per input."""
    t = THEMES[theme]
    picks = table(tables, "jobs.tsv")
    points = table(tables, "points.tsv")
    if not picks:
        return None
    names = list(dict.fromkeys(row["job"] for row in picks))
    fig, axes = plt.subplots(1, 2, figsize=(plot.WIDTH, 0.62 * len(names) + 2.4), sharey=True)
    head(fig, t, "Each job against the fastest other tools",
         "Right of the dashed line, the other tool takes longer or holds more memory than zpx. One CPU each, whole reference\n"
         "proteomes. Large marks: the geometric mean of a tool's ratios; faint marks: one input each.")
    high = max(max(float(p["time"]), float(p["memory"])) for p in points if p["look"] != "screen")
    labels = []
    for ax, column, title in ((axes[0], "time", "Wall time"), (axes[1], "memory", "Peak memory")):
        style(ax, t)
        ax.set_xscale("log")
        ax.grid(True, axis="x", color=t["grid"], linewidth=0.6)
        ax.axvline(1, color=ZPX, linewidth=1.6, linestyle=(0, (4, 3)), zorder=2)
        ax.text(1.06, -0.72, "zpx", color=t["ink"], fontsize=plot.TICK, fontweight="bold", va="center")
        for index, name in enumerate(names):
            rows = [row for row in picks if row["job"] == name]
            for slot, row in enumerate(rows):
                y = index + (slot - (len(rows) - 1) / 2) * 0.34
                whole = row["kind"] == "equal"
                value = float(row[column])
                ax.plot([1, value], [y, y], color=t["grid"], linewidth=1.3, zorder=1)
                for p in points:
                    if (p["suite"], p["family"], p["lane"]) == (row["suite"], row["family"], row["lane"]):
                        ax.plot([float(p[column])], [y], marker="o", markersize=4, linestyle="none", zorder=2.5, alpha=0.45,
                                markerfacecolor=t["ink2"] if whole else t["page"], markeredgecolor=t["ink2"], markeredgewidth=0.8)
                ax.plot([value], [y], marker="o", markersize=7.5, linestyle="none", zorder=3,
                        markerfacecolor=t["ink2"] if whole else t["page"], markeredgecolor=t["ink2"], markeredgewidth=1.4)
                # The ratio, then the tool, clear of the mean and of every input's mark.
                far = max([value] + [float(p[column]) for p in points
                                     if (p["suite"], p["family"], p["lane"]) == (row["suite"], row["family"], row["lane"])])
                number = ax.annotate(times(value), (far, y), xytext=(11, 0), textcoords="offset points", color=t["ink"],
                                     fontsize=plot.NOTE + 0.5, fontweight="bold", va="center")
                name = ax.annotate(short(row["tool"]), (1, 0.5), xycoords=number, xytext=(5, 0), textcoords="offset points",
                                   color=t["ink2"], fontsize=plot.NOTE + 0.5, va="center")
                labels.append((ax, far, number, name))
            if index:
                ax.axhline(index - 0.5, color=t["grid"], linewidth=0.5)
        ax.set_ylim(len(names) - 0.5, -1.1)
        ax.set_yticks(range(len(names)))
        ax.set_yticklabels(names, color=t["ink"], fontsize=plot.LABEL)
        ax.tick_params(axis="y", length=0)
        ticks = [v for v in (1, 3, 10, 30, 100, 300, 1000) if v <= high * 1.3]
        ax.set_xticks(ticks)
        ax.set_xticklabels([times(v) for v in ticks])
        ax.set_xlim(0.72, high * 30)
        ax.minorticks_off()
        ax.spines["bottom"].set_bounds(0.72, ticks[-1])
        ax.set_title(title, loc="left", color=t["ink"], fontsize=plot.LABEL + 1, fontweight="bold")
        ax.set_xlabel("the other tool's, as a multiple of zpx's, log scale", color=t["ink2"], fontsize=plot.LABEL)
    handles = [
        Line2D([0], [0], color=ZPX, linewidth=1.6, linestyle=(0, (4, 3)), label="zpx (1x)"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=7, markerfacecolor=t["ink2"], markeredgecolor=t["ink2"],
               label="fastest tool that does the whole job"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=7, markerfacecolor=t["page"], markeredgecolor=t["ink2"],
               markeredgewidth=1.4, label="fastest tool that does part of it"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=plot.LABEL, labelcolor=t["ink"])
    fig.subplots_adjust(left=0.235, right=0.985, top=1 - 1.2 / fig.get_figheight(), bottom=1.0 / fig.get_figheight(), wspace=0.04)
    # Both panels end where the longest label just fits, so the scale is the same and no room is left over.
    low = 0.72
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    reach = 0.0
    for ax, far, number, name in labels:
        room = ax.get_window_extent(renderer).width
        need = name.get_window_extent(renderer).x1 - number.get_window_extent(renderer).x0 + 11 * fig.dpi / 72 + 6
        reach = max(reach, math.log(far / low) * room / (room - need))
    for ax in axes:
        ax.set_xlim(low, low * math.exp(reach))
    return fig


def isocost(tables, theme):
    """Every tool of every suite on one plane: wall time and peak memory as multiples of zpx's. A faint mark per
    input, a large mark at the geometric mean, whiskers for the 95% interval of that mean, an ellipse where about
    half the inputs fall, curves of equal cost C = (time + memory) / 2, and the front of tools nothing beats on both."""
    t = THEMES[theme]
    tools = table(tables, "tools.tsv")
    points = [p for p in table(tables, "points.tsv") if p["look"] in ("main", "param", "scaling")]
    if not tools:
        return None
    fig, ax = plt.subplots(figsize=(plot.WIDTH, 8.6))
    fig.subplots_adjust(left=0.095, right=0.975, top=0.848, bottom=0.18)
    style(ax, t)
    ax.grid(True, color=t["grid"], linewidth=0.6)
    ax.set_xscale("log")
    ax.set_yscale("log")
    extent, means, marks = [(1.0, 1.0)], [], []
    for row in tools:
        color = row[theme]
        marker = MARKERS.get(row["shape"], "o")
        face = t["page"] if row["class"] == "descriptive" else color
        cloud = [(float(p["time"]), float(p["memory"])) for p in points if (p["suite"], p["lane"]) == (row["suite"], row["lane"])]
        lx, ly = np.log([x for x, _ in cloud]), np.log([y for _, y in cloud])
        gx, gy = float(row["time"]), float(row["memory"])
        extent += cloud
        for x, y in cloud:
            ax.plot([x], [y], marker=marker, markersize=4.2, linestyle="none", alpha=0.35, markerfacecolor=face,
                    markeredgecolor=color, markeredgewidth=0.8, zorder=2)
        n = len(cloud)
        if n >= 2:
            half = plot.t95(n - 1) / math.sqrt(n)
            hx, hy = half * lx.std(ddof=1), half * ly.std(ddof=1)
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
                ax.fill(ex, ey, facecolor=color, alpha=0.07, edgecolor="none", zorder=1.2)
                ax.plot(ex, ey, color=color, linewidth=0.8, alpha=0.5, zorder=1.3)
                extent += [(ex.min(), ey.min()), (ex.max(), ey.max())]
        marks.append(ax.plot([gx], [gy], marker=marker, markersize=10, linestyle="none", markerfacecolor=face,
                             markeredgecolor=color, markeredgewidth=1.5, zorder=4)[0])
        means.append((gx, gy, f"{short(row['label'])}, {row['suite']}"))
    xs, ys = [p[0] for p in extent], [p[1] for p in extent]
    x_lo, x_hi = min(xs) / 1.7, max(xs) * 1.6
    y_lo, y_hi = min(ys) / 1.7, max(ys) * 1.6
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(y_lo, y_hi)
    ax.add_patch(Rectangle((x_lo, y_lo), 1 - x_lo, 1 - y_lo, facecolor=t["region"], edgecolor="none", zorder=0))
    # Equal-cost curves through readable levels between the cheapest and dearest corner.
    levels = [c for c in (m * 10 ** e for e in range(0, 4) for m in (1, 2, 5)) if (x_lo + y_lo) / 2 < c < (x_hi + y_hi) / 2.4]
    if len(levels) > 6:
        levels = sorted({levels[round(i * (len(levels) - 1) / 5)] for i in range(6)})
    grid = np.exp(np.linspace(math.log(x_lo), math.log(x_hi), 400))
    for cost in levels:
        curve = 2 * cost - grid
        keep = (curve > y_lo) & (curve < y_hi)
        if keep.sum() < 2:
            continue
        ax.plot(grid[keep], curve[keep], color=t["muted"], linewidth=0.7, linestyle=(0, (4, 3)), alpha=0.8, zorder=1)
        room = keep & (grid > x_lo * 1.08)
        if room.any():
            at = np.flatnonzero(room)[0]
            ax.text(grid[at], curve[at], f"C={cost:g}", fontsize=plot.NOTE - 1, color=t["muted"], va="center", zorder=1.4,
                    bbox=dict(boxstyle="round,pad=0.12", facecolor=t["page"], edgecolor="none"))
    ax.axvline(1, color=ZPX, linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)
    ax.axhline(1, color=ZPX, linestyle="--", linewidth=0.9, alpha=0.7, zorder=1)
    # The front: the tools nothing beats on both measures, zpx among them.
    every = [(1.0, 1.0)] + [(x, y) for x, y, _ in means]
    front = sorted(p for p in every if not any(q != p and q[0] <= p[0] and q[1] <= p[1] for q in every))
    if len(front) > 1:
        ax.plot([p[0] for p in front], [p[1] for p in front], color=t["ink2"], linewidth=1.1, zorder=3.5)
    marks.append(ax.plot([1], [1], marker="o", markersize=11, linestyle="none", markerfacecolor=ZPX, markeredgecolor=t["ink"], zorder=5)[0])
    means.append((1.0, 1.0, "zpx"))

    ticks = plot.log_ticks(ax, "x", x_lo, x_hi)
    ax.set_xticklabels([times(v) for v in ticks])
    ticks = plot.log_ticks(ax, "y", y_lo, y_hi)
    ax.set_yticklabels([times(v) for v in ticks])
    ax.minorticks_off()
    ax.set_xlabel("wall time, as a multiple of zpx's (log)", color=t["ink2"], fontsize=plot.LABEL)
    ax.set_ylabel("peak memory, as a multiple of zpx's (log)", color=t["ink2"], fontsize=plot.LABEL)

    # A number beside each mean, in order of cost, at the first diagonal offset clear of marks and numbers;
    # the key under the plot gives each number its tool, suite, and ratios.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    taken = [m.get_window_extent(renderer).expanded(1.1, 1.1) for m in marks]
    order = sorted(range(len(means) - 1), key=lambda i: means[i][0] + means[i][1])
    offsets = ((8, 8, "left", "bottom"), (-8, 8, "right", "bottom"), (8, -8, "left", "top"), (-8, -8, "right", "top"),
               (13, 13, "left", "bottom"), (-13, 13, "right", "bottom"), (13, -13, "left", "top"), (-13, -13, "right", "top"))
    entries = []
    for rank, i in enumerate(order, 1):
        x, y, name = means[i]
        for dx, dy, ha, va in offsets:
            text = ax.annotate(str(rank), (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va, color=t["ink"],
                               fontsize=plot.NOTE, fontweight="bold", zorder=6,
                               bbox=dict(boxstyle="round,pad=0.14", facecolor=t["page"], edgecolor="none", alpha=0.85))
            box = text.get_window_extent(renderer)
            if not any(box.overlaps(other) for other in taken):
                break
            text.remove()
        else:
            text = ax.annotate(str(rank), (x, y), xytext=(8, 8), textcoords="offset points", color=t["ink"],
                               fontsize=plot.NOTE, fontweight="bold", zorder=6)
            box = text.get_window_extent(renderer)
        taken.append(box)
        line = marks[i]
        mark = DrawingArea(11, 10, 0, 0)
        mark.add_artist(Line2D([5.5], [5], linestyle="none", marker=line.get_marker(), markersize=7,
                               markerfacecolor=line.get_markerfacecolor(), markeredgecolor=line.get_markeredgecolor()))
        number = DrawingArea(15, 10, 0, 0)
        number.add_artist(Text(15, 1.2, str(rank), ha="right", color=t["ink"], fontsize=plot.LABEL - 1, fontweight="bold"))
        entries.append(HPacker(align="baseline", pad=0, sep=4, children=[
            number, mark,
            TextArea(name, textprops=dict(color=t["ink"], fontsize=plot.LABEL - 1)),
            TextArea(f"({times(x)} time, {times(y)} memory)", textprops=dict(color=t["ink2"], fontsize=plot.LABEL - 3, style="italic"))]))
    ax.annotate("zpx", (1, 1), xytext=(9, 7), textcoords="offset points", color=t["ink"], fontsize=plot.NOTE + 1,
                fontweight="bold", zorder=6)
    # The key reads down its columns, so neighbours in cost sit together.
    columns = 3
    deep = -(-len(entries) // columns)
    key = HPacker(align="top", pad=0, sep=14, children=[
        VPacker(children=entries[c * deep:(c + 1) * deep], align="left", pad=0, sep=5) for c in range(columns)])
    fig.add_artist(AnchoredOffsetbox(loc="lower center", child=key, bbox_to_anchor=(0.5, 0.012),
                                     bbox_transform=fig.transFigure, frameon=False, pad=0, borderpad=0))

    corner = [name for x, y, name in means if name != "zpx" and x < 1 and y < 1]
    head(fig, t, "Time and memory against zpx",
         "Every tool of every suite, on every timed input. Faint marks: one input; large marks: the geometric mean over\n"
         "a tool's inputs; whiskers: 95% interval of that mean; ellipse: where about half its inputs fall; hollow: a tool that\n"
         "does part of the job; numbers: the key below, in order of cost. Dashed curves: equal cost C = (time + memory) / 2.\n"
         + ("The tinted corner, faster and smaller than zpx, is empty." if not corner
            else "In the tinted corner, faster and smaller than zpx: " + ", ".join(corner) + "."))
    return fig


def memory(tables, theme):
    """Peak memory against database size, one panel per job: zpx beside every other tool."""
    t = THEMES[theme]
    rows = table(tables, "memory.tsv")
    panels = list(dict.fromkeys(row["panel"] for row in rows))
    if not panels:
        return None
    columns = 3
    lines_of = -(-len(panels) // columns)
    fig, grid = plt.subplots(lines_of, columns, figsize=(plot.WIDTH, 3.05 * lines_of + 1.0), sharey=True, squeeze=False)
    for spare in grid.flat[len(panels):]:
        spare.set_visible(False)
    axes = list(grid.flat[:len(panels)])
    head(fig, t, "Peak memory as the database grows",
         "Swiss-Prot in nested tiers, one CPU. A level line is a tool whose memory does not depend on the size of the database.",
         top=0.98)
    values = [int(row["kib"]) / 1024 for row in rows]
    ends = []
    for ax, panel in zip(axes, panels):
        style(ax, t)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.grid(True, color=t["grid"], linewidth=0.6)
        lines = {}
        for row in rows:
            if row["panel"] == panel:
                lines.setdefault(row["label"], []).append((int(row["bytes"]) / 2**20, int(row["kib"]) / 1024))
        for label, pts in lines.items():
            pts.sort()
            subject = label == "zpx"
            ax.plot([p[0] for p in pts], [p[1] for p in pts], color=ZPX if subject else t["muted"], linewidth=2.4 if subject else 1.4,
                    marker="o", markersize=4.5 if subject else 3.5, zorder=4 if subject else 3)
            ends.append((ax, pts[-1], short(label), subject))
        ax.set_title(panel, loc="left", color=t["ink"], fontsize=plot.LABEL, fontweight="bold")
        ax.set_xticks([1, 10, 100])
        ax.set_xticklabels(["1", "10", "100"])
        ax.tick_params(labelbottom=True)
        ax.minorticks_off()
        ax.set_xlabel("database, MiB", color=t["ink2"], fontsize=plot.LABEL)
    plot.plain_log(axes[0], "y", min(values) * 0.6, max(values) * 1.8)
    for ax in grid[:, 0]:
        ax.set_ylabel("peak memory, MiB", color=t["ink2"], fontsize=plot.LABEL)
    fig.subplots_adjust(left=0.075, right=0.99, top=1 - 0.95 / fig.get_figheight(), bottom=0.55 / fig.get_figheight(),
                        wspace=0.06, hspace=0.42)
    # A name right of each line's last point, names in one panel kept a line apart; every panel ends where the
    # longest name just fits, so the size scale is the same in all of them.
    low, last = 0.7, max(end[0] for _, end, _, _ in ends)
    for ax in axes:
        ax.set_xlim(low, last * 100)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    gap, apart, reach = 8, (plot.NOTE + 2.5) * fig.dpi / 72, 0.0
    for ax in axes:
        mine = sorted((ax.transData.transform(end)[1], end, name, subject) for a, end, name, subject in ends if a is ax)
        heights = [m[0] for m in mine]
        for _ in range(50):
            for i in range(1, len(heights)):
                short_by = apart - (heights[i] - heights[i - 1])
                if short_by > 0:
                    heights[i - 1] -= short_by / 2
                    heights[i] += short_by / 2
        for height, (at, end, name, subject) in zip(heights, mine):
            text = ax.annotate(name, end, xytext=(gap, (height - at) * 72 / fig.dpi), textcoords="offset points", va="center",
                               color=t["ink"], fontsize=plot.NOTE, fontweight="bold" if subject else None)
            room = ax.get_window_extent(renderer).width
            need = text.get_window_extent(renderer).width + gap * fig.dpi / 72 + 4
            reach = max(reach, math.log(end[0] / low) * room / (room - need))
    for ax in axes:
        ax.set_xlim(low, low * math.exp(reach))
        ax.spines["bottom"].set_bounds(low, last)
    return fig


def malformed(tables, theme):
    """What each tool does with the malformed inputs it is given, over every suite it is in."""
    t = THEMES[theme]
    rows = table(tables, "malformed.tsv")
    if not rows:
        return None
    fig, ax = plt.subplots(figsize=(plot.WIDTH, 0.42 * len(rows) + 2.0))
    head(fig, t, "What each tool does with a malformed protein database",
         "Small FASTA files a reader must refuse: text before the first header, an empty identifier, a control byte,\n"
         "a byte that is not a letter in a sequence. Each tool counts on every suite it is in.", top=0.97)
    style(ax, t)
    for index, row in enumerate(rows):
        given = int(row["given"])
        left = 0.0
        for verdict in ("refused", "passed", "crashed"):
            share = int(row[verdict]) / given
            if share:
                # A gap in the page color between segments.
                ax.barh(index, share, left=left, height=0.62, color=STATUS[verdict], edgecolor=t["page"], linewidth=1.5)
            left += share
        ax.text(1.02, index, f"{row['refused']} of {given}", color=t["ink"], fontsize=plot.NOTE, va="center",
                fontweight="bold" if row["tool"] == "zpx" else None)
    ax.text(1.02, -0.72, "refused", color=t["ink2"], fontsize=plot.NOTE, va="center")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([row["tool"] for row in rows], color=t["ink"], fontsize=plot.LABEL)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.set_xlim(0, 1.13)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xticklabels(["0", "25%", "50%", "75%", "100%"])
    ax.grid(True, axis="x", color=t["grid"], linewidth=0.6)
    ax.set_xlabel("share of the malformed inputs the tool was given", color=t["ink2"], fontsize=plot.LABEL)
    names = {"refused": "refused", "passed": "passed it on, exit 0", "crashed": "crashed"}
    fig.legend(handles=[Patch(facecolor=STATUS[v], label=names[v]) for v in names], loc="lower center", ncol=3,
               frameon=False, fontsize=plot.LABEL, labelcolor=t["ink"])
    fig.subplots_adjust(left=0.2, right=0.985, top=1 - 1.05 / fig.get_figheight(), bottom=0.95 / fig.get_figheight())
    return fig


FIGURES = (("01-jobs", jobs), ("02-isocost", isocost), ("03-memory", memory), ("04-malformed", malformed))


def main(argv):
    if len(argv) != 3:
        sys.exit("usage: summary.py TABLE_DIR FIGURE_DIR")
    os.makedirs(argv[2], exist_ok=True)
    for stem, draw in FIGURES:
        for theme in THEMES:
            fig = draw(argv[1], theme)
            if fig is not None:
                plot.save(fig, argv[2], stem, theme)
        print(stem)


if __name__ == "__main__":
    main(sys.argv)
