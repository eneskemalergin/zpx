"""Writes a suite's REPORT.md and its figure from one run's results.

A suite's report.py fills a `Suite` and calls `write_report`. A run's results directory holds
provenance.tsv, agreement.log, and per workload WORKLOAD.json (zebrac's) and WORKLOAD.labels (one
tool label per command, in order). Only the tools the suite lists are reported. The figure goes
to the suite's results/figures/, the one tracked part of results/.
"""

import dataclasses
import json
import math
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator  # noqa: E402

BASELINE = "zpx"

# Each tool's color: zpx in Zig's orange, Sage in rust, OpenMS in pink, the Python packages in
# Python's blue and yellow. pyOpenMS is OpenMS in Python: Python's yellow, hatched in OpenMS pink.
STYLES = {
    "zpx": {"color": "#f7a41d"},
    "Sage": {"color": "#8b3a1a"},
    "OpenMS": {"color": "#d6338a"},
    "Pyteomics": {"color": "#3776ab"},
    "pyOpenMS": {"color": "#ffd43b", "hatch": "///", "hatch_color": "#d6338a"},
}
ORDER = ["zpx", "Sage", "OpenMS", "Pyteomics", "pyOpenMS"]


def family(tool):
    return next((name for name in sorted(STYLES, key=len, reverse=True) if tool.startswith(name)), tool)


@dataclasses.dataclass
class Suite:
    directory: pathlib.Path
    title: str
    overview: str
    timed: list
    # (label as in run.sh, version, what the tool does)
    tools: list
    agreement: str
    # (workload, heading, what it is)
    workloads: list
    notes: list = dataclasses.field(default_factory=list)
    sections: list = dataclasses.field(default_factory=list)


def latest(suite_dir):
    results = pathlib.Path(suite_dir) / "results"
    return results / (results / "LATEST").read_text().strip()


def provenance(results):
    pairs = [line.split("\t", 1) for line in (results / "provenance.tsv").read_text().splitlines() if "\t" in line]
    return dict(pairs)


def load_workload(results, workload, keep=None):
    """One row per tool: means and standard deviations of wall (s), peak RSS (MiB), minor faults."""
    labels = (results / f"{workload}.labels").read_text().split("\n")[:-1]
    data = json.loads((results / f"{workload}.json").read_text())
    rows = []
    for label, result in zip(labels, data["results"]):
        if keep is not None and label not in keep:
            continue
        rows.append({
            "tool": label,
            "samples": result["sample_count"],
            "failed": result["failed_sample_count"],
            "wall": result["wall_time"]["mean"] / 1e9,
            "wall_sd": result["wall_time"]["std_dev"] / 1e9,
            "rss": result["peak_rss"]["mean"] / 2**20,
            "rss_sd": result["peak_rss"]["std_dev"] / 2**20,
            "faults": result["minor_faults"]["mean"],
            "faults_sd": result["minor_faults"]["std_dev"],
        })
    return rows


def seconds(value):
    return f"{value:,.0f}" if value >= 100 else f"{value:.2f}" if value >= 1 else f"{value:.3f}"


def megabytes(value):
    return f"{value:,.0f}" if value >= 100 else f"{value:.1f}"


def count(value):
    return f"{value:,.0f}"


def ratio(value, base):
    if base <= 0:
        return "n/a"
    r = value / base
    return f"{r:,.0f}×" if r >= 100 else f"{r:.1f}×" if r >= 10 else f"{r:.2f}×"


def mean_spread(value, mean, deviation):
    """`mean ± deviation`, the deviation with the mean's decimal places."""
    text = value(mean)
    places = len(text.split(".")[1]) if "." in text else 0
    return f"{text} ± {deviation:,.{places}f}"


def table(header, rows, align):
    """A Markdown table whose source columns line up: `align` holds "l" or "r" per column."""
    widths = [max(4, max(len(str(cell)) for cell in column)) for column in zip(header, *rows)]

    def line(cells):
        return "| " + " | ".join(str(c).ljust(w) if a == "l" else str(c).rjust(w) for c, w, a in zip(cells, widths, align)) + " |"

    rule = "| " + " | ".join(":" + "-" * (w - 1) if a == "l" else "-" * (w - 1) + ":" for w, a in zip(widths, align)) + " |"
    return "\n".join([line(header), rule] + [line(row) for row in rows])


# Name, unit, ratio column header, and number format of each measure.
METRICS = {
    "wall": ("Wall time", "s", "Time ×", seconds),
    "rss": ("Peak RSS", "MiB", "RSS ×", megabytes),
    "faults": ("Minor page faults", "count", "Faults ×", count),
}

# How provenance.tsv keys read in the report.
LABELS = {
    "zpx": "zpx", "commit": "Source commit", "zig": "Zig", "zebrac": "zebrac", "sage": "Sage", "openms": "OpenMS",
    "python": "Python", "pyteomics": "Pyteomics", "pyopenms": "pyOpenMS", "cpu": "CPU", "kernel": "Kernel",
    "pinned_cpu": "Pinned to CPU", "runs": "Minimum runs", "warmup": "Warmup runs", "duration_ms": "Sampling time per command (ms)",
    "date": "Date (UTC)", "inputs": "Inputs",
}


class Report:
    def __init__(self, suite):
        self.suite = suite
        self.results = latest(suite.directory)
        self.info = provenance(self.results)
        self.tables = 0
        keep = {label for label, _, _ in suite.tools}
        self.runs = [(name, label, load_workload(self.results, name, keep)) for name, label, _ in suite.workloads
                     if (self.results / f"{name}.json").exists()]
        tools = []
        for _, _, rows in self.runs:
            tools += [r["tool"] for r in rows if r["tool"] not in tools]
        rank = {name: index for index, name in enumerate(ORDER)}
        self.tools = sorted(tools, key=lambda t: rank.get(family(t), len(ORDER)))

    def caption(self, text):
        self.tables += 1
        return f"**Table {self.tables}:** {text}"

    def grid(self, key):
        """Workloads as rows, tools as columns, mean ± standard deviation in each cell."""
        value = METRICS[key][3]
        rows = []
        for _, label, measured in self.runs:
            by_tool = {r["tool"]: r for r in measured}
            rows.append([label] + [mean_spread(value, by_tool[t][key], by_tool[t][key + "_sd"]) if t in by_tool else "n/a" for t in self.tools])
        return table(["Workload"] + self.tools, rows, "l" + "r" * len(self.tools))

    def ratios(self, key):
        _, unit, header, value = METRICS[key]
        rows = []
        for _, label, measured in self.runs:
            base = next(r for r in measured if r["tool"] == BASELINE)
            rows += [[label, r["tool"], value(base[key]), value(r[key]), ratio(r[key], base[key])] for r in measured if r["tool"] != BASELINE]
        return table(["Workload", "Tool", f"zpx ({unit})", f"Tool ({unit})", header], rows, "llrrr")

    def metric_section(self, key, heading, text):
        name, unit, _, _ = METRICS[key]
        grid = self.grid(key)
        out = [f"## {heading}\n", text + "\n", self.caption(f"{name} ({unit}), mean ± standard deviation over the runs.") + "\n", grid + "\n"]
        if "n/a" in grid:
            out.append("n/a: the tool was not run on that workload; [Workloads](#workloads) says why.\n")
        self.tables += 1
        summary = f"<strong>Table {self.tables}:</strong> {name} of each tool as a multiple of zpx's."
        out += ["<details>", f"<summary>{summary}</summary>\n", self.ratios(key) + "\n", "</details>\n"]
        return out

    def figure(self, path):
        keys = list(METRICS)
        plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold"})
        fig, axes = plt.subplots(1, len(keys), figsize=(5.2 * len(keys), 4.6))
        # A fixed bar width, so one workload's bars are as wide as four workloads' are.
        width = min(0.82 / len(self.tools), 0.17)
        legend = {}
        for axis, key in zip(axes, keys):
            name, unit = METRICS[key][:2]
            lowest = min(r[key] for _, _, rows in self.runs for r in rows)
            for index, tool in enumerate(self.tools):
                style = STYLES.get(family(tool), {"color": "#7f7f7f"})
                offset = (index - (len(self.tools) - 1) / 2) * width
                for position, (_, _, rows) in enumerate(self.runs):
                    by_tool = {r["tool"]: r for r in rows}
                    if tool not in by_tool:
                        continue
                    row, base = by_tool[tool], by_tool[BASELINE]
                    bar = axis.bar(position + offset, row[key], width, yerr=row[key + "_sd"], color=style["color"],
                                   edgecolor=style.get("hatch_color", "#333333"), hatch=style.get("hatch"), linewidth=0.6,
                                   error_kw={"elinewidth": 0.8, "capsize": 2, "ecolor": "#333333"})
                    legend.setdefault(tool, bar)
                    if tool != BASELINE:
                        axis.annotate(ratio(row[key], base[key]), (position + offset, row[key] + row[key + "_sd"]),
                                      xytext=(0, 2), textcoords="offset points", ha="center", va="bottom", fontsize=6.5, rotation=90)
            axis.set_title(name)
            axis.set_xticks(range(len(self.runs)), [label.replace(", ", "\n") for _, label, _ in self.runs])
            axis.set_xlim(-0.6, len(self.runs) - 0.4)
            axis.set_yscale("log")
            axis.yaxis.set_major_locator(LogLocator(base=10))
            axis.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}" if v >= 1 else f"{v:g}"))
            axis.set_ylabel(f"{unit}, log scale")
            # From a decade at least 2 times below the smallest bar, so it shows; room above the
            # tallest for its label.
            axis.set_ylim(10 ** math.floor(math.log10(lowest / 2)), axis.get_ylim()[1] * 4)
            axis.grid(axis="y", which="major", color="#dddddd", linewidth=0.6)
            axis.set_axisbelow(True)
            axis.spines[["top", "right"]].set_visible(False)
        fig.legend(list(legend.values()), list(legend), loc="upper center", ncol=len(legend), frameon=False)
        fig.tight_layout(rect=(0, 0, 1, 0.92))
        fig.savefig(path, dpi=200)
        plt.close(fig)

    def write(self):
        suite, info = self.suite, self.info
        figures = suite.directory / "results" / "figures"
        figures.mkdir(parents=True, exist_ok=True)
        out = ["<!-- markdownlint-disable MD013 MD033 MD041 -->\n", f"# {suite.title}\n",
               f"_Generated by `bench/{suite.directory.name}/report.py` from the zebrac results of one run._\n"]
        if info.get("mode") == "quick":
            out.append(f"> [!WARNING]\n> Bring-up run (`--quick`): {info.get('inputs', '')} and fewer runs, not the inputs the workloads name. It checks the suite; it is not a result.\n")
        failed = [f"{label}: {r['tool']}" for _, label, rows in self.runs for r in rows if r["failed"]]
        if failed:
            out.append(f"> [!CAUTION]\n> Some runs failed and still count in the means: {', '.join(failed)}.\n")
        out += ["## Overview\n", suite.overview + "\n", "**What is timed**\n", "\n".join(f"- {line}" for line in suite.timed) + "\n"]
        out += ["## What each tool does\n", "\n".join(f"- **{label}** ({version}): {text}" for label, version, text in suite.tools) + "\n"]
        log = self.results / "agreement.log"
        passed = log.exists() and "ALL PASSED" in log.read_text()
        out += ["## Agreement\n", f"Status: **{'ALL PASSED' if passed else 'not run'}**. {suite.agreement}\n"]
        if log.exists():
            out.append("```text\n" + log.read_text().strip() + "\n```\n")
        out += ["## Run provenance\n", "\n".join(f"- **{LABELS.get(key, key)}:** {value}" for key, value in info.items() if key != "mode") + "\n"]
        if "sage" in info or "openms" in info:
            out.append("The pinned sources print other versions than their tags: Sage tag v0.14.7 prints 0.14.6, OpenMS release/3.5.0 prints 3.6.0 (`tools/versions.sh`).\n")
        identity = suite.directory.parent / "shared" / "data" / "IDENTITY.tsv"
        if identity.exists():
            names = set(info.get("inputs", "").split(", "))
            rows = [line.split("\t") for line in identity.read_text().splitlines()[1:]]
            rows = [[r[0], f"{int(r[3]):,}", f"{int(r[4]):,}", f"{int(r[2]) / 2**20:.1f}", r[6]] for r in rows if r[1] in names]
            out += [self.caption("Inputs, from `bench/shared/data/IDENTITY.tsv`.") + "\n",
                    table(["Dataset", "Records", "Residues", "MiB", "UniProt release"], rows, "lrrrl") + "\n"]
        out += ["## Workloads\n", "\n".join(f"- **{label}:** {text}" for name, label, text in suite.workloads
                                               if (self.results / f"{name}.json").exists()) + "\n"]
        out += ["Each ratio below is a tool's mean over zpx's on the same workload, $r = \\bar{x}_{\\mathrm{tool}} / \\bar{x}_{\\mathrm{zpx}}$. Above 1×, the tool takes more time, memory, or page faults than zpx.\n"]
        out += self.metric_section("wall", "Wall time", "Mean wall time of one process, its standard output discarded.")
        out += self.metric_section("rss", "Memory", "Peak resident set of the timed process. Zebrac starts it directly, not through a shell.")
        out += self.metric_section("faults", "Page faults", "Minor page faults of the same processes.")
        self.figure(figures / "perf.png")
        out += ["## Figure\n", "**Figure 1:** Wall time, peak RSS, and minor page faults by workload and tool.\n", "![Figure 1](results/figures/perf.png)\n",
                "**Reading Figure 1**\n",
                "- Facets: wall time, peak RSS, and minor page faults. Every y-axis is logarithmic: the tools differ by up to three orders of magnitude.\n"
                "- Bars: zpx in Zig's orange; Sage in rust; OpenMS in pink; Pyteomics in Python's blue; pyOpenMS in Python's yellow, hatched in OpenMS pink.\n"
                "- Labels: each tool's ratio to zpx on that workload. A missing bar: the tool was not run there.\n"
                "- Error bars: one standard deviation.\n"]
        for heading, markdown in suite.sections:
            out += [f"## {heading}\n", markdown.strip() + "\n"]
        if suite.notes:
            out += ["## Notes\n", "\n".join(f"- {line}" for line in suite.notes) + "\n"]
        (suite.directory / "REPORT.md").write_text("\n".join(out))
        print(f"wrote {suite.directory / 'REPORT.md'}")


def write_report(suite):
    Report(suite).write()
