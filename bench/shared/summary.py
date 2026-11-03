"""Writes the summary table of bench/README.md from each suite's latest run.

    tools/venv/bin/python -I -B bench/shared/summary.py

The table sits between the `summary` markers in bench/README.md; everything else in the file is
kept. One row per workload: zpx's time and memory, and the fastest peer's with their ratios.
"""

import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import report  # noqa: E402

BENCH = pathlib.Path(__file__).resolve().parent.parent
SUITES = [
    ("digest", [("full", "Tryptic peptides, human"), ("semi", "Semi-tryptic peptides, human"), ("large", "Tryptic peptides, Swiss-Prot")]),
    ("forms", [("forms", "Peptidoforms, human")]),
    ("decoy", [("reverse", "Reversed decoys, human"), ("pseudo", "Peptide-reversed decoys, human"),
               ("shuffle", "Shuffled decoys, human"), ("large", "Peptide-reversed decoys, Swiss-Prot")]),
    ("check", [("proteome", "Database check, human"), ("codes", "Database check, mouse"), ("large", "Database check, Swiss-Prot")]),
    ("space", [("tryptic", "Search space, human")]),
]


def main():
    rows = []
    for suite, workloads in SUITES:
        try:
            results = report.latest(BENCH / suite)
        except FileNotFoundError:
            continue
        if report.provenance(results).get("mode") != "full":
            continue
        for name, label in workloads:
            if not (results / f"{name}.json").exists():
                continue
            measured = report.load_workload(results, name)
            ours = next(r for r in measured if r["tool"] == "zpx")
            # Only the other tools: zpx's own extra commands are not compared.
            others = [r for r in measured if not r["tool"].startswith("zpx")]
            if not others:
                continue
            best = min(others, key=lambda r: r["wall"])
            rows.append([f"[{suite}]({suite}/REPORT.md)", label, report.seconds(ours["wall"]), report.megabytes(ours["rss"]), best["tool"],
                         report.seconds(best["wall"]), report.megabytes(best["rss"]), report.ratio(best["wall"], ours["wall"]), report.ratio(best["rss"], ours["rss"])])
    header = ["Suite", "Workload", "zpx (s)", "zpx (MiB)", "Fastest other tool", "Tool (s)", "Tool (MiB)", "Time ×", "RSS ×"]
    table = report.table(header, rows, "llrrlrrrr")
    readme = BENCH / "README.md"
    # The block between the markers may be empty, as it is before the first summary.
    text = re.sub(r"(<!-- summary -->\n)(?:.*?\n)?(<!-- /summary -->)", lambda m: m.group(1) + table + "\n" + m.group(2), readme.read_text(), flags=re.S)
    readme.write_text(text)
    print(table)


if __name__ == "__main__":
    main()
