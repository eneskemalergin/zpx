"""Checks OpenMS FileInfo's and the Pyteomics recount's facts against zpx check's report.

    python -I -B agree.py ZPX_REPORT.json FILEINFO_OUTPUT PYTHON_OUTPUT.json

Compared: records, residues, the count of every residue letter, and duplicate sequences (the
count beyond the first of each) in all three; duplicate identifiers between zpx and the recount
(FileInfo counts whole headers); records holding B, J, X, or Z between FileInfo and the recount
(zpx reports them per letter). Prints one line per fact; exits 1 on a mismatch.
"""

import json
import re
import sys


def fileinfo(path):
    text = open(path).read()
    number = lambda pattern: int(re.search(pattern, text, re.M).group(1))  # noqa: E731
    letters = {m.group(1): int(m.group(2)) for m in re.finditer(r"^  ([A-Za-z]):\t(\d+)$", text, re.M)}
    return {"records": number(r"^Number of sequences   : (\d+)"), "residues": number(r"^Total amino acids     : (\d+)"),
            "letters": letters, "duplicate_sequences": number(r"^# duplicated sequences: (\d+)"),
            "records_with_ambiguity": number(r"^Number of sequences with ambiguous amino acids: (\d+)")}


def main():
    zpx_report = json.load(open(sys.argv[1]))
    zpx = {"records": sum(i["records"] for i in zpx_report["inputs"]), "residues": sum(i["residues"] for i in zpx_report["inputs"]),
           "letters": {k: v for k, v in zpx_report["residues"].items() if v}, "duplicate_sequences": zpx_report["duplicates"]["sequences"],
           "duplicate_identifiers": zpx_report["duplicates"]["identifiers"]}
    openms = fileinfo(sys.argv[2])
    python = json.load(open(sys.argv[3]))
    failed = False
    for fact in ("records", "residues", "letters", "duplicate_sequences", "duplicate_identifiers", "records_with_ambiguity"):
        values = {name: source[fact] for name, source in (("zpx", zpx), ("OpenMS FileInfo", openms), ("Pyteomics recount", python)) if fact in source}
        same = len({json.dumps(v, sort_keys=True) for v in values.values()}) == 1
        failed |= not same
        shown = next(iter(values.values()))
        shown = f"{len(shown)} letters" if isinstance(shown, dict) else f"{shown:,}"
        print(f"{'pass' if same else 'FAIL'}  {fact.replace('_', ' ')}: {shown} ({', '.join(values)})" + ("" if same else f": {values}"))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
