#!/usr/bin/env python3
"""zpx's search space, read from `zpx space` TSV on standard input, as the space suite's rows in
one tool's convention (CONVENTION, sage or crux).

    python -I -B space_facts.py sage|crux < zpx-space.tsv

`T TAB peptidoform TAB proteins TAB mass` for each target, the mass to 0.001 Da. Sage's decoys are
made from the targets as Sage makes them: each peptide's interior reversed, both ends kept, and a
decoy whose residues equal any target's dropped; `D TAB peptidoform` each. Crux reshuffles decoys
that collide, so its targets alone are written, with fixed modifications left out and variable
ones without their sign, as Crux writes them.
"""

import re
import sys


def pieces(text):
    """Residues, each with the bracketed modification that follows it."""
    out, at = [], 0
    while at < len(text):
        end = at + 1
        if end < len(text) and text[end] == "[":
            end = text.index("]", end) + 1
        out.append(text[at:end])
        at = end
    return out


def bare(text):
    return re.sub(r"\[[^\]]*\]", "", text)


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("sage", "crux"):
        sys.exit("usage: space_facts.py sage|crux < zpx-space.tsv")
    convention = sys.argv[1]
    # The table starts with the line recording its set definition, then the column header.
    line = sys.stdin.readline()
    while line.startswith("#"):
        line = sys.stdin.readline()
    header = line.rstrip("\n").split("\t")
    col = {name: i for i, name in enumerate(header)}
    targets = []
    for line in sys.stdin:
        row = line.rstrip("\n").split("\t")
        if row[col["role"]] != "target":
            continue
        form = row[col["peptidoform"]]
        if convention == "crux":
            form = form.replace("C[+57.0216]", "C").replace("[+", "[")
        records, mass = row[col["records"]], float(row[col["mass"]])
        print(f"T\t{form}\t{records}\t{mass:.3f}")
        if convention == "sage":
            targets.append(form)
    residues = {bare(form) for form in targets}
    for form in targets:
        p = pieces(form)
        if len(p) > 2:
            p = [p[0]] + p[1:-1][::-1] + [p[-1]]
        decoy = "".join(p)
        if bare(decoy) not in residues:
            print(f"D\t{decoy}")


if __name__ == "__main__":
    main()
