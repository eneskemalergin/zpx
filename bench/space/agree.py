"""Checks Sage's peptide database against `zpx space` built from the same definition.

    python -I -B agree.py ZPX.tsv SAGE.tsv

zpx runs with `--identity exact`; SAGE.tsv is `sage-space DATABASE.json tsv`. Targets are
compared directly: the same peptidoforms, each held by the same number of proteins, masses within
1 ppm (Sage sums f32 masses). Sage's decoys are reproduced from zpx's targets before comparing:
Sage reverses each target's interior and keeps both ends, and drops a decoy whose residues equal
any target's. Prints one line per check; exits 1 on a mismatch.
"""

import re
import sys


def pieces(text):
    """Residues with their bracketed modification; terminal groups split off."""
    n_group = c_group = ""
    if text.startswith("["):
        close = text.index("]-")
        n_group, text = text[: close + 2], text[close + 2:]
    dash = text.rfind("-[")
    if dash >= 0:
        text, c_group = text[:dash], text[dash:]
    out, at = [], 0
    while at < len(text):
        end = at + 1
        if end < len(text) and text[end] == "[":
            end = text.index("]", end) + 1
        out.append(text[at:end])
        at = end
    return n_group, out, c_group


def sage_reverse(text):
    n_group, residues, c_group = pieces(text)
    if len(residues) > 2:
        residues = [residues[0]] + residues[1:-1][::-1] + [residues[-1]]
    return n_group + "".join(residues) + c_group


def bare(text):
    return re.sub(r"\[[^\]]*\]", "", text).replace("-", "")


def main(zpx_path, sage_path):
    targets = {}
    with open(zpx_path) as zpx:
        col = {name: i for i, name in enumerate(zpx.readline().rstrip("\n").split("\t"))}
        for line in zpx:
            row = line.rstrip("\n").split("\t")
            if row[col["role"]] == "target":
                targets[row[col["peptidoform"]]] = (float(row[col["mass"]]), int(row[col["records"]]))
    sage_targets, sage_decoys = {}, set()
    with open(sage_path) as sage:
        for line in sage:
            row = line.rstrip("\n").split("\t")
            if row[0] == "1":
                sage_targets[row[1]] = (float(row[2]), int(row[3]))
            else:
                sage_decoys.add(row[1])
    failed = False

    def check(ok, text):
        nonlocal failed
        failed |= not ok
        print(f"{'pass' if ok else 'FAIL'}  {text}")

    check(targets.keys() == sage_targets.keys(), f"targets: zpx {len(targets):,}, Sage {len(sage_targets):,}, "
          f"only zpx {len(targets.keys() - sage_targets.keys())}, only Sage {len(sage_targets.keys() - targets.keys())}")
    shared = targets.keys() & sage_targets.keys()
    worst = max((abs(targets[t][0] - sage_targets[t][0]) / targets[t][0] * 1e6 for t in shared), default=0.0)
    check(worst < 1, f"masses: largest difference {worst:.3f} ppm")
    differing = sum(targets[t][1] != sage_targets[t][1] for t in shared)
    check(differing == 0, f"proteins holding each target: {differing} differing")
    residues = {bare(t) for t in targets}
    expected = {d for d in map(sage_reverse, targets) if bare(d) not in residues}
    check(expected == sage_decoys, f"decoys reproduced from zpx's targets: {len(expected):,}, Sage {len(sage_decoys):,}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main(*sys.argv[1:])
