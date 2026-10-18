"""Checks one tool's target-decoy FASTA against the input and zpx's output.

    python -I -B agree.py INPUT ZPX_OUTPUT TOOL_OUTPUT exact|last-kept|permutation|length TOOL

Every input record must appear unchanged as a target, and each target's decoy, named `rev_`
and its identifier, must be: `exact`, equal to zpx's decoy; `last-kept`, equal to zpx's
peptide-level reversal between K, R, and X except that the protein's last residue stays last
(OpenMS DecoyDatabase keeps every peptide's last residue, the final peptide's too, where zpx
reverses the final segment whole, the protein's end being no cleavage site); `permutation`, a reordering of the
target's residues; `length`, as long as the target. Records are matched by identifier, so the
order a tool writes them in does not matter. Prints one line; exits 1 on a mismatch.
"""

import sys


def records(path):
    identifier, parts = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if identifier is not None:
                    yield identifier, "".join(parts).upper()
                identifier, parts = line[1:].split(None, 1)[0] if line[1:].strip() else "", []
            else:
                parts.append(line.strip())
    if identifier is not None:
        yield identifier, "".join(parts).upper()


def last_kept(target, decoy):
    """zpx's decoy with the final segment reversed except for the protein's last residue."""
    start = max((i for i in range(1, len(target)) if target[i - 1] in "KRX"), default=0)
    if len(target) - start < 2:
        return decoy
    return decoy[:start] + target[start:-1][::-1] + target[-1]


def split(path):
    targets, decoys = {}, {}
    for identifier, sequence in records(path):
        if identifier.startswith("rev_"):
            decoys[identifier[4:]] = sequence
        else:
            targets[identifier] = sequence
    return targets, decoys


def main():
    source, zpx_path, tool_path, mode, tool = sys.argv[1:]
    expected = dict(records(source))
    targets, decoys = split(tool_path)
    _, zpx_decoys = split(zpx_path)
    problems = []
    if targets != expected:
        problems.append(f"targets differ from the input ({len(targets)} against {len(expected)})")
    if decoys.keys() != expected.keys():
        problems.append(f"decoys for {len(decoys)} of {len(expected)} records")
    for identifier, decoy in decoys.items():
        target = expected.get(identifier, "")
        ok = {"exact": decoy == zpx_decoys.get(identifier),
              "last-kept": decoy == last_kept(target, zpx_decoys.get(identifier, "")),
              "permutation": sorted(decoy) == sorted(target),
              "length": len(decoy) == len(target)}[mode]
        if not ok:
            problems.append(f"decoy of {identifier}: {decoy[:30]} (zpx {zpx_decoys.get(identifier, '')[:30]})")
            break
    if problems:
        print(f"FAIL  {tool}: " + "; ".join(problems))
        sys.exit(1)
    print(f"pass  {tool}: {len(targets)} targets unchanged, {len(decoys)} decoys {dict(exact='equal to zpx', permutation='permute their targets', length='as long as their targets')[mode] if mode != 'last-kept' else "equal to zpx's but for the protein's last residue kept"}")


if __name__ == "__main__":
    main()
