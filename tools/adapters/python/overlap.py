#!/usr/bin/env python3
"""Counts the peptides a target-decoy database's targets and decoys share, with Pyteomics or
pyOpenMS digests and Python sets: the peptide section `zpx decoy --overlap` and
`zpx check --definition` report.

    python -I -B overlap.py ENGINE decoy RULE MISSED MIN MAX FASTA REPORT
    python -I -B overlap.py ENGINE definition RULE MISSED MIN MAX TAG FASTA
    python -I -B overlap.py pyopenms entrapment FASTA

ENGINE is pyteomics, whose RULE is a cleavage regex or an `expasy_rules` name, or pyopenms, whose
RULE is an OpenMS enzyme name. Peptides are fully specific, with up to MISSED missed cleavages,
MIN to MAX residues long (MAX 0 for no bound).

decoy writes each target and its reversed decoy, named `rev_` and the identifier, as FASTA on
standard output, and the counts as JSON to REPORT. definition reads a database that already holds
its decoys, a decoy being a record whose identifier starts with TAG, and writes the counts as JSON
on standard output. The counts are distinct target and decoy peptides, those of each held by two or
more records, and target peptides also among the decoys, exactly and with I read as L, in the
shape of zpx's peptide section (`peptides`: `distinct`, `shared`, `collisions_exact`,
`collisions_il`).

entrapment writes each target, its reversed decoy, one entrapment protein named `entrap_1_` and the
identifier, made by pyOpenMS `shufflePeptides` (Trypsin, 20 attempts), and that protein's reversed
decoy. `shufflePeptides` retries a shuffle that is too like its own peptide; it does not check the
other target peptides, which zpx's entrapment generation does.
"""

import collections
import json
import sys


def records(path):
    from pyteomics import fasta

    for description, sequence in fasta.read(path):
        identifier, _, rest = (description or "").partition(" ")
        yield identifier, rest, sequence.upper()


def write(out, prefix, identifier, description, sequence):
    out.write(f">{prefix}{identifier} {description}\n{sequence}\n" if description else f">{prefix}{identifier}\n{sequence}\n")


def digester(engine, rule, missed, low, high):
    """A function from a sequence to its set of peptides."""
    if engine == "pyteomics":
        from pyteomics import parser

        bound = high or None
        return lambda sequence: parser.cleave(sequence, rule, missed_cleavages=missed, min_length=low, max_length=bound)
    import pyopenms as oms

    digestion = oms.ProteaseDigestion()
    digestion.setEnzyme(rule)
    digestion.setMissedCleavages(missed)

    def digest(sequence):
        out = []
        digestion.digest(oms.AASequence.fromString(sequence), out, low, high)
        return {peptide.toUnmodifiedString() for peptide in out}

    return digest


class Counts:
    """Peptides by role, each with the number of records holding it."""

    def __init__(self):
        self.held = {"target": collections.Counter(), "decoy": collections.Counter()}

    def add(self, role, peptides):
        self.held[role].update(peptides)

    def report(self):
        """The counts in the shape of zpx's peptide section, so one reader takes both."""
        targets, decoys = self.held["target"], self.held["decoy"]
        folded = lambda peptides: {peptide.replace("I", "L") for peptide in peptides}
        return {"peptides": {
            "distinct": {"target": len(targets), "decoy": len(decoys)},
            "shared": {"target": sum(1 for n in targets.values() if n > 1), "decoy": sum(1 for n in decoys.values() if n > 1)},
            "collisions_exact": len(targets.keys() & decoys.keys()),
            "collisions_il": len(folded(targets) & folded(decoys)),
        }}


def reverse(engine):
    if engine == "pyteomics":
        return lambda sequence: sequence[::-1]
    import pyopenms as oms

    generator = oms.DecoyGenerator()
    return lambda sequence: generator.reverseProtein(oms.AASequence.fromString(sequence)).toUnmodifiedString()


def main():
    args = sys.argv[1:]
    if len(args) >= 2 and args[:2] == ["pyopenms", "entrapment"] and len(args) == 3:
        return entrapment(args[2])
    shapes = {"decoy": 8, "definition": 8}
    if len(args) < 2 or args[0] not in ("pyteomics", "pyopenms") or shapes.get(args[1]) != len(args):
        sys.exit(__doc__.split("\n\n")[1])
    engine, mode, rule = args[0], args[1], args[2]
    digest = digester(engine, rule, int(args[3]), int(args[4]), int(args[5]))
    counts = Counts()
    if mode == "decoy":
        path, report = args[6], args[7]
        backwards = reverse(engine)
        out = sys.stdout
        for identifier, description, sequence in records(path):
            decoy = backwards(sequence)
            write(out, "", identifier, description, sequence)
            write(out, "rev_", identifier, description, decoy)
            counts.add("target", digest(sequence))
            counts.add("decoy", digest(decoy))
        with open(report, "w") as file:
            json.dump(counts.report(), file)
        return
    tag, path = args[6], args[7]
    for identifier, _, sequence in records(path):
        counts.add("decoy" if identifier.startswith(tag) else "target", digest(sequence))
    json.dump(counts.report(), sys.stdout)
    sys.stdout.write("\n")


def entrapment(path):
    import pyopenms as oms

    generator = oms.DecoyGenerator()
    generator.setSeed(1)
    out = sys.stdout
    for identifier, description, sequence in records(path):
        write(out, "", identifier, description, sequence)
        write(out, "rev_", identifier, description, generator.reverseProtein(oms.AASequence.fromString(sequence)).toUnmodifiedString())
        trap = generator.shufflePeptides(oms.AASequence.fromString(sequence), "Trypsin", 20).toUnmodifiedString()
        write(out, "entrap_1_", identifier, description, trap)
        write(out, "rev_entrap_1_", identifier, description, trap[::-1])


if __name__ == "__main__":
    main()
