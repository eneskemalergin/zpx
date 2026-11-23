#!/usr/bin/env python3
"""Writes a target-decoy protein FASTA with Pyteomics or pyOpenMS, one protein at a time.

    python -I -B decoy.py pyteomics reverse|shuffle FASTA
    python -I -B decoy.py pyopenms reverse|pseudo-reverse|shuffle FASTA

Each target is written, then its decoy named `rev_` and the identifier. Pyteomics reverses or
shuffles whole proteins (`fasta.decoy_sequence`); pyOpenMS reverses proteins
(`DecoyGenerator.reverseProtein`), reverses each peptide between Trypsin/P sites with the
cleavage residue kept (`reversePeptides`, zpx's `pseudo-reverse --cut-after KRX`), or shuffles
each peptide (`shufflePeptides`). Records are written as zpx writes them: `>` identifier, a
space and the description when there is one, then the uppercase sequence on one line.
"""

import sys


def records(path):
    from pyteomics import fasta

    for description, sequence in fasta.read(path):
        identifier, _, rest = (description or "").partition(" ")
        yield identifier, rest, sequence.upper()


def write(out, prefix, identifier, description, sequence):
    out.write(f">{prefix}{identifier} {description}\n{sequence}\n" if description else f">{prefix}{identifier}\n{sequence}\n")


def main():
    engines = {"pyteomics": ("reverse", "shuffle"), "pyopenms": ("reverse", "pseudo-reverse", "shuffle")}
    if len(sys.argv) != 4 or sys.argv[2] not in engines.get(sys.argv[1], ()):
        sys.exit("usage: decoy.py pyteomics|pyopenms METHOD FASTA")
    engine, method, path = sys.argv[1:]
    out = sys.stdout
    if engine == "pyteomics":
        from pyteomics import fasta

        for identifier, description, sequence in records(path):
            write(out, "", identifier, description, sequence)
            write(out, "rev_", identifier, description, fasta.decoy_sequence(sequence, method))
        return
    import pyopenms as oms

    generator = oms.DecoyGenerator()
    generator.setSeed(1)
    for identifier, description, sequence in records(path):
        write(out, "", identifier, description, sequence)
        if method == "reverse":
            decoy = generator.reverseProtein(oms.AASequence.fromString(sequence))
        elif method == "pseudo-reverse":
            decoy = generator.reversePeptides(oms.AASequence.fromString(sequence), "Trypsin/P")
        else:
            decoy = generator.shufflePeptides(oms.AASequence.fromString(sequence), "Trypsin/P", 30)
        write(out, "rev_", identifier, description, decoy.toUnmodifiedString())


if __name__ == "__main__":
    main()
