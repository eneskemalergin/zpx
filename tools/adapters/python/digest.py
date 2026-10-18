#!/usr/bin/env python3
"""Digests a protein FASTA with Pyteomics or pyOpenMS, one protein at a time.

    python -I -B digest.py pyteomics|pyopenms FASTA MISSED MIN MAX full|semi

Pyteomics cleaves with its Expasy trypsin rule (zpx's `trypsin` profile), pyOpenMS with its
Trypsin enzyme (zpx's `trypsin-with-x`). Both libraries return each protein's distinct
peptides, so each row is `identifier<TAB>peptide` for one distinct peptide of a protein, in the
library's order. Lengths are filtered after semi-specific expansion, as zpx applies them.
"""

import sys


def pyteomics_rows(path, missed, low, high, semi):
    from pyteomics import fasta, parser

    rule = parser.expasy_rules["trypsin"]
    for description, sequence in fasta.read(path):
        identifier = description.split(None, 1)[0] if description else ""
        for peptide in parser.cleave(sequence.upper(), rule, missed, semi=semi):
            if low <= len(peptide) <= high:
                yield identifier, peptide


def pyopenms_rows(path, missed, low, high, semi):
    import pyopenms as oms

    digestion = oms.ProteaseDigestion()
    digestion.setEnzyme("Trypsin")
    digestion.setMissedCleavages(missed)
    specificity = oms.EnzymaticDigestion.Specificity
    digestion.setSpecificity(specificity.SPEC_SEMI if semi else specificity.SPEC_FULL)
    reader = oms.FASTAFile()
    reader.readStart(path)
    entry = oms.FASTAEntry()
    while reader.readNext(entry):
        peptides = []
        digestion.digest(oms.AASequence.fromString(entry.sequence.upper()), peptides, low, high)
        for peptide in {p.toUnmodifiedString() for p in peptides}:
            yield entry.identifier, peptide


def main():
    if len(sys.argv) != 7 or sys.argv[1] not in ("pyteomics", "pyopenms") or sys.argv[6] not in ("full", "semi"):
        sys.exit(__doc__.strip().splitlines()[2].strip())
    engine, path, missed, low, high, specificity = sys.argv[1:]
    rows = (pyteomics_rows if engine == "pyteomics" else pyopenms_rows)(path, int(missed), int(low), int(high), specificity == "semi")
    out = sys.stdout
    for identifier, peptide in rows:
        out.write(f"{identifier}\t{peptide}\n")


if __name__ == "__main__":
    main()
