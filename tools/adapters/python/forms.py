#!/usr/bin/env python3
"""Counts the peptidoforms of every tryptic peptide occurrence with Pyteomics or pyOpenMS:
Carbamidomethyl fixed on C and Oxidation variable on M, at most MAX_VARIABLE per form.

    python -I -B forms.py pyteomics|pyopenms FASTA MISSED MIN MAX MAX_VARIABLE

Peptides come from Pyteomics' Expasy trypsin rule (zpx's `trypsin`), one occurrence per span as
`parser.icleave` yields them. Pyteomics enumerates each one's forms with `parser.isoforms`,
pyOpenMS with `ModifiedPeptideGenerator`. A peptide holding B, J, X, or Z has no mass and no
forms, as in zpx. Writes `occurrences=P<TAB>peptidoforms=F`, the keys of `zpx digest --format count`.
"""

import sys


def occurrences(path, missed, low, high):
    from pyteomics import fasta, parser

    rule = parser.expasy_rules["trypsin"]
    for _description, sequence in fasta.read(path):
        for _start, peptide in parser.icleave(sequence.upper(), rule, missed):
            if low <= len(peptide) <= high and not any(code in peptide for code in "BJXZ"):
                yield peptide


def main():
    if len(sys.argv) != 7 or sys.argv[1] not in ("pyteomics", "pyopenms"):
        sys.exit("usage: forms.py pyteomics|pyopenms FASTA MISSED MIN MAX MAX_VARIABLE")
    engine, path = sys.argv[1:3]
    missed, low, high, limit = map(int, sys.argv[3:])
    peptides = forms = 0
    if engine == "pyteomics":
        from pyteomics import parser

        for peptide in occurrences(path, missed, low, high):
            peptides += 1
            forms += sum(1 for _ in parser.isoforms(peptide, fixed_mods={"cam": ["C"]}, variable_mods={"ox": ["M"]}, max_mods=limit))
    else:
        import pyopenms as oms

        generator = oms.ModifiedPeptideGenerator
        fixed = generator.getModifications([b"Carbamidomethyl (C)"])
        variable = generator.getModifications([b"Oxidation (M)"])
        for peptide in occurrences(path, missed, low, high):
            peptides += 1
            sequence = oms.AASequence.fromString(peptide)
            generator.applyFixedModifications(fixed, sequence)
            modified = []
            generator.applyVariableModifications(variable, sequence, limit, modified, True)
            forms += len(modified)
    print(f"occurrences={peptides}\tpeptidoforms={forms}")


if __name__ == "__main__":
    main()
