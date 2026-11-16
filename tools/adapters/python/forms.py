#!/usr/bin/env python3
"""Writes every peptidoform of every tryptic peptide occurrence with Pyteomics or pyOpenMS:
Carbamidomethyl fixed on C and Oxidation variable on M, at most MAX_VARIABLE per form.

    python -I -B forms.py pyteomics|pyopenms FASTA MISSED MIN MAX MAX_VARIABLE

Peptides come from Pyteomics' Expasy trypsin rule (zpx's `trypsin`), one occurrence per span as
`parser.icleave` yields them; a peptide holding B, J, X, or Z has no mass and no forms, as in zpx.
Pyteomics enumerates each one's forms with `parser.isoforms` and weighs them with `mass.fast_mass`
and the Unimod masses of the two modifications; pyOpenMS builds each form as an `AASequence` with
`ModifiedPeptideGenerator` and weighs it with `getMonoWeight`. One row per form, as
`zpx digest --format forms` writes them: identifier, start, end (zero-based, end exclusive), the
peptidoform in ProForma with each modification named inline, and the monoisotopic mass.
"""

import re
import sys

CARBAMIDOMETHYL = 57.021464
OXIDATION = 15.994915


def occurrences(path, missed, low, high):
    from pyteomics import fasta, parser

    rule = parser.expasy_rules["trypsin"]
    for description, sequence in fasta.read(path):
        identifier = (description or "").split(None, 1)[0] if description else ""
        for start, peptide in parser.icleave(sequence.upper(), rule, missed):
            if low <= len(peptide) <= high and not any(code in peptide for code in "BJXZ"):
                yield identifier, start, peptide


def main():
    if len(sys.argv) != 7 or sys.argv[1] not in ("pyteomics", "pyopenms"):
        sys.exit("usage: forms.py pyteomics|pyopenms FASTA MISSED MIN MAX MAX_VARIABLE")
    engine, path = sys.argv[1:3]
    missed, low, high, limit = map(int, sys.argv[3:])
    out = sys.stdout
    if engine == "pyteomics":
        from pyteomics import mass, parser

        names = {"cam": "Carbamidomethyl", "ox": "Oxidation"}
        for identifier, start, peptide in occurrences(path, missed, low, high):
            base = mass.fast_mass(peptide)
            for form in parser.isoforms(peptide, fixed_mods={"cam": ["C"]}, variable_mods={"ox": ["M"]}, max_mods=limit):
                pieces = re.findall(r"(cam|ox)?([A-Z])", form)
                text = "".join(f"{residue}[{names[mod]}]" if mod else residue for mod, residue in pieces)
                weight = base + CARBAMIDOMETHYL * form.count("cam") + OXIDATION * form.count("ox")
                out.write(f"{identifier}\t{start}\t{start + len(peptide)}\t{text}\t{weight:.9f}\n")
        return
    import pyopenms as oms

    generator = oms.ModifiedPeptideGenerator
    fixed = generator.getModifications([b"Carbamidomethyl (C)"])
    variable = generator.getModifications([b"Oxidation (M)"])
    for identifier, start, peptide in occurrences(path, missed, low, high):
        sequence = oms.AASequence.fromString(peptide)
        generator.applyFixedModifications(fixed, sequence)
        for form in generator.applyVariableModifications(variable, sequence, limit, True):
            text = form.toString().replace("(", "[").replace(")", "]")
            out.write(f"{identifier}\t{start}\t{start + len(peptide)}\t{text}\t{form.getMonoWeight():.9f}\n")


if __name__ == "__main__":
    main()
