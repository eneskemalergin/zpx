#!/usr/bin/env python3
"""Counts what a protein FASTA holds with Pyteomics, the facts `zpx check` and OpenMS FileInfo
report: records, residues, each residue letter, records holding B, J, X, or Z, and identifiers and
sequences that repeat an earlier record's (the count beyond the first of each).

    python -I -B check.py FASTA

Writes one JSON object.
"""

import collections
import json
import sys


def main():
    from pyteomics import fasta

    if len(sys.argv) != 2:
        sys.exit("usage: check.py FASTA")
    letters = collections.Counter()
    identifiers = set()
    sequences = set()
    records = residues = ambiguous = duplicate_identifiers = duplicate_sequences = 0
    for description, sequence in fasta.read(sys.argv[1]):
        sequence = sequence.upper()
        identifier = description.split(None, 1)[0] if description else ""
        records += 1
        residues += len(sequence)
        letters.update(sequence)
        ambiguous += any(code in sequence for code in "BJXZ")
        duplicate_identifiers += identifier in identifiers
        identifiers.add(identifier)
        duplicate_sequences += sequence in sequences
        sequences.add(sequence)
    json.dump({"records": records, "residues": residues, "letters": dict(sorted(letters.items())),
               "records_with_ambiguity": ambiguous, "duplicate_identifiers": duplicate_identifiers,
               "duplicate_sequences": duplicate_sequences}, sys.stdout)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
