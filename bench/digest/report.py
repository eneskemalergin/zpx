"""Writes bench/digest/REPORT.md from the latest run."""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "shared"))
import report  # noqa: E402

report.write_report(report.Suite(
    directory=pathlib.Path(__file__).resolve().parent,
    title="zpx digest benchmark report",
    overview=(
        "This report times `zpx digest` against the digesters of Sage, OpenMS, Pyteomics, and pyOpenMS. Every tool digests the same FASTA with trypsin, up to 2 missed cleavages, peptide lengths 7 to 50. "
        "zpx writes one TSV row per peptide occurrence, with its record, identifier, coordinates, and missed cleavages, and holds one protein at a time. The peers write each protein's distinct peptides, so zpx writes more rows than they do."
    ),
    timed=[
        "One process per command. Zebrac starts it without a shell and discards its standard output.",
        "Every tool of a workload runs in one zebrac batch, in rotating order, pinned to one CPU. zpx is single-threaded; each peer runs on one thread.",
        "The times of the Pyteomics and pyOpenMS commands include Python's start and its imports.",
    ],
    tools=[
        ("zpx", "this build", "`zpx digest --digest trypsin --missed 2 --length 7:50`, adding `--specificity semi` for the semi-tryptic workload. It writes TSV rows to standard output."),
        ("Sage", "tag v0.14.7", "`sage-digest` in `tools/adapters/sage`: Sage's FASTA parser and per-protein digest, rule `trypsin_p`. It reads the whole FASTA into memory first."),
        ("OpenMS Digestor", "release/3.5.0", "`Digestor -threads 1`, rule Trypsin, peptides written as FASTA to a file."),
        ("Pyteomics", "5.0.1", "`parser.cleave` per protein with the Expasy trypsin rule (`tools/adapters/python/digest.py`)."),
        ("pyOpenMS", "3.5.0", "`ProteaseDigestion` per protein with Trypsin (the same adapter)."),
    ],
    agreement=(
        "Before any timing, `run.sh` compares each peer's distinct peptides per protein with zpx's under the zpx profile that matches the peer's rule: `trypsin` for Pyteomics' Expasy rule, `trypsin-with-x` for OpenMS's Trypsin (which also cuts after X), and `trypsin-no-proline` for Sage's `trypsin_p`. "
        "A mismatch stops the run. The three rules cost zpx the same, so the timed zpx command uses `trypsin`. OpenMS Digestor has no semi-specific mode, so it is checked on tryptic peptides only."
    ),
    workloads=[
        ("full", "Tryptic, human", "the human reference proteome, fully specific peptides."),
        ("semi", "Semi-tryptic, human", "the same input with one end of each peptide free, 18 times the (protein, peptide) pairs; three runs each. OpenMS Digestor has no semi-specific mode."),
        ("large", "Tryptic, Swiss-Prot", "all of UniProtKB/Swiss-Prot, 18 times human's residues; three runs each. The Python peers are left out: they would take minutes per run."),
    ],
    notes=[
        "zpx's peak RSS is the same on every input: it holds one protein, its sites, a 64 KiB read buffer, and a 64 KiB output buffer. Sage holds the whole FASTA, so its RSS grows with the input.",
        "OpenMS Digestor writes its FASTA to a file in the run's scratch directory, which it requires; the other tools write to standard output.",
    ],
))
