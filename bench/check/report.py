"""Writes bench/check/REPORT.md from the latest run."""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "shared"))
import report  # noqa: E402

report.write_report(report.Suite(
    directory=pathlib.Path(__file__).resolve().parent,
    title="zpx check benchmark report",
    overview=(
        "This report times `zpx check` against OpenMS FileInfo and a Pyteomics recount. Each reads a whole protein database and reports what it holds: records, residues, every residue letter's count, records holding ambiguity codes, and duplicate identifiers and sequences. "
        "zpx also reports malformed records with their locations, rare letters, and decoy tags, and reads leniently: a malformed record is logged and read past."
    ),
    timed=[
        "One process per command. Zebrac starts it without a shell and discards its standard output.",
        "Every tool of a workload runs in one zebrac batch, in rotating order, pinned to one CPU. zpx is single-threaded; each other tool runs on one thread.",
        "The times of the Pyteomics recount include Python's start and its imports.",
    ],
    tools=[
        ("zpx", "this build", "`zpx check INPUT`, one JSON report. It streams the records and holds every identifier and sequence once for the duplicate counts."),
        ("OpenMS FileInfo", "release/3.5.0", "`FileInfo -threads 1 -in INPUT` on the FASTA. It loads the whole database, then counts."),
        ("Pyteomics recount", "5.0.1", "`fasta.read` with counters and sets (`tools/adapters/python/check.py`), streaming the records."),
    ],
    agreement=(
        "Before any timing, `run.sh` compares the facts the tools share on the human and mouse proteomes: records, residues, and every letter's count, and duplicate sequences, in all three; "
        "duplicate identifiers between zpx and the recount (FileInfo counts whole headers); records holding B, J, X, or Z between FileInfo and the recount (zpx reports them per letter). A mismatch stops the run."
    ),
    workloads=[
        ("proteome", "Human", "the human reference proteome."),
        ("codes", "Mouse", "the mouse reference proteome, where every ambiguity code occurs."),
        ("large", "Swiss-Prot", "all of UniProtKB/Swiss-Prot, 18 times human's residues; three runs each."),
    ],
    notes=[
        "Every tool's memory grows with the input here: each holds every identifier and sequence, or a hash of each, to count duplicates.",
    ],
))
