"""Writes bench/forms/REPORT.md from the latest run."""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "shared"))
import report  # noqa: E402

report.write_report(report.Suite(
    directory=pathlib.Path(__file__).resolve().parent,
    title="zpx peptidoform benchmark report",
    overview=(
        "This report times the peptidoform enumeration of `zpx digest` against Pyteomics and pyOpenMS. Every tool takes each tryptic peptide occurrence of the human reference proteome (up to 2 missed cleavages, lengths 7 to 50) and makes every peptidoform with Carbamidomethyl fixed on C and Oxidation variable on M, at most 2 per form. "
        "zpx writes each form in ProForma 2.1 with its exact mass; the Python tools build each form and count it."
    ),
    timed=[
        "One process per command. Zebrac starts it without a shell and discards its standard output.",
        "The tools run in one zebrac batch, in rotating order, pinned to one CPU. zpx is single-threaded; so are both Python tools.",
        "The times of the Pyteomics and pyOpenMS commands include Python's start and its imports.",
    ],
    tools=[
        ("zpx", "this build", "`zpx digest --digest trypsin --missed 2 --length 7:50 --fixed [Carbamidomethyl]@C --variable [Oxidation]@M --max-variable 2 --format forms`: one row per peptidoform, with its mass."),
        ("Pyteomics", "5.0.1", "`parser.icleave` for the peptides, `parser.isoforms` for each one's forms (`tools/adapters/python/forms.py`)."),
        ("pyOpenMS", "3.5.0", "the same peptides; `ModifiedPeptideGenerator` builds each form as an `AASequence` (the same adapter)."),
    ],
    agreement=(
        "Before any timing, `run.sh` compares the peptide and peptidoform counts of every tool on the human proteome, and checks that zpx writes as many forms as it counts. "
        "A peptide holding B, J, X, or Z has no mass and no forms in every tool. A mismatch stops the run."
    ),
    workloads=[
        ("forms", "Peptidoforms, human", "the human reference proteome under the settings above; three runs each, since the Pyteomics command takes over a minute."),
    ],
))
