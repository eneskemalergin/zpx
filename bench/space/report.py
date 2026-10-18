"""Writes bench/space/REPORT.md from the latest run."""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "shared"))
import report  # noqa: E402

report.write_report(report.Suite(
    directory=pathlib.Path(__file__).resolve().parent,
    title="zpx space benchmark report",
    overview=(
        "This report times `zpx space` against the peptide database build of Sage, a search engine that builds the same set in memory before it searches. "
        "Both build every distinct target peptidoform of one definition with its mass, the proteins holding it, and its decoy. The definition is the one Sage's configurations default to: trypsin not before P, up to 2 missed cleavages, lengths 7 to 50, 500 to 5,000 Da, C +57.0216 fixed, M +15.9949 variable, at most 2 per form. "
        "zpx builds in peptide-mass slices of a fixed size, so it holds the protein store and a fixed working set whatever the definition."
    ),
    timed=[
        "One process per command. Zebrac starts it without a shell and discards its standard output.",
        "The tools run in one zebrac batch, in rotating order, pinned to one CPU. zpx is single-threaded; Sage builds on one thread here, though a search would give it all of them.",
    ],
    tools=[
        ("zpx", "this build", "`zpx space INPUT --digest trypsin-low --missed 2 --length 7:50 --mass 500:5000 --fixed [+57.0216]@C --variable [+15.9949]@M --max-variable 2`: one TSV row per entry, with its peptidoform, mass, pair, collision flag, proteins, and first occurrence."),
        ("Sage", "tag v0.14.7", "`sage-space DATABASE.json tsv` in `tools/adapters/sage`: Sage's peptide database without the fragment index a search adds, one row per peptide. It reads the whole FASTA into memory first."),
    ],
    agreement=(
        "Before any timing, `run.sh` compares Sage's database with zpx's space on the human proteome, zpx run with `--identity exact`: the same target peptidoforms, each held by the same number of proteins, masses within 1 ppm (Sage sums `f32` masses). "
        "Sage reverses each target's interior and keeps both ends, and drops a decoy equal to a target, where zpx keeps the cleavage-side residue in place and flags such a decoy. So the check rebuilds Sage's decoys from zpx's targets and requires them equal to Sage's. A mismatch stops the run."
    ),
    workloads=[
        ("tryptic", "Tryptic space, human", "the human reference proteome under the definition above."),
    ],
    notes=[
        "zpx's memory is its protein store, one byte per residue, beside a fixed working set; Sage holds every peptide of the database.",
        "`run.sh` also builds the semi-specific human space and the space of all of Swiss-Prot with each tool once under a 40 GiB cap. That step did not finish in this run, so this report has no numbers for it.",
    ],
))
