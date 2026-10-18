"""Writes bench/decoy/REPORT.md from the latest run."""

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "shared"))
import report  # noqa: E402

report.write_report(report.Suite(
    directory=pathlib.Path(__file__).resolve().parent,
    title="zpx decoy benchmark report",
    overview=(
        "This report times `zpx decoy` against the decoy generators of OpenMS, Pyteomics, and pyOpenMS. Every tool reads the same protein FASTA and writes a target-decoy database: each input record unchanged, then its decoy, named `rev_` and the identifier. "
        "zpx holds one protein at a time. Three decoy methods are timed: protein reversal, peptide-level reversal, and shuffling."
    ),
    timed=[
        "One process per command. Zebrac starts it without a shell and discards its standard output.",
        "Every tool of a workload runs in one zebrac batch, in rotating order, pinned to one CPU. zpx is single-threaded; each other tool runs on one thread.",
        "The times of the Pyteomics and pyOpenMS commands include Python's start and its imports.",
    ],
    tools=[
        ("zpx", "this build", "`zpx decoy` with `--method reverse`, `--method pseudo-reverse --cut-after KRX`, or `--method shuffle`. It writes each sequence on one line."),
        ("OpenMS DecoyDatabase", "release/3.5.0", "`DecoyDatabase -threads 1`: `-enzyme 'no cleavage'` with neither end kept for reversal, `-enzyme Trypsin/P` for peptide-level reversal and for shuffling. It loads the whole database, then writes it to a file."),
        ("Pyteomics", "5.0.1", "`fasta.decoy_sequence` per protein, reverse or shuffle (`tools/adapters/python/decoy.py`). It has no peptide-level reversal."),
        ("pyOpenMS", "3.5.0", "`DecoyGenerator` per protein: `reverseProtein`, `reversePeptides` with Trypsin/P, or `shufflePeptides` (the same adapter)."),
    ],
    agreement=(
        "Before any timing, `run.sh` checks every tool's output on the human proteome: every input record appears unchanged, and every record has a decoy. "
        "Reversed decoys must equal zpx's exactly. OpenMS's Trypsin/P also cuts after X, so zpx runs `--cut-after KRX`, and then the peptide-reversed decoys of pyOpenMS equal zpx's exactly. "
        "OpenMS DecoyDatabase keeps the protein's last residue last, where zpx and pyOpenMS reverse the final segment whole (the protein's end is no cleavage site); its decoys must equal zpx's except for that residue. "
        "Shuffled decoys must permute their targets. OpenMS reshuffles a peptide too similar to its target up to 30 times, then mutates residues, so its shuffled decoys must only keep their length. A mismatch stops the run."
    ),
    workloads=[
        ("reverse", "Reversed, human", "every protein of the human reference proteome, reversed."),
        ("pseudo", "Peptide-reversed, human", "each peptide between K, R, and X reversed, its cleavage residue kept. Pyteomics has no such method."),
        ("shuffle", "Shuffled, human", "seeded shuffles. Each tool shuffles its own way (see [Agreement](#agreement)), so the work differs between tools."),
        ("large", "Peptide-reversed, Swiss-Prot", "all of UniProtKB/Swiss-Prot, 18 times human's residues, with the native tools; three runs each."),
    ],
    notes=[
        "zpx's peak RSS is the same on every input: it holds one protein, its decoy, and its read and write buffers. OpenMS DecoyDatabase loads the whole database, so its RSS grows with the input.",
        "OpenMS DecoyDatabase writes its FASTA to a file in the run's scratch directory, which it requires; the other tools write to standard output.",
    ],
))
