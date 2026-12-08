# Validation

The long and heavy checks of zpx: whole proteomes, every way a job can run, injected system faults, leak detection, and fuzzing well past what the test step runs. They are development checks, run before a release and whenever a change calls for one. They are not part of the package and not what `zig build test` runs; the fast tests that ship with zpx are in [tests/](../tests). Nothing here is timed; [bench/](../bench/README.md) times.

## Run

```bash
bench/lib/corpus/make.sh all          # the real inputs, shared with the benchmarks
validation/run.sh                     # the quick run, after a larger change
validation/run.sh --full              # every stage on whole proteomes, before a release
validation/run.sh determinism faults  # some stages
```

The quick run, without `--full`, leaves out the fuzz and rules stages and runs the others on the synthetic shapes below, with the human proteome only for the faults: each fault ends its job at once, and a job writes scratch only when its input outgrows memory. `--full` runs every stage and adds the human proteome and whole Swiss-Prot to each. A stage named on the command line runs in either mode.

The run builds zpx from the checkout twice, into a directory of its own, so it never checks a stale binary:

- The **Debug** build runs the in-depth stages. Its bounds and overflow checks stop a job at the first fault, and its allocator reports every allocation a job did not free.
- The **ReleaseFast** build is the one that ships. Its stages run only when no Debug stage of the run has failed; otherwise they are reported as skipped.

Each check prints one line, `pass`, `fail`, or `skip`, and the run ends with the totals. The exit status is 1 when a check fails or is skipped; `--allow-skip` accepts skips. `VALIDATION_DATA` names the corpus directory (default `bench/data`), and `VALIDATION_JOBS` the most checks and compiler jobs running at once (default 4).

The oracle also writes `tests/golden/mods/forms.tsv`, the tracked expected peptidoforms of `tests/data/mods.fa`: `oracle forms tests/data/mods.fa 1 1 0 2`.

The run needs Zig 0.16.0 on `PATH`, GNU `time` at `/usr/bin/time`, `jq`, and Linux's `/dev/full`. The rules stage also needs the peers of [tools/](../tools/README.md): the Python environment, OpenMS's sources, and for cleaver its pinned sources and `Rscript`. A comparison whose peer is missing is a reported skip. It writes under a directory of its own in `/var/tmp` and removes it; a check that finds a scratch directory zpx left behind keeps it there and names it.

## Debug stages

The stages that loop over the inputs run on four synthetic shapes of the corpus (`bench/lib/shapes/make.sh`), at 1 MB, and at 10 MB in the memory stage: proteins of titin's length, low-complexity repeats whose peptides crowd a few masses, 30-residue proteins by the hundred thousand, and ambiguity codes.

- **determinism**: each job's output, byte for byte, equals that of a second run, of a run with `--in-memory` when the job spills, and of a run reading standard input when the job takes it; for `zpx space --format mzpithos`, the output is the file it writes. The runs go at the same time and are compared through pipes, so nothing is stored, sorted, or hashed; a run that writes nothing fails, since two empty outputs prove nothing. Every run must also leave stderr empty, which is where the allocator reports a leak. A failed job leaves before that report, so the leak check covers the runs that succeed.
- **edges**: every job on every file of the edge set, which a benchmark suite's `check` mode writes to `bench/data/edges`: FASTA that is empty, malformed, oddly laid out, or holds bytes a reader must refuse. No job may crash or trap on any of them. It succeeds, `check` also with status 3 for malformed records, with stderr empty, so nothing leaked, or refuses with status 1 or 2 and a diagnostic that starts with `zpx:`, which must not hold bytes the allocator writes over freed memory; and no run leaves scratch behind.
- **faults**: a full scratch disk, a missing or read-only scratch parent, a full output device, and a full disk under the search-space file each end the job with status 1 and exactly the diagnostic that names the fault, its cause, and the path it concerns; a reader that leaves early ends it with 141; and no scratch directory is left in any case, nor any part of the search-space file.
- **fuzz**: every fuzz target of the test suites on 100,000 seeded mutations of its corpus, with or without `--full`. The stage stops after 15 minutes of wall time, its build included, and a stage stopped at that limit fails.
- **oracle**: zpx against [oracle.zig](oracle.zig), a plain second implementation that shares no code with it. Occurrence counts for full, semi-specific, and non-specific digestion and the initiator methionine; peptidoform counts with two variable modifications, at most 1, 3, and 5 per form; every peptidoform row with its mass to the nanodalton (Swiss-Prot's only in the release stage); occurrences in a mass window, and the spans left out for B, J, X, or Z; the target and reversed records of a decoy database, with and without the initiator kept; the search space's count line, with I read as L and residues as written: distinct target peptidoforms, one enzyme-reverse decoy each, and the decoys equal to a target; the database census: records, residues, each letter, and repeated identifiers and sequences, the last also on the duplicates shape; and the peptide overlap of a target-decoy database: distinct and shared peptides by side, collisions exactly and under I = L, the distinct ratio, and the length distance. The space, the census, and the overlap hold every distinct peptide in memory and leave out whole Swiss-Prot.
- **rules**: the rules the catalog takes from Pyteomics, OpenMS, and cleaver. The expression the catalog records must be the source's own, and zpx's cleavage sites must be the sites that expression gives, on every sequence of one to three letters and on the contexts the rules distinguish. The sources are Pyteomics' and OpenMS's rule tables and Bioconductor's cleaver. Expasy's PeptideCutter is checked for trypsin on one sequence, its answer kept in [peptidecutter.txt](peptidecutter.txt).

## ReleaseFast stages

- **release**: on every job the ReleaseFast build writes the bytes the Debug build writes, so nothing the optimizer does changes a result; then the same faults and the same oracle comparisons as above.
- **memory**: each job's peak resident memory stays within what its `--help` states, or 8 MiB for a job that holds one protein at a time and states no figure. The limit is the same for the human proteome and for whole Swiss-Prot, so a job that grows with its input fails. It also runs on a fifth shape, at 1 MB, proteins of A, G, Q, and N, where N weighs as two G and Q as A and G, so that thousands of peptides share each of a few masses.

## The quick check

```bash
ZIG=/path/to/zig-0.16.0/zig validation/check.sh
```

`check.sh` is the check before a push, or after a larger change, a few minutes long: formatting, the Debug and ReleaseFast tests, that ReleaseSmall is rejected, the stripped ReleaseFast build, and the built executable's behavior on the fixtures in `tests/data` for every command, the formats of `digest`, its diagnostics, and its exit statuses. It takes no arguments and builds from the checkout.

The jobs every stage of `run.sh` runs are the `CASES` of [run.sh](run.sh): digestion as rows, FASTA, counts, and peptidoforms, in a mass window, under `--ambiguity reject`, and with a rule that cuts before its residue; each decoy method, entrapment, and the peptide overlap with its report; the database check alone and with its peptide section; and the search space of [definition.json](definition.json), a semi-specific one, and the non-specific ones of HLA class I and class II, which skip whole Swiss-Prot.
