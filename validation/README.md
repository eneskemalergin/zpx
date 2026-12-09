# Validation

The long and heavy checks of zpx: whole proteomes, every way a job can run, injected system faults, and leak detection. They run once before a release; during the work, `zig build test` is the check. They are not part of the package and not what `zig build test` runs; the fast tests that ship with zpx are in [tests/](../tests). Nothing here is timed; [bench/](../bench/README.md) times.

## Run

```bash
bench/lib/corpus/make.sh all          # the real inputs, shared with the benchmarks
validation/run.sh                     # every stage, before a release
validation/run.sh determinism faults  # some stages
```

The stages run on the synthetic shapes below and the human proteome in both builds, and on whole Swiss-Prot in the ReleaseFast build, since a Debug build would take hours on it. A run takes about half an hour and puts about 15 GB on the disk.

The run builds zpx from the checkout twice, into a directory of its own, so it never checks a stale binary:

- The **Debug** build runs the in-depth stages. Its bounds and overflow checks stop a job at the first fault, and its allocator reports every allocation a job did not free.
- The **ReleaseFast** build is the one that ships. Its stages run only when no Debug stage of the run has failed; otherwise they are reported as skipped.

No job runs twice for one answer. The Debug build leaves the checksum of each output, and the oracle its results, and the ReleaseFast build is compared with those.

Each check prints one line, `pass`, `fail`, or `skip`, and the run ends with the totals. The exit status is 1 when a check fails or is skipped; `--allow-skip` accepts skips. `VALIDATION_DATA` names the corpus directory (default `bench/data`), and `VALIDATION_JOBS` the most checks and compiler jobs running at once (default 4).

The oracle also writes `tests/golden/mods/forms.tsv`, the tracked expected peptidoforms of `tests/data/mods.fa`: `oracle forms tests/data/mods.fa 1 1 0 2`.

The run needs Zig 0.16.0 on `PATH`, GNU `time` at `/usr/bin/time`, `jq`, and Linux's `/dev/full`. The rules stage also needs the peers of [tools/](../tools/README.md): the Python environment, OpenMS's sources, and for cleaver its pinned sources and `Rscript`. A comparison whose peer is missing is a reported skip. It writes under a directory of its own in `/var/tmp` and removes it; a check that finds a scratch directory zpx left behind keeps it there and names it.

## Debug stages

The stages that loop over the inputs run on four synthetic shapes of the corpus (`bench/lib/shapes/make.sh`), at 1 MB, and at 10 MB in the memory stage: proteins of titin's length, low-complexity repeats whose peptides crowd a few masses, 30-residue proteins by the hundred thousand, and ambiguity codes.

- **determinism**: each job runs twice at the same time, on two different paths, and writes the same bytes: from standard input where the job takes it, and with `--in-memory` when it spills, or from the file when it does not. For `zpx space --format mzpithos`, the output is the file it writes. The runs are compared through pipes, so no output is stored but its checksum, which the release stage reads; a run that writes nothing fails, since two empty outputs prove nothing. Every run must also leave stderr empty, which is where the allocator reports a leak. A failed job leaves before that report, so the leak check covers the runs that succeed.
- **edges**: every job on every file of the edge set, which a benchmark suite's `check` mode writes to `bench/data/edges`: FASTA that is empty, malformed, oddly laid out, or holds bytes a reader must refuse. No job may crash or trap on any of them. It succeeds, `check` also with status 3 for malformed records, with stderr empty, so nothing leaked, or refuses with status 1 or 2 and a diagnostic that starts with `zpx:`, which must not hold bytes the allocator writes over freed memory; and no run leaves scratch behind. The jobs with several peptides a residue skip the one file past 2 MB, a single 8 MB line, where they would write more scratch than the rest of the run together.
- **faults**: a full scratch disk, a missing or read-only scratch parent, a full output device, and a full disk under the search-space file each end the job with status 1 and exactly the diagnostic that names the fault, its cause, and the path it concerns; a reader that leaves early ends it with 141; and no scratch directory is left in any case, nor any part of the search-space file.
- **oracle**: zpx against [oracle.zig](oracle.zig), a plain second implementation that shares no code with it. Occurrence counts for full, semi-specific, and non-specific digestion and the initiator methionine; peptidoform counts with two variable modifications, at most 1, 3, and 5 per form; every peptidoform row with its mass to the nanodalton (Swiss-Prot's only in the release stage); occurrences in a mass window, and the spans left out for B, J, X, or Z; the target and reversed records of a decoy database, with and without the initiator kept; the search space's count line, with I read as L and residues as written: distinct target peptidoforms, one enzyme-reverse decoy each, and the decoys equal to a target; the database census: records, residues, each letter, and repeated identifiers and sequences, the last also on the duplicates shape; and the peptide overlap of a target-decoy database: distinct and shared peptides by side, collisions exactly and under I = L, the distinct ratio, and the length distance. The space, the census, and the overlap hold every distinct peptide in memory and leave out whole Swiss-Prot.
- **rules**: the rules the catalog takes from Pyteomics, OpenMS, and cleaver. The expression the catalog records must be the source's own, and zpx's cleavage sites must be the sites that expression gives, on every sequence of one to three letters and on the contexts the rules distinguish. The sources are Pyteomics' and OpenMS's rule tables and Bioconductor's cleaver. Expasy's PeptideCutter is checked for trypsin on one sequence, its answer kept in [peptidecutter.txt](peptidecutter.txt).

## ReleaseFast stages

- **release**: on every job the ReleaseFast build writes the bytes the Debug build writes, so nothing the optimizer does changes a result, and its peak resident memory stays within what the job's `--help` states, or 8 MiB for a job that holds one protein at a time and states no figure. The limit is the same for the human proteome and for whole Swiss-Prot, so a job that grows with its input fails. On whole Swiss-Prot, which no Debug build runs on, the build is compared with itself on two paths, scratch on disk and in memory, or file and standard input. Then the same faults and the same oracle comparisons as above.
- **memory**: the same limits on the shapes at 10 MB. A job with several peptides a residue writes gigabytes of scratch there, so one of them, the space file of HLA class I, runs on the two inputs that crowd single masses: the repeats, and at 1 MB proteins of I and L alone, whose peptides of one length all weigh the same.

## The quick check

```bash
ZIG=/path/to/zig-0.16.0/zig validation/check.sh
```

`check.sh` is the check CI runs on every push, a few minutes long: formatting, the Debug and ReleaseFast tests, that ReleaseSmall is rejected, the stripped ReleaseFast build, and the built executable's behavior on the fixtures in `tests/data` for every command, the formats of `digest`, its diagnostics, and its exit statuses. It takes no arguments and builds from the checkout.

The jobs every stage of `run.sh` runs are the `CASES` of [run.sh](run.sh): digestion as rows, FASTA, counts, and peptidoforms, in a mass window, under `--ambiguity reject`, and with a rule that cuts before its residue; each decoy method, entrapment, and the peptide overlap with its report; the database check alone and with its peptide section; and the search space of [definition.json](definition.json), a semi-specific one, and the non-specific ones of HLA class I and class II. The last three skip whole Swiss-Prot, where each run would write tens of gigabytes of scratch.
