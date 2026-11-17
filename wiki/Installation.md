# Installation

zpx is built from source with Zig. It has no dependencies beyond the Zig standard library.

## Requirements

- **Zig 0.16.0**, the version zpx is built and tested with. Get it from [ziglang.org/download](https://ziglang.org/download/).
- **Linux on x86-64.** That is the only platform zpx is tested on today.

## Build

In a checkout of the repository:

```bash
zig build -Doptimize=ReleaseFast
```

The executable is `zig-out/bin/zpx`. Copy it wherever your `PATH` looks, or run it from there.

```bash
zig-out/bin/zpx --version
zig-out/bin/zpx --help
```

`ReleaseFast` is the build to use. A plain `zig build` makes a Debug build, which checks every bound and allocation and runs about ten times slower; it is for developing zpx, not for running it.

## Check the build

```bash
zig build test --summary all
```

This runs the tests that ship with zpx, with nothing to download. [For contributors](For-Contributors) covers the longer checks on whole proteomes.

## Scratch space

Some jobs sort on scratch disk, under `$TMPDIR` or `/var/tmp`. Point `TMPDIR` at a fast local disk if `/var/tmp` is slow or small ([Memory and disk](Memory-and-Disk#where-scratch-goes)).

Next: [Getting started](Getting-Started).
