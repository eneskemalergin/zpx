# Installation

zpx is built from source with Zig. It has no dependencies beyond the Zig standard library.

## Requirements

- **Zig 0.16.0**, the version zpx is built and tested with. Get it from [ziglang.org/download](https://ziglang.org/download/).
- **Linux on x86-64.** That is the only platform zpx is tested on today.
- The examples in this wiki also use `jq`, `column`, `awk`, `gzip`, and the usual command-line tools.

## Build

In a checkout of the repository:

<!-- run: skip builds zpx from a checkout of the repository -->
```console
$ zig build -Doptimize=ReleaseFast
```

The executable is `zig-out/bin/zpx`. Copy it wherever your `PATH` looks, or run it from there:

```console
$ zpx --version
0.2.0-dev
$ zpx --help | head -n 3
Usage: zpx COMMAND [OPTIONS]
       zpx --help | --version

```

`ReleaseFast` is the build to use. A plain `zig build` makes a Debug build, which checks every bound and allocation and runs about 8 to 55 times slower on the human proteome, depending on the job and the machine's load; it is for developing zpx, not for running it.

## Check the build

<!-- run: skip runs the test suite in a checkout of the repository -->
```console
$ zig build test --summary all
```

This runs the tests that ship with zpx, with nothing to download. [For contributors](For-Contributors) covers the longer checks on whole proteomes.

## Scratch space

`check`, `space`, and `decoy` with entrapment or `--overlap` write scratch data to disk once it outgrows their memory buffers, under `$TMPDIR` or `/var/tmp`; a small database needs none. Point `TMPDIR` at a fast local disk if `/var/tmp` is slow or small ([Memory and disk](Memory-and-Disk#where-scratch-goes)).

Next: [Getting started](Getting-Started).
