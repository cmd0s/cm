# Building and testing CLI packages

Run the following commands from a clean checkout or the source archive.
For a custom installation, the C library or other platforms, use
[the standard build](../INSTALL).

## Build dependencies

On Ubuntu 24.04 (x86_64 or arm64), use the standard repositories with
Universe enabled.

```sh
sudo apt-get update
sudo apt-get install -y --no-install-recommends build-essential autoconf automake \
    libtool texinfo curl zlib1g-dev libgmp-dev libmpfr-dev libmpc-dev libpari-dev \
    pari-gp libflint-dev libopenmpi-dev openmpi-bin python3 ca-certificates
```

On macOS arm64, use the Command Line Tools, Python 3.9 or later and
Homebrew under its standard prefix.

```sh
brew install gmp mpfr libmpc pari flint open-mpi prrte
export CM_AUTOTOOLS=release
```

## Native build

Run as a regular user. The MPI tests start up to four local processes.
Use an empty output directory so the wildcard selects a single archive.

```sh
release/build.sh dist
release/test.sh dist/cm-*.tar.gz
```

[build.sh](build.sh) works in a temporary directory, builds MPFRCX 0.6.3
and CM with `-O2`, runs `make check` and stages the installation without
writing to the system prefix. It uses no native CPU tuning. The archive
includes five programs, the modular polynomial tables, installation
instructions, license files and the MPFRCX source. See the [runtime
requirements](README.md) for the shared libraries.

[pack.py](pack.py) checks for embedded home and build paths, compares
the installed tables with their sources and normalizes archive metadata.
[test.sh](test.sh) exercises the extracted programs in a different
location, verifies serial and MPI proofs, then runs the lab regression
and checkpoint recovery tests in a temporary directory.

- Set `CM_BUILD_JOBS` to change the number of build jobs (default 2).
- By default the script runs `autoreconf -fi`. With
  `CM_AUTOTOOLS=release` it takes the generated templates from CM 0.4.4
  after comparing the corresponding source inputs.
- For offline builds, point `CM_MPFRCX_ARCHIVE` at
  `mpfrcx-0.6.3.tar.gz` and, in template mode, `CM_UPSTREAM_ARCHIVE` at
  `cm-0.4.4.tar.gz`. The script checks the same pinned SHA-256 digests
  for local and downloaded archives.

## GitHub Actions

The [workflow](../.github/workflows/packages.yml) builds and tests each
target natively on pull requests, pushes to `main` or `release/**` and
manual runs. After all targets pass, the combined artifact contains the
three CLI archives, a source archive from the same commit, and
`SHA256SUMS`. The source archive includes the build and test scripts.

To prepare a draft, run **CM packages** on `main` with the draft option
selected, or push a fork tag matching the version in `lib/cm.h` (for
example, `0.4.4-omc2`). Use one method per version. Only the draft job
can write to the repository. Review the files and notes before manually
publishing the release.
