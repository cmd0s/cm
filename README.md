# CM 0.4.4-omc2

[CM](https://www.multiprecision.org/cm/) is Andreas Enge's C library and
command-line toolkit for constructing ring class fields and elliptic curves
with complex multiplication. This experimental fork by
[OneMoreCurve](https://onemorecurve.com/) focuses on **elliptic curve
primality proving (ECPP)**.

The fork fixes the dispatch of incomplete MPI batches, prevents cycles in
the search and checks the chain before resuming a proof. It also adds a
faster prime sieve, optional search heuristics and threaded verification.
The experimental FLINT exponentiation routine requires a separate build
option. See the [change log](ChangeLog) and
[omc2 implementation notes](lab/OMC2.md#changes-in-this-revision).

## ECPP performance

The largest speedup was **13.33×** for the 664-digit prime 2²²⁰³ − 1.
Both versions used four MPI processes. The `fixed24` profile lowered the
smoothness bound from 2²⁹ to 2²⁴, so the result includes the effect of
tuning the search for this input.

| Digits | omc2 configuration | CM 0.4.4 | omc2 | Time change |
| ---: | --- | ---: | ---: | ---: |
| 664 | 4 MPI processes, `fixed24` | 113.070 s | **8.485 s** | **−92.5%** |
| 664 | Serial, `fast24` | 15.439 s | 9.535 s | −38.2% |
| 664 | Serial, defaults | 19.156 s | 15.359 s | −19.8% |
| 969 | Serial, `fast24` | 44.838 s | 42.926 s | −4.3% |
| 969 | Serial, defaults | 43.740 s | 50.012 s | +14.3% |

Each row compares two runs per version on a shared Intel Core i9-14900K
running Linux x86-64. Times are medians including proof generation and
both certificate checks. For the 969-digit prime, `fast24` won one of the
two pairs and the defaults were slower in both.
[Method, raw timings and reproduction commands](lab/LINUX.md)

## Get the tools

Choose a binary archive for your system or build from source. All CLI
archives include the same five programs, the modular polynomial tables
and the licenses. They use shared libraries supplied by the operating
system or package manager.

| System | Archive |
| --- | --- |
| Ubuntu 24.04, x86-64 | `cm-0.4.4-omc2-ubuntu-24.04-x86_64.tar.gz` |
| Ubuntu 24.04, ARM64 | `cm-0.4.4-omc2-ubuntu-24.04-arm64.tar.gz` |
| macOS, ARM64 | `cm-0.4.4-omc2-macos-arm64.tar.gz` |

- **Binary packages** · For published builds, download your archive and
  `SHA256SUMS` from GitHub Releases. For a development build, use the
  combined artifact from a successful **CM packages** run. The
  [installation guide](release/README.md) lists the runtime libraries
  and explains how to set `PATH`.
- **Build a package** · Follow the [build instructions](release/BUILDING.md)
  to generate and test the archive locally with `release/build.sh` and
  `release/test.sh`. The [CI workflow](.github/workflows/packages.yml)
  runs the same tests on each target.
- **C library or other platforms** · See [INSTALL](INSTALL) for the
  standard Autotools build and optional MPI support.

Keep `bin/` and `share/cm/` together. On Linux and macOS the programs
resolve the data directory relative to the executable. If you store the
tables elsewhere, set `CM_MODPOLDIR` to the directory containing `af/`,
`df/` and `mf/`.

## Prove a prime

With the tools on your `PATH`, generate a certificate for the 157-digit
Mersenne prime **2⁵²¹ − 1**. The first command creates a fresh directory
so CM cannot pick up a checkpoint from an earlier proof.

```sh
work=$(mktemp -d)
ecpp -v -n '2^521-1' -c -f "$work/proof"
ecpp-check -f "$work/proof"
```

The `-c` flag checks the proof during generation. The second program reads
the saved certificate, exits with status 0 on success and prints

```text
The file contains a valid ECPP certificate in the CM format.
```

The directory also holds a Primo export (`proof.primo`) and two
checkpoints. See the [MPI example](release/README.md#unpack-and-run)
for a parallel proof and the [benchmark guide](lab/README.md) for
independent PARI/GP checks, regression tests and checkpoint recovery.

**Use trusted inputs.** CM evaluates `-n` expressions and reads certificate
files [through PARI/GP](lib/pari.c). Treat both as GP code.

## Results and reproducibility

| Question | Guide and data |
| --- | --- |
| How does the fork compare with CM 0.4.4? | [Linux x86-64 results](lab/LINUX.md#measurements), [initial serial runs](lab/RESULTS.md) and [eight-process MPI runs](lab/LARGE-MPI.md) |
| Where does time go on larger inputs? | [CPU scaling and a 10,000-digit proof on an earlier build](lab/CPU.md) |
| How do the search strategies differ? | [Full proofs](lab/OMC2.md) and [one MPI step at a time](lab/STEP.md) |
| Can both proof phases run at once? | [Overlapping search and curve construction](lab/OVERLAP.md) |
| Which arithmetic routines were tested? | [GMP and FLINT](lab/arith/README.md) and [a standalone Metal probe](lab/metal/README.md) |

## Upstream and license

`main` is based on [CM 0.4.4](https://gitlab.inria.fr/enge/cm/-/tree/0.4.4).
The `master` branch preserves an upstream development snapshot at
`b3f070c`. Tags through `0.4.4` belong to upstream. Fork releases use a
suffix such as `-omc2`. See the [CM source repository](https://gitlab.inria.fr/enge/cm) and the
[upstream manual](doc/cm.texi) for the original library and applications.

The `-omc2` suffix identifies the fork in the library, verbose command-line
output and new Primo format 4 certificates. The export keeps the CM project
URL and credits Andreas Enge for the original software and OneMoreCurve for
the performance and MPI changes. Existing certificates retain their original
bytes and hashes.

CM and the changes in this fork are distributed under the
[GNU General Public License, version 3 or later](COPYING).
