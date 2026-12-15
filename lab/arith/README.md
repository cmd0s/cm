# Modular exponentiation on Apple M4 Max

Across [64 single-threaded trials](native.csv), the FLINT routine reduced
elapsed time by **11.86% for base-2 Miller–Rabin tests** and **21.33% for the
initial exponentiation in Tonelli–Shanks**, relative to Homebrew GMP.
The inputs had 1,001, 1,301, 1,501 or 2,001 decimal digits. The
[full ECPP benchmarks](../OMC2.md) measure the effect on complete proofs
separately.

| Sum of median times (ms) | Homebrew GMP 6.3 | FLINT with 3.7-dev routine | Locally built GMP 6.3 |
|---|---:|---:|---:|
| Base-2 strong probable prime test | 124.328 | 109.589 | 123.510 |
| Tonelli–Shanks exponentiation with positive and negative bases | 134.764 | 106.024 | 135.131 |

## Reproduce the comparison

To recompute the table from the archived CSV, run the following command
from the repository root. Only Python 3 is required.

```sh
python3 -B lab/arith/report.py
```

To collect new timings on macOS arm64, install the dependencies in the
[Mac build guide](../README.md). The measurements above used FLINT 3.6.0
and GMP 6.3.0. The optional local GMP build must match the installed GMP
version.

```sh
lab/arith/build.sh
lab/arith/native-gmp.sh
.cm-lab/arith/compare .cm-lab/arith/gmp-build/.libs/libgmp.10.dylib > .cm-lab/arith/replay.csv
python3 -B lab/arith/report.py .cm-lab/arith/replay.csv
```

For just the Homebrew GMP and FLINT columns, run `lab/arith/build.sh`
followed by `.cm-lab/arith/compare` with no arguments.

## Method

The [build script](build.sh) downloads only
[Maël Hostettler's `powmod.c` from FLINT 3.7-dev](https://github.com/flintlib/flint/blob/47cfcea9a83321df209941d24016b7aef43c7440/src/mpn_extras/powmod.c),
checks its SHA-256 digest and builds a local archive. The file retains its
LGPL-3.0-or-later license. The other FLINT operations, including modular
multiplication, use the installed FLINT 3.6.0 library.

The [comparison program](compare.c) uses four primes from
[bench.py](../bench.py), `p1001`, `p1301`, `p1501` and `p2001`. For each
prime of the form `10^k + offset`, the Miller–Rabin tests also include the
composite `(10^(k/2) + 3) × (10^(k/2) + 11)`. For Tonelli–Shanks, the
program selects one positive and one negative prime discriminant for each
prime modulus. Both have Kronecker symbol 1 modulo that prime.

Each timing includes exponent preparation. The FLINT timings also include
normalization, precomputing the inverse, restoring the sign and converting
the result. The Miller–Rabin timings include all required final squarings.
The Tonelli–Shanks timings end after the initial modular power, before the
remaining square root steps.

Each input gets one warm-up and four timed repetitions, alternating the
order of implementations. The table sums the median times for eight inputs
per workload. On every repetition the program checks that the exact residues
and probable prime decisions agree. Its `--check` mode also covers all
normalization shifts from 0 to 63, input/output aliasing and fallback cases.

### Local GMP build

The last column replaces only `mpz_powm` via `dlopen` and `dlsym`. FLINT
continues to use Homebrew GMP. The [local build script](native-gmp.sh)
builds GMP 6.3.0 with Apple Clang, `-O3 -mcpu=native` and
`--build=applem4-apple-darwin`. This GMP version uses the `arm64/applem1`
assembly path on the M4 Max.

GMP stopped two short tuning attempts (`tune/tuneup -f 0 -p 2` and
`tune/tuneup -f 0 -p 30`) because timing variation exceeded the 1% tolerance.
The benchmark used no partial tuning parameters. Both workloads differed
from Homebrew GMP by less than 1%, giving little reason to recommend a
local GMP build for these inputs.

## Enable the experimental routine in CM

After preparing the [Mac build](../README.md), run
`CM_BUILD_PREINV=1 lab/build-mac.sh omc2` to compile with FLINT 3,
`-DCM_HAVE_PREINV` and `libcm_powmod.a`. The routine remains disabled until
you set `CM_ECPP_PREINV=1` at runtime. Verbose output confirms the setting
with `CM_ECPP_PREINV=1 (small-base modular powering)`.

The [helper](../../lib/omc-preinv.h) requires a positive odd modulus longer
than 22 limbs, a positive exponent and a nonzero base whose absolute value
fits in one limb. CM falls back to its usual implementation if any condition
fails, if the output would overwrite the modulus or if the FLINT result is
improperly normalized. Proof acceptance criteria and verifiers are unchanged.
