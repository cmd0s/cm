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

## Prove a prime on Apple Silicon

Install the Apple Command Line Tools, Homebrew and Python 3.9 or later.
Run these commands from the repository root. The scripts fetch CM 0.4.4
and MPFRCX 0.6.3, check their SHA-256 hashes and build under `.cm-lab/`.

```sh
brew install gmp mpfr libmpc pari flint open-mpi prrte
lab/prepare-mac.sh
lab/build-mac.sh omc2
make -C .cm-lab/omc2 -j4 check
```

Generate a certificate for the 157-digit Mersenne prime **2⁵²¹ − 1**.
This example runs on one process and checks the proof with CM and then
with PARI/GP in a separate process.

```sh
python3 -B lab/bench.py quickstart --cases m521 --profiles control
python3 -B lab/report.py quickstart > .cm-lab/logs/quickstart.csv
.cm-lab/omc2/install/bin/ecpp-check -f .cm-lab/runs/quickstart/m521-control-1/proof
```

The last command exits with status 0 only for a complete, valid proof.
Its final line should read

```text
The file contains a valid ECPP certificate in the CM format.
```

The run directory contains the PARI/GP certificate (`proof`), its Primo
export (`proof.primo`), two checkpoints and the verification record
(`result.json`). Use a fresh label in place of `quickstart` on each run.

**Use trusted inputs.** CM evaluates `-n` expressions and reads certificate
files [through PARI/GP](lib/pari.c). Treat both as GP code.

For a standard source build on other systems, see [INSTALL](INSTALL).
For MPI, the upstream comparison build, regression tests and checkpoint
recovery, follow the [benchmark guide](lab/README.md).

## Results and reproducibility

On an Apple M4 Max with 12 local MPI processes, the experimental
`invDefer` profile reduced the sum of median times by **20.4%** compared
with `fixed24` (35.55 s to 28.30 s). Both profiles used the same omc2
build. Each median covers two runs including both certificate checks.
See the [measurements and limitations](lab/OMC2.md#complete-proofs)
and the raw data for [three inputs of 969–1,001 digits](lab/omc2-abba.csv)
and [one input of 1,301 digits](lab/omc2-1301.csv).

You can [recalculate the four-input total](lab/OMC2.md#recalculate-the-four-input-total)
with Python alone. To see the individual pairs in the first CSV, run

```sh
python3 -B lab/paired.py lab/omc2-abba.csv --cases p1001 q1001 m3217 \
    --baseline fixed24 --profile invDefer --ranks 12 --repeat 2 --include-gp
```

| Question | Guide and data |
| --- | --- |
| How does the fork compare with CM 0.4.4? | [Initial serial runs](lab/RESULTS.md) and [eight-process MPI runs](lab/LARGE-MPI.md) |
| Where does time go on larger inputs? | [CPU scaling and a 10,000-digit proof on an earlier build](lab/CPU.md) |
| How do the search strategies differ? | [Full proofs](lab/OMC2.md) and [one MPI step at a time](lab/STEP.md) |
| Can both proof phases run at once? | [Overlapping search and curve construction](lab/OVERLAP.md) |
| Which arithmetic routines were tested? | [GMP and FLINT](lab/arith/README.md) and [a standalone Metal probe](lab/metal/README.md) |

## Upstream and license

`main` is based on [CM 0.4.4](https://gitlab.inria.fr/enge/cm/-/tree/0.4.4).
The `master` branch preserves an upstream development snapshot at
`b3f070c`. The release tags belong to upstream. See the
[CM source repository](https://gitlab.inria.fr/enge/cm) and the
[upstream manual](doc/cm.texi) for the original library and applications.

The `-omc2` suffix identifies the fork in the library, verbose command-line
output and new Primo format 4 certificates. The export keeps the CM project
URL and credits Andreas Enge for the original software and OneMoreCurve for
the performance and MPI changes. Existing certificates retain their original
bytes and hashes.

CM and the changes in this fork are distributed under the
[GNU General Public License, version 3 or later](COPYING).
