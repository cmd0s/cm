# CM 0.4.4-omc2 benchmarks with MPI and FLINT

14 December 2026 · OneMoreCurve fork of Andreas Enge’s CM · Apple M4 Max, macOS 27.2.1, arm64

**`invDefer` was faster than `fixed24` in all eight paired runs**
on numbers with 969–1,301 digits. The sum of the four median times fell from
35.55 s to 28.30 s, a **20.4% reduction**. Both profiles used the same build,
including the faster sieve. Timings include both final certificate checks.

## Complete proofs

Each run used 12 MPI processes on `localhost`, including 11 workers. The
final CM and GP checks each used 11 threads. Each time below is the median
of two runs with the profile order reversed for the second run. The metric
is `wall_s + gp_s`. It excludes the subsequent Python audit of Primo fields,
chain consistency and file hashes. CM and the separate GP process both use
PARI. These tests did not run the Primo application.

| Input | Digits | `fixed24` | `invDefer` | Time saved | Chain links | Probable prime (PRP) tests |
|---|---:|---:|---:|---:|---:|---:|
| `10^1000 + 453` | 1,001 | 7.869 s | 5.142 s | 34.7% | 70 → 77 | 3,206 → 3,390 |
| `10^1000 + 10^700 + 2247` | 1,001 | 6.382 s | 5.948 s | 6.8% | 69 → 85 | 2,594 → 4,343 |
| `2^3217 − 1` | 969 | 6.387 s | 4.543 s | 28.9% | 68 → 82 | 3,126 → 3,866 |
| `10^1300 + 11523` | 1,301 | 14.915 s | 12.666 s | 15.1% | 88 → 111 | 5,139 → 7,756 |

The first two inputs informed the profile choice. Tests on the last two
followed that choice. For every input and profile, both repetitions produced
the same hash of the mathematical fields in phase 1. The curve points and
the bytes of the final certificates can vary. See the [969–1,001 digit
runs](omc2-abba.csv) and [1,301 digit runs](omc2-1301.csv).

### Recalculate the four-input total

Run this example from the repository root with Python 3.9 or later.
It uses both CSV files and includes the separate GP check for each
trial before taking medians. The 1,301-digit file also contains the
`inv24` measurements discussed below.

```sh
python3 -B - <<'PY'
import csv
from collections import defaultdict
from statistics import median

times = defaultdict(list)
profiles = ("fixed24", "invDefer")
cases = ("p1001", "q1001", "m3217", "p1301")
for path in ("lab/omc2-abba.csv", "lab/omc2-1301.csv"):
    with open(path, newline="") as source:
        for row in csv.DictReader(source):
            if row["profile"] in profiles:
                times[row["case"], row["profile"]].append(
                    float(row["wall_s"]) + float(row["gp_s"]))
assert all(len(times[c, p]) == 2 for c in cases for p in profiles)
before, after = (sum(median(times[c, p]) for c in cases) for p in profiles)
print(f"{before:.2f} s to {after:.2f} s ({100 * (1 - after / before):.1f}% less)")
PY
```

### Isolating modular exponentiation

Two series compared `fixed24` and `inv24` on four identical prefixes of a
saved proof of `10^2000 + 4561`. At indices 0, 5, 10 and 15, the current
`p` had 2,001, 1,954, 1,887 and 1,824 digits, respectively. Within each
pair, both profiles produced the same `p`, `D`, `q` and PRP test count.
The four steps required 275 tests and reduced the bit length by 211 bits
in total. Reversing the profile order reproduced those results.

| Sum of medians over four steps | `fixed24` | `inv24` | Time saved |
|---|---:|---:|---:|
| Search excluding setup | 1.823 s | 1.622 s | 11.0% |
| PRP tests within the search | 0.738 s | 0.634 s | 14.1% |
| Modular square roots within the search | 0.428 s | 0.338 s | 21.2% |

The [16 samples with SHA-256 hashes](omc2-pow.csv) cover selected steps
in phase 1. On the full 1,301-digit proof, `inv24` kept the same 88 links
and took 14.632 s compared with 14.915 s for `fixed24`. Two repetitions
give little evidence for a difference as small as 1.9%.

### Why the percentages may change at 10,000 digits

For the three inputs with 969–1,001 digits, switching from `fixed24` to
`invDefer` cut the sum of median times for removing small factors from
7.83 s to 1.46 s. The number of PRP tests rose from 8,926 to 11,599, and
the time spent on them rose from 2.96 s to 3.70 s. On these inputs, the
savings outweighed the extra PRP work.

In the [earlier proof of `10^9999 + 33603`](long-mpi.csv), removing small
factors took just 160.58 s out of 40,134.06 s (0.4%). PRP tests took
23,228.29 s (57.9%). Each PRP test costs more as the input grows.
The initial bound `B` for `invDefer` would also be 2²⁶ for this number,
compared with 2²² in the 1,001-digit trials. This series did not repeat
the 10,000-digit proof. To evaluate modular exponentiation on larger
inputs, compare identical steps at a fixed `B`.

## Changes in this revision

* **Prime table.** [The new implementation](../lib/nt.c) uses a sieve of
  Eratosthenes over odd numbers. The [regression test](test_sieve.c)
  compared it with the former GMP loop on all 9,999,991 valid MPI inputs,
  all 99,991 valid serial inputs and three out-of-range cases per build.
  Initializing the MPI table in a separate process took 22 ms, down from
  765 ms. Each process pays this cost once, on first use.
* **Curve orders.** [The search](../lib/ecpp.c) reuses six temporary
  integers and moves matches with `mpz_swap`. The output array grows with
  the number of orders found. The earlier implementation allocated six
  integers per discriminant.
* **Adaptive MPI bound.** [CM](../lib/ecpp.c) recomputes products when
  the interval width changes and uses the bit length of the current `p`
  on resume. The [on-disk primorial cache](../lib/mpi.c) is valid only for
  intervals of width 2²⁹. The original proof input still determines `Dmax`
  and the class number constraints.
* **Modular exponentiation.** The [optional implementation](arith/README.md)
  uses one function from the FLINT development tree compiled against local
  FLINT 3.6.0. It requires both a build option and a runtime setting. In
  tests on 1,001–2,001 digits, Miller–Rabin tests took 11.86% less time and
  exponentiation in Tonelli–Shanks took 21.33% less time. Building GMP
  locally saved just 0.17% overall. The tests left system libraries unchanged.
* **Breaking ties.** The heuristic estimates root extraction cost from the
  prime factors of the degree `h/g`. For `t` distinct prime divisors of
  `|D|`, take `g = 2^(t−1)`. Counting multiplicities, each factor 2 gets
  weight 1.3, each 3 gets 4.5 and each larger prime `p` gets `3.5 × p^1.6`.
  [FLINT’s implementation](https://github.com/flintlib/flint/blob/47cfcea9a83321df209941d24016b7aef43c7440/src/ecpp/disc.c)
  inspired the heuristic. These profiles leave `CM_ECPP_ROOT_PENALTY` at
  zero, so the cost only breaks ties between candidates with `q < p` and
  equal bit lengths.
* **Deferring small reductions.** When `p` has at least 512 bits, the
  optional deferral policy sets aside candidates with low bit gains. If the
  first round yields too little progress, the search adds at most one batch
  of new signed primes `q*` before reconsidering those candidates. It merges
  duplicate `q` values, skips candidates already exhausted and restores the
  usual MPI criterion with cycle detection. The regular search can then
  continue. The threshold affects search order only. The proof requirements
  stay the same.

## Benchmark profiles

| Profile | Settings |
|---|---|
| `fixed24` | `CM_ECPP_MPI_B_BITS=24`, original ordering |
| `auto26` | `CM_ECPP_MPI_ADAPTIVE=1`, `CM_ECPP_MPI_B_BITS=26` |
| `ties26` | `auto26` plus `CM_ECPP_DEGREE_TIES=1` |
| `defer12` | `ties26` plus `CM_ECPP_MPI_DEFER_BITS=12` |
| `inv20`, `inv24` | Fixed `B` of 2²⁰ and 2²⁴ respectively, with `CM_ECPP_PREINV=1` |
| `inv26`, `invTies`, `invDefer` | `auto26`, `ties26`, `defer12` respectively, with `CM_ECPP_PREINV=1` |

With adaptation enabled, the exponent is
`min(limit, max(20, ceil(log2(L²/4))))`, where `L` is the current bit length
of `p` and `limit` is the configured cap. The bounds above assume one worker
per group. For larger MPI groups, multiply the bound by the number of workers
in the group. Adaptation and tie-breaking accept 0 or 1. The deferral
threshold accepts 0–64 bits. All three are off by default. Set
`CM_ECPP_PREINV=1` to activate the optional FLINT function.

## Other experiments

* [CM 0.4.4-omc1](omc1-b-small.csv) took 9.57, 12.04 and 17.16 s on the
  first 1,001-digit input at fixed bounds of 2²⁴, 2²⁵ and 2²⁶ respectively.
  At 2²⁴, the chain matched the one from omc2 with the same profile.
  The [first adaptive trial](omc2-screen.csv) and [seven-profile
  comparison](omc2-first.csv) used earlier development builds of omc2
  before the sieve was enabled. Each CSV records the hash of its executable.
* [Single-step tests](STEP.md) at indices 0, 4 and 9 of the first 1,001-digit
  input with 12 processes took 3.21 ms/bit for `fixed24`, 2.40 for `auto26`,
  2.55 for `inv26` and 2.54 for `invDefer`. This is total search time divided
  by total bits gained, with setup measured separately. See the [12 samples](omc2-samples.csv)
  and [75 PRP batches](omc2-batches.csv).
* [Overlapping phases](OVERLAP.md) cut the 664-digit trial from 4.60 s to
  3.93 s with a fixed 6+2 process split and an identical chain. A [regular
  eight-process run](omc2-plain8.csv) with the same profile took 1.71 s
  and produced 57 links compared with 59. The [split runs](omc2-overlap.csv)
  also include a 386-digit trial on an earlier build. All these times exclude
  the audit after GP. Phase overlap remains a separate experiment.
* The [Metal prototype](metal/README.md) passed 33,163 comparisons with GMP
  up to 1,024 bits. On a batch of 32 numbers of 1,024 bits each, it achieved
  0.028× the throughput of one GMP thread. The prototype remains separate
  from CM. This version of CM uses the specialized base-2 test only from
  3,000 bits onward.

## Reproducing the measurements

[Prepare the dependencies](README.md) and run these commands from the
repository root. Choose a new label for each series. On the first build,
the script downloads one pinned FLINT source file and checks its SHA-256 hash.

```sh
CM_BUILD_PREINV=1 lab/build-mac.sh omc2
export CM_BENCH_BUILD=omc2
python3 -B lab/bench.py compare-omc2 --cases p1001 q1001 m3217 \
    --profiles fixed24 invDefer --repeat 2 --ranks 12 --verify-threads 11
python3 -B lab/report.py compare-omc2 > .cm-lab/logs/compare-omc2.csv
python3 -B lab/paired.py .cm-lab/logs/compare-omc2.csv --cases p1001 q1001 m3217 \
    --baseline fixed24 --profile invDefer --ranks 12 --repeat 2 --include-gp
python3 -B lab/bench.py compare-1301 --cases p1301 --profiles fixed24 inv24 invDefer \
    --repeat 2 --ranks 12 --verify-threads 11
python3 -B lab/report.py compare-1301
```

For a build without the extra FLINT function, use `lab/build-mac.sh omc2`
and profiles without the `inv` prefix. Preserve any executable needed to
resume an earlier proof. The `.cm-lab/candidate` directory is separate.

The [single-step comparison](STEP.md) needs a local run directory with
checkpoint hashes in `result.json`. The original source was the
[eight-process `p2001-fixed24-1` run](discriminants.csv). If you need a
new source, generate a complete proof once with the following command.
Compare its `chain_sha256` from `lab/report.py` with `source_chain_sha256`
in [the samples](omc2-pow.csv) before comparing individual steps.

```sh
python3 -B lab/bench.py s2-2001 --cases p2001 --profiles fixed24 --ranks 8 --verify-threads 7
python3 -B lab/report.py s2-2001
```

These two commands work on copies of the saved prefixes. They do not run
another complete proof.

```sh
python3 -B lab/step.py powers-a --source .cm-lab/runs/s2-2001/p2001-fixed24-1 \
    --indices 0 5 10 15 --profiles fixed24 inv24 --ranks 12
python3 -B lab/step.py powers-b --source .cm-lab/runs/s2-2001/p2001-fixed24-1 \
    --indices 0 5 10 15 --profiles inv24 fixed24 --ranks 12
```

## Validation

Both builds passed `make check`. The build without the extra FLINT function
also passed `make dist`, and the archive contained the new headers. The
linker warned that the macOS deployment target was 26.1 while Homebrew
libraries targeted 27.0. Tests ran on 27.2.1.

Local tests covered point construction and export, rejection of invalid
certificates, recovery after interruption in either phase, cycles, chain
reproduction across a change in `B`, and forced fallback to deferred
candidates with a 64-bit threshold. Single-step mode requires `-1 -f`,
rejects `-c` and produces no final proof. See the [regression tests](README.md#regression-tests)
for commands.
