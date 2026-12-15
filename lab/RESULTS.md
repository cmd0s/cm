# Initial CM 0.4.4 benchmarks on a MacBook, 13 December 2026

In single-threaded runs, `fast24` was faster on **7 of 8 inputs**.
The sum of median times fell from 917.12 to 496.61 s, a 45.9% reduction.
This sum counts each input once, so the longest jobs dominate the result.
Some inputs were used for tuning. The [CSV](results.csv) contains all 65
completed trials.

## Full runs with one process

Each pair used the same input. Times include startup, both phases, writing
the certificate and checking it in CM with `-c`. The table gives medians
where runs were repeated and the observed time otherwise. Speedup is
upstream time divided by `fast24` time. A ratio below 1 means a slowdown.

| Case | Digits | Runs per build | Upstream (s) | fast24 (s) | Speedup | Steps, upstream → fast24 |
|---|---:|---:|---:|---:|---:|---:|
| m2203 | 664 | 3 | 12.40 | 5.68 | 2.18× | 52 → 57 |
| m3217 | 969 | 2 | 27.15 | 30.01 | 0.90× | 74 → 89 |
| p1001 | 1,001 | 3 | 34.13 | 25.96 | 1.31× | 79 → 94 |
| q1001 | 1,001 | 2 | 41.82 | 34.79 | 1.20× | 85 → 99 |
| m4253 | 1,281 | 1 | 191.63 | 78.52 | 2.44× | 88 → 114 |
| p1301 | 1,301 | 1 | 194.69 | 72.56 | 2.68× | 94 → 111 |
| m4423 | 1,332 | 2 | 174.32 | 96.11 | 1.81× | 91 → 120 |
| p1501 | 1,501 | 1 | 240.97 | 152.96 | 1.58× | 106 → 135 |

The [benchmark script](bench.py) defines `mK` as `2^K - 1`. The other inputs
are `p1001 = 10^1000 + 453`, `q1001 = 10^1000 + 10^700 + 2247`,
`p1301 = 10^1300 + 11523` and `p1501 = 10^1500 + 2329`.

## What affected performance

- **Smoothness bound B.** For the 4,253-bit input `m4253`, upstream used
  `B = 2^28` throughout the chain. Adapting the bound alone gave 98.59 s.
  Capping the adaptive bound at `2^24` gave 77.48 s. Adding point scaling
  gave 78.52 s. From upstream to `fast24`, time spent on greatest common
  divisors (GCDs) fell from 124.37 to 6.46 s. The longer chain increased
  phase 2 time from 26.99 to 33.50 s.
- **Cost of setting B too low.** For `m3217`, GCD time fell from 9.78 to
  3.34 s, but phase 2 time rose from 7.93 to 13.52 s. The full run took
  10.6% longer. A follow-up profile, `fast25`, chosen after seeing this
  result, had a median of 21.59 s over two trials. In single trials on
  `m2203`, `p1001` and `q1001`, it took 6.42, 32.64 and 35.72 s,
  respectively. On all three, `fast24` was faster. The table uses the same
  profile for all eight inputs.
- **Point scaling.** Replaying phase 2 three times per profile from the
  same `p1001` phase 1 file isolated the effect of point construction while
  keeping the chain fixed. Median wall time including CM verification
  fell from 12.95 to 12.61 s (2.6%). Median CPU time spent constructing
  points fell from 2.92 to 2.64 s.
- **Parameter selection.** A useful metric for future comparisons is the
  cost of both phases per bit of reduction, including polynomial root
  finding. On `p1501`, root finding alone used 46.70 CPU seconds with
  `fast24`. Before changing defaults, test the selection rule on fresh
  inputs and repeat the longest runs.

## Open MPI on the same MacBook

Eight MPI processes comprised one coordinator and seven workers. The
`fixed24` and `dynamic24` profiles ran twice each, reversing the order in
the second pair. The table shows median full CM times in seconds. At eight
processes, upstream MPI ran just once, on `m2203`.

| Case | Upstream MPI | fixed24 | dynamic24 | Probable prime tests, fixed / dynamic |
|---|---:|---:|---:|---:|
| m2203 | 52.12 | 4.96 | 4.95 | 1,573 / 2,105–2,107 |
| p1001 | — | 11.63 | 11.67 | 2,914 / 3,828–3,834 |

For `m2203`, upstream MPI used `B = 2^29`. In the first `fixed24` trial,
the time to prepare the prime product fell from 15.89 to 0.28 s and GCD
time fell from 32.75 to 1.29 s. Chain length rose from 38 to 46 steps.
The roughly 10.5× speedup reflects the high cost of the upstream MPI
settings on this input. The optimized serial build already took just
5.68 s. For `p1001`, serial `fast24` took 25.96 s and MPI `fixed24` took
11.63 s. The search rules and chain changed along with process count,
so these times cannot isolate the effect of parallelism.

With the same bound and process count, both scheduling policies produced
identical mathematical records in phase 1 across all five comparisons,
including those with three and four processes. The `chain_sha256` hash
excludes times and counters. Dynamic scheduling performed more tests with
no clear time saving. These results favor fixed scheduling.

## Method

The test system used an Apple M4 Max with 64 GiB RAM, macOS 27.2.1 arm64
and Apple Clang 17 with `-O3 -mcpu=native`. Both builds used GMP 6.3.0,
MPFR 4.2.2, MPC 1.4.1, MPFRCX 0.6.3, PARI 2.19.0, FLINT 3.6.0 and
Open MPI 5.0.11, with one PARI thread per process. Some independent jobs
ran concurrently within a total limit of eight compute processes. macOS
scheduled the processes across cores. Repeated comparisons reversed the
profile order. Changes in load and temperature may affect small timing
differences. The largest input in this series had 1,501 digits.

The benchmark script checked CM's log for a successful verification,
matched the proof to the input, checked the chain length and ran
`primecertisvalid` in a separate PARI/GP process. The extra check is timed
in `gp_s` and excluded from `wall_s`. Both checks rely on PARI and share
its mathematical implementation. The report also checks file hashes,
chain links and Primo export fields against the certificate. The Primo
application was never run.

The `phase1_s` and `phase2_s` values come from the last checkpoint. MPI
writes that checkpoint before the phase 2 timer stops, leaving `phase2_s`
blank in the CSV. Full process wall time is available for MPI runs.

## Reproducing the report

All 65 completed trials passed the checks, covering 43 full serial runs,
6 phase 2 replays and 16 MPI runs. The first table uses only full
`reference` and `fast24` serial runs for inputs with both results. A setup
trial called `mpi-test` stopped before computation because the sandbox
blocked local sockets. It was repeated as `mpi-local` with local socket
access.

Recalculate the opening comparison from the [included CSV](results.csv)
with Python's standard library. Run this from the repository root.

```sh
python3 -B - <<'PY'
import csv
from collections import defaultdict
from statistics import median

times = defaultdict(list)
with open("lab/results.csv", newline="") as source:
    for row in csv.DictReader(source):
        if row["ranks"] == "1" and not row["replay_sha256"]:
            times[row["case"], row["profile"]].append(float(row["wall_s"]))
cases = sorted({case for case, _ in times})
pairs = [(median(times[c, "reference"]), median(times[c, "fast24"]))
         for c in cases if times[c, "reference"] and times[c, "fast24"]]
before, after = map(sum, zip(*pairs))
print(f"Faster on {sum(b < a for a, b in pairs)} of {len(pairs)} inputs")
print(f"{before:.2f} s to {after:.2f} s ({100 * (1 - after / before):.1f}% less)")
PY
```

Regenerating the CSV itself requires the original local run directories,
including proofs and logs. For a fresh comparison, follow the
[benchmark guide](README.md).

```sh
python3 -B lab/report.py baseline trial-one trial-m trial-p paired-small paired-1001 \
    confirm-1332 confirm-1501 holdout-969 holdout-1001 \
    alternative-969 alternative-small replay-1001 mpi-local mpi-comparison \
    mpi-eight mpi-eight-compare mpi-eight-reverse \
    > .cm-lab/logs/rebuilt.csv
cmp lab/results.csv .cm-lab/logs/rebuilt.csv
```
