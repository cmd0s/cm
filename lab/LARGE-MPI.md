# ECPP with eight MPI processes, 13 December 2026

On an M4 Max MacBook, `fixed24` completed the full CM run **6.09× faster
for a 1,501-digit input** and **3.40× faster for a 2,001-digit input**
than upstream CM 0.4.4 in MPI mode. Including an additional PARI/GP check
of the saved proof reduced those ratios to **5.14× and 2.93×**. Each
version ran twice per input. The results apply to these two numbers and
this configuration.

[Eight runs and SHA-256 hashes](large-mpi8-v1.csv) · [Mac setup](README.md) · [Initial results](RESULTS.md)

## Timings

CM wall time includes MPI startup, both phases, writing the certificate
and checking it with `-c`. The first pair started with `fixed24` and the
second with upstream. For each input and build, the median is the mean
of the two observed times. The headline speedups are ratios of medians.

| Input | Pair | Upstream MPI (s) | fixed24 (s) | CM speedup | CM + GP speedup |
|---|---:|---:|---:|---:|---:|
| `10^1500 + 2329` | 1 | 214.75 | 35.04 | 6.13× | 5.16× |
| `10^1500 + 2329` | 2 | 211.82 | 34.98 | 6.06× | 5.11× |
| `10^2000 + 4561` | 1 | 344.05 | 101.80 | 3.38× | 2.91× |
| `10^2000 + 4561` | 2 | 347.89 | 101.70 | 3.42× | 2.95× |

| Digits | CM medians (s) | Speedup | CM + GP medians (s) | Speedup | Fastest upstream CM / slowest fixed24 CM |
|---:|---:|---:|---:|---:|---:|
| 1,501 | 213.29 → 35.01 | 6.09× | 220.02 → 42.83 | 5.14× | 6.04× |
| 2,001 | 345.97 → 101.75 | 3.40× | 363.46 → 124.00 | 2.93× | 3.38× |

The last column describes only the observed spread. Two runs cannot
establish a reliable confidence interval. Both builds used eight MPI
processes for each input.

## Where the time went

Most of the savings came from removing small factors from curve orders.
Upstream MPI used `B = 2^29` and `fixed24` used `B = 2^24`. Each of the
seven workers formed its own group. The fork also included a fix for
dispatching the last batch of probable prime tests. The measurements
capture the combined effect of these changes. Serial adaptation, point
scaling and dynamic scheduling were disabled.

Each cell shows the change from upstream to `fixed24`.

| Digits | Prime product setup (s) | GCD (s) | Full phase 1 (s) | Steps | Probable prime tests |
|---:|---:|---:|---:|---:|---:|
| 1,501 | 15.32 → 0.27 | 171.65 → 6.29 | 197.03 → 18.95 | 94 → 118 | 5,194 → 7,651 |
| 2,001 | 15.07 → 0.28 | 266.34 → 9.64 | 308.23 → 49.57 | 129 → 154 | 8,438 → 12,446 |

The smaller bound produced longer chains and required more tests. For the
2,001-digit input, aggregate CPU time spent finding roots in phase 2 rose
from 93.30 to 150.45 s. In 38 of the 154 `fixed24` steps, the largest prime
factor of the class number was at least 11. Those steps consumed about
110 CPU seconds, or 73% of root-finding time. The analysis matched increments
of the cumulative timer in `proof.cert2` to step numbers in the log.
CPU times overlap across workers.

The [follow-up study](CPU.md) tested whether giving priority to candidates
with lower estimated phase 2 costs could reduce total time including
verification. It kept the other candidates available and added 3,000-
and 5,000-digit inputs.

## Test conditions and validation

- These runs used the MPI executables from the [initial series](RESULTS.md).
  The upstream source was tag `0.4.4` and the fork source was commit
  `822a84a`. Both builds limited PARI to one thread per process.
- The MacBook had an Apple M4 Max and 64 GiB RAM and ran macOS 27.2.1,
  Apple Clang 17 and Open MPI 5.0.11. One coordinator and seven workers
  ran on localhost. Each trial ran alone in a fresh directory with
  `CM_ECPP_TMPDIR` unset.
- All eight certificates passed the CM check and a separate
  `primecertisvalid` check of the saved file in PARI/GP. Both use PARI.
  The audit checked the proof target, both phases and the Primo export
  fields. The Primo application was never run.
- Repeating a profile and input produced the same phase 1 chain. Some
  curve coefficients and points varied in phase 2, giving the final
  files different SHA-256 hashes. All proofs matched their targets.

## Reproducing the comparison

Run these commands from the repository root to calculate the ratios directly
from the included CSV. They require no MPI job or local proof files.

```sh
python3 -B lab/paired.py lab/large-mpi8-v1.csv --ranks 8 --cases p1501 p2001 --profile fixed24 --repeat 2
python3 -B lab/paired.py lab/large-mpi8-v1.csv --ranks 8 --cases p1501 p2001 --profile fixed24 --repeat 2 --include-gp
```

See the [build and benchmark guide](README.md) to run a new comparison.
The original working directories, certificates and logs stayed on the
benchmark machine. With those directories available,
`python3 -B lab/report.py large-mpi8-v1` regenerates the source CSV.
