# ECPP verification, discriminant selection and MPI scaling

**Proving the primality of `10^9999 + 33603` and checking the proof twice took 11 h 8 min 54 s.**
The certificate has 805 links. The [five long runs](long-mpi.csv) include
timings and SHA-256 hashes. The [breakdown by size](long-mpi-size.csv) shows
how costs changed as the numbers in the chain got smaller.

These experiments used the [ECPP engine](../lib/ecpp.c) and
[verifier](../lib/pari.c) changes from commit `8168ca2`. All runs used the
same MPI build on one MacBook Pro with an M4 Max (12 performance cores,
4 efficiency cores, 64 GiB RAM). All computation ran on the CPU. Each MPI
job used one coordinator and the remaining processes as workers. macOS
scheduled the processes across cores.

## Parallel verification of the same proof

[verify.py](verify.py) rebuilt the certificate for `10^2000 + 4561` from
the same completed `proof.cert1` and `proof.cert2` files and checked its
SHA-256 hash. The CM timing covers only the `-c` check. The GP timing
includes reading and converting the proof and starting a separate process.
Both checks use PARI. Each setting was tested once.

| Verifier | 1 thread | 7 threads | Speedup |
|---|---:|---:|---:|
| CM | 22.66 s | 3.25 s | 6.96× |
| PARI/GP | 22.63 s | 3.30 s | 6.86× |

The [timings and hashes](verification-threads.csv) apply to verification
alone. Regression tests cover a composite final *q* and a value of *q*
too small to satisfy the bound. The previous check could accept the latter
after squaring the inequality twice.

## Candidate ordering

Both `fixed24` and `ranked24` use the same smoothness bound `B = 2^24`.
The first prioritizes the smallest possible next number. The second also
considers the largest prime factor of the class number *h*. A large factor
often increases the polynomial degree in phase 2, making root finding more
expensive. The [benchmark guide](README.md) describes the scoring rule and
parameters. The deciding metric is elapsed time for a verified proof.

## Scaling from 8 to 16 processes

The input was `10^1500 + 2329`. Each check used seven threads, both in CM
and in the separate GP process. The table gives medians of two runs per
profile in A, B, B, A order. CM time includes both phases, writing the
proof and checking it with `-c`. GP time is additional. In the tables below,
a **high-degree step** is one where the largest prime factor of *h* is
at least 11. Root-finding CPU time is summed across workers.

| Processes | Profile | CM | GP | Steps | High-degree steps | Root-finding CPU |
|---:|---|---:|---:|---:|---:|---:|
| 8 | fixed24 | 28.55 s | 1.19 s | 118 | 15 | 30.79 s |
| 8 | ranked24 | 26.60 s | 1.14 s | 114 | 6 | 23.67 s |
| 12 | fixed24 | 24.25 s | 1.10 s | 106 | 14 | 27.48 s |
| 12 | ranked24 | 24.65 s | 1.12 s | 110 | 6 | 24.01 s |
| 16 | fixed24 | 27.90 s | 1.10 s | 105 | 13 | 30.21 s |
| 16 | ranked24 | 27.73 s | 1.11 s | 109 | 10 | 27.57 s |

Across [all 12 runs](scaling-mpi.csv), repeating a profile with the same
process count produced identical mathematical records in phase 1. Changing
the worker count changed the batch size and the chain itself. Both profiles
had their lowest median at 12 processes, so the longer trials used that
setting. The best setting may vary with the input.

## Discriminant selection at 2,001 digits

Each profile ran twice on `10^2000 + 4561` with eight processes and seven
verification threads. The first four runs used `ranked24`, `fixed24`,
`fixed24` and `ranked24`, in that order. The results informed the choice
of a smaller penalty for the two `ranked12` trials, making this a tuning
input.

| Profile | Steps | Probable prime tests | High-degree steps | Root CPU on those steps | Total root CPU | Phase 1 | CM + GP |
|---|---:|---:|---:|---:|---:|---:|---:|
| fixed24 | 154 | 12,446 | 38 | 109.92 s | 150.74 s | 49.38 s | 84.96 s |
| ranked24 | 170 | 16,453 | 21 | 44.30 s | 103.32 s | 65.69 s | 95.14 s |
| ranked12 | 160 | 13,441 | 23 | 77.30 s | 117.23 s | 52.56 s | 82.55 s |

These are medians from [six runs](discriminants.csv). Phase 1 and CM + GP
are wall times. The larger penalty reduced root-finding costs but produced
a longer chain and required more tests in phase 1. The smaller penalty
reduced total time by 2.8% relative to `fixed24` on this input. The original
ordering remains available.

## Long runs from 3,000 to 10,000 digits

The 3,000- and 5,000-digit inputs were `10^3000 - 4029` and
`10^5000 - 3027` from [OEIS A033874](https://oeis.org/A033874/b033874.txt).
The 10,000-digit input was `10^9999 + 33603` from
[OEIS A096548](https://oeis.org/A096548). Each input passed a preliminary
`ispseudoprime` test. A completed trial required a full proof, successful
checks in CM and PARI/GP, and an audit matching the two phase files and
the Primo export to the certificate.

The series used 12 local MPI processes and a separate limit of 11 verification
threads. Each profile ran once per input, starting with `fixed24` at 3,000
digits and `ranked12` at 5,000 digits. The script selects the profile with
the lowest CM + GP time at 5,000 digits for the 10,000-digit run. An exact
tie goes to `fixed24`. Each run started in an empty directory with no shared
`CM_ECPP_TMPDIR`.

To repeat the protocol with the configured build, use a fresh label and run
the progress command in a second terminal. The [benchmark guide](README.md)
covers setup and monitoring. The original working files are local to the
benchmark machine.

```sh
caffeinate -s python3 -B lab/large.py s2-long --ranks 12 --ranked ranked12
python3 -B lab/progress.py s2-long
```

### Results at 3,000 and 5,000 digits

| Digits | Profile | Steps | High-degree steps | Root CPU | Phase 1 | CM with check | Extra GP check | Total |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3,000 | fixed24 | 235 | 68 | 686.51 s | 202.04 s | 292.34 s | 9.17 s | 301.51 s |
| 3,000 | ranked12 | 217 | 47 | 530.68 s | 187.45 s | 264.05 s | 8.62 s | **272.68 s** |
| 5,000 | ranked12 | 396 | 102 | 3,594.24 s | 1,711.39 s | 2,249.29 s | 58.80 s | 2,308.09 s |
| 5,000 | fixed24 | 401 | 142 | 4,435.84 s | 1,614.51 s | 2,209.33 s | 56.51 s | **2,265.84 s** |

Totals use unrounded CM and GP times. Phase 1 is part of CM time. CPU times
overlap across workers. All four proofs passed both checks and the file
audit. Both profiles include earlier changes from this fork. The
[eight-process study](LARGE-MPI.md) compares the fork with upstream CM 0.4.4.

At 3,000 digits, `ranked12` reduced root-finding CPU time by 22.7% and total
time by 9.6%. At 5,000 digits, it saved 19.0% of root-finding CPU time but
increased total time by 1.9%. The script therefore selected `fixed24` for
10,000 digits. Ranking remains optional.

### Why the size of the current number matters

At 5,000 digits the probable prime (PRP) test count fell from 81,793 to
77,713. Grouping the steps by the number of digits in *p* at the start of
each step explains how fewer tests could take longer.

| Digits in p | Profile | Steps | PRP tests | PRP time | Phase 1 time in range |
|---|---|---:|---:|---:|---:|
| 4,001–5,000 | fixed24 | 82 | 26,290 | 636.32 s | 964.56 s |
| 4,001–5,000 | ranked12 | 92 | 32,493 | 807.19 s | 1,137.39 s |
| 1–4,000 | fixed24 | 319 | 55,503 | 423.61 s | 649.94 s |
| 1–4,000 | ranked12 | 304 | 45,220 | 353.45 s | 574.00 s |

In the most expensive range, 6,203 extra tests cost 170.87 s. On smaller
numbers, 10,283 fewer tests saved 70.16 s. Using unrounded timings, PRP
tests took 100.72 s longer overall. A future scoring rule could price each
bit of lost reduction using the measured test cost at the current size of
*p*. Evaluating that rule would require new inputs.

## The 10,000-digit proof

Run `p10000-fixed24-1` started on 13 December 2026 at 17:25:46 Warsaw time
and continued without a restart into 14 December. CM checked the proof as it
wrote it. A separate GP process checked the saved file with
`primecertisvalid`. Both checks use PARI. The audit confirmed that all 805
links form a chain for the exact input and that the Primo export fields
match. The final *q* was 617,189,590,649. The Primo application was never run.

| Measurement | Wall time | Seconds |
|---|---:|---:|
| Phase 1, chain search | 8 h 59 min 0 s | 32,340.25 |
| Phase 2, curve and point construction | 1 h 48 min 28 s | ≈ 6,508 |
| CM check on 11 threads | 10 min 38 s | 638.39 |
| Full CM process including the check | 10 h 58 min 15 s | 39,494.61 |
| Additional GP check on 11 threads | 10 min 39 s | 639.45 |
| **CM + GP** | **11 h 8 min 54 s** | **40,134.06** |

CM time also includes startup, preliminary testing and file output.
The phase 2 completion message reports time to the nearest second. The CSV
field `phase2_s` is empty because MPI writes the last checkpoint before
stopping that timer. The subsequent Python audit is outside the CM + GP time.

- Phase 1 performed 317,983 PRP tests in 23,228.29 s, or 71.8% of phase 1
  and 57.9% of total time. The 169 steps with more than 8,000 digits in *p*
  accounted for 14,383.11 s of PRP testing alone.
- In phase 2, the 336 high-degree steps out of 805 consumed 36,830.15 of
  51,903.13 CPU seconds spent finding roots (71.0%).
- An eight-hour run would require a saving of 3 h 8 min 54 s. Eliminating
  phase 2 entirely would still fall short. Halving PRP time on this chain
  while holding all other costs constant would give about 7 h 55 min 20 s.
  This estimate is hypothetical. The speedup has yet to be demonstrated.

### Build provenance and report generation

All five long runs used the same MPI executable with SHA-256
`124e1b7e7461b55107dac424837c3cd1a191ddf1016081251589e5cb9d2373f2`.
Commit `6e180a3` changed the version label and export comments while the
last trial was running. The processes and certificate headers still reported
`0.4.4`, although the measurements used the modified code from `8168ca2`.
The original files were preserved unchanged.

With the original `s2-long` run directories available, regenerate and compare
both CSV files from the repository root. Fresh runs will have different
timings and may produce different hashes.

```sh
python3 -B lab/report.py s2-long > .cm-lab/logs/s2-long.csv
python3 -B lab/report.py --by-size s2-long > .cm-lab/logs/s2-long-size.csv
cmp .cm-lab/logs/s2-long.csv lab/long-mpi.csv
cmp .cm-lab/logs/s2-long-size.csv lab/long-mpi-size.csv
```
