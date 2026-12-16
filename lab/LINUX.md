# CM 0.4.4 and omc2 on Linux x86-64

This comparison uses the `ecpp` and `ecpp-mpi` programs extracted from
the Ubuntu 24.04 x86-64 package. The reference is Andreas Enge's
[CM 0.4.4](https://www.multiprecision.org/cm/).

## Measurements

Times are medians in seconds for a complete CM run and the separate GP
check of the saved proof. The change is relative to upstream. Each pair
ratio divides the upstream time by the omc2 time for that repetition.
A ratio above 1 favors omc2. Select a profile to inspect its CSV.

| Input | Processes | Profile | CM 0.4.4 (s) | omc2 (s) | Time change | Pair ratios | Steps |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| m2203 | 1 | [`control`](linux-default.csv) | 19.156 | 15.359 | -19.8% | 1.425×, 1.082× | 52 → 52 |
| m3217 | 1 | [`control`](linux-default.csv) | 43.740 | 50.012 | +14.3% | 0.903×, 0.847× | 74 → 74 |
| m2203 | 1 | [`fast24`](linux-serial.csv) | 15.439 | 9.535 | -38.2% | 1.584×, 1.662× | 52 → 57 |
| m3217 | 1 | [`fast24`](linux-serial.csv) | 44.838 | 42.926 | -4.3% | 1.414×, 0.732× | 74 → 89 |
| m2203 | 4 | [`fixed24`](linux-mpi.csv) | 113.070 | 8.485 | -92.5% | 14.839×, 12.195× | 41 → 53 |

With default settings both programs produced byte-identical CM proofs
for each input. The fork finished sooner on `m2203` and took longer on
`m3217` in both repetitions. With `fast24`, the shorter search on
`m2203` outweighed the five extra steps. On `m3217`, each program won
one pair. The two upstream runs alone ranged from 34.05 to 55.63 s, so
the small difference in medians is inconclusive.

The largest difference, **13.33×** on `m2203`, came from the comparison
of two MPI configurations. With the lower smoothness bound, the median
time for phase 1 fell from 108.85 s to 5.96 s, despite the longer chain.
Both programs used four processes. The ratio applies to this input and
these settings. It cannot isolate the effect of code changes alone or
predict the benefit of adding more processes.

## Method

The test ran on 16 December 2026 on an Intel Core i9-14900K in a
12-vCPU KVM guest. The Ubuntu 24.04 container had a quota of four CPUs
and 6 GiB of RAM. The physical machine was shared and cores were not
pinned. These are elapsed times on that system, with only two trials
per configuration. Small differences may reflect scheduling and load.

Both builds used GCC 13.3.0 with `-O2` and no native CPU tuning, GMP
6.3.0, MPFR 4.2.1, MPC 1.3.1, MPFRCX 0.6.3, PARI/GP 2.15.4, FLINT
3.0.1 and Open MPI 4.1.6. The only change to the upstream source was in
its temporary copy of `lib/pari.c`. A single call to `sd_nbthreads("1", d_SILENT)`
before `pari_mt_init()` matched the package's one PARI thread per process.
The reference search, curve construction and verification code are
unchanged. [The build script](build-reference-linux.sh) verifies the
upstream tarballs and shows the adjustment.

The inputs are the Mersenne primes `m2203 = 2^2203 − 1` (664 digits)
and `m3217 = 2^3217 − 1` (969 digits). Three short proofs of `2^521 − 1`
exercised both serial programs and the fork's MPI program before timing.
Each series ran one job at a time, first upstream then omc2 for each
input, reversing the order on the second pass. Each series has its own
upstream timings.

- `control` uses the packaged fork's serial defaults.
- `fast24` enables adaptive smoothness bounds capped at 2²⁴ and point scaling.
- `fixed24` uses one coordinator and three local workers. It sets the
  MPI smoothness bound to 2²⁴. Upstream selects 2²⁹ for this layout.
  This comparison includes the cost of the different search settings.

Each timed job starts a fresh proof and checks it with CM (`-c`).
[bench.py](bench.py) verifies the saved target and calls
`primecertisvalid` in a separate single-threaded GP process.
[report.py](report.py) audits the checkpoints, proof, Primo export
and recorded hashes. The CSVs include the individual timings, step
counts, input hashes and executable hashes.

All 20 timed proofs also passed the packaged `ecpp-check` and a separate
PARI/GP 2.19.0 check on macOS ARM64. These additional checks are outside
the reported times. The Ubuntu x86-64 package built on the benchmark
machine contained byte-identical copies of the timed `ecpp` and
`ecpp-mpi` binaries. Separate CI builds can have different hashes
because the executables include compiler metadata and a build ID.

## Recalculate from the recorded data

With Python 3.9 or later, run the following from the repository root.
Remove `--include-gp` to measure CM alone, including its internal check.

```sh
python3 -B lab/paired.py lab/linux-default.csv --cases m2203 m3217 \
    --profile control --ranks 1 --repeat 2 --include-gp
python3 -B lab/paired.py lab/linux-serial.csv --cases m2203 m3217 \
    --profile fast24 --ranks 1 --repeat 2 --include-gp
python3 -B lab/paired.py lab/linux-mpi.csv --cases m2203 \
    --profile fixed24 --ranks 4 --repeat 2 --include-gp
```

## Run the comparison

Use a fresh checkout on Ubuntu 24.04 with the [build dependencies](../release/BUILDING.md#build-dependencies).
Run as an ordinary user. These commands create both installations
under `.cm-lab/` and leave existing experimental results in `lab/` intact.

```sh
export CM_BUILD_JOBS=4
release/build.sh
lab/build-reference-linux.sh
mkdir -p .cm-lab/omc2/install
tar -xzf dist/cm-*-ubuntu-24.04-*.tar.gz --strip-components=1 -C .cm-lab/omc2/install
lab/compare-linux.sh
```

The [comparison script](compare-linux.sh) writes its reports to
`.cm-lab/logs/` and keeps the proofs, logs and checkpoints under
`.cm-lab/runs/`. To test the extracted package separately, run
`release/test.sh dist/cm-*-ubuntu-24.04-*.tar.gz` outside the timing
window. See the [lab guide](README.md) for additional inputs and profiles.
