# Building and benchmarking CM on Linux and macOS

Compare this fork with upstream CM 0.4.4 on one machine. Choose the
[Linux setup](#linux) or the [Apple Silicon setup](#apple-silicon),
then use the same Python commands to run proofs, check certificates and
compare timings. Run all commands from the repository root.
[bench.py](bench.py) defines the inputs and profiles.

- [Builds and tests](#builds-and-tests) · [Running benchmarks](#running-benchmarks)
- [Profiles](#profiles) · [Candidate ranking](#candidate-ranking) · [Verification](#verification)
- [Long runs](#long-runs) · [Recovery](#recovery) · [Cycles in phase 1](#cycles-in-phase-1)
- [Linux reproduction](LINUX.md) · [M4 Max results](OMC2.md) · [Earlier experiments](#earlier-experiments)
- [Single steps](STEP.md) · [Overlapping phases](OVERLAP.md) · [GMP and FLINT](arith/README.md) · [Metal](metal/README.md)

## Builds and tests

The benchmark scripts require Python 3.9 or later and PARI/GP (`gp`).
For parallel runs, use Open MPI 4 or 5. The scripts look for `ecpp`,
`ecpp-check` and `ecpp-mpi` in the following directories.

| Executable directory | Source and purpose |
| --- | --- |
| `.cm-lab/omc2/install/bin/` | The fork, selected by default |
| `.cm-lab/reference/install/bin/` | CM 0.4.4, needed for comparisons with upstream |
| `.cm-lab/candidate/install/bin/` | An alternative build directory, also used for older runs |

**Keep the binary for any proof you may need to resume.** Rebuilding in
the same directory can change its hash. To select a preserved older build,
set `CM_BENCH_BUILD=candidate`. The runner compares the executable's SHA-256
with the value recorded at the start of the run.

### Linux

Follow the [Linux reproduction guide](LINUX.md) to install dependencies
and put the fork's tools and data in the layout above. To compare the
fork with upstream, run [build-reference-linux.sh](build-reference-linux.sh)
once in a checkout with no existing `.cm-lab/reference/` directory.

```sh
lab/build-reference-linux.sh
```

The script verifies the SHA-256 hashes of CM 0.4.4 and MPFRCX 0.6.3,
builds the reference version with GCC and Open MPI, runs `make check`
and prints both ECPP executable hashes. To use local release archives,
set `CM_UPSTREAM_ARCHIVE` and `CM_MPFRCX_ARCHIVE` to their paths. The
Linux reference build defaults to two parallel jobs. Set `CM_BUILD_JOBS`
to a positive integer to change it.

### Apple Silicon

Install the Apple Command Line Tools and Homebrew.
The scripts look for Homebrew in `/opt/homebrew`. Set `BREW_PREFIX` if your
installation uses another path. The default build uses eight jobs. Set
`CM_BUILD_JOBS` to an integer from 1 through 8 to change it.

```sh
brew install gmp mpfr libmpc pari flint open-mpi prrte
lab/prepare-mac.sh
lab/build-mac.sh reference
lab/build-mac.sh omc2
make -C .cm-lab/reference -j4 check
make -C .cm-lab/omc2 -j4 check
```

[prepare-mac.sh](prepare-mac.sh) downloads missing CM 0.4.4 and MPFRCX
0.6.3 archives from the upstream project and verifies their SHA-256 hashes.
It installs MPFRCX in `.cm-lab/prefix` and keeps an existing upstream
snapshot in `.cm-lab/upstream` intact. [build-mac.sh](build-mac.sh) works
on copies under `.cm-lab/`.

For a fresh checkout, the build script reuses the release's generated
Autotools files after checking compatibility. Changes beyond the supported
version string and `EXTRA_DIST` adjustments may require `autoreconf -fi`.
Changes to the manual require Texinfo. See [INSTALL](../INSTALL) for the
standard build. For the optional `inv*` profiles, follow the
[FLINT build instructions](arith/README.md#enable-the-experimental-routine-in-cm).

### Build settings for comparisons

The [release build](../release/build.sh) and the Mac benchmark build
compile the fork with `-DCM_SINGLE_THREAD`. This limits PARI to one thread
per process during computation. The reference scripts apply the same limit
directly to `lib/pari.c` in a working copy of CM 0.4.4, which predates
the flag. The runner checks the thread count in the CM log. The fork can
still use more threads during [verification](#verification).

Both builds of the fork also set `-DCM_RELOCATABLE`. Keep `bin/` and
`share/cm/` together when moving an installation. If the modular
polynomial tables live elsewhere, set `CM_MODPOLDIR` to the directory
containing `af/`, `df/` and `mf/`. See the [installation guide](../release/README.md).

### Regression tests

Run the same tests on Linux and macOS using the `omc2` build. The first
group needs a C compiler (`cc`) and runs without starting an MPI job.

```sh
python3 -B lab/test-local.py
python3 -B lab/test_checkpoints.py
python3 -B lab/overlap_test.py
```

Each of the following tests starts four local MPI processes. Open MPI needs
permission to open local sockets. The [launcher](bench.py) checks
`mpirun --version` and uses `localhost` with shared memory for data
transfer (`self,vader` on Open MPI 4 and `self,sm` on Open MPI 5).
On Linux the scripts use the current `PATH` by default. On macOS or with
an explicit `BREW_PREFIX`, they prepend Homebrew's Open MPI, PRRTE and
general binary directories.

```sh
python3 -B lab/test_cycle_mpi.py
python3 -B lab/test_resume_mpi.py
python3 -B lab/test_omc2_mpi.py
```

The tests cover incomplete MPI batches, out-of-order results, point
construction for discriminants −7, −3 and −4, resuming across changes in
the bound, invalid settings, altered proofs and mismatched inputs. They
also check for incomplete or mixed benchmark pairs. The
[sieve test](test_sieve.c) includes separate macOS build instructions.

### Check the source archive

Use this check with the build tree created by `lab/build-mac.sh`.
On case-insensitive filesystems the build script makes Automake copy
the `INSTALL` instructions from the source tree when packaging. Run
this check after installation to confirm that the file in the archive
matches the tracked instructions. This prevents a local `install/`
directory from taking the place of the `INSTALL` file.

```sh
make -C .cm-lab/omc2 dist
tar -xOf .cm-lab/omc2/cm-0.4.4-omc2.tar.gz cm-0.4.4-omc2/INSTALL | cmp - INSTALL
```

The fork's source archive retains the conditional `CM_SINGLE_THREAD`
setting. When configuring a fresh build from that archive, include
`-DCM_SINGLE_THREAD` in `CPPFLAGS` to reproduce the benchmark thread limit.

## Running benchmarks

Use a fresh label for every series. The runner executes one job at a time
and reverses profile order on alternate repetitions. Each job gets a
directory under `.cm-lab/runs/<label>/<case>-<profile>-<repetition>/`.
The ignored `.cm-lab/` directory holds local inputs, logs, proofs and hashes.
The CSV files in `lab/` record selected completed experiments.
Create the output directory before redirecting reports.

```sh
mkdir -p .cm-lab/logs
```

### Serial comparison

```sh
python3 -B lab/bench.py serial-01 --cases m2203 m3217 \
    --profiles reference fast24 fast25 --repeat 2
python3 -B lab/report.py serial-01 > .cm-lab/logs/serial-01.csv
```

To isolate point construction, replay phase 2 from a completed phase 1
checkpoint for the same number. The runner copies the checkpoint into each
new directory and checks that its bytes stay unchanged.

```sh
python3 -B lab/bench.py points-01 --cases m2203 --profiles control scaled --repeat 3 \
    --replay .cm-lab/runs/serial-01/m2203-reference-1/proof.cert1
```

### MPI comparisons

Compare the two scheduling policies with eight processes, including one
coordinator. Run each comparison in isolation to keep the CPU load stable.

```sh
python3 -B lab/bench.py queues-01 --ranks 8 --cases p1001 --profiles fixed24 dynamic24
```

To compare the fork with upstream, use the same process count on the same
machine and leave `--verify-threads` at its default of 1.
[paired.py](paired.py) requires a complete matched series.
It reports the ratio of medians, the fastest baseline time divided by the
slowest candidate time and a speedup for each pair. Add `--include-gp` to
count the extra GP verification time for each job before computing ratios.

```sh
python3 -B lab/bench.py large-01 --ranks 8 --cases p1501 p2001 \
    --profiles fixed24 reference --repeat 2
python3 -B lab/report.py large-01 > .cm-lab/logs/large-01.csv
python3 -B lab/paired.py .cm-lab/logs/large-01.csv --ranks 8 \
    --cases p1501 p2001 --profile fixed24 --repeat 2
```

### Direct command-line use

Use trusted inputs. CM evaluates `-n` expressions and reads proof files
through PARI/GP. Case names such as `m1279` belong to the Python runner.
For the same input on the command line, use `-n '2^1279-1'`.

Use a new output path for each number. CM looks for earlier checkpoints
with the same basename. The following example includes CM's `-c` check.
The separate GP check is part of the Python runner.

```sh
dest=$(mktemp -d "$PWD/.cm-lab/proof.XXXXXXXX") &&
    env CM_ECPP_ADAPTIVE_B=1 CM_ECPP_MAX_B_BITS=24 CM_ECPP_SCALE_POINT=1 \
    .cm-lab/omc2/install/bin/ecpp -v -c -n '10^1000+453' -f "$dest/proof"
```

## Profiles

`reference` selects upstream CM. `control` runs the fork with experimental
options disabled. The runner clears inherited `CM_ECPP_*` variables before
applying the selected profile.

### Serial profiles

- `adaptive` sets `CM_ECPP_ADAPTIVE_B=1`. CM updates the smoothness bound
  `B` for removing small factors as the chain descends, including on resume.
  For current bit length `L`, the exponent of 2 is
  `min(cap, 3 × ceil(log2(L)) − 11)`. Changing `B` also changes the minimum
  required reduction in bit length.
- `cap24` and `cap25` limit the adaptive bound to 2²⁴ and 2²⁵ respectively.
  `CM_ECPP_MAX_B_BITS` accepts 20–31 and defaults to 31. The cap also works
  with a fixed bound.
- `scaled` sets `CM_ECPP_SCALE_POINT=1`. If `r = u³ + Au + B` is a nonzero
  square in the prime field, `(ru, r²)` lies on an isomorphic curve with
  coefficients `(Ar², Br³)`. This avoids a modular square root while
  retaining cofactor multiplication, the curve equation check and the order
  test. After 64 unsuccessful attempts, CM falls back to the original method.
- `fast24` and `fast25` combine the corresponding `cap` profile with `scaled`.

### MPI profiles

With ten candidates and four workers, upstream could dispatch indices
0–3, then 4–7, then 4–5 again, skipping 8–9. The fork always assigns
stable indices to probable prime (PRP) tests. With `CM_ECPP_MPI_DYNAMIC=1`,
workers receive new tasks without waiting for the whole batch. The result
still uses the lowest successful index after collecting the replies.

`fixed24` and `dynamic24` both set `CM_ECPP_MPI_B_BITS=24` and differ only
in scheduling. This setting gives the exponent of the interval width per
worker. It accepts 20–29 and defaults to 29. Multiply the width by the
number of workers in the group to get `B`. In the local runs, each worker
has its own group. CM bypasses the on-disk prime product cache for
exponents other than 29. Neither profile enables adaptation or point
scaling. See [omc2 profiles](OMC2.md#benchmark-profiles) for adaptive MPI
bounds, tie-breaking, deferred candidates and optional modular powering.

## Candidate ranking

The `ranked12`, `ranked24` and `ranked48` profiles keep the `fixed24` bound
and set `CM_ECPP_ROOT_PENALTY` to 12, 24 or 48 bits. Here the number denotes
the maximum penalty. The setting accepts 0–64 and defaults to 0, preserving
the original ordering.

With a positive penalty `P`, CM sorts decreasing links by candidate bit
length plus an estimate of root-finding cost. The largest prime factor of
the class number determines the penalty.

| Largest prime factor | Added bits |
| --- | --- |
| Up to 5 | 0 |
| 7 | `ceil(P/4)` |
| 11–17 | `ceil(P/2)` |
| 19 or larger | `P` |

The exact candidate value and the original job index break ties. MPI keeps
nondecreasing steps as a last resort. Ranking changes the order of the
search without removing candidates or weakening proof requirements.

## Verification

The runner uses one PARI thread per process while computing. For the
fork's MPI runs, `--verify-threads N` sets `CM_ECPP_VERIFY_THREADS=N` for
CM's final `-c` check and uses the same thread count in the separate GP
process after MPI exits. CM restores the previous limit after verification.
Use one thread for the serial and reference builds.

CM enforces `q > (N^(1/4) + 1)^2` and tests the final `q` for primality.
It rejects empty certificates. Both `ecpp` and `ecpp-mpi` report a failed
`-c` check through their exit status. The standalone `ecpp-check` exits
with status 0 only for a complete valid CM or PARI proof. The two
verification processes both use PARI. [report.py](report.py) also checks
the Primo export against the saved proof without running Primo.

The following series runs `fixed24` and `ranked24` in A, B, B, A order.
To compare process counts, change `--ranks` in both commands, keep the
seven verification threads and choose a new label. The last command
measures verification alone using a previously verified local run.

```sh
python3 -B lab/bench.py test12 --ranks 12 --verify-threads 7 \
    --cases p1501 --profiles fixed24 ranked24 --repeat 2
python3 -B lab/report.py test12 > .cm-lab/logs/test12.csv
python3 -B lab/paired.py .cm-lab/logs/test12.csv --cases p1501 --ranks 12 \
    --repeat 2 --baseline fixed24 --profile ranked24 --include-gp
python3 -B lab/verify.py .cm-lab/runs/test12/p1501-fixed24-1 --threads 1 7
```

## Long runs

[large.py](large.py) runs two profiles on 3,000- and 5,000-digit inputs,
reversing the order between inputs. It picks the profile with the lower
combined CM and GP time at 5,000 digits and runs one 10,000-digit proof.
It audits each proof, Primo export and checkpoint pair. Both verification
steps use one fewer thread than the number of MPI processes.

Allow up to seven days per CM invocation and 24 hours per GP check. The
runner limits Python decimal conversions to 12,000 digits. Keep the host
awake for the duration of the series. On macOS with AC power, prefix the
command with `caffeinate -s` to prevent system sleep.

```sh
python3 -B lab/large.py large-02 --ranks 12 --ranked ranked24
```

Use `--ranked ranked12` to compare a smaller penalty with `fixed24`.
In another terminal, list active jobs or inspect the entire series.

```sh
python3 -B lab/progress.py
python3 -B lab/progress.py large-02
```

The final chain length becomes known when phase 1 ends. A trial's
`result.json` records successful CM and GP checks. The series gets
`complete.json` only after all five results pass the additional audit.
Generate the reports after the series finishes.

```sh
python3 -B lab/report.py large-02 > .cm-lab/logs/large-02.csv
python3 -B lab/report.py --by-size large-02 > .cm-lab/logs/large-02-size.csv
```

`--by-size` groups steps in 1,000-digit bands by the size of `p` before
each reduction. Differences between successive `proof.cert1` counters
give the number of PRP tests and their duration. The report attributes
root-finding CPU time from `proof.cert2` by step index, regardless of MPI
completion order. It checks the sums against the full run totals. Both
phases must have run from the start.

## Recovery

Recover one trial at a time after the original process has stopped.
Keep the original files. The inputs, settings and binaries must match
`input.json`. Choose the procedure that fits the interrupted run.

**CM finished, but GP did not.** If `cm-complete.json` exists and
`result.json` is missing, repeat only the GP check. The script checks
the hashes of the proof, export, checkpoints and verifier first.

```sh
python3 -B lab/retry_gp.py .cm-lab/runs/large-02/p5000-ranked24-1
```

**CM stopped with complete records in `proof.cert1`.** Use `--resume`
with a new label. The runner copies complete records, excludes any partial
tail after the last separator, validates the chain and phase 2 indices
and checks that the recovered prefix stays intact.

```sh
python3 -B lab/bench.py recovery-01 --ranks 12 --verify-threads 11 \
    --cases p5000 --profiles ranked24 --resume .cm-lab/runs/large-02/p5000-ranked24-1
```

The timing covers only the resumed invocation. Exclude it from full-run
comparisons. Resuming one trial leaves later trials in the series unstarted.
[test_resume_mpi.py](test_resume_mpi.py) simulates torn records in both
phases using temporary directories.

## Cycles in phase 1

MPI sometimes permits a step with the same bit length or an increase of
one bit. Before sorting candidates or running PRP tests, CM skips any `q`
equal to the current or a previous number in the chain. For a `q` below
the smallest value so far, a single comparison suffices. CM expands its
search if a batch has no suitable candidate. The check applies regardless
of MPI settings or root penalties.

On resume, CM checks continuity and repetition through the last `q` in
`proof.cert1`. With `-2` it does this before opening output files. For
example, the following diagnostic uses zero-based indices.

```text
Phase 1 cycle at link 69: q first seen at index 68, last acyclic prefix length 69
```

CM stops with an error and leaves the files intact. For manual recovery,
copy only the first 69 complete phase 1 records in this example into a
fresh directory. Leave the old `proof.cert2` behind because its job numbers
may refer to different curves after the path changes. The standard
`bench.py --resume` procedure rejects cyclic paths and requires a matching
build.

[test_cycle_mpi.py](test_cycle_mpi.py) checks a self-loop and a return
from a larger number to a smaller one for `D = −3`. It checks the proofs
in CM and GP, compares Primo fields and confirms that rejection leaves
a cyclic checkpoint unchanged.

### A 5,432-digit regression case

For `p5432 = (10^5441 + 619) / 5394101173`, the original MPI run alternated
between two 4,607-digit numbers after 68 links with `D = −667`. To repeat
the complete proof locally, use a fresh label. These commands do not upload
a certificate.

```sh
python3 -B lab/bench.py cycle-01 --cases p5432 --profiles fixed24 \
    --ranks 8 --verify-threads 7
python3 -B lab/report.py cycle-01
```

In the [14 December 2026 macOS run](cycle-5432.csv), the first 69 mathematical
rows `(p, D, order, q)` matched the original run. At the 70th transition,
CM skipped the return to index 68 and chose `D = −1,986,580`. The bit
length fell from 15,301 to 15,278. Resuming from a copy of the first
69 rows produced the same transition. CM rejected the complete cyclic
checkpoint without modifying it.

The fresh run finished unattended in 444 links. CM including verification
took 4,697.49 s and GP took another 120.83 s, for a total of 1 h 20 min 18 s.
The audit checked the relationship between both phase files and the Primo
export. This was a correctness test. An earlier public proof for the same
integer has 445 links because it used a serial step to escape the cycle.

## Earlier experiments

These reports describe earlier builds on an Apple M4 Max. Each report
records the inputs, configuration and limitations of that comparison.

- [First series](RESULTS.md) and its [65 measurements](results.csv)
- [Eight-process MPI comparison](LARGE-MPI.md)
- [Verification, candidate selection and CPU scaling](CPU.md)

The [historical patch](cm-0.4.4-local.patch) covers `lib/` and `tests/`
from the first series. Apply it only once to a separate copy of the
unmodified CM 0.4.4 release tarball after extraction. This checkout already
includes those changes. The benchmark scripts and data live under `lab/`.
The original patch passed a clean build and `make check`. The archive
from `make dist` included the new files.
