# Base-2 Miller–Rabin on Apple M4 Max with Metal

This standalone experiment tests odd integers from 3 through 2¹⁰²⁴ − 1
(up to 309 decimal digits). It runs independently of the CM library, MPI
queue and certificate generation.

A result of `1` means the input passed the strong probable prime test to
base 2. The composite **2,047 = 23 × 89** also passes. Establishing
primality still requires a proof.

## Run the probe

The GPU version requires macOS, Clang, Foundation, Metal and GMP. The
[script](run.sh) looks for GMP in `/opt/homebrew/opt/gmp` by default.
Set `GMP_PREFIX` to override that location. The executable is built in a
temporary directory. Run these commands from the repository root.

```sh
lab/metal/run.sh check
lab/metal/run.sh numbers 3 5 9 15 341 2047 32771
lab/metal/run.sh series
lab/metal/run.sh bench 128 4096 7
lab/metal/run.sh --cpu-only check
```

- `check` compares the implementations on the test cases described below.
- `numbers` accepts up to 32 decimal integers and prints each result.
- `series` runs the six benchmark configurations in the table below.
- `bench BITS COUNT REPEATS` accepts 16–1,024 bits, 1–8,192 candidates
  and 1–7 repetitions. To bound the work per dispatch, the probe requires
  `BITS × COUNT × ceil(BITS / 16)² ≤ 2²⁷`.

The GPU version exits with code 77 if no Metal device is available. On the
test machine the device was accessible outside the sandbox. The
`--cpu-only` option builds a C version with GMP, without Objective-C or
Metal. It reports `Metal=SKIP` when it skips the GPU comparison.

## Correctness checks

[mr2.h](mr2.h) contains the code shared by C and Metal. Each GPU thread
handles one candidate. Montgomery squaring uses radix 2¹⁶ so the product of
two digits plus the previous result digit and the carry fits in 32 bits.
Modular doubling replaces multiplication by the test base.
[probe.m](probe.m) independently implements the same test using GMP's
`mpz_powm` and successive modular squarings. Any disagreement fails the run.

On December 14, 2026, `check` reported matching GMP, C and Metal results
for **33,163 cases** on an Apple M4 Max with GMP 6.3.0.

- All 32,767 odd integers from 3 through 65,535.
- 73 cases at each of 32, 64, 128, 256 and 512 bits.
- 31 cases at 1,024 bits.

The larger test sets include values near powers of two and deterministic
samples. The seven explicit inputs in the `numbers` example were also
checked separately.

## Throughput

The table shows one `series` run on the same Mac, using a single GMP
thread as the baseline. Both implementations process the same fixed-width
batch in each repetition. The GMP random generator uses seed `20261214`
and the probe calls `mpz_nextprime` for every sixteenth candidate, starting
at index zero.

Throughput is the total number of tests divided by the sum of elapsed
times across repetitions. Metal timings include buffer allocation, packing
GMP inputs, dispatch, waiting for completion and reading results. Input
generation, compilation, warm-up and result comparisons are outside the
timed interval.

| Bits | Candidates per batch | Repetitions | GMP tests/s | Metal tests/s | Metal / GMP |
|---:|---:|---:|---:|---:|---:|
| 128 | 11 | 7 | 320,833 | 20,387 | 0.064× |
| 128 | 512 | 7 | 384,096 | 792,745 | 2.064× |
| 128 | 4,096 | 7 | 393,549 | 4,415,152 | 11.219× |
| 256 | 2,048 | 7 | 128,281 | 683,383 | 5.327× |
| 512 | 256 | 7 | 34,756 | 30,092 | 0.866× |
| 1,024 | 32 | 3 | 6,264 | 175 | 0.028× |

At 128 bits, throughput depended strongly on batch size. At larger widths,
both input width and batch size changed, so the table cannot isolate the
effect of width. Short timings may vary.

## Relevance to ECPP

The prototype remains separate from CM. [CM's primality test](../../lib/nt.c)
uses the specialized base-2 test starting at 3,000 bits and calls
`mpz_probab_prime_p` for smaller inputs. The probe covers at most 1,024
bits. These runs did not measure inputs near 33,000 bits, execution with
11 workers or the cost of testing surplus candidates after the first
success. The throughput ratios therefore cannot predict full proof times.
