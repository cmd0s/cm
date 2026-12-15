# Comparing a single ECPP search step with MPI

[`step.py`](step.py) compares profiles starting from the same input. Index
`i` is a zero-based record number in `proof.cert1`. The script copies the
first `i` complete records into a fresh trial directory. CM receives the
original starting number, which preserves the discriminant bounds and the
history of the chain. It appends one step starting from the same `p` in
each trial. The next trial starts from the original prefix even if the
previous profile selected a different `q`.

## Quick test

[Prepare the environment](README.md), then build `omc2` with single-step
support from the repository root. The `inv26` profile also requires
[optional FLINT modular exponentiation](arith/README.md).

```sh
CM_BUILD_PREINV=1 lab/build-mac.sh omc2
export CM_BENCH_BUILD=omc2
```

Choose a completed [`bench.py`](bench.py) run as the source. If you have no
such run, create one with an unused label.

```sh
python3 -B lab/bench.py omc2-first --cases p1001 --profiles fixed24 \
  --ranks 12 --verify-threads 11
```

Each combination of index and profile starts one local MPI job. This example
produces nine samples.

```sh
python3 -B lab/step.py sample-01 \
  --source .cm-lab/runs/omc2-first/p1001-fixed24-1 \
  --indices 0 4 9 --profiles fixed24 auto26 inv26 --ranks 12 --timeout 120
```

Use a new label for each repetition. The script runs profiles sequentially,
reversing their order on every other index. The `--ranks` count includes
the coordinator and ranges from 2 to 16 (default 4). The `--timeout` limit
applies to each trial and ranges from 1 to 3,600 seconds (default 120).
A timeout ends the series.

## Interpreting the results

In `.cm-lab/steps/sample-01/`, `complete.json` confirms that all trials
finished and lists SHA-256 hashes for the metadata and both CSV files.

- `samples.csv` records the actual bound `B`, the selected discriminant `D`
  and the decimal value of `q`. Import `q` as text in a spreadsheet to
  preserve all digits. `gain_bits` is the bit length of `p` minus the bit
  length of `q`. `search_s` measures wall time for the discriminant search,
  including MPI communication and logging. For a positive gain,
  `s_per_bit` equals `search_s / gain_bits`.
- `setup_s` sums the time to prepare the class number table (`classes_s`),
  the primorial (`primorial_s`) and the prime table (`primes_s`). `wall_s`
  covers the entire invocation, including MPI startup and shutdown. A
  full proof can reuse the same tables across many steps.
- `gcd_s`, `prp_s`, `qroots_s`, `cornacchia_s` and `disc_s` measure parts
  of the search. Timings and counters reflect the change in CM statistics
  during this step. `prp_count` includes speculative probable prime tests.
- `batches.csv` records the round, batch number within the step, test count,
  range of candidate gains and batch duration. When the dispatcher adds
  work dynamically, the batch ends once all replies have arrived.
- Both files include SHA-256 hashes for the executable, prefix, log and
  appended record. The record hash covers the counters, timings and two
  trailing LF characters. To compare mathematical results, use `D` and
  `q_sha256` in `samples.csv`. The `p_sha256` and `q_sha256` hashes cover
  decimal digits without a trailing newline.

For the same set of indices, divide total search time by total gain in bits.
Include steps with zero or negative gain in both totals.

```sh
python3 -B - <<'PY'
import csv
from pathlib import Path
root = Path(".cm-lab/steps/sample-01")
if not (root / "complete.json").is_file():
    raise SystemExit("Incomplete series")
with (root / "samples.csv").open(newline="") as stream:
    rows = list(csv.DictReader(stream))
for profile in sorted({r["profile"] for r in rows}):
    group = [r for r in rows if r["profile"] == profile]
    bits = sum(int(r["gain_bits"]) for r in group)
    seconds = sum(float(r["search_s"]) for r in group)
    print(profile, bits, "bits", f"{seconds/bits:.6f} s/bit" if bits > 0 else "no gain")
PY
```

## Verification limits

The script reads the source under a shared lock. [`report.audit`](report.py)
checks the record of earlier verification, the certificate, the Primo
fields and the consistency of the chain. The source `result.json` must
contain checksums for both `proof.cert1` and `proof.cert2`. The script also
checks arithmetic relations and chain continuity and rejects cycles.

Every trial runs CM with `CM_ECPP_MPI_ONE_STEP=1` and `-1 -g -v -f proof`.
The script rejects a changed prefix, an incomplete record, an incorrect
chain length, conflicting PRP test counts or any phase 2 output.
**The new record is only a search sample.** The script skips phase 2 and
does not run CM or GP verification on the sample. Use `bench.py` to measure
how the chosen `q` affects the rest of the chain and the total cost of the proof.
