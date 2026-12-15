# Overlapping the two ECPP phases on one host

[`overlap.py`](overlap.py) starts the chain search (phase 1, `-1`). As soon as
enough links are available, it starts constructing curves for those links
(phase 2, `-2`) while the search continues. This is a separate experiment.
The standard [`bench.py`](bench.py) runner executes the phases in sequence.

## Quick test

After [building CM locally](README.md), run these commands from the repository
root. Choose a fresh label for every run. The default build is `.cm-lab/omc2`.
Set `CM_BENCH_BUILD=candidate` to select an earlier build in `.cm-lab/candidate`.

```sh
python3 -B lab/overlap_test.py
python3 -B lab/overlap.py trial-521
```

The protocol tests use synthetic data. The second command runs CM on
`2^521 − 1` with one process per phase, the `fast20` profile, a minimum of
three new links per batch and one verification thread. For such a small
input, phase 1 may finish before the first batch starts.

## Comparing runs with the same process allocation

```sh
CM_BENCH_BUILD=omc2 python3 -B lab/overlap.py sequential-1279 --sequential \
    --case m1279 --down-ranks 3 --up-ranks 1 --batch 2
CM_BENCH_BUILD=omc2 python3 -B lab/overlap.py overlap-1279 \
    --case m1279 --down-ranks 3 --up-ranks 1 --batch 2
```

Both runs use `fixed24` with three MPI processes in phase 1 (one coordinator
and two workers) and a single process in phase 2. With `--sequential`, the
runner waits for phase 1 to finish and runs phase 2 once. With overlap
enabled, the runner starts a batch once it has at least `--batch` complete
new records. Only one batch runs at a time. Links that arrive in the meantime
wait for the next batch. After phase 1 finishes, the final batch covers all
remaining links.

MPI runs only on `localhost`. The sum of `--down-ranks` and `--up-ranks` may
be at most 16, including coordinators. Use `--verify-threads` to set the
thread count for each of the two final checks (1–16). The `--timeout` limit
covers the entire run, including the audit. It defaults to 1,800 seconds
and can be as long as seven days.

## Checkpoints and verification

Every run creates `.cm-lab/overlap/<label>/`. Only phase 1 writes to
`down/proof.cert1`. The runner reads records terminated by two newlines.
It may ignore an incomplete trailing record only while phase 1 is active.
After phase 1 exits, the runner requires a complete file, a chain length
matching the log and a final `q` of at most 64 bits. It rejects changes to a
previously read prefix, inconsistent transitions and cycles.

Each intermediate `-2 -t` run receives its own copy of the complete phase 1
records so far and the existing phase 2 records. The `-t` option skips the
initial input test on these temporary runs. Before starting another batch,
the runner verifies that the earlier bytes of both files are unchanged and
that every returned point corresponds to the correct link. Phase 2 records
may appear in any order. The runner keeps the latest complete snapshot in
memory and writes `part-*.log` files. It never appends intermediate results
to an active checkpoint. Interrupted runs cannot be resumed.

The completed export lives in `final/`. Look for `"verified": true` in
`result.json`. The runner writes this result only after CM succeeds with
`-2 -c`, a separate GP process accepts the certificate with
`primecertisvalid`, and the chain, points, Primo fields and file hashes
pass the audit. Both primality checks use PARI. The runner does not invoke
the Primo application.

## Interpreting the results

* Compare `chain_sha256`, the configuration and the executable hashes in both
  `result.json` files. Identical chains make it easier to isolate the effect
  of overlapping the phases.
* `elapsed_s` runs from the start of computation through the end of the
  audit. `wall_s` ends when CM finishes. `gp_s` measures the separate GP check.
* `batches` lists the cumulative link count and the start and end times of
  each intermediate batch. `overlap_s` estimates how long both phases ran
  concurrently, including startup. Compare total elapsed times to measure
  savings. Process startup, rereading earlier links and CPU contention may
  offset any time saved.
* Repeat the comparison in reverse order using fresh labels. Also compare
  with a standard `bench.py` run that uses all available processes for each
  phase in sequence. Changing the number of phase 1 processes can change
  the chain itself.

See the [recorded runs](omc2-overlap.csv) and the [comparison with all
eight processes assigned to each phase in turn](OMC2.md#other-experiments).
