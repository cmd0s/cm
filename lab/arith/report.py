#!/usr/bin/env python3
"""Sum one median per test input. The output is wall time in milliseconds."""
import csv
import math
import statistics
import sys
from pathlib import Path


def report(path):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
    modes = ["gmp_s", "flint_powmod_s"]
    if "local_gmp_s" in (reader.fieldnames or []):
        modes.append("local_gmp_s")
    tests = {}
    for row in rows:
        key = (int(row["bits"]), row["case"], int(row["base"]))
        timings = [float(row[mode]) for mode in modes]
        if not all(math.isfinite(x) and x > 0 for x in timings):
            raise ValueError(f"{path}: invalid timing")
        tests.setdefault(key, []).append((int(row["rep"]), timings))
    expected = {"prp_prime", "prp_composite", "tonelli_power"}
    for bits in (3322, 4319, 4983, 6644):
        if {k for b, k, _ in tests if b == bits} != expected:
            raise ValueError(f"{path}: missing cases for {bits} bits")
        if {a > 0 for b, k, a in tests if b == bits and k == "tonelli_power"} != {True, False}:
            raise ValueError(f"{path}: missing one sign of the Tonelli base")
    if len(tests) != 16 or any(sorted(rep for rep, _ in test) != [1, 2, 3, 4]
                               for test in tests.values()):
        raise ValueError(f"{path}: incomplete or duplicate trials")
    print("workload", *(key.replace("_s", "_ms") for key in modes), "flint_save_pct",
          *(["local_save_pct"] if len(modes) == 3 else []), sep=",")
    for kind in ("prp", "tonelli", ""):
        values = [sum(statistics.median(t[i] for _, t in test)
                      for (_, case, _), test in tests.items() if case.startswith(kind))
                  for i in range(len(modes))]
        print(kind or "all", *(f"{v*1000:.3f}" for v in values),
              *(f"{100*(1-v/values[0]):.2f}" for v in values[1:]), sep=",")


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("native.csv"))
