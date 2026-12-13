#!/usr/bin/env python3
"""Compare repeated CM runs from report.py CSV, including the slowest candidate."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
from statistics import median

from bench import CASES, PROFILES


def compare(rows, cases, profile, ranks, repeat, include_gp=False, baseline="reference"):
    """Require one matched pair per case and repetition from the same series."""
    if baseline == profile:
        raise ValueError("Select distinct profiles")
    rows = list(rows)
    if not rows or len({(r["platform"], r["gp_sha256"], r.get("verify_threads") or "1") for r in rows}) != 1:
        raise ValueError("Expected one platform, GP build and verification thread count")
    builds, timings = {}, {}
    labels = set()
    for r in rows:
        case, mode = r["case"], r["profile"]
        if (case not in cases or int(r["ranks"]) != ranks
                or mode not in (baseline, profile) or r["replay_sha256"] or r.get("resumed_from")):
            raise ValueError(f'Unexpected trial: {r["run"]}')
        label, name = r["run"].split("/")
        labels.add(label)
        trial = int(name.rsplit("-", 1)[1])
        key = case, trial, mode
        target = hashlib.sha256(str(CASES[case]).encode()).hexdigest()
        if (name != f"{case}-{mode}-{trial}" or r["target_sha256"] != target
                or not 1 <= trial <= repeat or key in timings):
            raise ValueError(f'Unmatched or duplicate trial: {r["run"]}')
        if builds.setdefault(mode, r["binary_sha256"]) != r["binary_sha256"]:
            raise ValueError(f"Different builds for {mode}")
        t = float(r["wall_s"])
        if not math.isfinite(t) or t <= 0:
            raise ValueError("Invalid wall time")
        if include_gp:
            gp = float(r["gp_s"])
            if not math.isfinite(gp) or gp <= 0:
                raise ValueError("Invalid GP time")
            t += gp
        timings[key] = t
    if len(labels) != 1 or len(timings) != 2 * len(cases) * repeat:
        raise ValueError("Use one complete series with all requested trials")
    if baseline != "reference" and builds[baseline] != builds[profile]:
        raise ValueError("Candidate profiles require a single identical build")
    result = {}
    for case in cases:
        a, b = ([timings[case, i, mode] for i in range(1, repeat + 1)]
                for mode in (baseline, profile))
        result[case] = (median(a), median(b), median(a) / median(b),
                        [x/y for x, y in zip(a, b)], min(a) / max(b))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--cases", nargs="+", required=True, choices=CASES)
    parser.add_argument("--profile", required=True, choices=sorted(set(PROFILES) - {"reference"}))
    parser.add_argument("--baseline", default="reference", choices=PROFILES)
    parser.add_argument("--ranks", type=int, required=True, choices=range(1, 17))
    parser.add_argument("--repeat", type=int, required=True, choices=range(2, 21))
    parser.add_argument("--include-gp", action="store_true",
                        help="Also include the separate verification of the saved proof")
    args = parser.parse_args()
    if len(set(args.cases)) != len(args.cases):
        parser.error("Duplicate case")
    with args.csv.open(newline="") as src:
        summaries = compare(csv.DictReader(src), args.cases, args.profile, args.ranks,
                            args.repeat, args.include_gp, args.baseline)
    print("CM + GP" if args.include_gp else "CM")
    print(f"case  {args.baseline}_s  {args.profile}_s  median_ratio  min_base/max_candidate  paired_ratios")
    for case, (x, y, ratio, pairs, floor) in summaries.items():
        print(case, f"{x:.3f}  {y:.3f}  {ratio:.3f}x  {floor:.3f}x",
              *(f"{value:.3f}x" for value in pairs))


if __name__ == "__main__":
    main()
