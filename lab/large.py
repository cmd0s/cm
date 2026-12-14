#!/usr/bin/env python3
"""Run the 3,000 / 5,000 / 10,000-digit qualification sequentially on localhost."""
import argparse
import json
import time

from bench import BUILD, LAB, digest, run
from report import inspect


def choose_profile(rows, ranked):
    # The larger comparison is the closest proxy for the target. Include
    # both verifiers and break exact ties in favour of the original order.
    expected = {"fixed24", ranked}
    if (ranked not in ("ranked12", "ranked24") or {r["profile"] for r in rows} != expected or len(rows) != 2 or
            len({(r["case"], r["ranks"], r["verify_threads"], r["binary_sha256"],
                  r["gp_sha256"], r["target_sha256"]) for r in rows}) != 1 or
            any(r["case"] != "p5000" or r.get("resumed_from") or r["replay_sha256"]
                for r in rows)):
        raise ValueError("Need two comparable full p5000 trials")
    return min(rows, key=lambda r: (r["wall_s"] + r["gp_s"], r["profile"]))["profile"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label")
    parser.add_argument("--ranks", type=int, required=True, choices=(8, 12, 16))
    parser.add_argument("--ranked", choices=("ranked12", "ranked24"), default="ranked24")
    args = parser.parse_args()
    if not args.label.replace("-", "").replace("_", "").isalnum():
        parser.error("Use a new simple label")
    base = LAB / "runs" / args.label
    base.mkdir(parents=True, exist_ok=False)
    binary = LAB / BUILD / "install/bin/ecpp-mpi"
    sha = digest(binary)
    threads = args.ranks - 1
    plan = {"binary": sha, "ranks": args.ranks, "verify_threads": threads, "ranked": args.ranked,
            "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "selection": "minimum CM + GP total for p5000"}
    (base / "plan.json").write_text(json.dumps(plan, indent=2) + "\n")

    def trial(case, profile):
        if digest(binary) != sha:
            raise RuntimeError("CM build changed during the series")
        folder = base / f"{case}-{profile}-1"
        run(folder, case, profile, args.ranks, threads=threads)
        record = inspect(folder / "result.json")
        if record["binary_sha256"] != sha:
            raise RuntimeError("Unexpected CM build")
        return record

    for mode in ("fixed24", args.ranked):
        trial("p3000", mode)
    rows = [trial("p5000", mode) for mode in (args.ranked, "fixed24")]
    profile = choose_profile(rows, args.ranked)
    print("Selected for p10000:", profile, flush=True)
    (base / "selection.json").write_text(json.dumps({"profile": profile, "comparison": rows}, indent=2) + "\n")
    record = trial("p10000", profile)
    (base / "complete.json").write_text(json.dumps(record, indent=2) + "\n")
    print("All five proofs verified and audited", flush=True)


if __name__ == "__main__":
    main()
