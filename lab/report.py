#!/usr/bin/env python3
"""Check run provenance and Primo fields, and emit the measured runs as CSV."""
import argparse
import configparser
import csv
import hashlib
import json
from pathlib import Path
import statistics
import sys

from bench import CASES, LAB, PROFILES, digest


def check_primo(cert, path):
    # CM puts unkeyed prose in [Comments]. Only '=' delimits Primo fields.
    config = configparser.ConfigParser(interpolation=None, allow_no_value=True, delimiters=("=",))
    config.read_string(path.read_text())
    header = config["PRIMO - Primality Certificate"]
    if header["Format"] != "4" or int(header["TestCount"]) != len(cert):
        raise ValueError(f"{path}: wrong Primo header")
    if config.sections() != ["PRIMO - Primality Certificate", "Comments", "Candidate",
                              *map(str, range(1, len(cert) + 1))]:
        raise ValueError(f"{path}: wrong Primo section order")
    if int(config["Candidate"]["N"], 0) != cert[0][0]:
        raise ValueError(f"{path}: wrong Primo target")
    for i, (n, t, s, a, (x, y)) in enumerate(cert, 1):
        b = (y*y - x*(x*x + a)) % n
        u = 4 * pow(a, 3, n)
        j = 1728 * u * pow(u + 27*b*b, -1, n) % n
        if j > n // 2:
            j -= n
        fields = {"s": s, "w": t}
        if j in (0, 1728):
            fields.update(a=a, b=b, t=x)
        else:
            fields.update(j=j, t=2*(1728-j)*a*x*pow(3*b, -1, n) % n)
        if {k: int(v, 0) for k, v in config[str(i)].items()} != fields:
            raise ValueError(f"{path}: inconsistent Primo fields at step {i}")


def check_phase2(cert, path, cpu):
    # MPI persists jobs in completion order. Tie each row to the numbered
    # certificate step before using the cumulative worker timings.
    seen = set()
    for row in path.read_bytes().strip().split(b"\n\n"):
        fields = row.splitlines()
        if len(fields) != 8 or len(fields[-1].split()) != 20:
            raise ValueError(f"{path}: malformed phase 2 checkpoint")
        i, p, t, s, a, x, y = map(int, fields[:-1])
        if (i in seen or not 0 <= i < len(cert)
                or cert[i] != [p, t, s, a, [x, y]]):
            raise ValueError(f"{path}: inconsistent phase 2 step {i}")
        seen.add(i)
    if not seen or len(seen) != len(cert):
        raise ValueError(f"{path}: missing phase 2 steps")
    times = list(map(float, fields[-1].split()[6:12:2]))
    if times != [cpu[key] for key in ("cm", "roots", "points")]:
        raise ValueError(f"{path}: inconsistent phase 2 timers")


def inspect(path):
    d = json.loads(path.read_text())
    folder = path.parent
    n = CASES[d["case"]]
    proof = folder / "proof"
    primo = folder / "proof.primo"
    cert = json.loads(proof.read_bytes())
    original = json.loads((folder / "input.json").read_bytes())
    if (d["verified"] is not True or d["environment"] != PROFILES[d["profile"]]
            or any(d.get(k) != v for k, v in original.items())
            or d["proof_sha256"] != digest(proof) or d["primo_sha256"] != digest(primo)
            or hashlib.sha256(str(n).encode()).hexdigest() != d["target_sha256"]
            or len(cert) != d["steps"] or cert[0][0] != n
            or "Time for ECPP check (true)" not in (folder / "run.log").read_text()):
        raise ValueError(f"Inconsistent benchmark record: {path}")
    check_primo(cert, primo)
    check_phase2(cert, folder / "proof.cert2", d["phase2_cpu"])
    if "replay_sha256" in d and digest(folder / "proof.cert1") != d["replay_sha256"]:
        raise ValueError(f"Different phase 1 input in {path}")
    rows = (folder / "proof.cert1").read_bytes().strip().split(b"\n\n")
    chain = [tuple(map(int, row.splitlines()[:4])) for row in rows]
    if len(chain) != len(cert):
        raise ValueError(f"Inconsistent depth: {path}")
    # Hash only the mathematical rows (p, D, order, q). Timers and
    # speculative test counts differ between runs and MPI schedules.
    chain_digest = hashlib.sha256(json.dumps(chain, separators=(",", ":")).encode()).hexdigest()
    for i, ((p, _, order, q), row) in enumerate(zip(chain, cert)):
        if (row[:3] != [p, p + 1 - order, order // q] or order % q
                or (i+1 < len(cert) and cert[i+1][0] != q)
                or (i+1 == len(cert) and q.bit_length() > 64)):
            raise ValueError(f"Bad chain at {i}: {path}")
    phase1 = d.get("phase1_wall", {})
    return dict(run=str(folder.relative_to(LAB / "runs")), case=d["case"], digits=d["digits"],
                profile=d["profile"], ranks=d["ranks"], steps=d["steps"], platform=d["platform"],
                wall_s=d["wall_s"], cpu_s=d.get("cpu_s", ""), gp_s=d["gp_s"],
                phase1_s=phase1.get("total", ""), gcd_s=phase1.get("gcd", ""),
                prp_s=phase1.get("prp", ""), prp_count=d["counts"][3] if phase1 else "",
                phase2_s=d["phase2_wall"]["total"] if d["ranks"] == 1 else "",
                roots_cpu_s=d["phase2_cpu"]["roots"], points_cpu_s=d["phase2_cpu"]["points"],
                chain_sha256=chain_digest, replay_sha256=d.get("replay_sha256", ""),
                target_sha256=d["target_sha256"],
                binary_sha256=d["binary"], gp_sha256=d["gp"],
                proof_sha256=d["proof_sha256"], primo_sha256=d["primo_sha256"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    args = parser.parse_args()
    records = []
    seen = set()
    binaries = {}
    for arg in args.runs:
        root = LAB / "runs" / arg
        files = sorted(root.glob("*/input.json"))
        if not files:
            raise ValueError(f"No recorded inputs in {root}")
        for f in files:
            if f.resolve() in seen:
                raise ValueError(f"Duplicated run: {f.parent}")
            seen.add(f.resolve())
            item = inspect(f.with_name("result.json"))
            key = (item["profile"] == "reference", item["ranks"] > 1)
            if binaries.setdefault(key, item["binary_sha256"]) != item["binary_sha256"]:
                raise ValueError("Mixed builds of the same version. Report separately")
            records.append(item)
    if len({(r["gp_sha256"], r["platform"]) for r in records}) != 1:
        raise ValueError("Mixed platforms or GP versions. Report separately")
    writer = csv.DictWriter(sys.stdout, fieldnames=records[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    print(f"Checked {len(records)} runs", file=sys.stderr)
    for case in sorted({r["case"] for r in records}, key=lambda k: CASES[k]):
        subset = [r for r in records if r["case"] == case and r["ranks"] == 1 and not r["replay_sha256"]]
        a, b = ([r["wall_s"] for r in subset if r["profile"] == key]
                for key in ("reference", "fast24"))
        if a and b:
            x, y = statistics.median(a), statistics.median(b)
            print(f"{case}: median of {len(a)}/{len(b)}: {x:.3f}s -> {y:.3f}s,"
                  f" {x/y:.3f}x, wall time {100*(y/x-1):+.1f}%", file=sys.stderr)


if __name__ == "__main__":
    main()
