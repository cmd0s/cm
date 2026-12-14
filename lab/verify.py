#!/usr/bin/env python3
"""Measure CM and GP on identical completed proof bytes at several thread counts."""
import argparse
import csv
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

from bench import BUILD, CASES, LAB, digest, local_env, validate
from checkpoints import restore
from report import inspect


def verify(source, threads):
    source = source.resolve()
    record = inspect(source / "result.json")
    target = CASES[record["case"]]
    binary = LAB / BUILD / "install/bin/ecpp"
    env = local_env()
    env["CM_ECPP_VERIFY_THREADS"] = str(threads)
    with tempfile.TemporaryDirectory() as work:
        folder = Path(work)
        prefixes = restore(source, folder, target)
        if len(prefixes) != 2 or any(data != (source / f).read_bytes() for f, data in prefixes.items()):
            raise ValueError("Expected complete checkpoints")
        output = subprocess.run([binary, "-2", "-v", "-c", "-f", "proof", "-n", str(target)],
                                cwd=folder, env=env, stdin=subprocess.DEVNULL,
                                capture_output=True, text=True, timeout=86400, check=True)
        match = re.search(r"Time for ECPP check \(true\): [\d.]+ \(([\d.]+)\)", output.stdout)
        if not match or f"ECPP verification threads: {threads}\n" not in output.stderr:
            raise RuntimeError("CM did not confirm the requested check")
        proof = folder / "proof"
        if digest(proof) != record["proof_sha256"]:
            raise ValueError("CM did not reproduce the original proof")
        t0 = time.perf_counter()
        if validate(proof, target, env, threads) != record["steps"]:
            raise ValueError("Different GP certificate depth")
        gp = time.perf_counter() - t0
    return [record["run"], threads, match[1], round(gp, 6), record["proof_sha256"],
            digest(binary), digest(Path(shutil.which("gp", path=env["PATH"])))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--threads", type=int, nargs="+", required=True, choices=range(1, 17))
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["source", "threads", "cm_check_s", "gp_s", "proof_sha256", "binary_sha256", "gp_sha256"])
    for threads in args.threads:
        writer.writerow(verify(args.source, threads))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
