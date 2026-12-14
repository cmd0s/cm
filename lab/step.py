#!/usr/bin/env python3
"""Compare one MPI search step on matching prefixes of a verified CM proof."""
import argparse
import csv
import fcntl
import hashlib
import json
import math
from pathlib import Path
import platform
import re
import signal
import time

from bench import BUILD, CASES, LAB, PROFILES, check_features, digest, local_env, save_metadata, stop_run
from checkpoints import _validate
from overlap import launch, snapshot
from report import audit

MPI_PROFILES = [name for name, env in PROFILES.items() if "CM_ECPP_MPI_B_BITS" in env]
EVENT = re.compile(r"PRP batch: count=(\d+) gain=(-?\d+)\.\.(-?\d+) seconds=(\d+\.\d+)")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def stats(row):
    if not row:
        return [0] * 4, [0.0] * 8
    fields = row.splitlines()[-1].split()
    return list(map(int, fields[:4])), list(map(float, fields[5::2]))


def read_log(log, depth, tests):
    done = re.findall(r"^MPI sample complete seconds=(\d+\.\d+) primes=(\d+\.\d+) depth=(\d+)$",
                      log, re.MULTILINE)
    if len(done) != 1 or int(done[0][2]) != depth:
        raise ValueError("Missing or inconsistent single-step completion marker")
    bounds = re.findall(r"Time for primorial of B=(\d+):", log)
    if len(bounds) != 1:
        raise ValueError("Expected exactly one primorial")
    rounds = 0
    batches = []
    for line in log.splitlines():
        if line.startswith("  Round "):
            rounds += 1
            if int(line.split()[-1]) != rounds:
                raise ValueError("Unexpected search round")
        if "PRP batch:" in line:
            match = EVENT.fullmatch(line.strip())
            if not match or not rounds:
                raise ValueError("Malformed PRP batch log")
            count, a, b = map(int, match.groups()[:3])
            batches.append(dict(round=rounds, batch=len(batches) + 1, count=count,
                                min_gain=min(a, b), max_gain=max(a, b), seconds=float(match[4])))
    if not tests or sum(item["count"] for item in batches) != tests:
        raise ValueError("PRP batch counts disagree with the checkpoint")
    return float(done[0][0]), float(done[0][1]), int(bounds[0]), rounds, batches


def measure(root, index, profile, args, source, rows, binary, binary_sha):
    n = CASES[source["case"]]
    prefix = b"".join(row + b"\n\n" for row in rows[:index])
    folder = root / f"{index:04d}-{profile}"
    folder.mkdir()
    checkpoint = folder / "proof.cert1"
    with checkpoint.open("xb") as out:
        out.write(prefix)
    key = dict(case=source["case"], index=index, profile=profile, ranks=args.ranks,
               prefix_sha256=sha(prefix), binary_sha256=binary_sha)
    settings = dict(PROFILES[profile], CM_ECPP_MPI_ONE_STEP="1")
    env = local_env()
    env.update(settings)
    save_metadata(folder / "input.json", dict(key, environment=settings, timeout=args.timeout,
                  start_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())))
    log_path = folder / "run.log"
    start = time.monotonic()
    with launch(folder, log_path, binary, args.ranks, env, n, "-1", "-g") as proc:
        proc.wait(timeout=args.timeout)
    elapsed = round(time.monotonic() - start, 6)
    log = log_path.read_text(errors="replace")
    check_features(profile, log)
    if digest(binary) != binary_sha or any((folder / name).exists()
                                           for name in ("proof", "proof.cert2", "proof.primo")):
        raise ValueError("Binary changed or phase 2 ran unexpectedly")
    data = snapshot(checkpoint, prefix, True)
    if data.count(b"\n\n") != index + 1:
        raise ValueError("Expected exactly one new checkpoint record")
    _validate(data, b"", n)
    added = data[len(prefix):]
    p, disc, _, q = added.splitlines()[:4]
    if p != rows[index].splitlines()[0]:
        raise ValueError("Wrong input for the selected step")
    gain = int(p).bit_length() - int(q).bit_length()
    previous_counts, previous_wall = stats(rows[index - 1] if index else None)
    counts, wall = stats(added.rstrip())
    counts = [x - y for x, y in zip(counts, previous_counts)]
    # compute_h starts its clock afresh. All other clocks here are cumulative.
    previous_wall[5] = 0.0
    times = [round(x - y, 6) for x, y in zip(wall, previous_wall)]
    search, primes, bound, rounds, batches = read_log(log, index + 1, counts[3])
    if any(x < 0 or not math.isfinite(x) for x in [*counts, *times, search, primes]):
        raise ValueError("Invalid search counters or times")
    key.update(log_sha256=digest(log_path), row_sha256=sha(added))
    sample = dict(key, digits=len(p), B=bound, D=int(disc), gain_bits=gain, search_s=search,
                  s_per_bit=round(search / gain, 9) if gain > 0 else None,
                  setup_s=round(times[5] + times[6] + primes, 6), classes_s=times[5],
                  primorial_s=times[6], primes_s=primes, wall_s=elapsed, rounds=rounds,
                  batches=len(batches), qroots_s=times[0], cornacchia_s=times[1],
                  gcd_s=times[2], prp_s=times[3], disc_s=times[4], qroot_count=counts[0],
                  cornacchia_count=counts[1], gcd_count=counts[2], prp_count=counts[3],
                  p_sha256=sha(p), q_sha256=sha(q), checkpoint_sha256=sha(data),
                  source_chain_sha256=source["chain_sha256"], q=q.decode("ascii"))
    save_metadata(folder / "sample.json", sample)
    print(f"{folder.name} B={bound} D={int(disc)} gain={gain} PRP={counts[3]} "
          f"search={search:.6f}s setup={sample['setup_s']:.6f}s", flush=True)
    return sample, [dict(key, **entry) for entry in batches]


def write_csv(path, rows):
    with path.open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(args):
    folder = args.source.resolve(strict=True)
    folder.relative_to((LAB / "runs").resolve())
    binary = LAB / BUILD / "install/bin/ecpp-mpi"
    binary_sha = digest(binary)
    root = LAB / "steps" / args.label
    if root.parent.is_symlink() or LAB.is_symlink():
        raise ValueError("Expected local directories below the checkout")
    with (folder / "run.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
        path = folder / "result.json"
        result_sha = digest(path)
        source, rows, _ = audit(path)
        raw = b"".join(row + b"\n\n" for row in rows)
        if sha(raw) != json.loads(path.read_text())["checkpoints"]["proof.cert1"]:
            raise ValueError("Missing or changed source checkpoint")
        _validate(raw, b"", CASES[source["case"]])
        if any(not 0 <= i < len(rows) for i in args.indices):
            raise ValueError(f"Select indices from 0 to {len(rows)-1}")
        root.mkdir(parents=True, exist_ok=False)
        save_metadata(root / "input.json", dict(source=source, source_result_sha256=result_sha,
                      source_checkpoint_sha256=sha(raw), build=BUILD, binary_sha256=binary_sha,
                      platform=platform.platform(), indices=args.indices, profiles=args.profiles,
                      ranks=args.ranks, timeout=args.timeout))
        samples, batches = [], []
        for pos, index in enumerate(args.indices):
            for profile in (args.profiles if pos % 2 == 0 else reversed(args.profiles)):
                row, details = measure(root, index, profile, args, source, rows, binary, binary_sha)
                samples.append(row)
                batches.extend(details)
        if digest(path) != result_sha or digest(folder / "proof.cert1") != sha(raw):
            raise ValueError("Source changed during sampling")
    write_csv(root / "samples.csv", samples)
    write_csv(root / "batches.csv", batches)
    save_metadata(root / "complete.json", dict(samples=len(samples), batches=len(batches),
                  sha256={name: digest(root / name) for name in ("input.json", "samples.csv", "batches.csv")}))
    print(root)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label")
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--indices", type=int, nargs="+", required=True)
    parser.add_argument("--profiles", choices=MPI_PROFILES, nargs="+", default=["fixed24", "auto26"])
    parser.add_argument("--ranks", type=int, choices=range(2, 17), default=4)
    parser.add_argument("--timeout", type=int, default=120, help="Seconds per MPI invocation")
    args = parser.parse_args()
    if BUILD != "omc2":
        parser.error("Use CM_BENCH_BUILD=omc2 with a build supporting one-step MPI")
    if not re.fullmatch(r"[a-zA-Z0-9_-]+", args.label) or not 1 <= args.timeout <= 3600:
        parser.error("Use a new simple label and a timeout of 1..3600 seconds")
    if any(len(set(items)) != len(items) for items in (args.indices, args.profiles)):
        parser.error("Indices and profiles must be distinct")
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, stop_run)
    run(args)


if __name__ == "__main__":
    main()
