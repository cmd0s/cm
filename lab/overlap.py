#!/usr/bin/env python3
"""Pipeline local CM phases on immutable snapshots. See OVERLAP.md."""
import argparse
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile
import time

from bench import (BUILD, CASES, LAB, PROFILES, check_features, digest, local_env,
                   save_metadata, stop_run, timing, validate)
from checkpoints import _validate
from report import check_phase2, check_primo


def snapshot(path, prefix, final):
    """Only the phase 1 producer may have an incomplete trailing record."""
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError(f"Expected regular checkpoint: {path}")
    raw = path.read_bytes() if path.exists() else b""
    if not raw.startswith(prefix):
        raise ValueError(f"Checkpoint prefix changed: {path}")
    end = raw.rfind(b"\n\n")
    data = raw[:end + 2] if end >= 0 else b""
    if final and (not data or data != raw):
        raise ValueError(f"Missing or incomplete checkpoint: {path}")
    return data


def terminal(first):
    return int(first[:-2].rsplit(b"\n", 2)[-2]).bit_length() <= 64


def stage(folder, first, second, n, final):
    if not first.endswith(b"\n\n") or (second and not second.endswith(b"\n\n")):
        raise ValueError("Incomplete checkpoint before phase 2")
    _validate(first, second, n)
    if final and not terminal(first):
        raise ValueError("Phase 1 ended before the terminal q")
    for name, data in (("proof.cert1", first), ("proof.cert2", second)):
        if data:
            with (folder / name).open("xb") as stream:
                stream.write(data)


def collect(folder, first, second, n):
    if snapshot(folder / "proof.cert1", first, True) != first:
        raise ValueError("Phase 2 appended to its input")
    updated = snapshot(folder / "proof.cert2", second, True)
    _validate(first, updated, n)
    if first.count(b"\n\n") != updated.count(b"\n\n"):
        raise ValueError("Missing phase 2 links")
    return updated


@contextmanager
def launch(folder, log, binary, ranks, env, n, *options):
    cmd = [str(binary), "-v", "-n", str(n), "-f", "proof", *options]
    if ranks > 1:
        cmd = ["mpirun", "--host", f"localhost:{ranks}", "--bind-to", "none",
               "--mca", "pml", "ob1", "--mca", "btl", "self,sm", "-np", str(ranks), *cmd]
    with log.open("xb") as stream:
        proc = subprocess.Popen(cmd, cwd=folder, env=env, stdin=subprocess.DEVNULL,
                                stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            yield proc
            if proc.wait():
                raise RuntimeError(f"CM failed, see {log}")
        finally:
            if proc.poll() is None:
                os.killpg(proc.pid, signal.SIGTERM)
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
    text = log.read_text(errors="replace")
    if not re.search(r"PARI: .* 1 threads\n", text):
        raise RuntimeError(f"Unexpected PARI configuration in {log}")
    if ranks > 1 and f"MPI with {ranks-1} workers in {ranks-1} groups initialised; {ranks-1} workers are local." not in text:
        raise RuntimeError(f"Unexpected MPI configuration in {log}")


def pipeline(root, producer, start, args, binary, env, n):
    """Wait for the producer while processing at most one snapshot at a time."""
    source = root / "down/proof.cert1"
    first = second = b""
    observed_size = 0
    batches = []
    down_s = None
    if args.sequential:
        producer.wait()
    while producer.poll() is None:
        size = source.stat().st_size if source.exists() else 0
        if size == observed_size:
            time.sleep(0.01)
            continue
        observed_size = size
        first = snapshot(source, first, False)
        depth = first.count(b"\n\n")
        if depth - second.count(b"\n\n") < args.batch or terminal(first):
            continue
        with tempfile.TemporaryDirectory(prefix="unchecked-", dir=root) as scratch:
            folder = Path(scratch)
            stage(folder, first, second, n, False)
            if producer.poll() is not None:
                break
            begin = time.monotonic() - start
            with launch(folder, root / f"part-{depth}.log", binary,
                        args.up_ranks, env, n, "-2", "-t") as worker:
                while producer.poll() is None and worker.poll() is None:
                    time.sleep(0.01)
                if producer.poll() is not None:
                    down_s = time.monotonic() - start
                    if producer.returncode:
                        raise RuntimeError(f"Phase 1 failed, see {root / 'down/run.log'}")
            end = time.monotonic() - start
            second = collect(folder, first, second, n)
            batches.append(dict(steps=depth, start_s=begin, end_s=end))
            print("Unchecked phase 2 prefix", depth, flush=True)
    return first, second, batches, down_s if down_s is not None else time.monotonic() - start


def run(args):
    n = CASES[args.case]
    env = local_env()
    env.update(PROFILES[args.profile], CM_ECPP_VERIFY_THREADS=str(args.verify_threads))
    binaries = [LAB / BUILD / "install/bin" / ("ecpp" if ranks == 1 else "ecpp-mpi")
                for ranks in (args.down_ranks, args.up_ranks)]
    tools = [*binaries, Path(shutil.which("gp", path=env["PATH"]))]
    hashes = {str(path): digest(path) for path in tools}
    root = LAB / "overlap" / args.label
    if root.parent.is_symlink() or LAB.is_symlink():
        raise ValueError("Expected local directories below the checkout")
    root.mkdir(parents=True, exist_ok=False)
    down, final = root / "down", root / "final"
    down.mkdir()
    final.mkdir()
    record = dict(vars(args), build=BUILD, binaries=hashes, environment=PROFILES[args.profile],
                  target_sha256=hashlib.sha256(str(n).encode()).hexdigest())
    save_metadata(root / "input.json", record)
    start = time.monotonic()
    source = down / "proof.cert1"
    with launch(down, down / "run.log", binaries[0], args.down_ranks, env, n, "-1") as producer:
        first, second, batches, down_s = pipeline(root, producer, start, args, binaries[1], env, n)
    first = snapshot(source, first, True)
    depth = first.count(b"\n\n")
    down_log = (down / "run.log").read_text()
    check_features(args.profile, down_log)
    if f"Time for first ECPP step, depth {depth}:" not in down_log:
        raise ValueError("Missing phase 1 completion or wrong depth")
    stage(final, first, second, n, True)
    with launch(final, final / "run.log", binaries[1], args.up_ranks, env, n, "-2", "-c"):
        pass
    cm_s = time.monotonic() - start
    log = (final / "run.log").read_text()
    if ("Time for ECPP check (true)" not in log
            or f"ECPP verification threads: {args.verify_threads}\n" not in log):
        raise RuntimeError("CM did not confirm the requested verification")
    second = collect(final, first, second, n)
    proof = final / "proof"
    files = [proof, final / "proof.primo", final / "proof.cert1", final / "proof.cert2"]
    checksums = {"proof": digest(proof), "proof.primo": digest(final / "proof.primo"),
                 "proof.cert1": hashlib.sha256(first).hexdigest(),
                 "proof.cert2": hashlib.sha256(second).hexdigest()}
    before = time.monotonic()
    if validate(proof, n, env, args.verify_threads) != depth:
        raise ValueError("Unexpected GP proof depth")
    gp_s = time.monotonic() - before
    cert = json.loads(proof.read_bytes())
    cpu = timing(final / "proof.cert2", ("total", "cm", "roots", "points"))[2]
    check_phase2(cert, final / "proof.cert2", cpu)
    check_primo(cert, final / "proof.primo")
    if (source.read_bytes() != first or any(digest(path) != checksums[path.name] for path in files)
            or any(digest(path) != hashes[str(path)] for path in tools)):
        raise ValueError("Inputs or outputs changed during verification")
    chain = [tuple(map(int, row.splitlines()[:4])) for row in first.strip().split(b"\n\n")]
    record.update(verified=True, steps=depth, batches=batches, down_s=down_s, wall_s=cm_s,
                  gp_s=gp_s, elapsed_s=time.monotonic() - start, files=checksums,
                  overlap_s=sum(max(0, min(b["end_s"], down_s) - b["start_s"]) for b in batches),
                  chain_sha256=hashlib.sha256(json.dumps(chain, separators=(",", ":")).encode()).hexdigest())
    save_metadata(root / "result.json", record)
    print(f"CM + GP OK, {depth} steps, {len(batches)} partial batches, "
          f"overlap {record['overlap_s']:.3f} s, total {record['elapsed_s']:.3f} s, {root}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label")
    parser.add_argument("--case", choices=CASES, default="m521")
    parser.add_argument("--down-ranks", type=int, default=1)
    parser.add_argument("--up-ranks", type=int, default=1)
    parser.add_argument("--profile", choices=PROFILES)
    parser.add_argument("--verify-threads", type=int, default=1)
    parser.add_argument("--batch", type=int, default=3, help="Minimum new phase 1 records")
    parser.add_argument("--timeout", type=int, default=1800, help="Whole run limit in seconds")
    parser.add_argument("--sequential", action="store_true", help="Wait for phase 1 before starting phase 2")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9_-]+", args.label):
        parser.error("Use a simple new label")
    if min(args.down_ranks, args.up_ranks) < 1 or args.down_ranks + args.up_ranks > 16:
        parser.error("Use at most 16 ranks in total and at least one per phase")
    if not 1 <= args.verify_threads <= 16 or not 1 <= args.batch <= 1024 or not 1 <= args.timeout <= 604800:
        parser.error("Use 1..16 verification threads, a batch of 1..1024 and 1..604800 seconds")
    mpi = args.down_ranks > 1
    args.profile = args.profile or ("fixed24" if mpi else "fast20")
    if args.profile in ("reference", "dynamic") or ("CM_ECPP_MPI_B_BITS" in PROFILES[args.profile]) != mpi:
        parser.error("Use a candidate profile matching the phase 1 rank count")
    for sig in (signal.SIGTERM, signal.SIGHUP, signal.SIGALRM):
        signal.signal(sig, stop_run)
    signal.alarm(args.timeout)
    try:
        run(args)
    finally:
        signal.alarm(0)


if __name__ == "__main__":
    main()
