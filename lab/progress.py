#!/usr/bin/env python3
"""Read only complete checkpoint records. Link counts alone never imply verification."""
import argparse
import datetime as dt
import fcntl
import json
from pathlib import Path

from bench import LAB


def checkpoint(path):
    if not path.exists():
        return 0, None
    data = path.read_bytes()
    end = data.rfind(b"\n\n")
    if end < 0:
        return 0, None
    buf = data[:end]
    return buf.count(b"\n\n") + 1, buf[buf.rfind(b"\n\n") + 2 if b"\n\n" in buf else 0:]


def active(folder):
    try:
        with (folder / "run.lock").open("rb") as lock:
            fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
    except BlockingIOError:
        return True
    except FileNotFoundError:
        pass
    return False


def status(folder):
    result = folder / "result.json"
    if result.is_file():
        rec = json.loads(result.read_text())
        if rec.get("verified"):
            return f'CM + GP OK, {rec["steps"]} steps, CM {rec["wall_s"]:.2f} s, GP {rec["gp_s"]:.2f} s'
    rec = json.loads((folder / "input.json").read_text())
    running = active(folder)
    state = "RUNNING" if running else "INCOMPLETE"
    if running and "start_utc" in rec:
        start = dt.datetime.fromisoformat(rec["start_utc"].replace("Z", "+00:00"))
        state += f" {str(dt.datetime.now(dt.timezone.utc) - start).split('.')[0]}"
    first, row = checkpoint(folder / "proof.cert1")
    second, _ = checkpoint(folder / "proof.cert2")
    if row:
        remaining = int(row.splitlines()[3])
        if remaining.bit_length() <= 64:
            if second == first:
                return f"{state}, {first} steps, awaiting complete verification"
            return f"{state}, phase 2: {second}/{first} steps"
        return f"{state}, phase 1: {first} steps, next number {len(str(remaining))} digits"
    return f"{state}, starting phase 1"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("labels", nargs="*", help="Show these series. Default: running trials only")
    labels = parser.parse_args().labels
    runs = LAB / "runs"
    folders = [runs / name for name in labels] if labels else runs.iterdir()
    for folder in folders:
        for path in sorted(folder.glob("*/input.json"), key=lambda p: p.stat().st_mtime):
            if labels or active(path.parent):
                print(path.parent.relative_to(runs), status(path.parent))


if __name__ == "__main__":
    main()
