#!/usr/bin/env python3
"""Finish independent GP verification after a stopped run saved cm-complete.json."""
import argparse
import fcntl
from pathlib import Path

from bench import LAB, finish_gp
from report import inspect


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder.resolve()
    folder.relative_to((LAB / "runs").resolve())
    with (folder / "run.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        finish_gp(folder)
        inspect(folder / "result.json")
    print("GP and certificate file checks passed")


if __name__ == "__main__":
    main()
