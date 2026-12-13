#!/usr/bin/env python3
"""One local ECPP run at a time in fresh folders, optionally replaying phase 2."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import resource
import shutil
import signal
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
LAB = ROOT / ".cm-lab"
CASES = {f"m{e}": 2**e - 1 for e in (127, 521, 1279, 2203, 3217, 4253, 4423)}
CASES.update({"p1001": 10**1000 + 453, "q1001": 10**1000 + 10**700 + 2247,
              "p1301": 10**1300 + 11523,
              "p1501": 10**1500 + 2329, "p2001": 10**2000 + 4561})
PROFILES = {
    "reference": {},
    "control": {},
    "adaptive": {"CM_ECPP_ADAPTIVE_B": "1"},
    "scaled": {"CM_ECPP_SCALE_POINT": "1"},
    "dynamic": {"CM_ECPP_MPI_DYNAMIC": "1"},
}
for e in (20, 22, 24, 25, 26, 28):
    PROFILES[f"cap{e}"] = {"CM_ECPP_ADAPTIVE_B": "1", "CM_ECPP_MAX_B_BITS": str(e)}
    PROFILES[f"fast{e}"] = {**PROFILES[f"cap{e}"], "CM_ECPP_SCALE_POINT": "1"}
    for mode in ("fixed", "dynamic"):
        PROFILES[f"{mode}{e}"] = {**PROFILES.get(mode, {}), "CM_ECPP_MPI_B_BITS": str(e)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate(path, target, env):
    data = json.loads(path.read_text())
    if not isinstance(data, list) or not data or data[0][0] != target:
        raise ValueError("Wrong proof target or empty certificate")
    for p, t, s, a, (x, y) in data:
        if not all(type(v) is int for v in (p, t, s, a, x, y)):
            raise ValueError("Non-integer certificate field")
    matrix = json.dumps(data, separators=(",", ":"))
    gp = subprocess.run(["gp", "-fq", "-s", "256M"], input=(
        f"default(nbthreads,1);print(primecertisvalid({matrix}))\n"),
        text=True, capture_output=True, timeout=3600, env=env, check=True)
    if gp.stdout.strip() != "1" or gp.stderr:
        raise ValueError("GP rejected proof: " + gp.stderr[:250])
    return len(data)


def timing(path, fields):
    records = path.read_bytes().strip().split(b"\n\n")
    stats = [r.splitlines()[-1].split() for r in records]
    if any(len(row) != 20 for row in stats):
        raise ValueError("Unexpected CM statistics")
    latest = stats[-1]
    return (len(records), list(map(int, latest[:4])),
            dict(zip(fields, map(float, latest[4::2]))),
            dict(zip(fields, map(float, latest[5::2]))))


def local_env():
    env = {k: v for k, v in os.environ.items() if not k.startswith("CM_ECPP_")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    brew = env.get("BREW_PREFIX", "/opt/homebrew")
    env["PATH"] = f"{brew}/opt/open-mpi/bin:{brew}/opt/prrte/bin:{brew}/bin:" + env["PATH"]
    return env


def run(folder, case, profile, ranks, replay=None):
    n = CASES[case]
    env = local_env()
    env.update(PROFILES[profile])
    build = "reference" if profile == "reference" else "candidate"
    binary = LAB / build / "install/bin" / ("ecpp-mpi" if ranks > 1 else "ecpp")
    cmd = [str(binary), "-v", "-c", "-n", str(n), "-f", "proof"]
    if replay:
        cmd.append("-2")
    if ranks > 1:
        cmd = ["mpirun", "--host", f"localhost:{ranks}", "--bind-to", "none",
               "--mca", "pml", "ob1", "--mca", "btl", "self,sm", "-np", str(ranks), *cmd]
    folder.mkdir(parents=True, exist_ok=False)
    rec = dict(case=case, digits=len(str(n)), profile=profile, ranks=ranks,
               environment=PROFILES[profile], binary=digest(binary),
               platform=platform.platform(), gp=digest(Path(shutil.which("gp", path=env["PATH"]))),
               target_sha256=hashlib.sha256(str(n).encode()).hexdigest())
    if replay:
        data = replay.read_bytes()
        if not data.startswith(str(n).encode() + b"\n") or not data.endswith(b"\n\n"):
            raise ValueError("Phase 1 checkpoint does not match the selected case")
        (folder / "proof.cert1").write_bytes(data)
        rec["replay_sha256"] = hashlib.sha256(data).hexdigest()
    (folder / "input.json").write_text(json.dumps(rec, indent=2) + "\n")
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with (folder / "run.log").open("xb") as log:
        start = time.perf_counter()
        with subprocess.Popen(cmd, cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT,
                              start_new_session=True, stdin=subprocess.DEVNULL) as proc:
            try:
                code = proc.wait(timeout=7200)
            except BaseException:
                if proc.poll() is None:
                    os.killpg(proc.pid, signal.SIGTERM)
                    try:
                        proc.wait(timeout=15)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid, signal.SIGKILL)
                raise
        rec["wall_s"] = round(time.perf_counter() - start, 6)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if ranks == 1:
        rec["cpu_s"] = round(after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime, 6)
    log = (folder / "run.log").read_text(errors="replace")
    if code or "Time for ECPP check (true)" not in log or not re.search(r"PARI: .* 1 threads\n", log):
        raise RuntimeError(f"CM failed or unexpected PARI configuration in {folder}: {log[-750:]}")
    proof = folder / "proof"
    rec["proof_sha256"] = digest(proof)
    rec["primo_sha256"] = digest(folder / "proof.primo")
    t0 = time.perf_counter()
    rec["steps"] = validate(proof, n, env)
    rec["gp_s"] = round(time.perf_counter() - t0, 6)
    a, rec["counts"], rec["phase1_cpu"], rec["phase1_wall"] = timing(
        folder / "proof.cert1", ("qroots", "cornacchia", "gcd", "prp", "disc", "classes", "primorial", "total"))
    b, _, rec["phase2_cpu"], wall = timing(
        folder / "proof.cert2", ("total", "cm", "roots", "points"))
    if ranks == 1:
        rec["phase2_wall"] = wall
    else:
        # MPI writes each checkpoint before stopping the overall phase timer.
        # Subphase CPU counters are returned by workers, wall times are absent.
        rec["phase2_cpu"].pop("total")
    if a != b or a != rec["steps"]:
        raise ValueError("Inconsistent checkpoint depths")
    if replay:
        if digest(folder / "proof.cert1") != rec["replay_sha256"]:
            raise ValueError("Phase 1 changed during replay")
        del rec["phase1_wall"], rec["phase1_cpu"], rec["counts"]
    rec["verified"] = True
    (folder / "result.json").write_text(json.dumps(rec, indent=2) + "\n")
    print(folder.name, rec["steps"], "steps,", rec["wall_s"], "s, GP", rec["gp_s"], "s OK", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label")
    parser.add_argument("--cases", nargs="+", choices=CASES, default=["m521"])
    parser.add_argument("--profiles", nargs="+", choices=PROFILES)
    parser.add_argument("--ranks", type=int, choices=range(1, 9), default=1)
    parser.add_argument("--repeat", type=int, choices=range(1, 21), default=1)
    parser.add_argument("--replay", type=Path, help="Reuse a complete local proof.cert1 for phase 2 only")
    args = parser.parse_args()
    if not args.label.replace("-", "").replace("_", "").isalnum():
        parser.error("Use a new simple label")
    if not args.profiles:
        if args.replay:
            args.profiles = ["control", "scaled"]
        elif args.ranks > 1:
            args.profiles = ["fixed24", "dynamic24"]
        else:
            args.profiles = ["reference", "fast24"]
    if any(len(set(xs)) != len(xs) for xs in (args.cases, args.profiles)):
        parser.error("Cases and profiles must be unique. Use --repeat for repetitions")
    for profile in args.profiles:
        if profile in ("reference", "control"):
            continue
        if profile.startswith(("fixed", "dynamic")) != (args.ranks > 1):
            parser.error(f"Profile {profile} cannot run with {args.ranks} rank(s)")
    if args.replay and (len(args.cases) != 1 or args.ranks != 1
                        or set(args.profiles) - {"control", "scaled", "reference"}):
        parser.error("For replay select one case and profiles control, scaled or reference")
    base = LAB / "runs" / args.label
    base.mkdir(parents=True, exist_ok=False)
    for i in range(args.repeat):
        for case in args.cases:
            for profile in (args.profiles if i % 2 == 0 else reversed(args.profiles)):
                run(base / f"{case}-{profile}-{i+1}", case, profile, args.ranks, args.replay)


if __name__ == "__main__":
    main()
