#!/usr/bin/env python3
"""One local ECPP run at a time in fresh folders, optionally replaying phase 2."""
import argparse
import fcntl
from functools import lru_cache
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
import sys
import time

from checkpoints import restore

# Both the decimal inputs and JSON certificates contain integers up to
# 10,000 digits. Keep a finite limit, including room for intermediate values.
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(12000)

ROOT = Path(__file__).resolve().parents[1]
LAB = ROOT / ".cm-lab"
BUILD = os.environ.get("CM_BENCH_BUILD", "omc2")
if BUILD not in ("candidate", "omc2"):
    raise ValueError("CM_BENCH_BUILD must be candidate or omc2")
CASES = {f"m{e}": 2**e - 1 for e in (127, 521, 1279, 2203, 3217, 4253, 4423)}
CASES.update({"p1001": 10**1000 + 453, "q1001": 10**1000 + 10**700 + 2247,
              "p1301": 10**1300 + 11523,
              "p1501": 10**1500 + 2329, "p2001": 10**2000 + 4561,
              "p3000": 10**3000 - 4029, "p5000": 10**5000 - 3027,
              "p5432": (10**5441 + 619) // 5394101173,
              "p10000": 10**9999 + 33603})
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
for penalty in (12, 24, 48):
    PROFILES[f"ranked{penalty}"] = {**PROFILES["fixed24"], "CM_ECPP_ROOT_PENALTY": str(penalty)}
PROFILES["auto26"] = {**PROFILES["fixed26"], "CM_ECPP_MPI_ADAPTIVE": "1"}
PROFILES["ties26"] = {**PROFILES["auto26"], "CM_ECPP_DEGREE_TIES": "1"}
PROFILES["defer12"] = {**PROFILES["ties26"], "CM_ECPP_MPI_DEFER_BITS": "12"}
for mode, base in (("inv20", "fixed20"), ("inv24", "fixed24"), ("inv26", "auto26"),
                   ("invTies", "ties26"), ("invDefer", "defer12")):
    PROFILES[mode] = {**PROFILES[base], "CM_ECPP_PREINV": "1"}


def check_features(profile, log):
    settings = PROFILES[profile]
    if "CM_ECPP_PREINV" in settings and "CM_ECPP_PREINV=1 (small-base modular powering)" not in log:
        raise ValueError("This profile requires CM_BUILD_PREINV=1 lab/build-mac.sh omc2")
    if "CM_ECPP_MPI_ADAPTIVE" in settings and "lib 0.4.4-omc2" not in log:
        raise ValueError("Adaptive MPI profiles require the omc2 build")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate(path, target, env, threads=1):
    if not 1 <= threads <= 16:
        raise ValueError("Invalid GP thread count")
    data = json.loads(path.read_text())
    if not isinstance(data, list) or not data or data[0][0] != target:
        raise ValueError("Wrong proof target or empty certificate")
    for p, t, s, a, (x, y) in data:
        if not all(type(v) is int for v in (p, t, s, a, x, y)):
            raise ValueError("Non-integer certificate field")
    matrix = json.dumps(data, separators=(",", ":"))
    gp = subprocess.run(["gp", "-fq", "-s", "512M" if target.bit_length() > 13000 else "256M"], input=(
        f"default(nbthreads,{threads});print(default(nbthreads));\n"
        f"print(primecertisvalid({matrix}))\n"),
        text=True, capture_output=True, timeout=86400, env=env, check=True)
    if gp.stdout.split() != [str(threads), "1"] or gp.stderr:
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
    env.setdefault("PATH", os.defpath)
    if sys.platform == "darwin" or env.get("BREW_PREFIX"):
        brew = env.get("BREW_PREFIX") or "/opt/homebrew"
        env["PATH"] = f"{brew}/opt/open-mpi/bin:{brew}/opt/prrte/bin:{brew}/bin:" + env["PATH"]
    return env


@lru_cache(maxsize=1)
def _mpi_btl(launcher):
    # Open MPI renamed its shared-memory transport in version 5.
    version = subprocess.run([launcher, "--version"], env=local_env(), timeout=10,
                             text=True, capture_output=True, check=True)
    match = re.search(r"\(Open MPI\) ([45])\.", version.stdout + version.stderr)
    if not match:
        raise RuntimeError(f"Expected Open MPI 4 or 5 from {launcher} --version")
    return "self,vader" if match[1] == "4" else "self,sm"


def mpi_launcher(ranks, env):
    if ranks == 1:
        return []
    launcher = shutil.which("mpirun", path=env["PATH"])
    if not launcher:
        raise RuntimeError("Open MPI mpirun is missing from PATH")
    return [launcher, "--host", f"localhost:{ranks}", "--bind-to", "none",
            "--mca", "pml", "ob1", "--mca", "btl", _mpi_btl(launcher), "-np", str(ranks)]


def save_metadata(path, record):
    part = path.with_suffix(".tmp")
    with part.open("w") as stream:
        json.dump(record, stream, indent=2)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    part.replace(path)


def stop_run(signum, frame):
    raise SystemExit(128 + signum)


def stopped(folder):
    # A launcher may outlive Python if the supervisor was killed abruptly.
    launcher = folder / "launcher.json"
    if launcher.exists() and not (folder / "cm-complete.json").exists():
        pid = json.loads(launcher.read_text())["pid"]
        if not isinstance(pid, int) or pid <= 1:
            raise ValueError("Invalid launcher ID")
        try:
            os.killpg(pid, 0)
        except ProcessLookupError:
            return
        raise RuntimeError(f"Launcher process group {pid} is still present")


def run(folder, case, profile, ranks, replay=None, threads=1, resume=None):
    folder.mkdir(parents=True, exist_ok=False)
    with (folder / "run.lock").open("xb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        old = {sig: signal.signal(sig, stop_run) for sig in (signal.SIGTERM, signal.SIGHUP)}
        try:
            _run(folder, case, profile, ranks, replay, threads, resume, lock.fileno())
        finally:
            for sig, handler in old.items():
                signal.signal(sig, handler)


def _run(folder, case, profile, ranks, replay, threads, resume, lock_fd):
    n = CASES[case]
    env = local_env()
    env.update(PROFILES[profile])
    if threads > 1:
        if profile == "reference" or threads > ranks:
            raise ValueError("Parallel verification requires a candidate build and enough ranks")
        env["CM_ECPP_VERIFY_THREADS"] = str(threads)
    build = "reference" if profile == "reference" else BUILD
    binary = LAB / build / "install/bin" / ("ecpp-mpi" if ranks > 1 else "ecpp")
    cmd = [*mpi_launcher(ranks, env), str(binary), "-v", "-c", "-n", str(n), "-f", "proof"]
    if replay:
        cmd.append("-2")
    rec = dict(case=case, digits=len(str(n)), profile=profile, ranks=ranks,
               verify_threads=threads,
               environment=PROFILES[profile], binary=digest(binary),
               platform=platform.platform(), gp=digest(Path(shutil.which("gp", path=env["PATH"]))),
               target_sha256=hashlib.sha256(str(n).encode()).hexdigest())
    prefixes = {}
    if resume:
        with (resume / "run.lock").open("rb") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            stopped(resume)
            if (resume / "cm-complete.json").exists() or (resume / "result.json").exists():
                raise ValueError("CM already completed. Check the result or retry GP only")
            source = json.loads((resume / "input.json").read_text())
            if any(source.get(k) != v for k, v in rec.items()) or "replay_sha256" in source:
                raise ValueError("Resume input, build or profile differs")
            prefixes = restore(resume, folder, n)
        if not prefixes:
            raise ValueError("No complete checkpoint to resume")
        rec["resumed_from"] = str(resume.resolve().relative_to((LAB / "runs").resolve()))
        rec["prefixes"] = {name: hashlib.sha256(data).hexdigest() for name, data in prefixes.items()}
    if replay:
        data = replay.read_bytes()
        if not data.startswith(str(n).encode() + b"\n") or not data.endswith(b"\n\n"):
            raise ValueError("Phase 1 checkpoint does not match the selected case")
        (folder / "proof.cert1").write_bytes(data)
        rec["replay_sha256"] = hashlib.sha256(data).hexdigest()
    rec["start_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    save_metadata(folder / "input.json", rec)
    print(rec["start_utc"], "starting", folder.name, "ranks", ranks, "check threads", threads, flush=True)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    with (folder / "run.log").open("xb") as log:
        start = time.perf_counter()
        with subprocess.Popen(cmd, cwd=folder, env=env, stdout=log, stderr=subprocess.STDOUT,
                              pass_fds=(lock_fd,), start_new_session=True, stdin=subprocess.DEVNULL) as proc:
            try:
                save_metadata(folder / "launcher.json", {"pid": proc.pid})
                code = proc.wait(timeout=7 * 86400)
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
    check_features(profile, log)
    if threads > 1 and f"ECPP verification threads: {threads}\n" not in log:
        raise RuntimeError("Unexpected CM verification thread count")
    if ranks > 1 and f"MPI with {ranks-1} workers in {ranks-1} groups initialised; {ranks-1} workers are local." not in log:
        raise RuntimeError("Unexpected MPI workers or locality")
    for name, data in prefixes.items():
        if not (folder / name).read_bytes().startswith(data):
            raise ValueError(f"{name} checkpoint prefix changed")
    elapsed = re.search(r"Time for ECPP check \(true\): [\d.]+ \(([\d.]+)\)", log)
    if elapsed:
        rec["cm_check_s"] = float(elapsed[1])
    proof = folder / "proof"
    rec["proof_sha256"] = digest(proof)
    rec["primo_sha256"] = digest(folder / "proof.primo")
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
    if a != b or not a:
        raise ValueError("Inconsistent checkpoint depths")
    rec["steps"] = a
    if replay:
        if digest(folder / "proof.cert1") != rec["replay_sha256"]:
            raise ValueError("Phase 1 changed during replay")
        del rec["phase1_wall"], rec["phase1_cpu"], rec["counts"]
    rec["checkpoints"] = {name: digest(folder / name) for name in ("proof.cert1", "proof.cert2")}
    save_metadata(folder / "cm-complete.json", rec)
    finish_gp(folder)


def finish_gp(folder):
    """Run only the second verifier on an immutable CM result. Caller holds the lock."""
    if (folder / "result.json").exists():
        raise FileExistsError("Already verified")
    rec = json.loads((folder / "cm-complete.json").read_text())
    initial = json.loads((folder / "input.json").read_text())
    env = local_env()
    n = CASES[rec["case"]]
    if (any(rec.get(k) != v for k, v in initial.items())
            or hashlib.sha256(str(n).encode()).hexdigest() != rec["target_sha256"]
            or digest(Path(shutil.which("gp", path=env["PATH"]))) != rec["gp"]
            or digest(folder / "proof") != rec["proof_sha256"]
            or digest(folder / "proof.primo") != rec["primo_sha256"]
            or any(digest(folder / name) != rec["checkpoints"][name]
                   for name in ("proof.cert1", "proof.cert2"))):
        raise ValueError("CM files or verification environment changed")
    t0 = time.perf_counter()
    steps = validate(folder / "proof", n, env, rec["verify_threads"])
    rec["gp_s"] = round(time.perf_counter() - t0, 6)
    if steps != rec["steps"]:
        raise ValueError("Unexpected proof depth")
    rec["verified"] = True
    save_metadata(folder / "result.json", rec)
    print(folder.name, rec["steps"], "steps,", rec["wall_s"], "s, GP", rec["gp_s"], "s OK", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label")
    parser.add_argument("--cases", nargs="+", choices=CASES, default=["m521"])
    parser.add_argument("--profiles", nargs="+", choices=PROFILES)
    parser.add_argument("--ranks", type=int, choices=range(1, 17), default=1)
    parser.add_argument("--verify-threads", type=int, choices=range(1, 17), default=1)
    parser.add_argument("--resume", type=Path, help="Stopped run folder. Reuse complete checkpoints in a fresh trial.")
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
        if ("CM_ECPP_MPI_B_BITS" in PROFILES[profile] or profile == "dynamic") != (args.ranks > 1):
            parser.error(f"Profile {profile} cannot run with {args.ranks} rank(s)")
    if args.verify_threads > args.ranks or (args.verify_threads > 1 and "reference" in args.profiles):
        parser.error("Use no more verification threads than ranks, and one with reference")
    if args.resume and (args.replay or len(args.cases) != 1 or len(args.profiles) != 1 or args.repeat != 1):
        parser.error("Resume only one case, profile and repetition without replay")
    if args.replay and (len(args.cases) != 1 or args.ranks != 1
                        or set(args.profiles) - {"control", "scaled", "reference"}):
        parser.error("For replay select one case and profiles control, scaled or reference")
    base = LAB / "runs" / args.label
    base.mkdir(parents=True, exist_ok=False)
    for i in range(args.repeat):
        for case in args.cases:
            for profile in (args.profiles if i % 2 == 0 else reversed(args.profiles)):
                run(base / f"{case}-{profile}-{i+1}", case, profile, args.ranks,
                    args.replay, args.verify_threads, args.resume)


if __name__ == "__main__":
    main()
