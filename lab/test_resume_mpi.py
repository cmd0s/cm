"""Simulate interruption at an incomplete record of each CM phase on localhost."""
from pathlib import Path
import tempfile

from bench import LAB, run
from report import inspect


def main():
    (LAB / "runs").mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=LAB / "runs") as tmp:
        base = Path(tmp)
        spec = ("m521", "ranked24", 4)
        src = base / "complete"
        run(src, *spec, threads=3)
        want = inspect(src / "result.json")
        for phase in (1, 2):
            interrupted = base / f"interrupted{phase}"
            dest = base / f"recovered{phase}"
            interrupted.mkdir()
            (interrupted / "run.lock").touch()
            (interrupted / "input.json").write_bytes((src / "input.json").read_bytes())
            if phase == 2:
                (interrupted / "proof.cert1").write_bytes((src / "proof.cert1").read_bytes())
            name = f"proof.cert{phase}"
            data = (src / name).read_bytes()
            # Preserve the first two completed jobs and part of the next row.
            records = data.split(b"\n\n")
            torn = b"\n\n".join(records[:2]) + b"\n\n" + records[2][:14]
            (interrupted / name).write_bytes(torn)
            run(dest, *spec, threads=3, resume=interrupted)
            result = inspect(dest / "result.json")
            if result["chain_sha256"] != want["chain_sha256"] or (interrupted / name).read_bytes() != torn:
                raise RuntimeError("Resume changed the chain or source")
            print("Recovered phase", phase, "with the original chain and a verified proof")


if __name__ == "__main__":
    main()
