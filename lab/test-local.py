"""Small integration tests with no MPI launcher or network access."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from bench import CASES, LAB, PROFILES, ROOT, validate

BASE = LAB / "candidate/install/bin/ecpp"
CLEAN = {k: v for k, v in os.environ.items() if not k.startswith("CM_ECPP_")}
CLEAN.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
N = CASES["m1279"]


def run(folder, profile, *args, check=True):
    env = dict(CLEAN, **PROFILES[profile])
    return subprocess.run([BASE, "-v", "-n", str(N), "-f", "proof", *args],
                          cwd=folder, env=env, text=True, capture_output=True,
                          timeout=90, check=check)


class Tests(unittest.TestCase):
    def test_dispatch(self):
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work) / "dispatch"
            subprocess.run(["cc", "-std=c99", "-Wall", "-Wextra", "-Werror",
                            ROOT / "tests/tprpdispatch.c", "-o", exe], check=True)
            subprocess.run([exe], check=True, timeout=10)

    def test_scaled(self):
        import sys
        subprocess.run([sys.executable, "-B", ROOT / "tests/test_scaled_point.py",
                        BASE, shutil.which("gp")], env=CLEAN, check=True, timeout=90,
                       stdout=subprocess.DEVNULL)

    def test_resume_and_reject_bad_proof(self):
        with tempfile.TemporaryDirectory() as work:
            first, resumed = (Path(work) / n for n in ("first", "resumed"))
            first.mkdir()
            resumed.mkdir()
            log = run(first, "fast20", "-1").stdout
            self.assertIn("primorial of B=1048576:", log)
            self.assertIn("Adaptive B=524288", log)
            rows = (first / "proof.cert1").read_bytes().strip().split(b"\n\n")
            fields = [r.splitlines()[:4] for r in rows]
            cut = next(i for i, row in enumerate(fields) if int(row[0]).bit_length() <= 1024)
            self.assertGreater(cut, 0)
            prefix = b"\n\n".join(rows[:cut]) + b"\n\n"
            checkpoint = resumed / "proof.cert1"
            checkpoint.write_bytes(prefix)
            log = run(resumed, "fast20", "-c").stdout
            self.assertIn("primorial of B=524288:", log)
            self.assertIn("ECPP check (true)", log)
            actual = checkpoint.read_bytes()
            self.assertTrue(actual.startswith(prefix))
            self.assertEqual([r.splitlines()[:4] for r in actual.strip().split(b"\n\n")], fields)
            proof = resumed / "proof"
            self.assertEqual(validate(proof, N, CLEAN), len(fields))
            with self.assertRaises(ValueError):
                validate(proof, N + 2, CLEAN)
            broken = json.loads(proof.read_text())
            broken[0][1] += 1
            invalid = resumed / "tampered"
            invalid.write_text(json.dumps(broken))
            with self.assertRaises(ValueError):
                validate(invalid, N, CLEAN)

    def test_bad_limit(self):
        for limit in ("0", "19", "32", "25x", ""):
            with tempfile.TemporaryDirectory() as work:
                proc = subprocess.run([BASE, "-n", str(N)], cwd=work, text=True,
                                      env=dict(CLEAN, CM_ECPP_MAX_B_BITS=limit),
                                      capture_output=True, timeout=10)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("CM_ECPP_MAX_B_BITS", proc.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
