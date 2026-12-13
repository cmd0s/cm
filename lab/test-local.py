"""Small integration tests with no MPI launcher or network access."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from bench import CASES, LAB, PROFILES, ROOT, local_env, validate
from paired import compare
from report import check_phase2

BASE = LAB / "candidate/install/bin/ecpp"
CLEAN = local_env()
N = CASES["m1279"]


def run(folder, profile, *args, check=True):
    env = dict(CLEAN, **PROFILES[profile])
    return subprocess.run([BASE, "-v", "-n", str(N), "-f", "proof", *args],
                          cwd=folder, env=env, text=True, capture_output=True,
                          timeout=90, check=check)


class Tests(unittest.TestCase):
    def test_checkpoints_in_completion_order(self):
        cert = [[11, 2, 2, 1, [4, 5]], [5, 1, 1, 2, [0, 3]]]
        cpu = {"cm": 1.0, "roots": 2.0, "points": 3.0}
        stats = "0 0 0 0 0 0 1 0 2 0 3 0 0 0 0 0 0 0 0 0\n\n"
        last = "1\n5\n1\n1\n2\n0\n3\n" + stats
        first = "0\n11\n2\n2\n1\n4\n5\n" + stats
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "proof.cert2"
            path.write_text(last + first)
            check_phase2(cert, path, cpu)
            with self.assertRaises(ValueError):
                check_phase2(cert, path, dict(cpu, roots=0.0))
            for bad in (last, first + first, last + first.replace("11", "13")):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    check_phase2(cert, path, cpu)

    def test_paired_report(self):
        with (ROOT / "lab/results.csv").open(newline="") as src:
            rows = [r for r in csv.DictReader(src) if r["run"].startswith("paired-small/")]

        def summarize(data, include_gp=False):
            return compare(data, ["m2203"], "fast24", 1, 3, include_gp)["m2203"]

        x, y, ratio, pairs, floor = summarize(reversed(rows))
        self.assertAlmostEqual(x, 12.402155)
        self.assertAlmostEqual(y, 5.681679)
        self.assertAlmostEqual(ratio, x / y)
        self.assertEqual(len(pairs), 3)
        self.assertAlmostEqual(floor, 12.193554 / 5.727795)
        total = summarize([dict(r, gp_s="1.25") for r in rows], include_gp=True)
        self.assertAlmostEqual(total[2], (x + 1.25) / (y + 1.25))
        for bad in [rows[:-1], rows + rows[:1]]:
            with self.assertRaises(ValueError):
                summarize(bad)
        for key, value in (("ranks", "2"), ("binary_sha256", "other"),
                           ("target_sha256", "other"), ("wall_s", "nan"),
                           ("replay_sha256", "not-a-full-run")):
            with self.assertRaises(ValueError):
                summarize([dict(rows[0], **{key: value}), *rows[1:]])

    def test_dispatch(self):
        with tempfile.TemporaryDirectory() as work:
            exe = Path(work) / "dispatch"
            subprocess.run(["cc", "-std=c99", "-Wall", "-Wextra", "-Werror",
                            ROOT / "tests/tprpdispatch.c", "-o", exe], check=True)
            subprocess.run([exe], check=True, timeout=10)

    def test_scaled(self):
        import sys
        subprocess.run([sys.executable, "-B", ROOT / "tests/test_scaled_point.py",
                        BASE, shutil.which("gp", path=CLEAN["PATH"])], env=CLEAN, check=True, timeout=90,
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
