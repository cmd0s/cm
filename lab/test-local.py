"""Small integration tests with no MPI launcher or network access."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from bench import CASES, LAB, PROFILES, ROOT, finish_gp, local_env, validate, run as full_run
from large import choose_profile
from paired import compare
from report import check_phase2, size_bands

BASE = LAB / "candidate/install/bin/ecpp"
CLEAN = local_env()
N = CASES["m1279"]


def run(folder, profile, *args, check=True):
    env = dict(CLEAN, **PROFILES[profile])
    return subprocess.run([BASE, "-v", "-n", str(N), "-f", "proof", *args],
                          cwd=folder, env=env, text=True, capture_output=True,
                          timeout=90, check=check)


class Tests(unittest.TestCase):
    def test_select_long_trial(self):
        fixed = dict(case="p5000", ranks=12, verify_threads=11, binary_sha256="b", gp_sha256="g",
                     target_sha256="t", replay_sha256="", profile="fixed24", wall_s=55, gp_s=3)
        alternate = dict(fixed, profile="ranked12", wall_s=53, gp_s=7)
        self.assertEqual(choose_profile([fixed, alternate], "ranked12"), "fixed24")
        alternate["gp_s"] = 4
        self.assertEqual(choose_profile([fixed, alternate], "ranked12"), "ranked12")
        for bad in [dict(alternate, ranks=8), dict(alternate, binary_sha256="c"),
                    dict(alternate, resumed_from="test"), dict(alternate, profile="ranked24")]:
            with self.assertRaises(ValueError):
                choose_profile([fixed, bad], "ranked12")
        for digits in (3000, 5000, 10000):
            self.assertEqual(len(str(CASES[f"p{digits}"])), digits)

    def test_gp_retry_keeps_cm_timing(self):
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as work:
            dest = Path(work) / "trial"
            with patch("bench.validate", side_effect=ValueError("GP interrupted")):
                with self.assertRaisesRegex(ValueError, "GP interrupted"):
                    full_run(dest, "m127", "control", 1)
            saved = json.loads((dest / "cm-complete.json").read_text())
            self.assertFalse((dest / "result.json").exists())
            proof = dest / "proof"
            original = proof.read_bytes()
            proof.write_bytes(original + b" ")
            with self.assertRaisesRegex(ValueError, "changed"):
                finish_gp(dest)
            proof.write_bytes(original)
            finish_gp(dest)
            result = json.loads((dest / "result.json").read_text())
            self.assertTrue(result["verified"])
            self.assertEqual(result["wall_s"], saved["wall_s"])
            with self.assertRaises(FileExistsError):
                finish_gp(dest)

    def test_terminal_prime_and_strict_bound(self):
        # y² = x³ + 2x + 7 over F101 has 106 points. (4,33) has
        # order 53, (2,25) order 106. Composite q must be rejected.
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "toy"
            for entry, valid in (("[[101,-4,2,2,[4,33]]]", True),
                                 ("[[101,-4,2,2,[2,25]]]", True),
                                 ("[[101,-4,1,2,[2,25]]]", False),
                                 ("[[101,0,51,1,[0,0]]]", False),
                                 ("[[101,-4,0,2,[4,33]]]", False),
                                 ("[]", False), ("[1]", False)):
                path.write_text(entry + "\n")
                proc = subprocess.run([BASE.with_name("ecpp-check"), "-f", path],
                                      text=True, capture_output=True, env=CLEAN, timeout=15)
                self.assertEqual(proc.returncode, 0 if valid else 1, entry)
                if not valid:
                    self.assertIn("also invalid", proc.stdout)

    def test_ranking_and_parallel_check(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work)
            for mode in (None, "0", "24"):
                env = dict(CLEAN, CM_ECPP_VERIFY_THREADS="2")
                if mode is not None:
                    env["CM_ECPP_ROOT_PENALTY"] = mode
                dest = path / str(mode)
                proc = subprocess.run([BASE, "-v", "-c", "-n", str(CASES["m521"]), "-f", dest],
                                      text=True, capture_output=True, env=env, timeout=60, check=True)
                self.assertIn("ECPP verification threads: 2", proc.stderr)
                self.assertIn("ECPP check (true)", proc.stdout)
                self.assertGreater(validate(dest, CASES["m521"], CLEAN, 2), 0)
            self.assertEqual((path / "None").read_bytes(), (path / "0").read_bytes())
            for key, values in (("CM_ECPP_ROOT_PENALTY", ("-1", "65", "24x", "")),
                                ("CM_ECPP_VERIFY_THREADS", ("0", "17", "2x", ""))):
                for bad in values:
                    p = subprocess.run([BASE, "-n", str(CASES["m127"]), "-c"],
                                       cwd=work, text=True, capture_output=True,
                                       env={**CLEAN, key: bad}, timeout=15)
                    self.assertNotEqual(p.returncode, 0)
                    self.assertIn(key, p.stderr)

    def test_checkpoints_in_completion_order(self):
        cert = [[11, 2, 2, 1, [4, 5]], [5, 1, 1, 2, [0, 3]]]
        cpu = {"cm": 1.0, "roots": 2.0, "points": 3.0}
        stats = "0 0 0 0 0 0 1 0 2 0 3 0 0 0 0 0 0 0 0 0\n\n"
        last = "1\n5\n1\n1\n2\n0\n3\n" + stats
        first = "0\n11\n2\n2\n1\n4\n5\n" + stats
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "proof.cert2"
            path.write_text(last + first)
            self.assertEqual(check_phase2(cert, path, cpu), {1: 2.0, 0: 0.0})
            with self.assertRaises(ValueError):
                check_phase2(cert, path, dict(cpu, roots=0.0))
            for bad in (last, first + first, last + first.replace("11", "13")):
                path.write_text(bad)
                with self.assertRaises(ValueError):
                    check_phase2(cert, path, cpu)

    def test_size_bands(self):
        def link(digits, count, prp, elapsed):
            stats = [0] * 20
            stats[3], stats[11], stats[19] = count, prp, elapsed
            return (("9" * digits) + "\n-3\n1\n1\n" + " ".join(map(str, stats))).encode()

        trial = dict(run="test", replay_sha256="", steps=3, prp_count=10, prp_s=4.5,
                     phase1_s=7.0, roots_cpu_s=2.0)
        rows = [link(1001, 6, 2.5, 4), link(1000, 9, 4, 6), link(999, 10, 4.5, 7)]
        roots = {2: 0.25, 1: 0.5, 0: 1.25}
        self.assertEqual(size_bands(trial, rows, roots), [
            dict(run="test", min_digits=1001, max_digits=2000, steps=1,
                 prp_count=6, prp_s=2.5, phase1_s=4.0, roots_cpu_s=1.25),
            dict(run="test", min_digits=1, max_digits=1000, steps=2,
                 prp_count=4, prp_s=2.0, phase1_s=3.0, roots_cpu_s=0.75)])
        for invalid in (dict(trial, resumed_from="old"), dict(trial, replay_sha256="hash"),
                        dict(trial, prp_count=9), dict(trial, roots_cpu_s=3)):
            with self.assertRaises(ValueError):
                size_bands(invalid, rows, roots)
        with self.assertRaises(ValueError):
            size_bands(trial, [rows[1], rows[0], rows[2]], roots)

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
