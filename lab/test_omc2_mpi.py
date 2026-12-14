"""CM_BENCH_BUILD=omc2 python3 -B lab/test_omc2_mpi.py (four local MPI ranks)."""
import json
from pathlib import Path
import re
import subprocess
import tempfile
import unittest

from bench import BUILD, CASES, LAB, local_env, timing, validate
from report import check_phase2, check_primo


def invoke(folder, case, *flags, **options):
    env = local_env()
    env["CM_ECPP_MPI_B_BITS"] = "20"
    env.update(options)
    binary = LAB / BUILD / "install/bin/ecpp-mpi"
    cmd = ["mpirun", "--host", "localhost:4", "--bind-to", "none",
           "--mca", "pml", "ob1", "--mca", "btl", "self,sm", "-np", "4",
           binary, "-n", str(CASES[case]), "-f", "proof", *flags]
    return subprocess.run(cmd, cwd=folder, env=env, text=True, capture_output=True, timeout=90)


class Omc2Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if BUILD != "omc2":
            raise RuntimeError("Run with CM_BENCH_BUILD=omc2")

    def complete(self, folder, case, flag, **options):
        proc = invoke(folder, case, flag, "-c", **options)
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout[-1000:])
        self.assertIn("Time for ECPP check (true)", proc.stdout)
        self.assertIn("3 workers are local.", proc.stdout)
        proof = folder / "proof"
        depth = validate(proof, CASES[case], local_env())
        cert = json.loads(proof.read_bytes())
        check_primo(cert, folder / "proof.primo")
        second = folder / "proof.cert2"
        _, _, cpu, _ = timing(second, ("total", "cm", "roots", "points"))
        check_phase2(cert, second, cpu)

        # Compare mathematical records only. Runtime counters are independent.
        data = (folder / "proof.cert1").read_bytes()
        self.assertTrue(data.endswith(b"\n\n"))
        chain = [tuple(map(int, row.splitlines()[:4])) for row in data[:-2].split(b"\n\n")]
        self.assertEqual(len(chain), depth)
        seen = {CASES[case]}
        for i, (p, _, order, q) in enumerate(chain):
            self.assertNotIn(q, seen)
            seen.add(q)
            self.assertEqual(order % q, 0)
            self.assertEqual(cert[i][:3], [p, p + 1 - order, order // q])
            if i + 1 < depth:
                self.assertEqual(q, chain[i+1][0])
        self.assertLessEqual(chain[-1][3].bit_length(), 64)
        return proc.stdout, chain

    def test_adaptive_boundary_and_resume(self):
        settings = dict(CM_ECPP_MPI_ADAPTIVE="1", CM_ECPP_MPI_B_BITS="26",
                        CM_ECPP_MPI_DEFER_BITS="0", CM_ECPP_DEGREE_TIES="0")
        with tempfile.TemporaryDirectory() as work:
            src, dst = Path(work) / "complete", Path(work) / "resumed"
            src.mkdir()
            dst.mkdir()
            log, chain = self.complete(src, "m2203", "-v", **settings)
            # Each worker has its own communicator. ceil(log2(L^2/4))
            # starts at 21 and reaches the floor of 20 at L <= 2048.
            step = next(i for i, row in enumerate(chain) if row[0].bit_length() <= 2048)
            self.assertGreater(step, 0)
            self.assertIn(f"Time for primorial of B={1 << 21}:", log)
            self.assertEqual(re.findall(r"Adaptive MPI B=(\d+) at step (\d+)", log),
                             [(str(1 << 20), str(step))])
            # The next p is already in the smaller band at the restart.
            rows = (src / "proof.cert1").read_bytes().split(b"\n\n")
            prefix = b"\n\n".join(rows[:step]) + b"\n\n"
            checkpoint = dst / "proof.cert1"
            checkpoint.write_bytes(prefix)
            resumed, actual = self.complete(dst, "m2203", "-v", **settings)
            self.assertIn(f"Time for primorial of B={1 << 20}:", resumed)
            self.assertNotIn("Adaptive MPI B=", resumed)
            self.assertTrue(checkpoint.read_bytes().startswith(prefix))
            self.assertEqual(actual, chain)

    def test_deferred_pool_and_degree_ties(self):
        with tempfile.TemporaryDirectory() as work:
            log, _ = self.complete(Path(work), "m1279", "-g", CM_ECPP_MPI_ADAPTIVE="0",
                                   CM_ECPP_MPI_DEFER_BITS="64", CM_ECPP_DEGREE_TIES="1")
            self.assertIn("Deferred pool:", log)
            self.assertIn("  Round 2\n", log)
            self.assertNotIn("Adaptive MPI B=", log)

    def test_one_step_is_not_a_proof(self):
        opts = dict(CM_ECPP_MPI_ONE_STEP="1")
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "proof.cert1"
            for args in [("-c",), ("-2",), ("-1", "-c")]:
                result = invoke(work, "m521", *args, **opts)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("requires -1 -f without -c", result.stderr)
                self.assertFalse(path.exists())
            prefix = b""
            for i in (1, 2):
                result = invoke(work, "m521", "-1", "-g", **opts)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("MPI sample complete", result.stdout)
                self.assertIn("PRP batch: count=", result.stdout)
                self.assertNotIn("Time for first ECPP step", result.stdout)
                data = path.read_bytes()
                self.assertTrue(data.startswith(prefix))
                self.assertEqual(data.count(b"\n\n"), i)
                self.assertEqual(list(Path(work).iterdir()), [path])
                prefix = data
            self.complete(Path(work), "m521", "-v")
            full = path.read_bytes()
            self.assertTrue(full.startswith(prefix))
            result = invoke(work, "m521", "-1", **opts)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("No phase 1 link left", result.stderr)
            self.assertEqual(path.read_bytes(), full)

    def test_invalid_options(self):
        for key, maximum in (("CM_ECPP_MPI_ADAPTIVE", 1), ("CM_ECPP_DEGREE_TIES", 1),
                             ("CM_ECPP_MPI_DEFER_BITS", 64)):
            for value in ("-1", str(maximum + 1), "1x"):
                with self.subTest(key=key, value=value), tempfile.TemporaryDirectory() as work:
                    proc = invoke(work, "m127", "-1", **{key: value})
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn(f"{key} must be 0..{maximum}", proc.stderr)


if __name__ == "__main__":
    unittest.main(verbosity=2)
