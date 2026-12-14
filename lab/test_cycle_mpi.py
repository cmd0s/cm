"""Exercise CM's actual cycle filter on small primes using only localhost."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

from bench import BUILD, LAB, local_env, validate
from report import check_primo


# At D = -3, 4*P = 5^2 + 3*v^2 and 4*Q = 7^2 + 3*v^2.
# Traces -5 and 7 therefore give the two prime orders Q and P.
P = 221360955298564277767
Q = P + 6
# 4*S = 1 + 3*17179869253^2 makes S itself a possible order.
S = 221360930662631083507


def link(p, q):
    return (f"{p}\n-3\n{q}\n{q}\n" + " ".join(["0"] * 20) + "\n\n").encode()


def invoke(folder, n, *options, mpi=True, **extra):
    cmd = ["mpirun", "--host", "localhost:4", "--bind-to", "none",
           "--mca", "pml", "ob1", "--mca", "btl", "self,sm", "-np", "4"] if mpi else []
    binary = LAB / BUILD / "install/bin" / ("ecpp-mpi" if mpi else "ecpp")
    return subprocess.run([*cmd, binary, "-n", str(n), "-f", "proof", *options],
                          cwd=folder, env=dict(local_env(), CM_ECPP_MPI_B_BITS="20", **extra),
                          capture_output=True, text=True, timeout=60)


class CycleTests(unittest.TestCase):
    def test_skip_cycle_and_finish_proof(self):
        # A fresh self-loop, then a checkpoint whose next q could go back
        # to a *smaller* ancestor. Keep the legitimate increasing first link.
        for n, prefix, index in ((S, b"", 0), (P, link(P, Q), 1)):
            for mode in ({}, {"CM_ECPP_MPI_DYNAMIC": "1", "CM_ECPP_ROOT_PENALTY": "12"}):
                with self.subTest(n=n, mode=mode), tempfile.TemporaryDirectory() as work:
                    folder = Path(work)
                    path = folder / "proof.cert1"
                    if prefix:
                        path.write_bytes(prefix)
                    proc = invoke(folder, n, "-g", "-c", **mode)
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    self.assertIn(f"Skipping cycle at link {index} to index 0 (D=-3)", proc.stdout)
                    self.assertIn("ECPP check (true)", proc.stdout)
                    data = path.read_bytes()
                    self.assertTrue(data.startswith(prefix))
                    rows = [r.splitlines() for r in data.strip().split(b"\n\n")]
                    values = [n] + [int(row[3]) for row in rows]
                    self.assertEqual(values[:-1], [int(row[0]) for row in rows])
                    self.assertEqual(len(values), len(set(values)))
                    proof = folder / "proof"
                    self.assertEqual(validate(proof, n, local_env()), len(rows))
                    check_primo(json.loads(proof.read_bytes()), folder / "proof.primo")

    def test_reject_bad_prefix_without_writes(self):
        for mpi in (False, True):
            for option in ("-1", "-2"):
                with self.subTest(mpi=mpi, option=option), tempfile.TemporaryDirectory() as work:
                    folder = Path(work)
                    saved = {"proof.cert1": link(P, Q) + link(Q, P),
                             "proof.cert2": b"", "proof": b"previous", "proof.primo": b"previous"}
                    for name, data in saved.items():
                        (folder / name).write_bytes(data)
                    proc = invoke(folder, P, option, mpi=mpi)
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn("Phase 1 cycle at link 1: q first seen at index 0", proc.stderr)
                    self.assertEqual({p.name: p.read_bytes() for p in folder.iterdir()}, saved)

    def test_disconnected_prefix(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "proof.cert1"
            data = link(P, Q) + link(P, Q)
            path.write_bytes(data)
            proc = invoke(work, P, "-1", mpi=False)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("Disconnected phase 1 checkpoint at link 1", proc.stderr)
            self.assertEqual(path.read_bytes(), data)

    def test_return_to_older_ancestor(self):
        # A structural checkpoint only. The last candidate P lies above
        # the running minimum r and below the current value Q.
        r = 221360955272794472457
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "proof.cert1"
            data = link(P, r) + link(r, Q) + link(Q, P)
            path.write_bytes(data)
            proc = invoke(work, P, "-1", mpi=False)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("Phase 1 cycle at link 2: q first seen at index 0", proc.stderr)
            self.assertEqual(path.read_bytes(), data)

    def test_phase_two_requires_existing_rows(self):
        for empty in (False, True):
            with self.subTest(empty=empty), tempfile.TemporaryDirectory() as work:
                path = Path(work) / "proof.cert1"
                if empty:
                    path.touch()
                proc = invoke(work, P, "-2", mpi=False)
                self.assertNotEqual(proc.returncode, 0)
                self.assertEqual(list(Path(work).iterdir()), [path] if empty else [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
