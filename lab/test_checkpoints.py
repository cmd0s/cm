"""Standalone checkpoint tests. Run with python3 -B lab/test_checkpoints.py."""
from decimal import Decimal
from pathlib import Path
import tempfile
import unittest

if __package__:
    from .checkpoints import restore
else:
    from checkpoints import restore


# Phase 1 example from doc/cm.texi. The synthetic phase 2 points merely
# exercise parsing and binding. A successful restore is not a proof check.
CHAIN = [
    (10**31 + 33, -4, 10000000000000005882759018432068, 826200196239071096737717),
    (826200196239071096737717, -3, 826200196238403498810652, 901965279736248361147),
    (901965279736248361147, -3, 901965279681846971868, 7636116990373),
]
N = CHAIN[0][0]
STATS = b"1 2 3 4 " + b" ".join([b"0.000000"] * 16)


def record(*fields):
    return b"".join(str(x).encode() + b"\n" for x in fields) + STATS + b"\n\n"


def point(i):
    p, _, order, q = CHAIN[i]
    return record(i, p, p + 1 - order, order // q, 0, 0, 1)


FIRST = b"".join(record(*row) for row in CHAIN)
SECOND = point(2) + point(0)


class CheckpointTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.src, self.dst = (Path(tmp.name) / x for x in ("source", "new"))
        self.src.mkdir()
        self.one = self.src / "proof.cert1"
        self.two = self.src / "proof.cert2"

    def test_empty_and_torn_first_record(self):
        self.assertEqual(restore(self.src, self.dst, N), {})
        self.one.write_bytes(record(*CHAIN[0])[:-1])
        self.assertEqual(restore(self.src, self.dst, N), {})
        self.assertFalse((self.dst / self.one.name).exists())

    def test_resume_descent(self):
        prefix = record(*CHAIN[0])
        self.one.write_bytes(prefix + record(*CHAIN[1])[:-5])
        self.assertEqual(restore(self.src, self.dst, N), {self.one.name: prefix})
        self.assertEqual((self.dst / self.one.name).read_bytes(), prefix)
        self.assertEqual(self.one.read_bytes(), prefix + record(*CHAIN[1])[:-5])

    def test_resume_unordered_sparse_steps(self):
        self.one.write_bytes(FIRST)
        self.two.write_bytes(SECOND + point(1)[:-1])
        original = self.two.read_bytes()
        expected = {self.one.name: FIRST, self.two.name: SECOND}
        self.assertEqual(restore(self.src, self.dst, N), expected)
        self.assertEqual({p.name: p.read_bytes() for p in self.dst.iterdir()}, expected)
        self.assertEqual(self.two.read_bytes(), original)
        with self.assertRaises(FileExistsError):
            restore(self.src, self.dst, N)
        with self.assertRaises(ValueError):
            restore(self.src, self.src, N)

    def test_reject_malformed_complete_links(self):
        for data in (FIRST[1:], FIRST + FIRST, FIRST.replace(b"-4\n", b"-3\n", 1),
                     FIRST.replace(b"1 2 3 4", b"1 2 3", 1),
                     FIRST.replace(b"0.000000", b"nan", 1),
                     FIRST.replace(b"0.000000", b"1.0x", 1),
                     FIRST.replace(b"826200196239071096737717", b"1", 1)):
            self.one.write_bytes(data)
            with self.assertRaises(ValueError):
                restore(self.src, self.dst, N)
        self.assertFalse(self.dst.exists())

    def test_reject_invalid_phase_two_before_copying(self):
        self.two.write_bytes(SECOND)
        with self.assertRaises(ValueError):
            restore(self.src, self.dst, N)
        self.one.write_bytes(FIRST)
        for data in (SECOND + point(0), b"-1" + SECOND[1:], b"02" + SECOND[1:],
                     b"3" + SECOND[1:], b"1" + SECOND[1:],
                     SECOND.replace(b"\n0\n0\n1\n", b"\n0\n0\n0\n", 1)):
            self.two.write_bytes(data)
            with self.assertRaises(ValueError):
                restore(self.src, self.dst, N)
        self.assertFalse(self.dst.exists())

    def test_non_decreasing_mpi_link(self):
        p = (1 + 11 * (2**34 + 1)**2) // 4
        data = record(p, -11, p + 2, p + 2)
        self.one.write_bytes(data)
        self.assertEqual(restore(self.src, self.dst, p), {self.one.name: data})

    def test_self_loop_at_start_or_after_one_link(self):
        # Traces 1 and 3 give the same positive square (4p - 1) / 11.
        p = (1 + 11 * (2**34 + 1)**2) // 4
        loop = record(p, -11, p, p)
        for i, (start, data) in enumerate(((p, loop), (p + 2, record(p + 2, -11, p, p) + loop))):
            with self.subTest(index=i):
                self.one.write_bytes(data)
                with self.assertRaisesRegex(ValueError, f"cycle at link {i}: q first seen at index {i}, "
                                                        f"last acyclic prefix length {i}"):
                    restore(self.src, self.dst, start)
                self.assertEqual(self.one.read_bytes(), data)
                self.assertFalse(self.dst.exists())

    def test_cycle_closes_at_last_q(self):
        # Structural CM fixture. For the three links below, 4p - t²
        # equals 3, 3(m-1)² and 3(m-1)² respectively.
        m = 2**34
        start, p, q = m*m - 3*m + 3, m*m - m + 1, m*m + 3
        self.assertEqual(start.bit_length(), p.bit_length())
        self.assertEqual(p.bit_length() + 1, q.bit_length())
        enter = record(start, -3, p, p)
        forward = record(p, -3, q, q)
        back = record(q, -3, p, p)
        cases = ((0, p, forward + back), (1, start, enter + forward + back),
                 (1, start, enter + forward + back + forward))
        for i, target, data in cases:
            with self.subTest(index=i):
                self.one.write_bytes(data)
                with self.assertRaisesRegex(ValueError, f"cycle at link {i+1}: q first seen at index {i}, "
                                                        f"last acyclic prefix length {i+1}"):
                    restore(self.src, self.dst, target)
                self.assertEqual(self.one.read_bytes(), data)
                self.assertFalse(self.dst.exists())

        # A torn final record is never part of the restored prefix. Both
        # preceding links are resumable despite the increase in bit length.
        self.one.write_bytes(enter + forward + back[:-1])
        self.assertEqual(restore(self.src, self.dst, start), {self.one.name: enter + forward})

    def test_ten_thousand_digits(self):
        # Structural fixture with t = -1. Avoid changing Python's process-wide
        # maximum decimal conversion length even while constructing the input.
        p = (1 + 11 * (2*10**4999 + 1)**2) // 4
        n, q = str(Decimal(p)), str(Decimal(p + 2))
        self.assertEqual(len(n), 10000)
        first = record(n, -11, q, q)
        second = record(0, n, -1, 1, 1, 0, 0)
        self.one.write_bytes(first)
        self.two.write_bytes(second)
        self.assertEqual(restore(self.src, self.dst, p),
                         {self.one.name: first, self.two.name: second})


if __name__ == "__main__":
    unittest.main()
