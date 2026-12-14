"""Exercise the local snapshot protocol without launching CM, MPI or GP."""
from contextlib import contextmanager
from pathlib import Path
import tempfile
import time
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from overlap import collect, pipeline, snapshot, stage
from test_checkpoints import CHAIN, FIRST, N, SECOND, point, record


class OverlapTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "down").mkdir()
        self.source = self.root / "down/proof.cert1"
        self.first = self.root / "proof.cert1"
        self.second = self.root / "proof.cert2"

    def test_partial_tail_only_while_writing(self):
        self.assertEqual(snapshot(self.source, b"", False), b"")
        prefix = record(*CHAIN[0])
        self.source.write_bytes(prefix + record(*CHAIN[1])[:-1])
        self.assertEqual(snapshot(self.source, b"", False), prefix)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            snapshot(self.source, prefix, True)
        self.source.write_bytes(FIRST.replace(b"1 2 3 4", b"2 2 3 4", 1))
        with self.assertRaisesRegex(ValueError, "prefix changed"):
            snapshot(self.source, prefix, False)
        self.source.write_bytes(b"")
        with self.assertRaisesRegex(ValueError, "prefix changed"):
            snapshot(self.source, prefix, False)

    def test_incomplete_or_corrupt_final_input(self):
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            stage(self.root, FIRST[:-1], b"", N, True)
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            stage(self.root, FIRST, SECOND[:-1], N, True)
        with self.assertRaisesRegex(ValueError, "terminal"):
            stage(self.root, record(*CHAIN[0]), b"", N, True)
        with self.assertRaises(ValueError):
            stage(self.root, FIRST.replace(b"-4\n", b"-3\n", 1), b"", N, True)
        self.assertFalse(self.first.exists())

    def test_collect_requires_complete_bound_prefixes(self):
        stage(self.root, FIRST, SECOND, N, True)
        with self.assertRaises(FileExistsError):
            stage(self.root, FIRST, SECOND, N, True)
        for bad in (SECOND, SECOND + point(1)[:-1], SECOND + point(2),
                    point(0) + point(2) + point(1)):
            self.second.write_bytes(bad)
            with self.assertRaises(ValueError):
                collect(self.root, FIRST, SECOND, N)
        self.second.write_bytes(SECOND + point(1))
        self.assertEqual(collect(self.root, FIRST, SECOND, N), SECOND + point(1))
        self.first.write_bytes(FIRST + FIRST)
        with self.assertRaises(ValueError):
            collect(self.root, FIRST, SECOND, N)

    def test_two_snapshots_before_final(self):
        # A fake producer appends one complete link per invocation. The
        # intermediate consumer sees only its private stable input copy.
        producer = SimpleNamespace(returncode=None)
        producer.poll = lambda: producer.returncode
        args = SimpleNamespace(batch=1, sequential=False, up_ranks=1)
        self.source.write_bytes(record(*CHAIN[0]) + record(*CHAIN[1])[:9])

        @contextmanager
        def fake_launch(folder, log, binary, ranks, env, n, *options):
            self.assertEqual(options, ("-2", "-t"))
            first = (folder / "proof.cert1").read_bytes()
            second = folder / "proof.cert2"
            if first == record(*CHAIN[0]):
                self.assertFalse(second.exists())
                self.source.write_bytes(first + record(*CHAIN[1]))
                second.write_bytes(point(0))
            else:
                self.assertEqual(first, record(*CHAIN[0]) + record(*CHAIN[1]))
                self.assertEqual(second.read_bytes(), point(0))
                self.source.write_bytes(FIRST)
                second.write_bytes(point(0) + point(1))
                producer.returncode = 0
            yield SimpleNamespace(poll=lambda: 0)

        with patch("overlap.launch", fake_launch):
            first, second, batches, _ = pipeline(
                self.root, producer, time.monotonic(), args, None, {}, N)
        self.assertEqual([b["steps"] for b in batches], [1, 2])
        self.assertEqual(second, point(0) + point(1))
        self.assertEqual(snapshot(self.source, first, True), FIRST)
        self.assertFalse(list(self.root.glob("unchecked-*")))

    def test_sequential_waits_for_phase_one(self):
        producer = SimpleNamespace(returncode=None)
        producer.poll = lambda: producer.returncode

        def finish():
            self.source.write_bytes(FIRST)
            producer.returncode = 0

        producer.wait = finish
        args = SimpleNamespace(batch=1, sequential=True, up_ranks=1)
        with patch("overlap.launch") as launch:
            first, second, batches, _ = pipeline(
                self.root, producer, time.monotonic(), args, None, {}, N)
        launch.assert_not_called()
        self.assertEqual((first, second, batches), (b"", b"", []))
        self.assertEqual(snapshot(self.source, first, True), FIRST)


if __name__ == "__main__":
    unittest.main()
