"""Tests for src/cstats_io.py: locked appends to coverage.stats and tolerant reads."""
import errno
import multiprocessing
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

SRC = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))
import cstats_io  # noqa: E402

STATS = tuple(float(i) for i in range(15))


def _line(bam, stats=STATS):
    return bam + '\t' + '\t'.join(map(str, stats)) + '\n'


def _append_many(path, writer, n):
    for i in range(n):
        cstats_io.append_line(path, _line("/data/w{}_{}.bam".format(writer, i)))


HOLD_LOCK = """
import fcntl, sys, time
f = open(sys.argv[1], 'a')
fcntl.lockf(f, fcntl.LOCK_EX)
print('locked', flush=True)
time.sleep(float(sys.argv[2]))
"""


class CstatsIOTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = os.path.join(tmp.name, "coverage.stats")
        open(self.path, 'w').close()
        cstats_io._lock_warning_given = False

    def _hold_lock(self, seconds):
        proc = subprocess.Popen([sys.executable, "-c", HOLD_LOCK, self.path, str(seconds)],
                                stdout=subprocess.PIPE, universal_newlines=True)
        self.addCleanup(proc.wait)
        self.assertEqual(proc.stdout.readline().strip(), "locked")
        return proc

    def test_append_then_read(self):
        cstats_io.append_line(self.path, _line("/data/a.bam"))
        cstats_io.append_line(self.path, _line("/data/b.bam", STATS[:14] + (99.0,)))

        self.assertEqual(cstats_io.read_entries(self.path),
                         [("/data/a.bam", STATS), ("/data/b.bam", STATS[:14] + (99.0,))])

    def test_damaged_lines_are_skipped_and_order_is_kept(self):
        with open(self.path, 'w') as f:
            f.write(_line("/data/a.bam"))
            f.write("\n")
            f.write("/data/b.bam\t1.0\t2.0/data/c.bam\t3.0\n")     # two writers merged
            f.write("/data/old.bam\t1.0\t2.0\n")                   # older, shorter format: callers decide
            f.write(_line("/data/a.bam", STATS[:14] + (7.0,)))
            f.write("/data/d.bam\t1.0\t2.")                        # still being written

        with self.assertLogs(level="DEBUG") as logs:
            entries = cstats_io.read_entries(self.path)

        self.assertEqual(entries, [("/data/a.bam", STATS),
                                   ("/data/old.bam", (1.0, 2.0)),
                                   ("/data/a.bam", STATS[:14] + (7.0,))])
        self.assertTrue(any("damaged line 3" in m for m in logs.output))
        self.assertTrue(any("incomplete line 6" in m for m in logs.output))

    def test_append_after_a_broken_last_line_starts_a_new_line(self):
        with open(self.path, 'w') as f:
            f.write(_line("/data/a.bam"))
            f.write("/data/b.bam\t1.0\t2.")

        cstats_io.append_line(self.path, _line("/data/c.bam"))

        self.assertEqual(cstats_io.read_entries(self.path),
                         [("/data/a.bam", STATS), ("/data/b.bam", (1.0, 2.0)), ("/data/c.bam", STATS)])

    def test_concurrent_appends_from_many_processes_stay_intact(self):
        writers, per_writer = 8, 200
        procs = [multiprocessing.Process(target=_append_many, args=(self.path, w, per_writer))
                 for w in range(writers)]
        for p in procs:
            p.start()
        for p in procs:
            p.join()

        entries = cstats_io.read_entries(self.path)
        self.assertEqual(len(entries), writers * per_writer)
        self.assertEqual(len(set(e[0] for e in entries)), writers * per_writer)
        self.assertTrue(all(e[1] == STATS for e in entries))

    def test_append_waits_for_another_process_lock(self):
        self._hold_lock(1.0)
        start = time.time()
        cstats_io.append_line(self.path, _line("/data/a.bam"))

        self.assertGreaterEqual(time.time() - start, 0.5)
        self.assertEqual(len(cstats_io.read_entries(self.path)), 1)

    def test_lock_held_too_long_warns_and_appends_anyway(self):
        self._hold_lock(5.0)
        with patch.object(cstats_io, "LOCK_TIMEOUT", 0.3), self.assertLogs(level="WARNING") as logs:
            start = time.time()
            cstats_io.append_line(self.path, _line("/data/a.bam"))

        self.assertLess(time.time() - start, 3.0)
        self.assertIn("stayed locked", logs.output[0])
        with open(self.path) as f:
            self.assertEqual(f.read(), _line("/data/a.bam"))

    def test_filesystem_without_locks_warns_once_and_works(self):
        def no_locks(f, op):
            raise OSError(errno.ENOLCK, "No locks available")

        with patch.object(cstats_io.fcntl, "lockf", side_effect=no_locks), \
                self.assertLogs(level="WARNING") as logs:
            cstats_io.append_line(self.path, _line("/data/a.bam"))
            cstats_io.append_line(self.path, _line("/data/b.bam"))
            entries = cstats_io.read_entries(self.path)

        self.assertEqual(len(entries), 2)
        self.assertEqual(len(logs.output), 1)
        self.assertIn("No locks available", logs.output[0])

    def test_no_fcntl_module(self):
        with patch.object(cstats_io, "fcntl", None):
            cstats_io.append_line(self.path, _line("/data/a.bam"))
            self.assertEqual(cstats_io.read_entries(self.path), [("/data/a.bam", STATS)])


if __name__ == "__main__":
    unittest.main()
