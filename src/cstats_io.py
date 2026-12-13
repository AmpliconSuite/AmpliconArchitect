"""
Read and append $AA_DATA_REPO/coverage.stats, which concurrent AA runs share, possibly from several machines.

Appends hold an exclusive POSIX lock (fcntl.lockf; NFSv4 enforces it across clients) and reach the disk before
the lock is released. Reads hold a shared lock and skip damaged lines, so a line broken by an unlocked writer
cannot stop a run. If a lock cannot be taken (no lock support, or still busy after LOCK_TIMEOUT seconds), AA warns
once and reads or appends without it, as before.
"""
import errno
import logging
import os
import time

try:
    import fcntl
except ImportError:  # not available on Windows
    fcntl = None

LOCK_TIMEOUT = 30  # seconds to wait for another run's lock before going ahead without one
_lock_warning_given = False


def _lock(f, exclusive):
    """Lock the whole of open file f, retrying until LOCK_TIMEOUT. Returns True if f is now locked."""
    global _lock_warning_given
    if fcntl is None:
        return False

    op = (fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH) | fcntl.LOCK_NB
    deadline = time.time() + LOCK_TIMEOUT
    while True:
        try:
            fcntl.lockf(f, op)
            return True
        except (IOError, OSError) as e:
            busy = e.errno in (errno.EACCES, errno.EAGAIN)
            if busy and time.time() < deadline:
                time.sleep(0.1)
                continue
            if not _lock_warning_given:
                _lock_warning_given = True
                reason = "it stayed locked for " + str(LOCK_TIMEOUT) + " seconds" if busy else str(e)
                logging.warning("Could not lock " + str(f.name) + " (" + reason + "). Continuing without a lock.")
            return False


def _unlock(f):
    try:
        fcntl.lockf(f, fcntl.LOCK_UN)
    except (IOError, OSError):
        pass


def append_line(path, line):
    """
    Append one complete line to the coverage stats file under an exclusive lock. If the file does not end with a
    newline (a writer stopped mid-line), the line starts on a new line, so it is not merged with the broken one.
    """
    with open(path, 'ab+') as f:
        locked = _lock(f, exclusive=True)
        try:
            data = line.encode('utf-8')
            f.seek(0, os.SEEK_END)
            if f.tell() > 0:
                f.seek(-1, os.SEEK_END)
                if f.read(1) != b'\n':
                    data = b'\n' + data
            f.write(data)
            f.flush()
            try:
                os.fsync(f.fileno())
            except OSError:
                pass
        finally:
            if locked:
                _unlock(f)


def read_entries(path):
    """
    Return (bam_path, stats) for each intact line of the coverage stats file, in file order. stats is a tuple of
    floats. Skips blank lines, a last line without its newline (still being written), and lines whose values are
    not all numbers (two lines merged by concurrent writers).
    """
    with open(path) as f:
        locked = _lock(f, exclusive=False)
        try:
            lines = f.readlines()
        finally:
            if locked:
                _unlock(f)

    entries = []
    for n, l in enumerate(lines, 1):
        ll = l.strip().split()
        if not ll:
            continue
        if not l.endswith('\n'):
            logging.debug("Skipping incomplete line " + str(n) + " of " + path)
            continue
        try:
            stats = tuple(map(float, ll[1:]))
        except ValueError:
            logging.debug("Skipping damaged line " + str(n) + " of " + path)
            continue
        entries.append((ll[0], stats))

    return entries
