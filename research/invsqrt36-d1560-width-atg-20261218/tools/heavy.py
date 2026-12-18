# Global "at most 2 heavy jobs at a time" gate for the InvSqrt candidate work (this PC has ~2.7 GB free RAM,
# and a nearly full C: whose pagefile grows under pressure).  Wrap EVERY job that takes >5 s CPU or >300 MB RAM:
#     import sys; sys.path.insert(0, r'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand')
#     from heavy import heavy
#     with heavy('my-tag'):
#         ... run the numpy replay / the official-equivalent driver ...
# A slot is a lock file; a heartbeat keeps it fresh, a crashed holder's lock goes stale after 180 s.
import os, time, threading, contextlib

LOCKDIR = 'C:/Users/81808/AppData/Local/Temp/claude/s/805771997180/scratchpad/inv_cand/locks'
MAXSLOTS = 2
STALE = 180


@contextlib.contextmanager
def heavy(tag='', poll=5, verbose=True):
    os.makedirs(LOCKDIR, exist_ok=True)
    slot = None
    waited = 0
    while slot is None:
        for i in range(MAXSLOTS):
            p = os.path.join(LOCKDIR, 'slot%d.lock' % i)
            try:
                if os.path.exists(p) and time.time() - os.path.getmtime(p) > STALE:
                    os.remove(p)
                fd = os.open(p, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                os.write(fd, ('%d %s %d' % (os.getpid(), tag, time.time())).encode())
                os.close(fd)
                slot = p
                break
            except (FileExistsError, PermissionError, OSError):
                continue
        if slot is None:
            if verbose and waited % 60 == 0:
                print('[heavy] waiting for a free slot (%s) ...' % tag, flush=True)
            time.sleep(poll)
            waited += poll
    stop = threading.Event()

    def beat():
        while not stop.wait(30):
            try:
                os.utime(slot, None)
            except OSError:
                pass

    threading.Thread(target=beat, daemon=True).start()
    try:
        yield
    finally:
        stop.set()
        try:
            os.remove(slot)
        except OSError:
            pass
