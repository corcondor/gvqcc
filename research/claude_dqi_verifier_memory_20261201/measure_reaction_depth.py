"""Peak memory of circuit.reaction_depth(), the last step of the official DQI verify().

usage (in an environment with the competition's kickmix on sys.path, Linux):
    python measure_reaction_depth.py KICKMIX_DIR CIRCUIT.kmb [CIRCUIT.kmb ...]
Each circuit runs in its own child process, so an out-of-memory kill of one does not stop the next.
"""
import subprocess
import sys
import time

CHILD = r'''
import sys, time
sys.path.insert(0, sys.argv[1])
import kickmix
def st():
    d = dict(l.split(':', 1) for l in open('/proc/self/status').read().splitlines() if ':' in l)
    return 'rss %.2f GiB, peak %.2f GiB' % (int(d['VmRSS'].split()[0]) / 1048576, int(d['VmHWM'].split()[0]) / 1048576)
t = time.time(); c = kickmix.Circuit.from_file(sys.argv[2], format='kmb')
print('  load', len(c), 'ops;', st(), '%.0fs' % (time.time() - t), flush=True)
t = time.time(); c.operation_statistics(); print('  operation_statistics;', st(), '%.0fs' % (time.time() - t), flush=True)
t = time.time(); d = c.reaction_depth(); print('  reaction_depth', d, ';', st(), '%.0fs' % (time.time() - t), flush=True)
'''

kickmix_dir = sys.argv[1]
print('MemTotal %.1f GiB' % (next(int(l.split()[1]) for l in open('/proc/meminfo') if l.startswith('MemTotal')) / 1048576))
for path in sys.argv[2:]:
    print(path, flush=True)
    p = subprocess.Popen([sys.executable, '-c', CHILD, kickmix_dir, path])
    peak = 0.0
    while p.poll() is None:
        try:
            for line in open('/proc/%d/status' % p.pid):
                if line.startswith('VmRSS:'):
                    peak = max(peak, int(line.split()[1]) / 1048576)
        except OSError:
            pass
        time.sleep(0.5)
    print('exit code %s, highest rss sampled %.2f GiB' % (p.returncode, peak), flush=True)
