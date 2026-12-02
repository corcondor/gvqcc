# Extra check of the public chemistry circuits chosen for the swap: the OFFICIAL verifier with 16x more measurement
# samples per address (1,024 instead of 64), a fresh salt, and a list of the operation types / registers used.
# Data files only; no third-party code is run.  Nothing is submitted.
import random, re

zips = [p for p in glob.glob('/kaggle/input/**/submission.zip', recursive=True) if 'goodpjw2008' in p]
assert len(zips) == 1, zips
d = os.path.join(TMP, 'chem', 'dfthcsos')
os.makedirs(d, exist_ok=True)
with zipfile.ZipFile(zips[0]) as z:
    for n in z.namelist():
        b = n.rsplit('/', 1)[-1]
        if re.fullmatch(r'angle_k_\d+\.kmb|submission\.npz', b):
            with z.open(n) as s, open(os.path.join(d, b), 'wb') as o:
                shutil.copyfileobj(s, o, 8 << 20)
log('files', sorted(os.listdir(d)))
for n in sorted(os.listdir(d)):
    log('   ', n, sha256_file(os.path.join(d, n))[:16], os.path.getsize(os.path.join(d, n)))

comp = find_comp()
os.makedirs('/tmp/rt', exist_ok=True)
for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
    shutil.copy(p, '/tmp/rt/')
sys.path.insert(0, '/tmp/rt')
import kickmix as km

totals = {}
regs = set()
for n in sorted(os.listdir(d)):
    if n.endswith('.kmb'):
        c = km.Circuit.from_file(os.path.join(d, n), format='kmb')
        for k, v in c.operation_statistics().items():
            totals[k] = totals.get(k, 0) + v
        regs |= set(c.register_data)
log('operation types', json.dumps(totals, sort_keys=True))
log('register names', sorted(map(str, regs))[:40], 'count', len(regs))

VDIR = os.path.join(comp, 'verifiers')
env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
FRESH = 'chemstress-%08x' % random.SystemRandom().getrandbits(32)
for salt in (FRESH, ''):
    cmd = [sys.executable, VDIR + '/dfthcsos/verify.py', d, '--shots-per-address', '1024']
    if salt:
        cmd += ['--salt', salt]
    t = time.time()
    p = subprocess.run(cmd, env=env, cwd=VDIR, capture_output=True, text=True)
    try:
        rep = json.loads(p.stdout[p.stdout.index('{'):])
    except ValueError:
        rep = {'status': 'NO_REPORT', 'stderr': p.stderr[-1500:], 'stdout': p.stdout[-800:]}
    rep.pop('shot_operation_counts', None)
    log('OFFICIAL chem 1024/address', repr(salt), 'status', rep.get('status'), 'score', rep.get('score'),
        'toffoli', rep.get('toffoli_count'), 'qubits', rep.get('num_qubits'), 'verified_shots', rep.get('verified_shots'),
        'rc', p.returncode, 'seconds', round(time.time() - t), str(rep.get('error', ''))[:400], str(rep.get('stderr', ''))[-400:])
log('done')
