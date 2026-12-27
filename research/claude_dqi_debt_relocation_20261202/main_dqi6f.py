# Information only: check the newer public DQI circuit (dqi_6f292c66, attached dataset) with the OFFICIAL verifier.
# The file is only decompressed (xz) and read as data; no third-party code is run.  Nothing is submitted.
import lzma, random, re

for p in glob.glob('/kaggle/input/**/NOTICE*', recursive=True):
    log('---- text', p)
    print(open(p, encoding='utf-8', errors='replace').read()[:3500], flush=True)
src = [p for p in glob.glob('/kaggle/input/**/dqi_6f292c66.kmb.xz', recursive=True)]
assert len(src) == 1, src
dst = os.path.join(TMP, 'dqi.kmb')
with lzma.open(src[0]) as s, open(dst, 'wb') as d:
    shutil.copyfileobj(s, d, 8 << 20)
sha = sha256_file(dst)
with open(dst, 'rb') as f:
    head = f.read(104)
ver, nq, nb, nreg = [int(x) for x in __import__('struct').unpack('<4I', head[16:32])]
log('dqi 6f', sha[:16], 'bytes', os.path.getsize(dst), 'qubits', nq, 'bits', nb, 'registers', nreg)
assert sha.startswith('6f292c66'), sha

comp = find_comp()
os.makedirs('/tmp/rt', exist_ok=True)
for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
    shutil.copy(p, '/tmp/rt/')
VDIR = os.path.join(comp, 'verifiers')
env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
FRESH = 'dqi6f-fresh-%08x' % random.SystemRandom().getrandbits(32)
reports = {}
for salt in ('', 'notebook-verification', FRESH):
    cmd = [sys.executable, VDIR + '/dqi/verify_submission_dqi.py', dst, '--max-workers', '4']
    if salt:
        cmd += ['--salt', salt]
    t = time.time()
    p = subprocess.run(cmd, env=env, cwd=VDIR, capture_output=True, text=True)
    try:
        rep = json.loads(p.stdout[p.stdout.index('{'):])
    except ValueError:
        rep = {'status': 'NO_REPORT', 'stderr': p.stderr[-1500:], 'stdout': p.stdout[-800:]}
    rep.pop('shot_operation_counts', None)
    rep['seconds'] = round(time.time() - t)
    reports[salt] = rep
    log('OFFICIAL dqi6f', repr(salt), json.dumps({k: (v if len(json.dumps(v)) < 200 else json.dumps(v)[:200])
                                                  for k, v in rep.items()}))
d = reports['']
log('summary status', d.get('status'), 'score', d.get('score'), 'qubits', d.get('num_qubits'), 'toffoli', d.get('toffoli_count'))
json.dump({'sha256': sha, 'fresh_salt': FRESH, 'reports': reports}, open(OUT + '/dqi6f.json', 'w'), indent=1)
log('done')
