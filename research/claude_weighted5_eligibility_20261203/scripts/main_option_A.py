# Option A package = InvSqrt 19ac00a3 + DQI 4b572141, both byte-identical to the public aaronflouro bundle that scored
# 33.62172, + the goodpjw2008 angle circuits + the new orthogonal-gauge chemistry npz.  The metric seeds each
# benchmark from the circuit's SHA-256 plus a secret split salt, so identical files get identical tests.
# Builds submission.zip and runs the official verifiers.  Nothing is submitted (internet off).
import random, re

KIT_SHA = '159ed7ad080ea325bc6e4af30d39a87cacbd95feb43efafac1483de0ad8a6cda'
NPZ_NEW = 'db0c56ca0dee6b464339d736f512a3700360d9b309d9192ae7199ceec1e8b5be'
INV_PUB = '19ac00a3612d1d20489b842bd9b4796d2a7f8e174d67fe924612db7b58aca7e1'
AARON_ZIP_SHA = '8ad8ecbd7ce0f61abeaaae849d93c7ce86a9a7ac509bf2d6f2321f3eca1a5d01'


def find_by_sha(size_hint, sha):
    for p in glob.glob('/kaggle/input/**/*', recursive=True):
        if os.path.isfile(p) and os.path.getsize(p) == size_hint and sha256_file(p) == sha:
            return p
    raise SystemExit('input not found %s' % sha[:12])


kit = find_by_sha(1972565, KIT_SHA)
aaron = [p for p in glob.glob('/kaggle/input/**/*', recursive=True)
         if os.path.isfile(p) and os.path.getsize(p) == 78043054]
if len(aaron) != 1:
    log('inputs seen:', [(p, os.path.getsize(p)) for p in glob.glob('/kaggle/input/**/*', recursive=True)
                         if os.path.isfile(p) and 'google-verifiable' not in p][:40])
    raise SystemExit('public bundle zip not found: %s' % aaron)
h = sha256_file(aaron[0])
log('public bundle zip sha256', h[:16], 'identical to the zip named in its notice:', h == AARON_ZIP_SHA)

D = '/tmp/wa'
os.makedirs(os.path.join(D, 'dfthcsos'), exist_ok=True)
pins = {}
with zipfile.ZipFile(kit) as z:
    man = json.loads(z.read('manifest.json'))
    for n, sha in man['members'].items():
        if n in ('dqi.kmb', 'invsqrt.kmb'):
            continue
        assert re.fullmatch(r'dfthcsos/(angle_k_\d+\.kmb|submission\.npz)', n), n
        with z.open(n) as s, open(os.path.join(D, n), 'wb') as o:
            shutil.copyfileobj(s, o, 8 << 20)
        assert sha256_file(os.path.join(D, n)) == sha, n
        pins[n] = sha
    notes = [(n, z.read(n).decode('utf-8', 'replace')) for n in z.namelist() if 'NOTICE' in n.rsplit('/', 1)[-1]]
assert pins['dfthcsos/submission.npz'] == NPZ_NEW and len(pins) == 16
with zipfile.ZipFile(aaron[0]) as z:
    for want, sha in (('invsqrt.kmb', INV_PUB), ('dqi.kmb', PUB_SHA)):
        m = [n for n in z.namelist() if n.rsplit('/', 1)[-1] == want]
        assert len(m) == 1, m
        with z.open(m[0]) as s, open(os.path.join(D, want), 'wb') as o:
            shutil.copyfileobj(s, o, 8 << 20)
        assert sha256_file(os.path.join(D, want)) == sha, want
        pins[want] = sha
log('18 members restored: invsqrt and dqi identical to the public bundle; chemistry = new gauge npz')

NAMES = sorted(pins)
sub = OUT + '/submission.zip'
with zipfile.ZipFile(sub, 'x', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for n in NAMES:
        z.write(os.path.join(D, n), n)
with zipfile.ZipFile(sub) as z:
    assert sorted(z.namelist()) == NAMES
    for n in NAMES:
        d = hashlib.sha256()
        with z.open(n) as f:
            for b in iter(lambda: f.read(8 << 20), b''):
                d.update(b)
        assert d.hexdigest() == pins[n], n
log('submission.zip (NOT submitted) sha256', sha256_file(sub), os.path.getsize(sub), 'bytes')
with open(OUT + '/CREDITS_AND_NOTICE.md', 'w', encoding='utf-8') as f:
    f.write('# Credits and NOTICE (not submitted)\n\n'
            'Original builder: **Syed Asad Ali** (Apache-2.0). Then maoxin123, Elias T.-H. Shieh (b05204047elias), '
            'goodpjw2008, Team ThemBones, Rithvik Redrouthu, varianceofx, evgendvorkin, Tony Li (tonylica), '
            'alex chilton and Aaron Flouro (public bundle). InvSqrt and DQI are used unchanged from that bundle; '
            'the chemistry weights are an orthogonal re-rotation of the goodpjw2008 factorization.\n')
    for n, body in notes:
        f.write('\n## %s (verbatim)\n\n%s\n' % (n, body))

comp = find_comp()
os.makedirs('/tmp/rt', exist_ok=True)
for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
    shutil.copy(p, '/tmp/rt/')
VDIR = os.path.join(comp, 'verifiers')
env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
SCRIPTS = {'invsqrt': 'invsqrt/verify_submission_invsqrt.py', 'dqi': 'dqi/verify_submission_dqi.py',
           'dfthcsos': 'dfthcsos/verify.py'}
PATHS = {'invsqrt': os.path.join(D, 'invsqrt.kmb'), 'dqi': os.path.join(D, 'dqi.kmb'),
         'dfthcsos': os.path.join(D, 'dfthcsos')}
reports = {}


def combined(ci, cd, cc):
    return 33.17027647461655 * ((60927.57739905387 / ci) * (305041647011.3978 / cd) * (251090780.9397702 / cc)) ** (1 / 3)


def run(task, salt=''):
    cmd = [sys.executable, VDIR + '/' + SCRIPTS[task], PATHS[task]]
    if task != 'dfthcsos':
        cmd += ['--max-workers', '4']
    if salt:
        cmd += ['--salt', salt]
    t = time.time()
    p = subprocess.run(cmd, env=env, cwd=VDIR, capture_output=True, text=True)
    try:
        rep = json.loads(p.stdout[p.stdout.index('{'):])
    except ValueError:
        rep = {'status': 'NO_REPORT', 'stderr': p.stderr[-2000:], 'stdout': p.stdout[-1000:]}
    rep.pop('shot_operation_counts', None)
    rep.pop('resources', None)
    reports['%s|%s' % (task, salt)] = rep
    log('OFFICIAL', task, repr(salt), json.dumps(rep)[:700], 'rc', p.returncode, 'seconds', round(time.time() - t))
    chem = reports.get('dfthcsos|', {}).get('score')
    if task == 'dqi' and rep.get('score') and chem:
        inv = reports.get('invsqrt|', {}).get('score', 60127.786384860774)
        log('COMBINED %.6f with dqi salt %r (value_errors %s phase_errors %s)'
            % (combined(inv, rep['score'], chem), salt, rep.get('value_errors'), rep.get('phase_errors')))
    with open(OUT + '/reports.json', 'w') as f:
        json.dump(reports, f, indent=1)


fresh = 'wa-fresh-%08x' % random.SystemRandom().getrandbits(32)
run('dfthcsos')
run('dqi')
run('dqi', 'notebook-verification')
run('dqi', fresh)
log('OFFICIAL invsqrt not re-run here: the identical file 19ac00a3 passed the official verifier earlier today '
    '(score 60127.786384860774)')
log('all statuses', {k: (r.get('status'), r.get('value_errors'), r.get('phase_errors')) for k, r in reports.items()})
log('done; nothing was submitted')
