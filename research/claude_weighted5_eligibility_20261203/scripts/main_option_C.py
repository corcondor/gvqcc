# Option C package = DQI 3fb3bafb taken byte-identical from our graded q36c submission (public 33.47371) +
# InvSqrt 19ac00a3 + goodpjw2008 angle circuits + the new orthogonal-gauge chemistry npz.
# Builds submission.zip and re-checks chemistry.  The DQI file and the InvSqrt file were officially verified
# earlier today (same SHA-256).  Nothing is submitted (internet off).
import re

KIT_SHA = '159ed7ad080ea325bc6e4af30d39a87cacbd95feb43efafac1483de0ad8a6cda'
NPZ_NEW = 'db0c56ca0dee6b464339d736f512a3700360d9b309d9192ae7199ceec1e8b5be'
INV_PUB = '19ac00a3612d1d20489b842bd9b4796d2a7f8e174d67fe924612db7b58aca7e1'
DQI_Q36C = '3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'


def find_by_sha(size_hint, sha):
    for p in glob.glob('/kaggle/input/**/*', recursive=True):
        if os.path.isfile(p) and os.path.getsize(p) == size_hint and sha256_file(p) == sha:
            return p
    raise SystemExit('input not found %s' % sha[:12])


kit = find_by_sha(1972565, KIT_SHA)
D = '/tmp/wc'
os.makedirs(os.path.join(D, 'dfthcsos'), exist_ok=True)
pins = {}
with zipfile.ZipFile(kit) as z:
    man = json.loads(z.read('manifest.json'))
    for n, sha in man['members'].items():
        if n == 'dqi.kmb':
            continue
        assert re.fullmatch(r'dfthcsos/(angle_k_\d+\.kmb|submission\.npz)|invsqrt\.kmb', n), n
        with z.open(n) as s, open(os.path.join(D, n), 'wb') as o:
            shutil.copyfileobj(s, o, 8 << 20)
        assert sha256_file(os.path.join(D, n)) == sha, n
        pins[n] = sha
    notes = [(n, z.read(n).decode('utf-8', 'replace')) for n in z.namelist() if 'NOTICE' in n.rsplit('/', 1)[-1]]
assert pins['dfthcsos/submission.npz'] == NPZ_NEW and pins['invsqrt.kmb'] == INV_PUB and len(pins) == 17
find_member(DQI_Q36C[:8], 'dqi', os.path.join(D, 'dqi.kmb'))
assert sha256_file(os.path.join(D, 'dqi.kmb')) == DQI_Q36C
pins['dqi.kmb'] = DQI_Q36C
log('18 members restored: dqi identical to our graded q36c submission')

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
            'Original builder: **Syed Asad Ali** (Apache-2.0). Then maoxin123, Elias T.-H. Shieh/team (36Q InvSqrt '
            '19ac00a3), konrad/The Loose Goose (DQI 3fb3bafb), Tony Li, Team ThemBones, Atakan Aldemir, goodpjw2008 '
            '(chemistry loaders), Aaron Flouro, Rithvik Redrouthu, varianceofx, evgendvorkin, other public '
            'contributors and corcondor/gvqcc. Chemistry weights are an orthogonal re-rotation of the goodpjw2008 '
            'factorization.\n')
    for n, body in notes:
        f.write('\n## %s (verbatim)\n\n%s\n' % (n, body))

comp = find_comp()
os.makedirs('/tmp/rt', exist_ok=True)
for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
    shutil.copy(p, '/tmp/rt/')
VDIR = os.path.join(comp, 'verifiers')
env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
t = time.time()
p = subprocess.run([sys.executable, VDIR + '/dfthcsos/verify.py', os.path.join(D, 'dfthcsos')], env=env, cwd=VDIR,
                   capture_output=True, text=True)
rep = json.loads(p.stdout[p.stdout.index('{'):]) if '{' in p.stdout else {'status': 'NO_REPORT', 'stderr': p.stderr[-2000:]}
rep.pop('shot_operation_counts', None)
rep.pop('resources', None)
log('OFFICIAL dfthcsos', json.dumps(rep)[:700], 'rc', p.returncode, 'seconds', round(time.time() - t))
log('done; nothing was submitted')
