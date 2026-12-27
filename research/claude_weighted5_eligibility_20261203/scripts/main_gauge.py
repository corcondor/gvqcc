# New package = Weighted5 DQI (unchanged) + orthogonal-gauge chemistry npz (new) + InvSqrt 19ac00a3 (unchanged).
# The kit's own scripts are NOT executed: members are read with zipfile, checked against its manifest, and the DQI is
# decompressed from the previous package with our own code.  Official chemistry verifier on 3 salts.  Not submitted.
import random, re

KIT_SHA = '159ed7ad080ea325bc6e4af30d39a87cacbd95feb43efafac1483de0ad8a6cda'
PKG_SHA = '1d32cc4da9dfb98bd3750f467788e03870a7266fd2d7c566b23e462a1361a395'
NPZ_NEW = 'db0c56ca0dee6b464339d736f512a3700360d9b309d9192ae7199ceec1e8b5be'


def find_by_sha(size_hint, sha):
    for p in glob.glob('/kaggle/input/**/*', recursive=True):
        if os.path.isfile(p) and os.path.getsize(p) == size_hint and sha256_file(p) == sha:
            return p
    raise SystemExit('input not found %s' % sha[:12])


kit = find_by_sha(1972565, KIT_SHA)
pkg = find_by_sha(116111016, PKG_SHA)
D = '/tmp/w5new'
os.makedirs(os.path.join(D, 'dfthcsos'), exist_ok=True)
with zipfile.ZipFile(pkg) as z:
    old = json.loads(z.read('manifest.json'))
    comp_zst = os.path.join(TMP, 'dqi.kmb.zst')
    with z.open('payload/dqi.kmb.zst') as s, open(comp_zst, 'wb') as o:
        shutil.copyfileobj(s, o, 8 << 20)
    assert sha256_file(comp_zst) == old['dqi_compressed_sha256']
    notes = [(n, z.read(n).decode('utf-8', 'replace')) for n in z.namelist() if n.rsplit('/', 1)[-1].startswith('NOTICE')]
raw = os.path.join(D, 'dqi.kmb')
try:
    import zstandard
    with open(comp_zst, 'rb') as s, open(raw, 'wb') as o:
        zstandard.ZstdDecompressor(max_window_size=2 ** 31).copy_stream(s, o, read_size=8 << 20, write_size=8 << 20)
except ImportError:
    subprocess.run(['zstd', '-d', '-f', '--long=31', comp_zst, '-o', raw], check=True)
os.remove(comp_zst)
with zipfile.ZipFile(kit) as z:
    man = json.loads(z.read('manifest.json'))
    pins = man['members']
    assert len(pins) == 18
    for n in pins:
        assert re.fullmatch(r'dfthcsos/(angle_k_\d+\.kmb|submission\.npz)|invsqrt\.kmb|dqi\.kmb', n), n
    for n, h in pins.items():
        if n == 'dqi.kmb':
            continue
        with z.open(n) as s, open(os.path.join(D, n), 'wb') as o:
            shutil.copyfileobj(s, o, 8 << 20)
        assert sha256_file(os.path.join(D, n)) == h, n
    notes += [(n, z.read(n).decode('utf-8', 'replace')) for n in z.namelist() if 'NOTICE' in n.rsplit('/', 1)[-1]]
assert sha256_file(raw) == pins['dqi.kmb'] == old['members']['dqi.kmb']
assert pins['dfthcsos/submission.npz'] == NPZ_NEW
changed = sorted(n for n in pins if pins[n] != old['members'][n])
log('18/18 members match the new manifest; members changed vs the previous package:', changed)

NAMES = sorted(pins)
sub = OUT + '/submission.zip'
with zipfile.ZipFile(sub, 'x', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for n in NAMES:
        z.write(os.path.join(D, n), n)
with zipfile.ZipFile(sub) as z:
    assert sorted(z.namelist()) == NAMES
    for n in NAMES:
        h = hashlib.sha256()
        with z.open(n) as f:
            for b in iter(lambda: f.read(8 << 20), b''):
                h.update(b)
        assert h.hexdigest() == pins[n], n
log('submission.zip (NOT submitted) sha256', sha256_file(sub), os.path.getsize(sub), 'bytes')
with open(OUT + '/CREDITS_AND_NOTICE.md', 'w', encoding='utf-8') as f:
    f.write('# Credits and NOTICE (research package, not submitted)\n\n'
            'Original builder: **Syed Asad Ali** (Apache-2.0), then the contributors named in the NOTICE files below '
            '(DQI decoder line: Atakan Aldemir, Team ThemBones, Tony Li, konrad).  Chemistry loaders and InvSqrt are '
            'public Apache-2.0 releases named in those files; the chemistry weights are re-rotated and the DQI selector '
            'is a research modification of the konrad decoder line.\n')
    for n, body in notes:
        f.write('\n## %s (verbatim)\n\n%s\n' % (n, body))

comp = find_comp()
os.makedirs('/tmp/rt', exist_ok=True)
for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
    shutil.copy(p, '/tmp/rt/')
VDIR = os.path.join(comp, 'verifiers')
env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
for salt in ('', 'notebook-verification', 'w5gauge-%08x' % random.SystemRandom().getrandbits(32)):
    cmd = [sys.executable, VDIR + '/dfthcsos/verify.py', os.path.join(D, 'dfthcsos')]
    if salt:
        cmd += ['--salt', salt]
    t = time.time()
    p = subprocess.run(cmd, env=env, cwd=VDIR, capture_output=True, text=True)
    try:
        rep = json.loads(p.stdout[p.stdout.index('{'):])
    except ValueError:
        rep = {'status': 'NO_REPORT', 'stderr': p.stderr[-2000:], 'stdout': p.stdout[-1000:]}
    rep.pop('shot_operation_counts', None)
    log('OFFICIAL chem', repr(salt), json.dumps({k: rep[k] for k in rep if k != 'resources'})[:900], 'rc', p.returncode,
        'seconds', round(time.time() - t))
log('done; nothing was submitted')
