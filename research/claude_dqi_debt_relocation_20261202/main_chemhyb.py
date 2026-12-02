# Chemistry swap test.  Reads public chemistry circuits (attached datasets / notebook outputs), keeps our current
# DQI + InvSqrt (q36c package), and checks everything with the OFFICIAL verifiers.  Only data files are read from the
# third-party inputs; no code from them is run.  Nothing is submitted (internet is off).
import random, re
import numpy as np

COMP_TAG = 'google-verifiable-quantum-circuit-compilation'
MEMBER_RE = re.compile(r'angle_k_\d+\.kmb|submission\.npz')
inputs = [p for p in sorted(glob.glob('/kaggle/input/**/*', recursive=True)) if os.path.isfile(p) and COMP_TAG not in p]
log('non-competition input files', len(inputs))
for p in inputs:
    if not re.search(r'angle_k_\d+\.kmb$', p):
        log('   ', p, os.path.getsize(p))
for p in inputs:
    b = os.path.basename(p)
    if re.match(r'(?i)(notice|credits|readme)', b) or b in ('receipt.json', 'facts.json', 'sources.csv', 'manifest.json'):
        txt = open(p, encoding='utf-8', errors='replace').read()
        log('---- text', p, len(txt))
        print(txt[:3500], flush=True)


def label_of(p):
    rel = os.path.relpath(p, '/kaggle/input')
    return re.sub(r'[^A-Za-z0-9]+', '_', rel)[-70:]


def zsha(zf, n):
    h = hashlib.sha256()
    with zf.open(n) as f:
        for b in iter(lambda: f.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def chem_fp(d):
    h = hashlib.sha256()
    for n in sorted(os.listdir(d)):
        h.update((n + ':' + sha256_file(os.path.join(d, n)) + '\n').encode())
    return h.hexdigest()[:12]


cands = {}
for p in inputs:
    if not zipfile.is_zipfile(p) or p.endswith('.npz'):
        continue
    with zipfile.ZipFile(p) as zf:
        names = zf.namelist()
        bases = [n.rsplit('/', 1)[-1] for n in names]
        log('zip', p, len(names), 'members', sorted(set(re.sub(r'\d+', 'N', b) for b in bases))[:12])
        if 'submission.npz' not in bases or 'angle_k_0.kmb' not in bases:
            continue
        lab = label_of(p)
        d = os.path.join(TMP, 'c', lab, 'dfthcsos')
        os.makedirs(d, exist_ok=True)
        info = {'dir': d, 'zip': p}
        for n, b in zip(names, bases):
            if MEMBER_RE.fullmatch(b):
                with zf.open(n) as s, open(os.path.join(d, b), 'wb') as o:
                    shutil.copyfileobj(s, o, 8 << 20)
            elif b in ('invsqrt.kmb', 'dqi.kmb'):
                info[b] = (n, zsha(zf, n))
            else:
                log('    other member', n, zf.getinfo(n).file_size)
                if re.match(r'(?i)(notice|credits|license|readme)', b):
                    info.setdefault('notes', []).append((b, zf.read(n).decode('utf-8', 'replace')))
        cands[lab] = info
for p in inputs:
    d0 = os.path.dirname(p)
    if os.path.basename(p) == 'submission.npz' and os.path.exists(os.path.join(d0, 'angle_k_0.kmb')):
        lab = label_of(d0)
        d = os.path.join(TMP, 'c', lab, 'dfthcsos')
        os.makedirs(d, exist_ok=True)
        for n in os.listdir(d0):
            if MEMBER_RE.fullmatch(n):
                shutil.copy(os.path.join(d0, n), os.path.join(d, n))
        cands[lab] = {'dir': d, 'zip': None}

def max_qubits(d):
    best = 0
    for n in os.listdir(d):
        if n.endswith('.kmb'):
            with open(os.path.join(d, n), 'rb') as f:
                best = max(best, int(np.frombuffer(f.read(32), '<u4')[5]))
    return best


for lab, c in cands.items():
    c['fp'] = chem_fp(c['dir'])
    c['nq'] = max_qubits(c['dir'])
    with np.load(os.path.join(c['dir'], 'submission.npz'), allow_pickle=False) as z:
        shapes = {k: (str(z[k].dtype), z[k].shape) for k in z.files}
    log('candidate', lab, 'chem', c['fp'], 'files', len(os.listdir(c['dir'])),
        'invsqrt', c.get('invsqrt.kmb', ('', '-'))[1][:8], 'dqi', c.get('dqi.kmb', ('', '-'))[1][:8], 'nq', c['nq'])
    log('    npz', dict(list(shapes.items())[:12]))

mine = [lab for lab, c in cands.items() if 'gvqcc_claude_q36c' in lab]
assert len(mine) == 1, (mine, list(cands))
ME = cands[mine[0]]
assert ME['dqi.kmb'][1].startswith('3fb3bafb') and ME['invsqrt.kmb'][1].startswith('c04bf1d0'), ME
assert sha256_file(os.path.join(ME['dir'], 'submission.npz')).startswith('c8fd4ae86372fc94')
PKG = '/tmp/pkg'
with zipfile.ZipFile(ME['zip']) as zf:
    NAMES = zf.namelist()
    zf.extractall(PKG)
log('current package', len(NAMES), 'members')
assert len(NAMES) == 18, NAMES

comp = find_comp()
os.makedirs('/tmp/rt', exist_ok=True)
for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
    shutil.copy(p, '/tmp/rt/')
VDIR = os.path.join(comp, 'verifiers')
env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
SCRIPTS = {'invsqrt': 'invsqrt/verify_submission_invsqrt.py', 'dqi': 'dqi/verify_submission_dqi.py',
           'dfthcsos': 'dfthcsos/verify.py'}
reports = {}


def run(tag, task, path, salt=''):
    cmd = [sys.executable, VDIR + '/' + SCRIPTS[task], path]
    if task != 'dfthcsos':
        cmd += ['--max-workers', '4']
    if salt:
        cmd += ['--salt', salt]
    t = time.time()
    p = subprocess.run(cmd, env=env, cwd=VDIR, capture_output=True, text=True)
    dec, rep = json.JSONDecoder(), None
    for i, ch in enumerate(p.stdout):
        if ch == '{':
            try:
                obj, _ = dec.raw_decode(p.stdout[i:])
            except json.JSONDecodeError:
                continue
            if isinstance(obj, dict) and 'status' in obj:
                rep = obj
                break
    if rep is None:
        rep = {'status': 'NO_REPORT', 'stderr': p.stderr[-1500:], 'stdout': p.stdout[-1500:]}
    rep.pop('shot_operation_counts', None)
    rep['seconds'] = round(time.time() - t)
    rep['returncode'] = p.returncode
    reports['%s|%s|%s' % (tag, task, salt)] = rep
    short = {k: (v if len(json.dumps(v)) < 300 else json.dumps(v)[:300]) for k, v in rep.items()}
    log('OFFICIAL', tag, task, repr(salt), json.dumps(short))
    return rep


def combined(ci, cd, cc):
    return 33.17027647461655 * ((60927.57739905387 / ci) * (305041647011.3978 / cd) * (251090780.9397702 / cc)) ** (1 / 3)


FRESH = 'chemswap-fresh-%08x' % random.SystemRandom().getrandbits(32)
log('fresh salt', FRESH)
base_chem = run('current', 'dfthcsos', os.path.join(PKG, 'dfthcsos'))
seen = {ME['fp']: base_chem}
for lab, c in cands.items():
    if c['fp'] not in seen:
        seen[c['fp']] = run('cand:' + lab, 'dfthcsos', c['dir'])
    c['report'] = seen[c['fp']]

def resources(r):
    res = r.get('resources') or {}
    return json.loads(res) if isinstance(res, str) else res


rows = []
for lab, c in cands.items():
    r = c['report']
    res = resources(r)
    rows.append((r.get('score') or 1e300, lab, c['fp'], r.get('status'), res.get('angles_qubits'),
                 res.get('angles_toffoli_per_pass'), r.get('num_qubits'), r.get('toffoli_count')))
rows.sort()
log('chemistry candidates (cost, label, fp, status, angle qubits, angle paid/pass, total qubits, toffoli):')
for row in rows:
    log('   ', row)
cur_total_q = base_chem['num_qubits']
# conditions: official PASS, angle loader within 128 qubits and 3,225 paid/pass, total width not above the current one
ok = [row for row in rows if row[3] == 'PASS' and row[4] <= 128 and row[5] <= 3225 and row[6] <= cur_total_q]
assert ok, 'no passing chemistry within the conditions'
best_lab = ok[0][1]
for k in ('current', ):
    log('RESOURCES current', json.dumps(resources(base_chem)))
log('RESOURCES best', json.dumps(resources(cands[best_lab]['report'])))
BEST = cands[best_lab]
log('best chemistry', best_lab, BEST['fp'], 'cost', ok[0][0], 'current cost', base_chem.get('score'))

HYB = '/tmp/hyb'
shutil.copytree(PKG, HYB)
shutil.rmtree(os.path.join(HYB, 'dfthcsos'))
shutil.copytree(BEST['dir'], os.path.join(HYB, 'dfthcsos'))
hyb_names = sorted(os.path.relpath(os.path.join(r, f), HYB).replace(os.sep, '/') for r, _, fs in os.walk(HYB) for f in fs)
log('hybrid members', len(hyb_names), hyb_names)
assert sorted(hyb_names) == sorted(NAMES)
MEMBERS = {n: sha256_file(os.path.join(HYB, n)) for n in hyb_names}
assert MEMBERS['dqi.kmb'] == ME['dqi.kmb'][1] and MEMBERS['invsqrt.kmb'] == ME['invsqrt.kmb'][1]

run('hybrid', 'dfthcsos', os.path.join(HYB, 'dfthcsos'))
run('hybrid', 'dfthcsos', os.path.join(HYB, 'dfthcsos'), 'notebook-verification')
run('hybrid', 'dfthcsos', os.path.join(HYB, 'dfthcsos'), FRESH)
run('hybrid', 'invsqrt', os.path.join(HYB, 'invsqrt.kmb'))
run('hybrid', 'invsqrt', os.path.join(HYB, 'invsqrt.kmb'), FRESH)
run('hybrid', 'dqi', os.path.join(HYB, 'dqi.kmb'))
run('hybrid', 'dqi', os.path.join(HYB, 'dqi.kmb'), FRESH)
ci = reports['hybrid|invsqrt|']['score']
cd = reports['hybrid|dqi|']['score']
cc = reports['hybrid|dfthcsos|']['score']
score_hyb = combined(ci, cd, cc)
score_cur = combined(ci, cd, base_chem['score'])
log('COMBINED current %.6f (chem %.3f)' % (score_cur, base_chem['score']))
log('COMBINED hybrid  %.6f (invsqrt %.6f dqi %.1f chem %.3f)' % (score_hyb, ci, cd, cc))
for k, r in reports.items():
    if k.startswith('hybrid|'):
        log('CHECK', k, r.get('status'), 'value_errors', r.get('value_errors'), 'phase_errors', r.get('phase_errors'))

with zipfile.ZipFile(OUT + '/submission.zip', 'x', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for n in NAMES:
        z.write(os.path.join(HYB, n), n)
with zipfile.ZipFile(OUT + '/submission.zip') as z:
    assert sorted(z.namelist()) == sorted(NAMES)
    for n in NAMES:
        assert zsha(z, n) == MEMBERS[n], n
log('hybrid submission.zip sha256', sha256_file(OUT + '/submission.zip'), os.path.getsize(OUT + '/submission.zip'))
own = [p for p in inputs if 'gvqcc-claude-q36c' in p and p.endswith('CREDITS_AND_NOTICE.md')]
text = open(own[0], encoding='utf-8').read() if own else ''
src_root = os.path.relpath(BEST['zip'] or BEST['dir'], '/kaggle/input').split(os.sep)
text += '\n\n## Chemistry files (dfthcsos/*) taken from a public Apache-2.0 release\nsource: %s\nfingerprint: %s\n' % (
    '/'.join(src_root[:4]), BEST['fp'])
root = os.path.dirname(BEST['zip'] or BEST['dir'])
for _ in range(4):
    notes = [p for p in inputs if os.path.dirname(p) == root and re.match(r'(?i)(notice|credits)', os.path.basename(p))]
    if notes or root == '/kaggle/input':
        break
    root = os.path.dirname(root)
for p in notes:
    text += '\n### %s\n\n%s\n' % (os.path.basename(p), open(p, encoding='utf-8', errors='replace').read())
for b, body in BEST.get('notes', []):
    text += '\n### %s (inside the source package)\n\n%s\n' % (b, body)
open(OUT + '/CREDITS_AND_NOTICE.md', 'w', encoding='utf-8').write(text)
json.dump({'chemistry_source': best_lab, 'chemistry_fp': BEST['fp'], 'members': MEMBERS, 'fresh_salt': FRESH,
           'score_current': score_cur, 'score_hybrid': score_hyb, 'reports': reports},
          open(OUT + '/manifest.json', 'w'), indent=1)
log('saved hybrid package (NOT submitted)')

# Information only: score of each complete public package (its own invsqrt / dqi), if different from ours.
done = {('invsqrt', MEMBERS['invsqrt.kmb']): reports['hybrid|invsqrt|'], ('dqi', MEMBERS['dqi.kmb']): reports['hybrid|dqi|']}
for lab, c in cands.items():
    if c is ME or c['zip'] is None or 'invsqrt.kmb' not in c or 'dqi.kmb' not in c:
        continue
    part = {}
    for task, key in (('invsqrt', 'invsqrt.kmb'), ('dqi', 'dqi.kmb')):
        n, h = c[key]
        if (task, h) not in done:
            dst = os.path.join(TMP, 'pub_' + key)
            with zipfile.ZipFile(c['zip']) as zf, zf.open(n) as s, open(dst, 'wb') as o:
                shutil.copyfileobj(s, o, 8 << 20)
            done[(task, h)] = run('public:' + lab, task, dst)
            os.remove(dst)
        part[task] = done[(task, h)]
    r = c['report']
    if all(x.get('status') == 'PASS' for x in (r, part['invsqrt'], part['dqi'])):
        log('PUBLIC FULL PACKAGE', lab, '%.6f' % combined(part['invsqrt']['score'], part['dqi']['score'], r['score']),
            'invsqrt', part['invsqrt']['score'], 'dqi', part['dqi']['score'], 'chem', r['score'])
    else:
        log('PUBLIC FULL PACKAGE', lab, 'not all PASS', r.get('status'), part['invsqrt'].get('status'), part['dqi'].get('status'))
json.dump({'chemistry_source': best_lab, 'chemistry_fp': BEST['fp'], 'members': MEMBERS, 'fresh_salt': FRESH,
           'score_current': score_cur, 'score_hybrid': score_hyb, 'reports': reports},
          open(OUT + '/manifest.json', 'w'), indent=1)
log('done')
