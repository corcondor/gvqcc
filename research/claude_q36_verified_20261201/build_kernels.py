"""Write the two private Kaggle kernels that build (and, for variant a, officially verify) the q36 package.
usage: python -I make_q36.py SCRATCHDIR"""
import ast
import json
import sys
from pathlib import Path

BODY = r'''"""q36 package: r3262 with the 36-qubit invsqrt c04bf1d0 (public donor + deferred phase repair), the c8fd
chemistry npz, and DQI variant VARIANT ('a' = public 4b572141, 'b' = 24e9d894).  Writes submission.zip only if every
check passes."""
import glob, hashlib, json, os, shutil, subprocess, sys, time, zipfile

VARIANT = __VARIANT__
VERIFY = __VERIFY__

def sha_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()

def one(pattern):
    hits = glob.glob(pattern, recursive=True)
    assert len(hits) == 1, (pattern, hits)
    return hits[0]

base = one('/kaggle/input/**/package_r3262.bin')
assert sha_file(base) == '8d55e1eb2ee3050e3979766cbee202c253a3cb9d1dbd20b80c3686985ef8b925'
with zipfile.ZipFile(base) as z:
    NAMES = z.namelist()
    z.extractall('/tmp/pkg')
assert len(NAMES) == 18
r3262_sha = {n: sha_file('/tmp/pkg/' + n) for n in NAMES}
parts = os.path.dirname(one('/kaggle/input/**/c04bf1d0.kmb'))
shutil.copy(parts + '/c04bf1d0.kmb', '/tmp/pkg/invsqrt.kmb')
shutil.copy(parts + '/submission.npz', '/tmp/pkg/dfthcsos/submission.npz')
if VARIANT == 'a':
    shutil.copy(one('/kaggle/input/**/gvqcc-claude-pubbase/**/dqi.kmb'), '/tmp/pkg/dqi.kmb')
WANT = {'invsqrt.kmb': 'c04bf1d09ff7e51b', 'dfthcsos/submission.npz': 'c8fd4ae86372fc94',
        'dqi.kmb': '4b5721411adc239f' if VARIANT == 'a' else '24e9d894b98af548'}
MEMBERS = {n: sha_file('/tmp/pkg/' + n) for n in NAMES}
for n in NAMES:
    if n in WANT:
        assert MEMBERS[n].startswith(WANT[n]), (n, MEMBERS[n])
    else:
        assert MEMBERS[n] == r3262_sha[n], n
    print(MEMBERS[n][:16], n, flush=True)

reports = {}
if VERIFY:
    os.makedirs('/tmp/rt', exist_ok=True)
    for p in glob.glob('/kaggle/input/**/kickmix*.so', recursive=True):
        shutil.copy(p, '/tmp/rt/')
    VDIR = os.path.dirname(os.path.dirname(one('/kaggle/input/**/verifiers/dqi/__init__.py')))
    sys.path.insert(0, '/tmp/rt')
    import kickmix
    ALLOWED = {'X', 'CX', 'CCX', 'Z', 'CZ', 'CCZ', 'Z_POW', 'NEG', 'SWAP', 'CSWAP', 'R', 'HMR', 'BIT_INVERT',
               'BIT_STORE0', 'BIT_STORE1', 'PUSH_CONDITION', 'POP_CONDITION', 'INFO_TAG', 'DEBUG_PRINT'}
    c = kickmix.Circuit.from_file('/tmp/pkg/invsqrt.kmb', format='kmb')
    extra = set(c.operation_statistics()) - ALLOWED
    print('invsqrt metric checks: extra ops', extra, 'qubits', c.num_qubits, 'bits', c.num_bits,
          'registers', c.num_registers, flush=True)
    assert not extra and max(c.num_qubits, c.num_bits) - 1 < 2 ** 30 // 1536 and c.num_registers <= 1
    assert all(isinstance(n, str) for n in c.register_data)
    del c
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
    SCRIPTS = {'invsqrt': 'invsqrt/verify_submission_invsqrt.py', 'dqi': 'dqi/verify_submission_dqi.py',
               'dfthcsos': 'dfthcsos/verify.py'}
    PATHS = {'invsqrt': '/tmp/pkg/invsqrt.kmb', 'dqi': '/tmp/pkg/dqi.kmb', 'dfthcsos': '/tmp/pkg/dfthcsos'}

    def run(task, salt):
        cmd = [sys.executable, VDIR + '/' + SCRIPTS[task], PATHS[task]]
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
        keep = {k: rep.get(k) for k in ('status', 'score', 'num_qubits', 'toffoli_count', 'value_errors',
                                         'phase_errors', 'worst_error_over_tolerance', 'verified_shots',
                                         'submission_sha256', 'error', 'stderr', 'seconds')}
        print('OFFICIAL', task, repr(salt), json.dumps(keep), flush=True)
        reports['%s|%s' % (task, salt)] = rep
        return rep

    run('dfthcsos', '')
    run('dfthcsos', 'notebook-verification')
    run('invsqrt', '')
    run('dqi', '')
    run('invsqrt', 'notebook-verification')
    ok = all(r.get('status') == 'PASS' for r in reports.values())
    d = reports['dqi|']
    ok = ok and d.get('value_errors') == 0 and d.get('phase_errors') == 0
    if ok:
        ci, cd, cc = reports['invsqrt|']['score'], d['score'], reports['dfthcsos|']['score']
        score = 33.17027647461655 * ((60927.57739905387 / ci) * (305041647011.3978 / cd)
                                     * (251090780.9397702 / cc)) ** (1 / 3)
        print('COMBINED invsqrt %.6f dqi %.1f chem %.3f -> score %.6f' % (ci, cd, cc, score), flush=True)
    assert ok, 'verification failed; no submission.zip written'

with zipfile.ZipFile('/kaggle/working/submission.zip', 'x', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for n in NAMES:
        z.write('/tmp/pkg/' + n, n)
with zipfile.ZipFile('/kaggle/working/submission.zip') as z:
    assert sorted(z.namelist()) == sorted(NAMES)
    for n in NAMES:
        h = hashlib.sha256()
        with z.open(n) as f:
            for b in iter(lambda: f.read(1 << 22), b''):
                h.update(b)
        assert h.hexdigest() == MEMBERS[n], n
print('submission.zip sha256', sha_file('/kaggle/working/submission.zip'),
      os.path.getsize('/kaggle/working/submission.zip'), flush=True)
shutil.copy(parts + '/CREDITS_AND_NOTICE.md', '/kaggle/working/CREDITS_AND_NOTICE.md')
json.dump({'variant': VARIANT, 'members': MEMBERS, 'reports': reports},
          open('/kaggle/working/manifest.json', 'w'), indent=1)
'''

root = Path(sys.argv[1])
base_sources = ['OWNER/gvqcc-claude-r3262-submit-data', 'OWNER/gvqcc-claude-q36-parts']
for v, verify in (('a', True), ('b', False)):
    d = root / ('q36' + v)
    d.mkdir(exist_ok=True)
    code = BODY.replace('__VARIANT__', repr(v)).replace('__VERIFY__', repr(verify))
    ast.parse(code)
    (d / 'build.py').write_text(code, encoding='utf-8')
    slug = 'gvqcc-claude-q36' + v
    sources = base_sources + (['OWNER/gvqcc-claude-pubbase'] if v == 'a' else [])
    (d / 'kernel-metadata.json').write_text(json.dumps({
        'id': 'OWNER/' + slug, 'title': slug, 'code_file': 'build.py', 'language': 'python',
        'kernel_type': 'script', 'is_private': True, 'enable_gpu': False, 'enable_tpu': False,
        'enable_internet': False, 'dataset_sources': sources, 'kernel_sources': [],
        'competition_sources': ['google-verifiable-quantum-circuit-compilation'], 'model_sources': []}, indent=1))
    print('written', d)
