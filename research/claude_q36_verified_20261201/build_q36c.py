"""Private kernel q36c: the verified q36a package with dqi.kmb replaced by the newer public DQI 3fb3bafb taken from a
public notebook's output; official DQI verification (two salts) plus replays of known hard inputs.
usage: python -I make_q36c.py SCRATCHDIR"""
import ast
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
fx = json.load(open('<WORK>/w_push11/base_cert/data/dqi_fixtures_pub.json'))
FIX = [(f['name'], str(f['rng_seed']), int(f['offset']),
        str(f['sim_seeds'][0] if isinstance(f['sim_seeds'], list) else json.loads(f['sim_seeds'].replace("'", '"'))[0]))
       for f in fx]
BODY = r'''"""q36c = q36a (verified) with dqi.kmb replaced by the public DQI 3fb3bafb (konrad, team The Loose Goose)."""
import glob, hashlib, json, os, shutil, subprocess, sys, time, zipfile
import numpy as np

DQI_SHA = '3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'
Q36A_SHA = 'd230a53a0135fed5bd2c70d470adb972f8c69ce7f82f349bc0357b8c5bf3d1a7'
G88_HASH = '2a91d293cbe5d182437a8c24f5d69a3ac5d437421ba50fae7fdad994e20d06b7'
FIXTURES = __FIXTURES__

def sha_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()

print('inputs:', sorted(glob.glob('/kaggle/input/**/*', recursive=True))[:60], flush=True)
base = [p for p in glob.glob('/kaggle/input/**/submission.zip', recursive=True) if sha_file(p) == Q36A_SHA]
assert len(base) == 1, base
with zipfile.ZipFile(base[0]) as z:
    NAMES = z.namelist()
    z.extractall('/tmp/pkg')
assert len(NAMES) == 18
q36a_sha = {n: sha_file('/tmp/pkg/' + n) for n in NAMES}
found = None
for p in glob.glob('/kaggle/input/**/*.zip', recursive=True):
    if sha_file(p) == Q36A_SHA:
        continue
    with zipfile.ZipFile(p) as z:
        for n in z.namelist():
            if n.endswith('dqi.kmb'):
                with z.open(n) as src, open('/tmp/dqi_candidate.kmb', 'wb') as dst:
                    shutil.copyfileobj(src, dst, 1 << 22)
                h = sha_file('/tmp/dqi_candidate.kmb')
                print('dqi in', p, h[:16], flush=True)
                if h == DQI_SHA:
                    found = '/tmp/dqi_candidate.kmb'
    if found:
        break
if not found:
    for p in glob.glob('/kaggle/input/**/dqi.kmb', recursive=True):
        h = sha_file(p)
        print('dqi file', p, h[:16], flush=True)
        if h == DQI_SHA:
            found = p
assert found, 'public DQI 3fb3bafb not found in the attached outputs'
shutil.copy(found, '/tmp/pkg/dqi.kmb')
MEMBERS = {n: sha_file('/tmp/pkg/' + n) for n in NAMES}
for n in NAMES:
    if n != 'dqi.kmb':
        assert MEMBERS[n] == q36a_sha[n], n
assert MEMBERS['dqi.kmb'] == DQI_SHA
for n in sorted(NAMES):
    print(MEMBERS[n][:16], n, flush=True)

os.makedirs('/tmp/rt', exist_ok=True)
for p in glob.glob('/kaggle/input/**/kickmix*.so', recursive=True):
    shutil.copy(p, '/tmp/rt/')
VDIR = os.path.dirname(os.path.dirname(glob.glob('/kaggle/input/**/verifiers/dqi/__init__.py', recursive=True)[0]))
sys.path.insert(0, '/tmp/rt')
sys.path.insert(0, VDIR)
import kickmix as km
from dqi import verify_submission_dqi as v
env = dict(os.environ, PYTHONPATH=os.pathsep.join(['/tmp/rt', VDIR]))
reports = {}
for salt in ('', 'notebook-verification'):
    cmd = [sys.executable, VDIR + '/dqi/verify_submission_dqi.py', '/tmp/pkg/dqi.kmb', '--max-workers', '4']
    if salt:
        cmd += ['--salt', salt]
    t = time.time()
    p = subprocess.run(cmd, env=env, cwd=VDIR, capture_output=True, text=True)
    try:
        rep = json.loads(p.stdout[p.stdout.index('{'):])
    except ValueError:
        rep = {'status': 'NO_REPORT', 'stderr': p.stderr[-1500:]}
    rep.pop('shot_operation_counts', None)
    rep['seconds'] = round(time.time() - t)
    reports[salt] = rep
    print('OFFICIAL dqi', repr(salt), json.dumps({k: rep.get(k) for k in (
        'status', 'score', 'num_qubits', 'toffoli_count', 'value_errors', 'phase_errors', 'num_ops', 'seconds',
        'error', 'stderr')}), flush=True)
    assert rep.get('status') == 'PASS'

spec = v.ProblemSpecDQI.benchmark_instance(num_shots=400 * 256)
tables = v.FieldTables(km.GF2Field(spec.degree))
wp = v.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
c = km.Circuit.from_file('/tmp/pkg/dqi.kmb', format='kmb')
sq, bits, anc = v.validate_registers(c, spec)
s_arr, m_arr = km.array(sq), km.array(bits)

def replay(label, rng_seed, off, sim_seed):
    syn, mb, ph = v.sample_shots(spec, tables, np.random.default_rng(rng_seed), 256, wp)
    sim = km.Simulator(batch_size=256, debug_print=False, counting_operations=True, seed=sim_seed)
    sim.use_same_registers_as(c)
    inp = v.to_bits(syn, spec.degree)
    sim.write_across_shots(s_arr, inp)
    sim.write_across_shots(m_arr, v.to_bits(mb, spec.degree))
    sim.do(c)
    val = (sim.read_across_shots(s_arr) ^ inp).any(axis=0) | (sim.read_across_shots(anc).any(axis=0) if len(anc) else False)
    phase = (sim.read_phase_flipped_across_shots() ^ ph) & ~val
    print('REPLAY %s target_value_error=%s target_phase_error=%s batch_errors=%d' % (
        label, bool(val[off]), bool(phase[off]), int(val.sum() + phase.sum())), flush=True)

for name, rng_seed, off, sim_seed in FIXTURES:
    replay(name, int(rng_seed), off, int(sim_seed))
seeds = np.random.SeedSequence(int(G88_HASH, 16), pool_size=8).generate_state(8 * 400, dtype=np.uint64).reshape(-1, 2, 4)
replay('g88-weight35', int.from_bytes(seeds[176, 0].tobytes(), 'little'), 100,
       int.from_bytes(seeds[176, 1].tobytes(), 'little'))

with zipfile.ZipFile('/kaggle/working/submission.zip', 'x', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
    for n in NAMES:
        z.write('/tmp/pkg/' + n, n)
with zipfile.ZipFile('/kaggle/working/submission.zip') as z:
    for n in NAMES:
        h = hashlib.sha256()
        with z.open(n) as f:
            for b in iter(lambda: f.read(1 << 22), b''):
                h.update(b)
        assert h.hexdigest() == MEMBERS[n], n
print('submission.zip sha256', sha_file('/kaggle/working/submission.zip'), flush=True)
credits = [p for p in glob.glob('/kaggle/input/**/CREDITS_AND_NOTICE.md', recursive=True)]
text = open(credits[0], encoding='utf-8').read()
text = text.replace('- dqi: Tony Li (tonylica)', "- dqi 3fb3bafb: konrad (team The Loose Goose), six-anchor selector on Syed Asad Ali's generator; earlier decoder\n  work by Tony Li (tonylica)", 1)
open('/kaggle/working/CREDITS_AND_NOTICE.md', 'w', encoding='utf-8').write(text)
json.dump({'members': MEMBERS, 'dqi_reports': reports}, open('/kaggle/working/manifest.json', 'w'), indent=1)
'''
code = BODY.replace('__FIXTURES__', repr(FIX))
ast.parse(code)
d = root / 'q36c'
d.mkdir(exist_ok=True)
(d / 'build.py').write_text(code, encoding='utf-8')
(d / 'kernel-metadata.json').write_text(json.dumps({
    'id': 'OWNER/gvqcc-claude-q36c', 'title': 'gvqcc-claude-q36c', 'code_file': 'build.py',
    'language': 'python', 'kernel_type': 'script', 'is_private': True, 'enable_gpu': False, 'enable_tpu': False,
    'enable_internet': False, 'dataset_sources': [],
    'kernel_sources': ['OWNER/gvqcc-claude-q36a', 'goodpjw2008/qcc-shorter-chemistry-loaders-lb-33-40293'],
    'competition_sources': ['google-verifiable-quantum-circuit-compilation'], 'model_sources': []}, indent=1))
print('written', d, len(FIX), 'fixtures')
