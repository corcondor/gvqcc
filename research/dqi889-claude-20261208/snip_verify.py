# Appended after a build: run the unchanged official DQI verifier on a circuit at several salts and log the numbers.
# usage inside a kernel: official_dqi(path_to_kmb, ['', 'notebook-verification', 'fresh-<hex>'], label)
RUNNER = r'''
import sys, json
sys.path[:0] = [sys.argv[1], sys.argv[1] + '/../kickmix', sys.argv[2]]
import kickmix as km
import verify_submission_dqi as V
c = km.Circuit.from_file(sys.argv[3], format='kmb')
kw = dict(salt=sys.argv[4])
if sys.argv[4].startswith('of:'):          # paired control: replay the inputs of another (circuit sha, salt)
    _, sha_, salt_ = sys.argv[4].split(':', 2)
    kw = dict(seed=V._initial_seed(sha_, salt_))
try:
    rep = V.verify(c, V.ProblemSpecDQI.benchmark_instance(), max_workers=int(sys.argv[5]), **kw)
    rep.pop('shot_operation_counts', None)
except (AssertionError, ValueError) as ex:
    rep = {'status': 'FAIL', 'error': str(ex)[:2000]}
print('RESULT ' + json.dumps(rep, default=str), flush=True)
'''


def official_dqi(kmb, salts, label, workers=2):
    comp = find_comp()
    vdir = os.path.join(comp, 'verifiers', 'dqi')
    rt = '/tmp/rt'
    os.makedirs(rt, exist_ok=True)
    for p in glob.glob(comp + '/**/kickmix*.so', recursive=True):
        shutil.copy(p, rt)
    runner = os.path.join(TMP, 'dqi_runner.py')
    with open(runner, 'w') as f:
        f.write(RUNNER)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([rt, os.path.join(comp, 'verifiers'), vdir]))
    out = {}
    for salt in salts:
        t = time.time()
        p = subprocess.run([sys.executable, runner, rt, vdir, kmb, salt, str(workers)], env=env,
                           cwd=os.path.join(comp, 'verifiers'), capture_output=True, text=True)
        line = [l for l in p.stdout.splitlines() if l.startswith('RESULT ')]
        rep = json.loads(line[-1][7:]) if line else {'status': 'NO_REPORT', 'rc': p.returncode, 'stderr': p.stderr[-1500:]}
        rep['seconds'] = round(time.time() - t)
        out[salt] = rep
        log('OFFICIAL', label, repr(salt), json.dumps({k: rep.get(k) for k in ('status', 'score', 'value_errors', 'phase_errors',
            'toffoli_count', 'num_qubits', 'reaction_depth', 'circuit_sha256', 'seconds', 'error') if k in rep}))
        with open(os.path.join(OUT, 'official_' + label + '.json'), 'w') as f:
            json.dump(out, f, indent=1, default=str)
    return out
