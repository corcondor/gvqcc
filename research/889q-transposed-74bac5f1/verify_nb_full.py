import sys, os, hashlib, json, time, concurrent.futures as cf, multiprocessing as mp
sys.path.insert(0,'/tmp/rawwork/frac/work/restart/source/runtime')
import verify_submission_dqi as v
import kickmix as km
import importlib.metadata as md
p='/tmp/rawwork/candidate.kmb'
expected='74bac5f1a66e066bc0e2594ac300519010dbc208be30d207683c5280496203e3'
def hashfile(p):
    with open(p,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
assert hashfile(p)==expected
print('Native kickmix',md.version('kickmix'),'load',flush=True)
c=km.Circuit.from_file(p,format='kmb')
print('loaded',c.num_qubits,flush=True)
tmp='/tmp/rawwork/canonical-notebook-full.kmb'
c.to_file(tmp,format='kmb')
h=hashfile(tmp)
assert h==expected,h
os.remove(tmp)
print('canonical SHA verified',h,flush=True)
v._circuit_sha256=lambda circuit:h
def logged_parallel(fn,tasks,max_workers):
    # Only scheduling/logging differs; original task closure, RNG and aggregation unchanged.
    v._WORKER_FN=fn
    rows=[]
    try:
        with cf.ProcessPoolExecutor(max_workers=2,mp_context=mp.get_context('fork')) as pool:
            for i,r in enumerate(pool.map(v._call_worker,tasks,chunksize=1)):
                rows.append(r)
                print('batch',i+1,'value',r[0],'phase',r[1],'paid',r[2],flush=True)
    finally: v._WORKER_FN=None
    return rows
v._run_parallel=logged_parallel
spec=v.ProblemSpecDQI.benchmark_instance(num_shots=102400)
for salt in ('notebook-verification',):
    print('SALT',repr(salt),flush=True)
    try:
        r=v.verify(c,spec,salt=salt,batch_size=256,max_workers=2)
        print('RESULT',json.dumps(r),flush=True)
    except Exception as e:
        print('FAIL',repr(e),flush=True)
