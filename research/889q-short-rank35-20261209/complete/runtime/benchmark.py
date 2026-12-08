"""Score a real complete 889Q KMB and pair an arbitrary parent and successor by shot.

The two official populations use their own circuit SHA. Every paired population
uses the supplied parent SHA as its seed source. In stratified panels the upstream
generator samples new support positions, nonzero amplitudes and independent public masks.
"""
import argparse
from collections import deque
from contextlib import contextmanager
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import signal
import sys
import traceback

import numpy as np
import kickmix as km

import compact_bits
from io_rows import open_store

HERE=Path(__file__).resolve().parent
OFFICIAL_SHA='f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65'
NATIVE_SHA='d965e0ad42e7e3a147d4b28d6971a517f772dd79795cfc364be2fe9ffe3a7b80'
SALTS={'default':'','notebook':'notebook-verification'}


def atomic_json(path, value):
    part=path.with_suffix(path.suffix+'.new')
    part.write_text(json.dumps(value,indent=2)+'\n')
    os.replace(part,path)


def load_checked(path, expected_sha, output):
    # Retain the same FIFO-based, byte-for-byte native canonical round-trip
    # that was used for the previous full-circuit benchmarks.
    compact_bits.install()
    import sys
    saved=sys.argv
    sys.argv=['benchmark-canonical',str(path),str(HERE/'verify_submission_dqi.py'),
              str(output),'--expected-sha',expected_sha,'--workers','1']
    context={'__name__':'__main__','__file__':str(HERE/'canonical_legacy.py')}
    try:
        text=(HERE/'canonical_legacy.py').read_text().split('from native_panels import panels')[0]
        exec(compile(text,str(HERE/'canonical_legacy.py'),'exec'),context)
    finally:
        sys.argv=saved
    circuit=context['circuit'];official=context['official']
    if circuit.num_qubits!=889 or hashlib.sha256(Path(km.__file__).read_bytes()).hexdigest()!=NATIVE_SHA:
        raise ValueError('unexpected quantum width or KickMix binary identity')
    return circuit,official


class Captured(Exception):
    pass


def upstream_batch(official,circuit,spec,salt,seed_sha,weight):
    run=official._run_parallel
    optimal=official.optimal_dqi_weights
    result=[]
    if weight is not None:
        def one_weight(*args):
            a=np.zeros(spec.max_errors+1)
            a[weight]=1
            return a
        official.optimal_dqi_weights=one_weight
    def capture(fn,tasks,max_workers):
        result.extend([fn,tasks])
        raise Captured()
    official._run_parallel=capture
    try:
        official.verify(circuit,spec,salt=salt,
                        seed=official._initial_seed(seed_sha,salt) if seed_sha else None,max_workers=1)
    except Captured:
        pass
    finally:
        official._run_parallel=run
        official.optimal_dqi_weights=optimal
    if len(result)!=2 or len(result[1])!=400:
        raise RuntimeError('unexpected official task schedule')
    return result


def record(tag,task,batch,official,store,load):
    if load(tag,task[0]) is not None:
        return
    def observe(frame,event,result):
        if event!='return' or frame.f_code is not batch.__code__ or result is None:
            return
        local=frame.f_locals
        sim=local['sim']
        paid=[int(sim.operation_statistics(i).num_toffoli_like) for i in range(256)]
        value=np.flatnonzero(local['val_err']).tolist()
        phase=np.flatnonzero(local['phase_err']).tolist()
        if [len(value),len(phase),sum(paid)]!=list(result[:3]):
            raise ValueError('individual lanes disagree with upstream aggregate')
        plain=local['mbuc']
        dirty=np.zeros(256,dtype=bool)
        for j in range(0,plain.shape[1],128):
            k=min(j+128,plain.shape[1])
            wires=local['mbuc_array'][j*12:k*12]
            dirty|=(sim.read_across_shots(wires)!=official.to_bits(plain[:,j:k],12)).any(axis=0)
        dig=hashlib.sha256()
        for field in ('syndromes','mbuc','phases'):
            dig.update(memoryview(np.ascontiguousarray(local[field])).cast('B'))
        prob=local['weight_probs']
        weights=np.random.default_rng(task[1]).choice(36,256,p=prob).tolist()
        if 'w34' in tag and set(weights)!={34} or 'w35' in tag and set(weights)!={35}:
            raise AssertionError(tag)
        store(tag,task[0],dict(task=list(task),input_hash=dig.hexdigest(),result=result,weight=weights,
              paid_by_shot=paid,value=value,phase=phase,raw_phase=np.flatnonzero(local['phase_flipped']^local['phases']).tolist(),
              wrong_syndrome=np.flatnonzero(local['reg_diff'].any(axis=0)).tolist(),
              wrong_workspace=np.flatnonzero(local['junk'].any(axis=0)).tolist(),wrong_public=np.flatnonzero(dirty).tolist()))
    sys.setprofile(observe)
    try:
        batch(task)
    finally:
        sys.setprofile(None)
    if load(tag,task[0]) is None:
        raise AssertionError((tag,task[0]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kmb',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--sha256',required=True);p.add_argument('--parent-sha',required=True)
    p.add_argument('--run',choices=['all','official','paired','smoke'],default='all')
    p.add_argument('--workers',type=int,default=1);p.add_argument('--worker-limit',type=Path)
    a=p.parse_args()
    for digest in (a.sha256,a.parent_sha):
        if not re.fullmatch(r'[0-9a-f]{64}',digest):p.error('pass the full lowercase SHA-256')
    d=a.output.resolve();d.mkdir(exist_ok=True,parents=True)
    circuit,up=load_checked(a.kmb.resolve(),a.sha256,d)
    ident=dict(sha256=a.sha256,parent_seed_source=a.parent_sha,qubits=circuit.num_qubits,
               classical_bits=circuit.num_bits,instructions=len(circuit),official_sha256=OFFICIAL_SHA,native_sha256=NATIVE_SHA)
    path=d/'identity.json'
    if path.exists() and json.loads(path.read_text())!=ident:
        raise ValueError('output directory has another circuit or parent seed')
    atomic_json(path,ident)
    store,load=open_store(d);spec=up.ProblemSpecDQI.benchmark_instance()
    work=[]
    official_tasks={};fns={}
    for key,salt in SALTS.items():
        if a.run in ('all','paired','smoke'):
            for label,w,stride in [('paired',None,8),('w34',34,50),('w35',35,50)]:
                tag=label+'-'+key
                fn,tasks=upstream_batch(up,circuit,spec,salt,a.parent_sha,w);fns[tag]=fn
                selection=tasks[::stride] if a.run!='smoke' else tasks[:1]
                work.extend((tag,t) for t in selection)
        if a.run in ('all','official','smoke'):
            fn,tasks=upstream_batch(up,circuit,spec,salt,None,None);fns[key]=fn
            official_tasks[key]=tasks
            work.extend((key,t) for t in (tasks if a.run!='smoke' else tasks[:1]))
    # Run the paired batch-zero regressions first to reproduce counterexamples.
    # Prioritize both complete official populations after those first six batches.
    def priority(item):
        tag, task = item
        index = task[0]
        if tag not in SALTS and index == 0:
            return (0, index, tag)
        return (1 if tag in SALTS else 2, index, tag)
    work.sort(key=priority)
    pending=deque((tag,t) for tag,t in work if load(tag,t[0]) is None)
    print('remaining',len(pending),flush=True)
    limit=a.workers;active={};retries=0;last=None
    if os.environ.get('GVQ_SINGLE_PROCESS')=='1':
        # A single native process can run with less memory than even one forked
        # worker after loading a multi-gigabyte circuit.
        while pending:
            tag,t=pending.popleft()
            record(tag,t,fns[tag],up,store,load)
            import gc, ctypes
            gc.collect()
            ctypes.CDLL(None).malloc_trim(0)
            if len(pending)%4==0:
                usage=[line for line in Path('/proc/self/status').read_text().splitlines() if line.startswith(('VmRSS:', 'VmHWM:'))]
                print('pending',len(pending),*usage,flush=True)
            if a.worker_limit and int(a.worker_limit.read_text().split()[0])>1:
                break
    while pending or active:
        if a.worker_limit is not None:
            current=a.worker_limit.read_text().strip()
            if current!=last:
                last=current;limit=max(1,min(a.workers,int(current.split()[0])))
        while pending and len(active)<limit:
            chunk=[pending.popleft() for _ in range(min(len(pending),8))]
            pid=os.fork()
            if pid==0:
                try:
                    for tag,t in chunk:record(tag,t,fns[tag],up,store,load)
                except BaseException:
                    traceback.print_exc();os._exit(1)
                os._exit(0)
            active[pid]=chunk
        pid,status=os.waitpid(-1,0);chunk=active.pop(pid);code=os.waitstatus_to_exitcode(status)
        if code:
            if code!=-signal.SIGKILL:
                raise RuntimeError(f'worker exited {code}')
            retries+=1;limit=max(1,limit-1)
            pending.extendleft(reversed([(tag,t) for tag,t in chunk if load(tag,t[0]) is None]))
            if retries>=8:
                raise RuntimeError('native workers repeatedly killed, preserve receipts and resume with available memory')
    for tag,salt in SALTS.items():
        if tag not in official_tasks or a.run=='smoke':
            continue
        results=[load(tag,t[0]) for t in official_tasks[tag]]
        assert len(results)==400
        def replay(fn,tasks,max_workers):
            assert [r['task'] for r in results]==[list(t) for t in tasks]
            return [r['result'] for r in results]
        old=up._run_parallel;up._run_parallel=replay
        try:
            verdict=up.verify(circuit,spec,salt=salt,max_workers=1)
        except AssertionError as exc:
            if 'phase_errors=' not in str(exc) or 'value_errors=' not in str(exc):raise
            verdict={'status':'FAIL','reason':str(exc)}
        finally:
            up._run_parallel=old
        atomic_json(d/('official-'+tag+'.json'),verdict)
        print(tag,verdict,flush=True)

if __name__=='__main__':main()
