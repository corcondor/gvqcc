"""Run the unmodified official native closure for each of the 800 own-hash tasks."""
from collections import deque
import hashlib
import json
import os
from pathlib import Path
import signal
import sys
import time
import traceback

import kickmix as km
import numpy as np
from io_rows import open_store
from native_load import args, circuit, official, raw_hash

spec=official.ProblemSpecDQI.benchmark_instance()
save,fetch=open_store(args.output)
identity=dict(sha256=raw_hash,num_qubits=circuit.num_qubits,num_bits=circuit.num_bits,instructions=len(circuit),
              native_sha256=hashlib.sha256(Path(km.__file__).read_bytes()).hexdigest(),
              official_sha256=hashlib.sha256(args.official.read_bytes()).hexdigest())
if identity['native_sha256']!='d965e0ad42e7e3a147d4b28d6971a517f772dd79795cfc364be2fe9ffe3a7b80':
    raise ValueError('wrong native binary')
f=args.output/'identity.json'
if f.exists() and json.loads(f.read_text())!=identity:raise ValueError('checkpoint belongs to a different circuit')
f.write_text(json.dumps(identity,indent=2)+'\n')
salts={'default':'','notebook':'notebook-verification'}
batches={}
tasks_by_salt={}
weights=official.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
class Scheduled(Exception):pass
for tag,salt in salts.items():
    def receive(fn,tasks,max_workers=None):
        batches[tag]=fn
        tasks_by_salt[tag]=tasks
        raise Scheduled
    official._run_parallel=receive
    try:official.verify(circuit,spec,salt=salt,max_workers=1)
    except Scheduled:pass


def execute(tag,task):
    old=fetch(tag,task[0])
    if old:
        if old['task']!=list(task):raise ValueError('seed mismatch')
        return
    code=batches[tag].__code__
    def receipt(frame,event,out):
        if event!='return' or frame.f_code is not code or out is None:return
        loc=frame.f_locals
        sim=loc['sim']
        raw=loc['phase_flipped']^loc['phases']
        masks=(sim.read_across_shots(loc['mbuc_array'])!=official.to_bits(loc['mbuc'],spec.degree)).any(axis=0)
        value=loc['val_err']
        flags={'syndrome':loc['reg_diff'].any(axis=0),'workspace':loc['junk'].any(axis=0),'mask':masks,'raw_phase':raw,'value':value,'scored_phase':loc['phase_err']}
        if not np.array_equal(value,flags['syndrome']|flags['workspace']) or not np.array_equal(loc['phase_err'],raw & ~value):raise ValueError('native flags')
        paid=[int(sim.operation_statistics(i).num_toffoli_like) for i in range(256)]
        if sum(paid)!=out[2] or sum(out[3].get(op,0) for op in ('CCX','CCZ','CSWAP'))!=out[2]:raise ValueError('paid accounting')
        digest=hashlib.sha256()
        for k in ('syndromes','mbuc','phases'):digest.update(memoryview(np.ascontiguousarray(loc[k])).cast('B'))
        row=dict(task=list(task),input_phase_sha256=digest.hexdigest(),paid=paid,
                 weights=np.random.default_rng(task[1]).choice(36,256,p=weights).tolist(),
                 errors={k:np.flatnonzero(v).tolist() for k,v in flags.items()},upstream_result=out)
        save(tag,task[0],row)
    sys.setprofile(receipt)
    try:batches[tag](task)
    finally:sys.setprofile(None)


def run(work,workers):
    pending=deque((tag,task,0) for tag,task in work)
    children={}
    done=0
    try:
        while pending or children:
            while pending and len(children)<workers:
                tag,task,attempt=pending.popleft()
                pid=os.fork()
                if pid==0:
                    try:execute(tag,task)
                    except BaseException:
                        traceback.print_exc();os._exit(71)
                    os._exit(0)
                children[pid]=(tag,task,attempt)
            pid,status=os.wait()
            tag,task,attempt=children.pop(pid)
            code=os.waitstatus_to_exitcode(status)
            if code==0:
                done+=1
                if done%16==0:print('completed',done,'of',len(work),flush=True)
            elif code==-signal.SIGKILL and attempt<7:
                workers=max(1,workers-1)
                pending.append((tag,task,attempt+1))
                print('memory retry, workers',workers,flush=True)
                if not children:time.sleep(2)
            else:raise RuntimeError((tag,task[0],code))
    finally:
        for pid in children:
            try:os.kill(pid,signal.SIGTERM)
            except ProcessLookupError:pass
        for pid in children:
            try:os.waitpid(pid,0)
            except ChildProcessError:pass


format_path=args.output/'format.json'
format_name='field-elements-and-phase/v1'
if format_path.exists() and json.loads(format_path.read_text())!=format_name:
    raise ValueError('use a separate run_full.sh directory from the fixed-input scorer')
if not format_path.exists():
    for test_tag in salts:
        for test_task in tasks_by_salt[test_tag]:
            test_row=fetch(test_tag,test_task[0])
            if test_row is None:continue
            test_hash=hashlib.sha256()
            sample=official.sample_shots(spec,official.FieldTables(km.GF2Field(12)),np.random.default_rng(test_task[1]),256,weights)
            for arr in sample:test_hash.update(memoryview(np.ascontiguousarray(arr)).cast('B'))
            if test_row['input_phase_sha256']!=test_hash.hexdigest():
                raise ValueError('use a separate run_full.sh directory from the fixed-input scorer')
            break
    format_path.write_text(json.dumps(format_name)+'\n')

start=int(os.environ.get('GVQ_START','0')); stop=int(os.environ.get('GVQ_STOP','400'))
if not 0<=start<=stop<=400:raise ValueError('invalid batch range')
work=[]
for i in range(start,stop):
    for tag in salts:
        task=tasks_by_salt[tag][i]
        old=fetch(tag,task[0])
        if old is None:work.append((tag,task))
        elif old['task']!=list(task):raise ValueError('checkpoint seed mismatch')
print('missing',len(work),'workers',args.workers,flush=True)
if os.environ.get('GVQ_REVERSE') == '1': work.reverse()
run(work,args.workers)
for tag,salt in salts.items():
    rows=[fetch(tag,t[0]) for t in tasks_by_salt[tag]]
    if any(r is None for r in rows):continue
    def stored(fn,tasks,max_workers=None):
        if [list(t) for t in tasks]!=[r['task'] for r in rows]:raise ValueError('seeds during aggregation')
        return [r['upstream_result'] for r in rows]
    official._run_parallel=stored
    try:score=official.verify(circuit,spec,salt=salt,max_workers=1)
    except AssertionError as error:
        if 'phase_errors=' not in str(error):raise
        score={'status':'FAIL','error':str(error)}
    (args.output/f'official-{tag}.json').write_text(json.dumps(score,indent=2)+'\n')
    print(tag,score,flush=True)
