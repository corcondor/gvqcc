"""Replay pinned upstream Native batch closures, checking full output and input hashes."""
from pathlib import Path
import hashlib
import json
import os
import sys

from benchmark import upstream_batch, record
from io_rows import open_store
from native_load import args, circuit, official, raw_hash

here=Path(__file__).resolve().parent
ref=json.loads((here/'official-counterexamples.json').read_text())
import kickmix as km
if hashlib.sha256(Path(km.__file__).read_bytes()).hexdigest()!=ref['native_binary_sha256']:
    raise ValueError('unexpected native KickMix binary')
spec=official.ProblemSpecDQI.benchmark_instance()
save,fetch=open_store(args.output)
summary={}
for w in ref['witnesses']:
    salt=w['salt'];tag='default' if not salt else 'notebook'
    call,tasks=upstream_batch(official,circuit,spec,salt,ref['circuit_sha256'],None)
    i=w['batch_start'];task=tasks[i//256]
    if list(task)!=[i,int(w['data_seed']),int(w['measurement_seed'])]:raise ValueError('historical seed schedule')
    record('matched-'+tag,task,call,official,save,fetch);a=fetch('matched-'+tag,i)
    if a['input_hash']!=w['input_sha256']:raise ValueError('historical input content')
    def totals(a):
        return dict(shots=len(a['paid_by_shot']),wrong_syndrome=a['wrong_syndrome'],wrong_workspace=a['wrong_workspace'],wrong_public=a['wrong_public'],wrong_raw_phase=a['raw_phase'],wrong_scored_phase=a['phase'],mean_paid=sum(a['paid_by_shot'])/len(a['paid_by_shot']))
    result=totals(a);result.update(original_lane=w['lane'],original_lane_phase_error=w['lane'] in a['raw_phase'],original_lane_paid=a['paid_by_shot'][w['lane']],input_sha256=w['input_sha256'])
    summary['matched-'+tag]=result
    own,own_tasks=upstream_batch(official,circuit,spec,salt,None,None)
    record('own-'+tag,own_tasks[0],own,official,save,fetch);summary['own-'+tag]=totals(fetch('own-'+tag,0))
    receipt={'candidate':raw_hash,'comparison_reference':ref['circuit_sha256'],'batches':summary}
    (args.output/'native-replay.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(tag,json.dumps(result),flush=True)
