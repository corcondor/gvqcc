"""Execute two official salted panels sequentially, sharing only the reference read."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from dfthcsos.verify import evaluate_circuits, load_inputs, load_tree_edges, rejection_reason
from dfthcsos.scoreinfra.circuits import SHOTS_PER_ADDRESS
from importlib.metadata import version

def pins(folder):
    return {p.name:hashlib.file_digest(p.open('rb'),'sha256').hexdigest() for p in
            [folder/'submission.npz',*[folder/f'angle_k_{k}.kmb' for k in range(15)]]}

def run(folder,out,fresh):
    out.mkdir(parents=True,exist_ok=True)
    before=pins(folder)
    inp=load_inputs(folder/'submission.npz');edges=load_tree_edges(None,folder)
    with np.load(folder/'submission.npz') as z: target=z['angle_words']
    for key,salt in [('default',''),('fresh',fresh)]:
        result=evaluate_circuits(inp,folder,edges,salt=salt)
        reason=rejection_reason(result['metrics'],result['resources'])
        differences=int(np.count_nonzero(result['angle_words']!=target))
        if differences:
            raise ValueError(f'{differences} unexpected angle words')
        if pins(folder)!=before:raise ValueError('inputs changed during simulation')
        record=dict(algorithm='dfthcsos.verify.evaluate_circuits',kickmix_version=version('kickmix'),
                    salt=salt,status='FAIL' if reason else 'PASS',reason=reason,
                    score=None if reason else float(result['score']),
                    verified_shots=result['verified_shots'],shots_per_address=SHOTS_PER_ADDRESS,
                    submission_sha256=result['submission_sha256'],inputs_sha256=before,
                    word_mismatches=differences,metrics=result['metrics'],resources=result['resources'])
        (out/f'official_{key}.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
        print(key,record['status'],record['verified_shots'],record['reason'],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('family',type=Path);p.add_argument('out',type=Path);p.add_argument('fresh_salt')
    a=p.parse_args();run(a.family,a.out,a.fresh_salt)
