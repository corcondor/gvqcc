"""Mixed-rank ANGLE QROM pilot, same DFTHC and XOR ABI, no adoption.

Dense output lanes use paired rank factorization. Sparse low-feature lanes use
factorization of each low-coordinate slice into high-control x output-code
directions. Equal output directions are packed into a single Toffoli. Both
channels share the same low/high reversible feature cache in one KMB.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from collections import defaultdict
from pathlib import Path

import kickmix as km
import numpy as np

from tensorqrom_generated import anf_tensor, build_circuit, mixed_of, per_output, rank_factor
from dfthcsos.verify import verify

ROOT = Path('gvq_next/audit3185/bundle/dfthcsos')
PARENT = 'b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0'
M = 4

def sha(x: bytes) -> str:
    return hashlib.sha256(x).hexdigest()

def packed(bits):
    return sum(int(bit) << i for i,bit in enumerate(bits))

def choose_channels(C, limit):
    x = C[1:, 1:, :]
    active = x.any(axis=1).sum(axis=0)
    return [o for o, n in enumerate(active) if 0 < n <= limit]

def sparse_terms(C, os):
    x = C[1:, 1:, :]
    # Factor each high x output slice and route rows through shared basis.
    # Regroup all decomposed rank-one terms by exact output-code direction.
    pats = defaultdict(list)
    for l in range(x.shape[0]):
        rows = [packed(row[os]) for row in x[l]]
        basis, weights = rank_factor(rows)
        for i, d in enumerate(basis):
            h = sum(1<<j for j,c in enumerate(weights) if c>>i&1)
            s = sum(1<<os[j] for j in range(len(os)) if d>>j&1)
            pats[s].append((1<<l,h))
    terms = []
    for s,v in sorted(pats.items()):
        # Same low feature OR same high feature can be merged for free.
        rows = {}
        for a,b in v:
            rows[a] = rows.get(a,0)^b
        v=[(a,b) for a,b in rows.items() if b]
        for i in range(0,len(v),2):
            a,b=v[i]
            c,e=v[i+1] if i+1<len(v) else (0,0)
            terms.append((a,b,c,e,s))
    return terms

def dense_terms(C, os):
    if not os: return []
    return [(a,b,c,d,sum(1<<os[j] for j in range(len(os)) if s>>j&1))
            for a,b,c,d,s in per_output(C[:,:,os])]

def plan(C, sparse):
    dense = [o for o in range(C.shape[-1]) if o not in sparse]
    ts = dense_terms(C,dense)+sparse_terms(C,sparse)
    assert np.array_equal(mixed_of(ts,C.shape[0]-1,C.shape[1]-1,C.shape[2]), C[1:,1:,:])
    return ts

def materialize(c, dest):
    if dest is None:
        fd=os.memfd_create('mixed-qrom.kmb')
        p=f'/proc/self/fd/{fd}'
    else:
        fd=None
        p=str(dest)
    c.to_file(p,format='kmb')
    actual=km.Circuit.from_file(p,format='kmb')
    js=sha(Path(p).read_bytes())
    if fd is not None: os.close(fd)
    return actual,js

def run(root, destination, certify=True):
    npz=root/'submission.npz'
    assert sha(npz.read_bytes())==PARENT
    a=np.load(npz)
    w=a['angle_words']
    d=w^np.pad(w[:,:-5],((0,0),(5,0)))
    report={'factorization_sha256':PARENT,'gates_by_bank':[],'validation':[]}
    parent=[]; family=[]; control=[]; pure_sparse=[]
    if destination: destination.mkdir(parents=True,exist_ok=True)
    for k in range(15):
        delta=d[:,5*k:5*(k+1)]
        C=anf_tensor(delta,7,M)
        # Compare different degrees of sparsity, not merely different seeds.
        opts=[]
        for lim in (0,1,2,4,8,15):
            cs=choose_channels(C,lim)
            ts=plan(C,cs)
            opts.append((len(ts),lim,ts,cs))
        _,lim,ts,cs=min(opts,key=lambda t:(t[0],t[1]))
        # Explicit hybrid even if that bank's best result is uniform.
        mixlim=2
        mixed=plan(C,choose_channels(C,mixlim))
        p=root/f'angle_k_{k}.kmb'
        parent.append(km.Circuit.from_file(p,format='kmb'))
        rec={'bank':k,'parent_paid':parent[-1].operation_statistics().num_toffoli_like,
             'parent_KMB_SHA256':sha(p.read_bytes()),'lim':lim,
             'sparse_lanes_hybrid':choose_channels(C,mixlim),
             'plan_paid_mixed_products':[(i,n,len(s)) for n,i,_,s in opts]}
        for name,terms,lst in [('adaptive',ts,family),('dense',opts[0][2],control),('sparse',opts[-1][2],pure_sparse),('mixed',mixed,None)]:
            c=build_circuit(delta,terms,11,7,M)
            c,h=materialize(c,destination/f'{name}_angle_k_{k}.kmb' if destination else None)
            stats=c.operation_statistics()
            rec[name]={'q':c.num_qubits,'ccx':stats.num_toffoli_like,'ops':stats.num_instructions,'KMB_SHA256':h}
            if lst is not None: lst.append(c)
        print(json.dumps(rec),flush=True)
        report['gates_by_bank'].append(rec)
    if certify:
        for salt in ('','notebook-verification'):
            ans=verify(family,npz,a['tree_edges'],salt=salt)
            report['validation'].append({'salt':salt,'receipt':ans})
            print('VALIDATED',json.dumps(report['validation'][-1]),flush=True)
    if destination: (destination/'receipt.json').write_text(json.dumps(report,indent=2)+'\n')
    print('SUMMARY',json.dumps(report),flush=True)
    return report

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--parent',type=Path,default=ROOT)
    parser.add_argument('--out',type=Path)
    parser.add_argument('--quick',action='store_true')
    args=parser.parse_args()
    run(args.parent,args.out,not args.quick)
