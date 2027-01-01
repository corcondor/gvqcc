"""Check all A9G3 single ±1 moves for E1, E2, gap and effective lambda before selection."""
import argparse
import hashlib
import multiprocessing as mp
import time
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linear_sum_assignment
from pairs import (prepare,reference,measure,decode,trial_words,project,pack,symmetric,
                    changes,exact_delta,ref,m,TOL)

def setup(source,refs):
    global h,V,H,W,Z,base,offset,lam0,parent,params
    data,S,beta,F=refs
    params=dict(np.load(source))
    h=prepare(source,refs)
    W=h['W'];Z=params['H2_I']-W.sum(1)
    base=m.lambda_h2(W,Z)
    V=decode(params['angle_words'][:76],h['edges'])
    H=m.build_h1_prime(data['h1_thc'],S,beta,data['electrons'],Z,
                       symmetric(W.transpose(0,2,1)@h['D']))
    offset=ref.UPPER_ENERGY-data['ecore']+data['electrons']*beta+.5*np.sum(Z**2)
    parent=measure(params['angle_words'],W,Z,h['edges'],refs)
    lam0=parent['lambda_eff']

def row_candidates(row,indices):
    g,b=divmod(row,127)
    v=decode(trial_words(h['words'][row],indices),h['edges'])
    _,p,s=project(v,h['U'][g],h['inv'][g],b)
    ds=(pack(v)-p@h['D'][g])/s[:,None]
    p[:,b]-=1
    wt=W[g,b]
    Hdiff=-float(wt@Z[g])*symmetric(ds)
    local=m.lambda_h2(W[g:g+1],Z[g:g+1])
    for i,idx in enumerate(indices):
        new=W[g]-np.outer(p[i],wt)/s[i]
        dl=m.lambda_h2(new[None],Z[g:g+1])-local
        yield Hdiff[i],dl,ds[i],new

def physical(dh,dl):
    mat=H+dh
    e,Q=np.linalg.eigh(mat)
    j=linear_sum_assignment(-abs(V@Q))[1]
    e1=np.linalg.norm((V.T*e[j])@V-mat)
    gap=offset+np.sum(abs(e)-e)
    Lam=np.sum(abs(e))+base+dl
    eff=np.sqrt(gap*(2*Lam-gap))
    return float(e1),float(gap),float(Lam),float(eff)

def analyze(row):
    candidates=np.arange(150)
    deltas=exact_delta(h,row,candidates)
    # Include even roundoff-sized contenders at the E2 threshold.
    passed=candidates[parent['error_2']**2+deltas<=.02**2+1.e-15]
    records=[]
    if len(passed):
        for j,(dh,dl,d,w) in zip(passed,row_candidates(row,passed)):
            records.append((row,int(j),float(deltas[j]),*physical(dh,dl),float(np.linalg.norm(d))))
    return records

def march(workers,out):
    start=time.time()
    total=0
    with mp.get_context('fork').Pool(workers) as pool,Path(out).open('w') as fw:
        for i,batch in enumerate(pool.imap(analyze,range(1143),chunksize=3)):
            total+=len(batch)
            print(json.dumps(batch,separators=(',',':')),file=fw)
            if i%120==0:
                fw.flush()
                print(i,total,round(time.time()-start,3),flush=True)
    print("done",total,time.time()-start,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('output')
    p.add_argument('--workers',type=int,default=2)
    args=p.parse_args()
    setup(args.source,reference())
    march(args.workers,args.output)

