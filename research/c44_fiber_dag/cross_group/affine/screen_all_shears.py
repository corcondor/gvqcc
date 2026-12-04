"""Fixed primal-independent dual-pair tests for every enumerated address permutation.

A pair of biorthogonal atoms i,j landing in different groups annihilates every
allowable group Gram model, regardless of coefficients/rank. The symmetric
dyad u_i u_j^T + u_j u_i^T gives an immediate test. Several such dyads give
an optimized joint certificate via their small Gram matrix.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed

def run(parent,reference,patterns,output):
    with np.load(parent) as npz:
        groups,rows,_=npz['W'].shape
        D=packed(npz['angle_words'][76:],npz['tree_edges'])
    Q,R=la.qr(D,mode='economic',check_finite=False)
    F=np.load(reference)['F'];B=Q.T@(F@Q)
    base=la.norm(F-Q@B@Q.T)**2
    del F,Q,D
    U=la.solve_triangular(R.T,np.eye(len(R)),lower=True,check_finite=False)
    U/=la.norm(U,axis=0)
    gram=U.T@U
    score=U.T@(B@U)
    I,J=np.triu_indices(len(R),k=1)
    strength=2*score[I,J]**2/(1+gram[I,J]**2)
    order=np.argsort(-strength);I=I[order];J=J[order];strength=strength[order]
    cases=json.loads(patterns.read_text())['results']
    orig=np.arange(len(R))//rows
    results=[];single=0;by_signature={}
    for case in cases:
        ids=np.array(case['left'])-76;other=((ids+76)^case['d'])-76
        grouping=orig.copy();grouping[ids]=orig[other];grouping[other]=orig[ids]
        sig=grouping.astype('int8').tobytes()
        if sig not in by_signature:
            limit=2048
            while True:
                hit=np.flatnonzero(grouping[I[:limit]]!=grouping[J[:limit]])
                if len(hit)>=96 or limit>=len(I):break
                limit*=2
            selected=hit[:96];p=I[selected];q=J[selected]
            lo=float(1000*np.sqrt(base+strength[selected[0]]))
            best=lo;used=1
            if best<=20.1:
                for take in (12,36,96):
                    x=p[:take];y=q[:take];t=2*score[x,y]
                    H=2*(gram[np.ix_(x,x)]*gram[np.ix_(y,y)]+gram[np.ix_(x,y)]*gram[np.ix_(y,x)])
                    w=la.solve(H,t,assume_a='pos',check_finite=False)
                    energy=(w@t)**2/(w@H@w)
                    best=max(best,float(1000*np.sqrt(base+energy)))
                    used=take
                    if best>20.1:break
            by_signature[sig]=(lo,best,used)
        lo,best,used=by_signature[sig];single+=(lo>20)
        results.append(dict(d=case['d'],mask=case['control'],bias=case['bias'],
                            transferred_pairs=case['pair_count'],single_lower_mha=lo,
                            joint_lower_mha=best,witnesses_used=used))
    output.write_text(json.dumps(dict(float64=True,global_outside_mha=1000*np.sqrt(base),
        patterns=len(results),ordered_partitions=len(by_signature),single_exclusions=single,
        joint_exclusions=sum(v['joint_lower_mha']>20 for v in results),
        distinct_partition_exclusions=sum(z[1]>20 for z in by_signature.values()),results=results),indent=2)+'\n')
    print('cases',len(results),'single',single,'combined',sum(v['joint_lower_mha']>20 for v in results),
          'unique',len(by_signature),'range',min(z[1] for z in by_signature.values()),
          max(z[1] for z in by_signature.values()),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['parent','reference','patterns','output']:p.add_argument(n,type=Path)
    a=p.parse_args();run(a.parent,a.reference,a.patterns,a.output)
