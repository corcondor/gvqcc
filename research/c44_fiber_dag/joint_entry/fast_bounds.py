"""Fast all-coefficient lower bounds by deleting old columns and inserting new ones.

All computations are numerical. Dense QR recomputation on the strongest retained
candidate checks the Schur result independently. Does not certify E1 feasibility.
"""
import argparse,json
from pathlib import Path
import numpy as np
import scipy.linalg as la
from donor_screen import packed

def run(z,ref,recipes,out):
    P=packed(z['angle_words'],z['tree_edges']);h=ref['h0']
    Q,R=la.qr(P,mode='economic',check_finite=False)
    inv=la.solve_triangular(R,np.eye(R.shape[0]),check_finite=False)
    dualGram=inv@inv.T
    hd=inv@(Q.T@h);res=h-Q@(Q.T@h);base=res@res
    results=[]
    for block in range(0,len(recipes),180):
        items=recipes[block:block+180];ww=[];index={};parts=[]
        for rec in items:
            idx=[]
            for w in rec['words']:
                u=tuple(w)
                if u not in index:index[u]=len(ww);ww.append(u)
                idx.append(index[u])
            parts.append(idx)
        V=packed(np.asarray(ww),z['tree_edges']);C=Q.T@V;rh=V.T@res
        for rec,tags in zip(items,parts):
            ix=rec['rows'];ii=np.ix_(ix,ix)
            B=V[:,tags];E=C[:,tags];S=dualGram[ii]
            dy=hd[ix];Z=inv[ix]@E
            yy=la.solve(S,np.column_stack([dy,Z]),assume_a='pos',check_finite=False)
            RR=base+dy@yy[:,0]
            H=B.T@B-E.T@E+Z.T@yy[:,1:]
            g=rh[tags]+Z.T@yy[:,0]
            delta=la.lstsq((H+H.T)/2,g,cond=1e-12,check_finite=False)[0]
            bound=1000*np.sqrt(max(0.,RR-g@delta))
            results.append(dict(id=rec['id'],bank=rec['bank'],rows=ix,e1_lower_mha=float(bound)))
        if block%900==0:
            print(block,len(recipes),'below_20',sum(x['e1_lower_mha']<20 for x in results),flush=True)
    results.sort(key=lambda r:r['e1_lower_mha'])
    idx={r['id']:r for r in recipes};checks=[]
    for rr in (results[0],results[min(4,len(results)-1)],results[-1]):
        rec=idx[rr['id']];B=P.copy();B[:,rec['rows']]=packed(np.array(rec['words']),z['tree_edges'])
        q,_=la.qr(B,mode='economic',check_finite=False);true=1000*la.norm(h-q@(q.T@h))
        checks.append([rr['id'],rr['e1_lower_mha'],true])
        if abs(rr['e1_lower_mha']-true)>1e-4:raise ValueError(('failed direct check',checks))
    out.write_text(json.dumps(dict(parent_floor=float(1000*np.sqrt(base)),below_20=sum(x['e1_lower_mha']<20 for x in results),dense_qr_checks=checks,results=results),separators=(',',':')))
    print('DONE',len(results),sum(x['e1_lower_mha']<20 for x in results),checks,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for k in ('parent','reference','recipes','out'):p.add_argument(k,type=Path)
 a=p.parse_args();run(np.load(a.parent),np.load(a.reference),json.loads(a.recipes.read_text()),a.out)
