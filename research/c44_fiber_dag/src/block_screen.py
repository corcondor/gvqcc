"""Exact local best rank-C block for every single donor assignment.
Fix all other physical factors. In the 128-space spanned by the old group
and donor, replace the source dual by its rotated donor direction, compress
the residual target and retain its C largest positive eigenvalues.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed

def screen(source,extended,domains,reference):
    z=np.load(source); w=z['W'];R,B,C=w.shape
    f=np.load(reference)['F'];words=np.load(extended)['words']
    donors=np.asarray(json.loads(domains.read_text())['extra'])
    a=packed(words,z['tree_edges']);d=a[:,76:len(z['angle_words'])].reshape(len(f),R,B).transpose(1,0,2)
    xx=d@w;xflat=np.concatenate(xx,axis=1);res=f-xflat@xflat.T;f2=np.sum(res**2)
    records=[]
    for r in range(R):
        q,l=la.qr(d[r],mode='economic');x=xx[r];y=q.T@x
        old=q.T@(res@q)+y@y.T
        # Evaluate the constant without subtracting large ambient norms.
        base=f2+2*np.sum(x*(res@x))+np.sum((x.T@x)**2)
        dual=la.solve_triangular(l.T,np.eye(B),lower=True);dual/=np.linalg.norm(dual,axis=0)
        u=a[:,donors];coord=q.T@u;u=u-q@coord;rho=np.linalg.norm(u,axis=0);u/=rho
        cross=q.T@(res@u);last=np.sum(u*(res@u),axis=0)
        for h in range(B):
            e=dual[:,h];v=e.copy();v[-1]+=np.copysign(1.,v[-1]);v/=np.linalg.norm(v)
            # Reflect u=e into the last coordinate.
            ke=old@e;fv=old@v
            h_old=old-2*np.outer(v,fv)-2*np.outer(fv,v)+4*(v@fv)*np.outer(v,v)
            h_cross=cross-2*np.outer(v,v@cross)
            alpha=e@coord;s=np.hypot(alpha,rho);ce=alpha/s;cu=rho/s
            cross_e=(ke-2*v*(v@ke))[:-1]
            o=np.empty((B,B));o[:-1,:-1]=h_old[:-1,:-1]
            for k,donor in enumerate(donors):
                o[:-1,-1]=o[-1,:-1]=ce[k]*cross_e+cu[k]*h_cross[:-1,k]
                o[-1,-1]=ce[k]**2*(e@ke)+2*ce[k]*cu[k]*(e@cross[:,k])+cu[k]**2*last[k]
                ev=la.eigvalsh(o,subset_by_index=[B-C,B-1],check_finite=False)
                error=1000*np.sqrt(max(0,base-np.sum(np.maximum(ev,0)**2)))
                records.append(dict(group=r,address=int(76+r*B+h),donor=int(donor),e2_block_mha=float(error)))
        print(r,min(z['e2_block_mha'] for z in records if z['group']==r),flush=True)
    records.sort(key=lambda z:z['e2_block_mha'])
    return dict(base_mha=1000*float(np.sqrt(f2)),candidates=len(records),top=records[:100],group_best=[next(z for z in records if z['group']==r) for r in range(R)])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ['source','extended','domains','reference','output']:p.add_argument(n,type=Path)
    a=p.parse_args();r=screen(a.source,a.extended,a.domains,a.reference);a.output.write_text(json.dumps(r,indent=2))
