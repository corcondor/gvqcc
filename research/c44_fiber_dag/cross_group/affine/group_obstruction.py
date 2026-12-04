"""Bound the two-body error under arbitrary symmetric coefficients in each group.

For D=QR and B=Q^T FQ, the fixed residual outside col(Q) is orthogonal to
the representable density matrices. Duals of the atoms in group g annihilate
every other group. Thus a representable Gram matrix maps their span into
the group's primal span. The component of B violating this condition gives
another orthogonal error term. This bound is numerical (LAPACK).
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed

def bound(file, reference):
    with np.load(file) as z:
        raw=packed(z['angle_words'][76:],z['tree_edges'])
        ng,m,_=z['W'].shape
    F=np.load(reference)['F'];q,r=la.qr(raw,mode='economic')
    B=q.T@(F@q)
    outside=F-q@B@q.T
    outside_norm=la.norm(outside)
    dual=la.solve_triangular(r.T,np.eye(len(r)),lower=True)
    groups=[]
    for g in range(ng):
        sl=slice(g*m,(g+1)*m)
        U,_=la.qr(dual[:,sl],mode='economic')
        V,_=la.qr(r[:,sl],mode='economic')
        M=B@U
        residual=M-V@(V.T@M)
        loss=la.norm(residual)
        groups.append(dict(group=g,obstruction_mha=1000*loss,
                      total_lower_mha=1000*np.hypot(outside_norm,loss)))
    return dict(common_outside_mha=1000*outside_norm,groups=groups,lower_bound_mha=max(v['total_lower_mha'] for v in groups))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ['npz','reference','output']:p.add_argument(n,type=Path)
    a=p.parse_args();b=bound(a.npz,a.reference);a.output.write_text(json.dumps(b,indent=2)+'\n');print(b)
