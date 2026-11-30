"""Pre-screen archived bank-14 proposals by a fixed-shift necessary condition.
No optimization of physical coefficients or official scoring is performed.
Place in the extracted candidates/ directory.
"""
import time,json
from pathlib import Path
import numpy as np
from scipy.linalg import qr
from weighted_full import make,verify_propagation
from core_extract import V,F,N,H,T
from exact_physical_bypass import W,z,project,unpack
B=76; i,j=np.tril_indices(B); scale=np.where(i==j,1.,np.sqrt(2.))
def vp(words):
    u=project(words)[B:]
    return u[:,i]*u[:,j]*scale
X=np.einsum('rbm,rbc->rcm',vp(W).reshape(9,127,-1),z['W'],optimize=True).reshape(414,-1)
G=X@X.T
c=V.parse(F/'angle_k_14.kmb')
def score(w):
    v=vp(w);Q,_=qr(v.T,mode='economic',check_finite=False)
    Y=X@Q;Z=X-Y@Q.T;zz=Z@Z.T
    val=float(np.sqrt(max(0.,2*np.sum(zz*G)-np.sum(zz*zz))))
    return val,max(0.,val-0.02)
res=[]
for mode in ('weighted','central'):
    rows=json.load(open(mode+'_results_14.json'))
    ix={r[1]:r for r in sorted(rows,key=lambda r:r[0])[:6]+sorted(rows,key=lambda r:r[4])[:6]}
    for site,r in ix.items():
        if mode=='weighted':
            w=verify_propagation(14,make(14,c,r))
            if w is None:
                res.append({'mode':mode,'site':site,'admitted_kinematic':False});continue
        else:
            w=W.copy();w[unpack(r[6]),70:75]^=np.array([(r[3]>>(7*h))&127 for h in range(5)])
        val,lb=score(w); row={'mode':mode,'site':site,'changed':int(np.any(w!=W,axis=1).sum()),'baseline_projection_distance':val,'reference_lower_bound':lb,'reject_fixed_shift_refit':lb>0.020001,'compiled':mode=='weighted'}
        res.append(row);print(row,flush=True)
Path('../shortlist_refit_receipt.json').write_text(json.dumps(res,indent=2)+'\n')
