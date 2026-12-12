"""Exact conditional rank-43 PSD updates with a fixed one-body contraction.

Write each rank-44 group in a gauge whose first factor carries its entire
one-body offset. Its coefficient times this factor is fixed and the other
43 factors remain freely optimizable against the whole two-body residual.
First adjust the one-body offset norm if the SOS gap needs slack; the
bilinear contraction, separate one-body eigenvalues and assignment stay fixed.
"""
import sys,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from scipy.optimize import linear_sum_assignment
from donor_screen import packed
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from multigroup import Groups
def run(src,ref_file,out,cycles=160):
 z=dict(np.load(src));ref=np.load(ref_file);words=z['angle_words'];M=Groups(z,ref,words);d=z['H2_I']-z['W'].sum(1);norms=la.norm(d,axis=1);dn=d/norms[:,None];co=(M.y@d[:,:,None])[:,:,0];hh=ref['h0']-np.concatenate(M.q,axis=1)@co.flatten();ii,jj=np.tril_indices(76);sc=np.where(ii==jj,1.,np.sqrt(2.));H=np.empty((76,76));H[ii,jj]=H[jj,ii]=hh/sc;ev,V=la.eigh(H);U=reconstruct_u_vectors(words[:76]/64,z['tree_edges']);p=linear_sum_assignment(-abs(U@V))[1];E1=1000*la.norm(hh-packed(words[:76],z['tree_edges'])@ev[p]);gap=ref['const']+sum(abs(ev)-ev)+.5*np.sum(d*d)
 norms2=norms*np.sqrt(1+2*max(0.,4.08-gap)/np.sum(d*d));d2=dn*norms2[:,None];fixed=co/norms2[:,None]
 # Initialize the unconstrained 43 remaining columns in the d-orthogonal gauge.
 gauges=[]
 for g in range(M.r):
  V=la.null_space(dn[g:g+1]);off=M.y[g]@V;gauges.append(np.column_stack((dn[g],V)));M.y[g]=np.column_stack((fixed[g],off))
 M.build();hist=[];out.mkdir(exist_ok=True,parents=True)
 for j in range(cycles+1):
  if j in (0,4,16,48,cycles):
   e2=M.dense();hist.append(dict(iter=j,e1=E1,e2=e2,gap=float(gap+.5*(np.sum(d2*d2)-np.sum(d*d)))));print(hist[-1],flush=True)
   WW=np.stack([la.solve_triangular(l,y@O.T)for l,y,O in zip(M.l,M.y,gauges)])
   # Match current free columns as closely as possible to the source gauge.
   # Its first direction is untouched so the one-body contraction stays fixed.
   np.savez_compressed(out/'submission.npz',**dict(z,W=WW,H2_I=WW.sum(1)+d2));(out/'history.json').write_text(json.dumps(hist,indent=2))
  if j==cycles:break
  for g in range(M.r):
   T=M.a[g]-M.m[g]-np.outer(fixed[g],fixed[g]);ee,u=la.eigh((T+T.T)/2,subset_by_index=(M.b-M.c+1,M.b-1),check_finite=False);M.update(g,np.column_stack((fixed[g],u*np.sqrt(np.maximum(ee,0)))))
if __name__=='__main__':run(*map(Path,sys.argv[1:4]))
