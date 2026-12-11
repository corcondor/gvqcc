"""FeMoCo two-electron tests. Only the input dictionary is fixed, not the weights."""
import numpy as np, scipy.linalg as la, json, sys
from scipy.sparse.csgraph import connected_components
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from pathlib import Path
def read(path):
 z=np.load(path); v=reconstruct_u_vectors(z['angle_words']/64,z['tree_edges'])
 v/=la.norm(v,axis=1,keepdims=True)
 i,j=np.tril_indices(76);s=np.where(i==j,1.,np.sqrt(2))
 P=(v[:,i]*v[:,j]*s).T
 f=np.load('target.npz')
 return P[:,76:],f['T'],P,f['H'][i,j]*s
def floor(e,k,r=0.):
 return np.sqrt(r*r+np.sum(np.minimum(e,0.)**2)+np.sum(np.maximum(e[:-k],0.)**2))
def screen(path):
 P,T,A,h=read(path)
 # Project onto the space of all coefficient matrices on the original dictionary.
 Q,R=la.qr(P,mode='economic')
 H=Q.T@T@Q; H=(H+H.T)*.5
 base=la.norm(T-Q@H@Q.T)
 E=la.eigvalsh(H); L=la.eigvalsh(T)
 print("projection floor mHa",base*1e3, "global and projected rank floors")
 ranks={k:[1000*floor(L,k),1000*floor(E,k,base)] for k in [342,360,380,384,396,405,408,420,432]}
 print(ranks)
 J=la.qr(A,mode='economic')[0]; h1=la.norm(h-J@(J.T@h))
 M=len(H); U=la.solve_triangular(R,np.eye(M)).T
 V=U/la.norm(U,axis=0)
 G=V.T@V; F=H@V; D=V.T@F;D=(D+D.T)*.5
 # Deleting any one column, even when arbitrarily many of the OTHER columns are duplicated.
 lost=2*np.sum(F**2,axis=0)-np.diag(D)**2
 rm=np.sqrt(base**2+lost)
 # Symmetric Frobenius cost of one forbidden cross term
 edge=np.sqrt(base**2+2*D**2/(1+G**2))
 np.fill_diagonal(edge,0)
 def size(t):
  labels=connected_components(edge>t,directed=False,return_labels=True)[1]
  return int(np.bincount(labels).max())
 maxcap={}
 for b in [63,79,95,96,111,126]:
  lo=base;hi=edge.max()
  for _ in range(36):
   mid=(lo+hi)/2
   if size(mid)>b: lo=mid
   else: hi=mid
  maxcap[b]=lo*1000
 print('min deletion',rm.min()*1000, np.argmin(rm),'allowable deletions',np.sum(rm<=.020),'largest mandatory component',size(.020),maxcap)
 print('quantiles',np.quantile(rm,[0,.01,.1,.5,1])*1000)
 record=dict(npz=path,one_body_linear_mHa=h1*1000,projection_mHa=base*1000,rank_mHa=ranks,min_delete_mHa=rm.min()*1000,delete_index=int(np.argmin(rm)),num_deletable=int(np.sum(rm<=.02)),mandatory=size(.02),component_floor_mHa=maxcap,dual_residual=la.norm(R.T@U-np.eye(M)))
 # Sum cheapest forbidden entries per row, retain old-group dual frame only.
 def grouped(v):
  return v.reshape(len(v),9,127).transpose(1,0,2)
 Vg=grouped(V);Eig=la.eigvalsh
 bounds={}
 for b in [63,79,95,96,111,126]:
  counts=[]
  for x in Vg:
   g=x.T@x;d=x.T@H@x
   np.fill_diagonal(d,0)
   weights=np.sort(d**2,axis=1)
   lost=weights[:,:127-b+1].sum()
   maxev=Eig(g)[-1]
   counts.append(1000*np.sqrt(base**2+lost/maxev**2))
  bounds[b]=counts
 record['frame_mHa']=bounds;print('frame bound 95',bounds[95])
 # Direct QR cross-check at the minimizing deletion
 j=np.argmin(rm);q=la.qr(np.delete(P,j,axis=1),mode='economic')[0]
 record['min_delete_direct_mHa']=la.norm(T-q@(q.T@T@q)@q.T)*1000
 print('direct',record['min_delete_direct_mHa'],'one-body',h1*1000)
 return record
if __name__=='__main__':
 rec=screen(sys.argv[1])
 Path(sys.argv[2]).write_text(json.dumps(rec,indent=2))
