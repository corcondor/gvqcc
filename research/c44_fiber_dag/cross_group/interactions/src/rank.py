"""Test the one-body dictionary floor, then project all 44 factors of the changed group."""
import json,sys
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
def run(parent,refpath,path):
 z=np.load(parent);ref=np.load(refpath);W=z['W'];old=z['angle_words'];edges=z['tree_edges']
 U=reconstruct_u_vectors(old/64,edges);P=packed(old,edges);Q,R=la.qr(P,mode='economic');inv=la.solve_triangular(R,np.eye(len(U)));s2=np.sum(inv*inv,axis=1);h=ref['h0'];hq=Q.T@h;rh=h-Q@hq;bas=rh@rh;hd=inv@hq
 source=np.load(path/'maps.npz');words=source['words'];rows=source['rows'];ok=[];nontrivial=0
 for j in range(0,len(rows),256):
  ids=rows[j:j+256];B=packed(words[j:j+len(ids)],edges);D=Q.T@B
  alpha=np.einsum('ij,ji->i',inv[ids],D)/np.sqrt(s2[ids]);xi=hd[ids]/np.sqrt(s2[ids])
  norm=1.0-np.sum(D*D,axis=0)+alpha**2;g=rh@B+alpha*xi
  floor=1000*np.sqrt(np.maximum(0.,bas+xi**2-g**2/np.maximum(1.e-24,norm)))
  dist2=np.sum((P[:,ids]-B)**2,axis=0);nontrivial+=np.count_nonzero(dist2>1.e-23)
  for l in np.flatnonzero((floor<=20.0000001)&(dist2>1.e-23)):
   ok.append(dict(id=int(j+l),row=int(ids[l]),floor=float(floor[l]),dist2=float(dist2[l])))
 print('one-body feasible necessary',len(ok),'nontrivial',nontrivial,flush=True)
 Wold=P[:,76:].reshape(len(h),9,127).transpose(1,0,2);X=Wold@W;xx=np.concatenate(list(X),axis=1);E=xx@xx.T-ref['F'];base=np.sum(E*E)
 for group in range(9):
  rec=[r for r in ok if (r['row']-76)//127==group]
  if not rec:continue
  ids=np.array([r['id'] for r in rec]);ix=np.array([r['row']-76-127*group for r in rec]);D=Wold[group];x=X[group];q,l=la.qr(D,mode='economic')
  dual=q@la.solve_triangular(l.T,np.eye(127),lower=True);dual/=np.linalg.norm(dual,axis=0)
  B=packed(words[ids],edges);perp=B-q@(q.T@B);a=np.sum(dual[:,ix]*B,axis=0);rho2=np.sum(perp*perp,axis=0);den=a*a+rho2
  delta=dual[:,ix]*(-rho2/den)+perp*(a/den);coef=x.T@dual[:,ix];t=x@coef;mag=np.sum(coef**2,axis=0)
  dt=np.sum(delta*t,axis=0);dn=np.sum(delta*delta,axis=0)
  change=4*np.sum(delta*(E@t),axis=0)+2*mag*np.sum(delta*(E@delta),axis=0)+2*dn*np.sum(t*t,axis=0)+2*dt**2+4*mag*dt*dn+mag**2*dn**2
  for r,v in zip(rec,change):r['projected_e2']=float(1000*np.sqrt(base+v))
 ok.sort(key=lambda r:r['projected_e2'])
 (path/'rank.json').write_text(json.dumps(dict(parent_e2=1000*np.sqrt(base),val_unique=len(rows),nontrivial=int(nontrivial),onebody_permitted=len(ok),top=ok),indent=2))
 print('best',ok[:6],flush=True)
 patches=json.loads((path/'patches.json').read_text());cand=[]
 for r in ok[:20]:
  i=r['id'];ps=[patches[k] for k in source['choices'][i]];cand.append(dict(id=i,group=(r['row']-76)//127,bank=ps[0]['bank'],patches=ps,rows=[r['row']],words=[words[i].tolist()]))
 (path/'recipes.json').write_text(json.dumps(cand,separators=(',',':')))
if __name__=='__main__':run(*map(Path,sys.argv[1:4]))
