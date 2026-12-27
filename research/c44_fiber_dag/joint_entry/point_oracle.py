"""Physical design targets for a single local entry pulse, with rank-44 factor transport.

The weakly nonlinear second-order contraction with the parent residual is
bounded during screening and measured on every target whose bound can win.
Optionally screen a finite-duration pulse that is repaid at the next bank.
"""
from pathlib import Path
import argparse,json
import numpy as np
from scipy import linalg as la
from donor_screen import packed
def screen(source,ref,out):
 z=dict(np.load(source));w=z['W'];words=z['angle_words'];edges=z['tree_edges'];r,b,c=w.shape;F=np.load(ref)['F']
 a=packed(words[76:],edges);P=a.reshape(len(F),r,b).transpose(1,0,2);X=P@w;xx=np.concatenate(X,axis=1);res=xx@xx.T-F;f0=np.sum(res*res);norm=np.sqrt(f0)
 rec=[];seen=0;best=1e9;order={}
 for g in range(r):
  D=P[g];x=X[g];q,l=la.qr(D,mode='economic');e=q@la.solve_triangular(l.T,np.eye(b),lower=True);e/=np.linalg.norm(e,axis=0);bb=x.T@e;t=x@bb;rt=res@t;mag=np.sum(bb*bb,axis=0);tnorm=np.sum(t*t,axis=0);scalar=np.sum(e*t,axis=0);ow=words[76+g*b:76+(g+1)*b]
  targets=[]
  for k in range(15):
   for end in sorted(set((k+1,15))):
    for lane in range(5):
     for bit in (0,1):
      ww=ow.copy();ww[:,np.arange(5*k+lane,5*end,5)]^=1<<bit
      pnew=packed(ww,edges);perp=pnew-q@(q.T@pnew);rho=np.linalg.norm(perp,axis=0);alpha=np.sum(e*pnew,axis=0)
      den=alpha**2+rho**2;ce=-rho**2/den;coef=alpha/den
      delta=e*ce+perp*coef
      dn2=np.sum(delta*delta,axis=0);dt=ce*scalar
      common=4*np.sum(delta*rt,axis=0)+2*dn2*tnorm+2*dt**2+4*mag*dt*dn2+mag**2*dn2**2
      bound=2*norm*mag*dn2;seen+=b
      # Retain all provably possible improving directions. Select the top
      # nonimproving direction as a control if this group has none.
      possible=np.flatnonzero((common-bound < 1e-13)&(dn2>1e-22))
      if possible.size:
       d=delta[:,possible];true=common[possible]+2*mag[possible]*np.sum(d*(res@d),axis=0)
       for j,df in zip(possible,true):
        if df>=-1e-14:continue
        targets.append(dict(group=g,address=int(76+g*b+j),bank=k,end=end,lane=lane,bit=bit,e2_warm_mha=float(1000*np.sqrt(f0+df))))
  targets.sort(key=lambda a:a['e2_warm_mha']);rec+=targets;print(g,len(targets), targets[:1],flush=True)
  (out.with_suffix('.partial.json')).write_text(json.dumps(dict(screened=seen,improving=len(rec),top=sorted(rec,key=lambda a:a['e2_warm_mha'])[:100]),indent=2))
 rec.sort(key=lambda a:a['e2_warm_mha']);out.with_suffix('.all.json').write_text(json.dumps(rec,separators=(',',':')));out.write_text(json.dumps(dict(base=1000*norm,screened=seen,improving=len(rec),improving_per_group=[sum(t['group']==g for t in rec)for g in range(r)],top=rec[:300],best_terminal=[t for t in rec if t['bank']==14][:70],best_one_entry=[t for t in rec if t['end']==15][:70]),indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('reference',type=Path);p.add_argument('out',type=Path);x=p.parse_args();screen(x.parent,x.reference,x.out)
