"""Fit one-body offsets with fixed two-body factors for exact local head dictionaries."""
from pathlib import Path
import itertools,json,sys
import numpy as np
from scipy import linalg as la
from scipy.optimize import linear_sum_assignment
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from donor_screen import packed

def solve(parent,factors,reference,candidate_file,out):
 out.mkdir(exist_ok=True,parents=True);z=dict(np.load(parent));zz=np.load(factors);ref=np.load(reference);edges=z['tree_edges'];ow=z['angle_words'];W=zz['W'];r,b,c=W.shape
 p=packed(ow[76:],edges);px=p.reshape(len(p),r,b).transpose(1,0,2);xx=np.concatenate(list(px@W),axis=1)
 ii,jj=np.tril_indices(76);sc=np.where(ii==jj,1.,np.sqrt(2.));h0=ref['h0'];const=ref['const'];d0=(zz['H2_I']-W.sum(1)).ravel();E2=1000*la.norm(xx@xx.T-ref['F']);recipes=json.loads(candidate_file.read_text())
 if isinstance(recipes,dict):recipes=recipes['top']
 def fun(wd):
  u=reconstruct_u_vectors(wd/64,edges);D=packed(wd,edges)
  def metric(v,jac=False):
   h=h0-xx@v;H=np.empty((76,76));H[ii,jj]=H[jj,ii]=h/sc;ev,V=la.eigh(H,check_finite=False);_,pi=linear_sum_assignment(-abs(u@V));rv=h-D@ev[pi];gap=const+sum(abs(ev)-ev)+.5*v@v
   if not jac:return float(la.norm(rv)),float(gap)
   vc=(V[ii]*V[jj]*sc[:,None])[:,pi]
   return rv,-xx+D@(vc.T@xx),gap
  return metric
 scored=[];base=ow[:76].copy()
 for j,it in enumerate([None]+recipes):
  if it is None: wd=base
  elif 'words' in it:
   wd=base.copy();wd[it['rows']]=it['words']
  else:
   wd=base.copy();wd[np.ix_(it['rows'],np.arange(5*it['begin']+it['lane'],5*it['end'],5))]^=1<<it['pb']
  f=fun(wd);raw,gg=f(d0);scored.append((raw,j,wd,it))
 scored.sort(key=lambda row:row[:2]);print('raw best',scored[0][0]*1000,'control',fun(base)(d0),flush=True)
 rec=[];best=None
 tofit=scored[:16]
 for raw,j,wd,it in tofit:
  f=fun(wd);d=d0.copy()
  for t in range(24):
   val,gap=f(d)
   if val<.019994 and gap>3.915:break
   resid,J,gg=f(d,True);step=la.lstsq(J,-resid,cond=1e-8,lapack_driver='gelsy',check_finite=False)[0]
   opts=[(v,d+a*step) for a in (1,.5,.25,.125,.0625,.03125,.015625,.0078125,.00390625) for v,_ in [f(d+a*step)]]
   v,dnew=min(opts,key=lambda k:k[0])
   if v>=val-1e-11:break
   d=dnew
  v,gap=f(d);row=dict(index=j,bank=it.get('bank') if it else None,id=it.get('id') if it else None,rows=it.get('rows') if it else [],before=raw*1000,after=v*1000,gap=gap,e2=E2)
  rec.append(row);print(row,flush=True)
  if best is None or v<best:
   best=v;words=ow.copy();words[:76]=wd;np.savez_compressed(out/'submission.npz',**dict(z,W=W,H2_I=W.sum(1)+d.reshape(r,c),angle_words=words))
   (out/'best.json').write_text(json.dumps(dict(metrics=row,recipe=it),indent=2))
  (out/'history.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':solve(*map(Path,sys.argv[1:6]))
