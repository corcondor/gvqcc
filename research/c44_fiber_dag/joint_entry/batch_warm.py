"""Exact multirow finite Hamiltonian residuals and spectral-error lower bounds."""
import json,sys
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed
def run(parent,refs,src,out):
 z=np.load(parent);ref=np.load(refs);F=ref['F'];ww=z['angle_words'];ed=z['tree_edges'];W=z['W'];r,b,c=W.shape;P=packed(ww[76:],ed).reshape(len(F),r,b).transpose(1,0,2);X=P@W;xx=np.concatenate(X,axis=1);E=xx@xx.T-F;f0=np.sum(E*E);rs=json.loads(src.read_text());results=[];out.mkdir(exist_ok=True)
 for g in range(r):
  items=[t for t in rs if t['group']==g];lookup={};keys=[]
  for t in items:
   t['ix']=[]
   for a,w in zip(t['rows'],t['words']):
    key=a,bytes(w)
    if key not in lookup:lookup[key]=len(keys);keys.append(key)
    t['ix'].append(lookup[key])
  if not items:continue
  idx=np.array([a-76-b*g for a,w in keys]);uu=np.array([np.frombuffer(w,np.uint8)for a,w in keys]);H=(packed(uu,ed)-P[g][:,idx]).T.copy();RE=(H@E).copy();B=(X[g]@W[g].T).T.copy();C=W[g]@W[g].T;T=B@B.T;dot=np.sum(RE*B[idx],axis=1)
  for t in items:
   ix=t['ix'];ids=idx[ix];u=H[ix];eu=RE[ix];dc=C[np.ix_(ids,ids)];dt=T[np.ix_(ids,ids)];S=u@u.T;m=u@B[ids].T;a=S@dc
   df=4*np.sum(dot[ix])+2*np.sum(dc*(u@eu.T))+2*np.sum(S*dt)+2*np.sum(m*m.T)+4*np.sum(m.T*a)+np.sum(a*a.T)
   results.append(dict(id=t['id'],bank=t['bank'],group=g,rows=t['rows'],e2=float(1000*np.sqrt(max(0,f0+df)))))
  results.sort(key=lambda v:v['e2']);(out/'rank.json').write_text(json.dumps(results,indent=2));print(g,len(keys),results[0],flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:5]))
