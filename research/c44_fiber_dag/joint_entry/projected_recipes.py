"""Full rank-44 conditional comparison of discrete, compiler-realizable row edits."""
from pathlib import Path
import json,sys
import numpy as np
from scipy import linalg as la
from donor_screen import packed
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors

def solve(parent,reference,recipe_file,out):
 z=dict(np.load(parent));words=z['angle_words'];ed=z['tree_edges'];W=z['W'];R,B,C=W.shape
 A=packed(words[76:],ed);P=A.reshape(len(A),R,B).transpose(1,0,2);X=P@W;flat=np.concatenate(list(X),axis=1);F=np.load(reference)['F'];rr=F-flat@flat.T;f=np.sum(rr*rr)
 recipes=json.loads(recipe_file.read_text());result=[]
 for g in range(R):
  items=[t for t in recipes if len(t['rows']) and all((i-76)//B==g for i in t['rows'])]
  if not items:continue
  q,l=la.qr(P[g],mode='economic');xt=X[g];T=rr+xt@xt.T;tq=T@q;h=q.T@tq;base=f+2*np.sum(xt*(rr@xt))+np.sum((xt.T@xt)**2)
  for item in items:
   ids=np.asarray(item['rows'])-76-g*B;new=packed(np.asarray(item['words']),ed)
   coord=q.T@new;perp=new-q@coord;v,sv,vt=la.svd(perp,full_matrices=False,check_finite=False);active=sv>1e-10;v=v[:,active];bextra=sv[active,None]*vt[active]
   crossed=tq.T@v;matrix=np.block([[h,crossed],[crossed.T,v.T@(T@v)]])
   factors=np.zeros((B+len(bextra),B));factors[:B]=l;factors[:B,ids]=coord;factors[B:,ids]=bextra
   ortho,_=la.qr(factors,mode='economic');k=ortho.T@matrix@ortho
   vals=la.eigvalsh(k,subset_by_index=[B-C,B-1],check_finite=False)
   score=float(1000*np.sqrt(max(0,base-np.sum(np.maximum(vals,0)**2))))
   result.append(dict(bank=item['bank'],id=item['id'],rows=item['rows'],e2=score))
  print(g,len(items),min(v['e2'] for v in result),flush=True)
 result.sort(key=lambda i:i['e2']);out.mkdir(exist_ok=True);(out/'rank.json').write_text(json.dumps(result,indent=2))
 for i,best in enumerate(result[:4]):
  it=next(t for t in recipes if t['id']==best['id'] and t['bank']==best['bank']);ww=words.copy();ww[it['rows']]=it['words'];u=reconstruct_u_vectors(ww[76:]/64,ed);np.savez_compressed(out/f'candidate{i}.npz',**dict(z,angle_words=ww,U=u.reshape(R,B,76)))
if __name__=='__main__':solve(*map(Path,sys.argv[1:5]))
