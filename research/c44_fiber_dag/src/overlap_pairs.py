"""Exact residual of overlapping local-control recipes with compatible gate indices.
Recheck KMB semantics separately if the selected word table improves physics.
"""
from pathlib import Path
from collections import defaultdict
import json,itertools,sys
import numpy as np
from scipy import linalg as la
from donor_screen import packed
def go(parent,refp,recipes,out):
 z=np.load(parent);words=z['angle_words'].astype(np.uint8);E0=np.load(refp)['F'];edges=z['tree_edges'];W=z['W'];r,b,c=W.shape;D=packed(words[76:],edges).reshape(len(E0),r,b).transpose(1,0,2);X=D@W;flat=np.concatenate(X,axis=1);E=flat@flat.T-E0;f0=np.sum(E*E);rs=json.loads(recipes.read_text())
 stats=[];total=0;uni=0;records=[];idrows=[]
 for g in range(r):
  members=[(i,t)for i,t in enumerate(rs) if t['group']==g]
  changes={};by=defaultdict(list);pairs=set();recipes_by_word={}
  for i,t in members:
   changes[i]={s:(ww^words[s]).tobytes()for s,ww in zip(t['rows'],np.asarray(t['words'],dtype=np.uint8))}
   for s in changes[i]:by[s].append(i)
  for l in by.values():
   for i,j in itertools.combinations(l,2):
    if (rs[i]['bank'],rs[i]['index'])!=(rs[j]['bank'],rs[j]['index']):pairs.add((i,j))
  for i,j in pairs:
   v=changes[i].copy()
   for s,h in changes[j].items():
    if s in v:
     hh=(np.frombuffer(v[s],np.uint8)^np.frombuffer(h,np.uint8)).tobytes()
     if any(hh):v[s]=hh
     else:v.pop(s)
    else:v[s]=h
   key=tuple(sorted(v.items()));recipes_by_word[key]=(i,j)
  if not recipes_by_word:continue
  keys=sorted(set(x for ww in recipes_by_word for x in ww));lookup={v:i for i,v in enumerate(keys)}
  offsets=np.array([s-76-g*b for s,_ in keys]);new=np.stack([words[s]^np.frombuffer(h,np.uint8) for s,h in keys]);H=packed(new,edges)-D[g][:,offsets];B=X[g]@W[g].T;C=W[g]@W[g].T;T=B.T@B
  S=H.T@H;P=H.T@(E@H);M=H.T@B;G=H.T@(E@B)
  count=0
  for key,ij in recipes_by_word.items():
   if not key:continue
   hi=np.array([lookup[x] for x in key]);di=offsets[hi];dd=np.ix_(di,di);vv=np.ix_(hi,hi);sd=S[vv];cc=C[dd];mm=M[np.ix_(hi,di)];a=sd@cc
   df=4*np.sum(G[hi,di])+2*np.sum(cc*P[vv])+2*np.sum(sd*T[dd])+2*np.sum(mm*mm.T)+4*np.sum(mm.T*a)+np.sum(a*a.T)
   v=float(1000*np.sqrt(f0+df));records.append((v,ij,g));count+=1
  total+=len(pairs);uni+=count;print(g,len(pairs),count,min(v[0]for v in records),flush=True)
 records.sort();out.mkdir(exist_ok=True)
 details=[]
 for s,ij,g in records[:80]:
  details.append(dict(e2=s,group=g,candidates=[{k:rs[i][k]for k in ['id','bank','index','rows']}for i in ij]))
 res=dict(baseline=1000*np.sqrt(f0),pairs=total,distinct_nonidentity=uni,top=details);(out/'rank.json').write_text(json.dumps(res,indent=2))
 v,ij,_=records[0];ww=z['angle_words'].copy()
 for i in ij:
  row=rs[i];ids=row['rows'];ww[ids]^=(np.asarray(row['words'])^words[ids])
 np.savez_compressed(out/'words.npz',angle_words=ww)
if __name__=='__main__':go(*map(Path,sys.argv[1:5]))
