import markerReplay as M
import numpy as np
from discover599 import Model
import json
from pathlib import Path
found=[]
def rep(form):
 return [i-1 for i in range(form.bit_length()) if form>>i&1]
from itertools import combinations
M.K=['']+M.read('child726.kmb')
X=list(map(int,np.unique(np.r_[np.arange(1,16385),np.linspace(1,3133452,4096,dtype=int)])))
one=(1<<len(X))-1
def rref(vals):
 d={}
 for v in vals:
  while v and v.bit_length() in d:v^=d[v.bit_length()]
  if v:d[v.bit_length()]=v
 return d
def red(d,v):
 while v and v.bit_length() in d:v^=d[v.bit_length()]
 return v
m=0
D={k:tuple(q)for k,g,p,h,q,b in M.replay(X,0,26067) if k in [25970,25976,25982,25995,26001,26018,26059,26065,26067]}
for k,q in D.items():
  if k>=26018: continue
  E=D[26018]
  a=(one^E[33])&(one^E[10]);c=(one^E[20])&(one^E[12]);r=E[8]
  T=[('acR',a&c&r)]
  V=[one,*q]
  d=rref(V+[v&w for v,w in combinations(q,2)])
  for name,y in T:
   pos=rref(v&y for v in V);nr=red(d,y)
   print('cut',k,'history',m,'target',name,'support',y.bit_count(),'drop in affine rank',len(rref(V))-len(pos),'degree<=2',not nr,flush=True)
   def dep(vs):
    d={};j=[]
    for i,a in enumerate(vs):
     b=1<<i
     while a and a.bit_length() in d:
      c,e=d[a.bit_length()];a^=c;b^=e
     if a:d[a.bit_length()]=a,b
     else:j.append(b)
    return j
   def val(b):
    a=0
    for i,v in enumerate(V):
     if b>>i&1:a^=v
    return a
   cand=dep([v&y for v in V]); U=[]; forms=[]; DD={}
   for f in cand:
    u=val(f);v=red(DD,u)
    if v: DD[v.bit_length()]=v;U.append(u);forms.append(f)
   n=len(U); sig={}
   for j in range(len(X)):
    a=sum((u>>j&1)<<i for i,u in enumerate(U)); pos=y>>j&1
    sig[a]=sig.get(a,0)|(1<<pos)
   print('positive codim',n,'projected',len(sig),'collision',sig.get(0,0)&1,flush=True)
   neg=[u for u,v in sig.items() if v&1]
   if 0 in neg:continue
   for nn in (3,4):
    s=Model(); A=[[s.v()for _ in U]for _ in range(nn)]
    def dot(a,u):
     z=-1
     for i in range(n):
      if u>>i&1:z=s.xor(z,a[i])
     return z
    for u in neg:s.S.add_clause([dot(a,u)for a in A])
    s.S.conf_budget(30000);ok=s.S.solve_limited()
    print('result',k,m,name,nn,ok,flush=True)
    if ok:
     model=s.S.get_model(); masks=[]
     for a in A:
      z=1
      for i,t in enumerate(a):
       if model[t-1]==t:z^=forms[i]
      masks.append(z)
     print('affine factors',list(map(rep,masks)),flush=True)
     found.append(dict(cut=k,history=m,target=name,masks=masks))
     break
Path('mio726_tail_joint_hull_moved_candidates.json').write_text(json.dumps(found))
print('n',len(X))

