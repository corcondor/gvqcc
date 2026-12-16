from pathlib import Path
from hashlib import sha256
import sys, numpy as np
from collections import Counter
from functools import reduce
from operator import xor
from itertools import combinations
here=Path(__file__).resolve().parent;lab=here.parent
import os, json
Csrc = here.parents[1]/'chemistry-3179r-backup'
root=Path(os.environ['DF_3173']).resolve()
parent=json.loads((here/'parent.json').read_text('utf8'))
for name,h in parent.items():
 if sha256((root/name).read_bytes()).hexdigest()!=h:
  raise ValueError(f'Incorrect 3173 parent: {name}')
def build_model(d):
 src=(Csrc/'model.py').read_text('utf8')
 src=src.replace("'parent/submission.npz'",repr(str(d/'submission.npz'))).replace("Path('parent')",repr(str(d))).replace("NativeKMB.read("+repr(str(d))+"/","NativeKMB.read(Path("+repr(str(d))+")/")
 return src
exec(compile(build_model(root),str(Csrc/'model.py'),'exec'))
def Dwords(k):
 return [x^y for x,y in zip(getwords(k-1),getwords(k))]
def delta(k):
 return Dwords(k) if k==0 else [x for j,x in enumerate(Dwords(k))if j%7!=6]
def null(vec):
 b={};k=[]
 for i,v in enumerate(vec):
  a,m=add(b,v,1<<i)
  if not a:k.append(m)
 return k
def dot(a,b):return (a&b).bit_count()&1
def mat(V,n):
 return [XX(1<<i for i,v in enumerate(V)if (v>>j)&1)for j in range(n)]
def orth(V,n):return null(mat(V,n))
def vals(B):
 h=[0]
 for b in B:h+=[x^b for x in h]
 return h
def tail(k):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,d=partition(k)
 def s30(s):return sum(((s>>(7*j))&63)<<(6*j) for j in range(5))
 ml=[(i,u,v,s30(out[i]),a,b)for i,u,v,a,b in mix]
 lo1=[t for t in ml if (t[4]==0 or (t[4]&((1<<144)-1))in(0,(1<<144)-1))and t[5]&((1<<144)-1)in(0,(1<<144)-1)]
 m=[t for t in ml if t not in lo1]
 assert len(m)==95,(k,len(ml),len(m))
 return m
def study(k):
 t=load(k);H=t.header
 q,tr,P,hist,events=simulate(k,save=True,t=t)
 y,tr2,P2,*_=simulate(k,getwords(k),t=t)
 assert q==addr+getwords(k)+[0]*82 and y==addr+getwords(k-1)+[0]*82
 assert not any(P+P2)
 assert all(a[2:]==b[2:]for a,b in zip(tr,tr2))
 tags=[getwords(k-1)[j*7+5]^getwords(k-1)[j*7+6]for j in range(5)]
 a=[F]+addr+tags
 G=a+[p[4]for p in tr]
 assert all(red(bs(G),x)[0]==0 for x in delta(k))
 M=[(p[2],p[3])for p in tr]
 W=[];U=bs(a)
 for i,(f,g) in enumerate(M):
  w,v=red(U,f);u,t2=red(U,g);assert not(w or u)
  W.append((v,t2));add(U,f&g,1<<(i+17))
 R=[red(U,x)[1]for x in delta(k)]
 o=mat(R,17+len(tr))[17:]
 print(k,len(tr),len(P),len(U),rank(delta(k)),rank(o),sum(z!=0 for z in o),hist[0][:2],tr[-1][:2],'max_time',max(rank([F]+e[3]) for e in events if e[1]=='H'))
 return a,tr,P,hist,events,W,o,R
def study2(k):
 M=tail(k)
 B=[XX(s<<(30*i)for i in ids(u)) for _,x,y,s,a,b in M for u in (x,y)]
 U=orth(B,210)
 A=[mat([int(v>>(30*j))&((1<<30)-1) for j in range(7)],30) for v in U]
 D=[None]+[[XX((v>>(30*j))&((1<<30)-1)for j in ids(i))for v in U]for i in range(1,128)]
 c=Counter();V=[]
 for i in range(1,128):
  for j in range(i+1,128):
   if j>(i^j):continue
   E=orth(D[i]+D[j],30)
   if E:c[len(E)]+=1;V+=[XX(s<<(30*l)for l in ids(b))for s in E for b in(i,j)]
 print('mixed',len(M),len(U),c,rank(V),'uniq_out',len(set(r[3]for r in M)),'uniq_plane',len(set(tuple(sorted((x,y,x^y)))for _,x,y,*_ in M)))
if __name__=='__main__':
 for k in range(15):
  study(k)
  if k in (0,1,5,7,11):study2(k)
