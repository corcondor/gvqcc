from commute import *
from functools import cache
from itertools import permutations
from hashlib import sha256
from collections import deque
@cache
def allframes(n):
 I=tuple(1<<j for j in range(n));P={I:[]};D=deque([I]);edges=list(permutations(range(n),2))
 while D:
  q=D.popleft()
  for i,j in edges:
   v=list(q);v[i]^=q[j];v=tuple(v)
   if v in P:continue
   P[v]=P[q]+[(i,j)];D.append(v)
 return P
@cache
def flight(a):
 n=len(a);path=allframes(n)[a];cur=[1<<j for j in range(n)]
 Q={}
 for k in range(len(path)+1):
  for m in range(1,1<<n):
   v=apply(cur,m);Q[v]=min(Q.get(v,(99,)),(m.bit_count(),k,m))
  if k<len(path):
   i,j=path[k];cur[i]^=cur[j]
 return path,Q
def cx(i,j):
 return Op(33,(i,j))if i<128 else Op(17,(j,))
def rep(l):
 X=decode(l)
 if not X:return []
 d=list(X);m=len(d)
 if m>4:return l
 if m==1:
  q=[cx(i,d[0])for i in ids(X[d[0]]^(1<<d[0]))]
  return q if len(q)<len(l)else l
 D=sum(1<<i for i in d);A=tuple(sum(((X[i]>>j)&1)<<b for b,i in enumerate(d))for j in d)
 seq,Q=flight(A)
 P=defaultdict(int)
 for h,i in enumerate(d):
  for j in ids(X[i]&~D):P[j]|=1<<h
 J=defaultdict(list)
 for j,m in P.items():J[m].append(j)
 parts=[[]for i in range(len(seq)+1)]
 for v,src in J.items():
  n,k,s=Q[v];r=parts[k];z=[d[i]for i in ids(s)]
  if n>1 and len(src)>2:
   pre=[cx(z[0],j)for j in z[1:]]
   r.extend(pre);r.extend(cx(i,z[0])for i in src);r.extend(pre)
  else:r.extend(cx(i,j)for i in src for j in z)
 new=[]
 for k,p in enumerate(parts):
  new.extend(p)
  if k<len(seq):
   i,j=seq[k];new.append(cx(d[i],d[j]))
 new=new[::-1]
 if len(new)>=len(l):return l
 assert decode(new)==X
 return new
def split(l,cap):
 A=[];Q=set();start=0
 for i,u in enumerate(l):
  t=u.wires[-1]
  if t not in Q and len(Q)>=cap:
   A+=rep(l[start:i]);Q.clear();start=i
  Q.add(t)
 A+=rep(l[start:]);return A
def optimize(l):
 if len(l)<=2:return l
 best=l
 for cap in (4,):
  for direction in (1,-1):
   z=split(best[::direction],cap)[::direction]
   if len(z)<len(best):best=z
 return best
def run(k):
 t=load(k);old=t.ops[:];new=[]
 for l in chunks(t):
  if not isinstance(l,list):
   new.append(l);continue
  a=optimize(l)
  assert decode(a)==decode(l)
  new.extend(a)
 t.ops=new
 p=Path(f'compiled/angle_k_{k}.kmb')
 p.write_bytes(t.to_bytes());u=NativeKMB.read(p)
 for x,y in [(k-1,k),(k,k-1)]:
  q,tr,ph,hist,_=simulate(k,getwords(x),t=u)
  assert q==addr+getwords(y)+[0]*82 and not any(ph)
 print(k,len(old),len(new),len(tr),len(hist),sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
 Path('compiled').mkdir(exist_ok=True)
 for k in map(int,sys.argv[1:]):run(k)
