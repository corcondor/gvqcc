from collections import Counter
from functools import lru_cache
import upper_parity as up, magnitude_convert as mc

def rw(o):
 k,*a=o
 if k in ('mx','recipmx'):return set(a[:2]),{a[2]},'add'
 if k in ('ix','sx'):return {a[0]},{a[1]},'scale'
 if k=='xor':return {a[0]},{a[1]},'add'
 if k=='conv':return set(a[0])|set(a[1]),set(a[2]),'add'
 if k=='one':return set(),{a[0]},'add'
 if k=='sw':return set(a),set(a),'other'
 if k=='frob':return set(),{a[0]},'frob'
 raise ValueError(o)
def commute(a,b):
 r,w,t=rw(a);s,v,u=rw(b)
 if r&v or s&w:return False
 return not(w&v) or (t==u and t in ('add','scale','frob'))
def inv(o):
 k,*a=o
 if k=='frob':return k,a[0],-a[1]
 return ({'ix':'sx','sx':'ix'}.get(k,k),*a)
def simplify(ops):
 out=[];removed=[]
 for i,o in enumerate(ops):
  for j in range(len(out)-1,-1,-1):
   oi,prev=out[j]
   if prev==inv(o):
    # Stronger disjoint read/write check for the actual cancellation, not
    # just the broad commutation predicate used to discover it.
    r,w,_=rw(o)
    for _,c in out[j+1:]:
     s,v,_=rw(c)
     assert not(r&v or s&w or w&v)
    removed.append((oi,i,o));out.pop(j);break
   if not commute(o,prev):out.append((i,o));break
  else:out.append((i,o))
 return [o for i,o in out],removed

def conversion(m=17):return simplify(up.conversion(m))[0]
if __name__=='__main__':
 a=up.conversion();b,r=simplify(a);print(len(a),len(b),Counter(x[2][0] for x in r));print(r)
 import packed_shared as ps,random
 rng=random.Random(819239);n=0
 for m in (1,2,3,5,8,17):
  a=up.conversion(m);b=conversion(m)
  for _ in range(80):
   d=2*m+1;P=[1]
   for x in rng.sample(range(1,4096),d):P=ps.mul(P,[x,1])
   if not mc.profile(P):continue
   x=P[:-1]+[rng.randrange(4096) for _ in range(d)]+[0]; y=mc.ct.apply(x,a);z=mc.ct.apply(x,b)
   assert y==z and mc.ct.apply(z,b,True)==x;n+=1
 print('verified',n)
