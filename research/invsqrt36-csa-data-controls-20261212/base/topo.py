from network import *
from itertools import permutations
def apply(X,ts,w):
 y=list(X)
 for j,(a,b) in enumerate(ts):
  if w>>j&1:y[a],y[b]=y[b],y[a]
 return tuple(y)
def table(c):
 ii=[tuple(int(z[1:])for z in s[i].split()[2:])for i in c];q=sorted(set(sum(map(list,ii),[])))
 T=[(q.index(a),q.index(b))for a,b in ii]
 x1=[P[c[0]][j]for j in q];O=enum(c)
 return q,[[tuple(x&v for x in x1),tuple(y&v for y in apply(x1,T,r[0]))]for v,r in zip(classes,O)]
def find(c,hs):
 q,D=table(c);n=len(q);k=len(c);J=list(range(n));E=list(combinations(J,2))
 for T in product(E,repeat=k):
  t=[apply(J,T,w)for w in range(1<<k)]
  for p in permutations(J):
   Z=[]
   for x,y in D:
    r=[w for w,m in enumerate(t) if tuple(x[m[i]]for i in p)==y]
    if not r:break
    Z.append(r)
   if len(Z)==11:
    for h in hs[:]:
     a=choices(Z,h)
     if a:
      print(h,T,p,a)
      hs.remove(h)
   if not hs:return
 print('unavailable',hs)
if __name__=='__main__':find(lanes[2],[[h] for h in [30,51,102,120,390,408,480,771,816]]+[[30,h]for h in [51,480,771,816]])
