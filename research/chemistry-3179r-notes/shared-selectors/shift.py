from innerdual import *
from dataclasses import dataclass
import pickle, itertools, random, time, os
def cat(x):return XX(v<<(76*i)for i,v in enumerate(x))
def span(x):return [v[0]for v in bs(x).values()]
def image(X,f):
 B=bs(X)
 def q(x):
  r,j=red(B,x)
  assert r==0,x
  return j
 return list(map(q,f))
def tocol(V,mask):return [XX(x for x,m in zip(V,mask)if m>>y&1)for y in range(76)]
def grp(st,k):return XX(t<<(st*i)for i,t in enumerate(k))
def collect(q):
 return [s for a,b,s in q]
def bitver(h,x):
 return XX(1<<i for i,v in enumerate(h)if v>>x&1)
def mixmask(x,mask):
 return XX(1<<(16*i+x)for i in ids(mask))
def code(x,y=0):
 return [i for i in range(16)if (x>>i)&1==y]
class Shift:
 def __init__(sf,k,c=None):
  sf.k=k
  G,M,S,R=data(k)
  sf.G=G;sf.M=M;sf.S=S;sf.R=R
  ex=code(domain(G))
  sf.ex=ex;sf.c=c=ex[-1]if c is None else c
  J=[i+17 for i,(p,a,b,z,u,v) in enumerate(M[:74])if i>=6 and u&0x7ff01e]
  sf.first=j0=J[0]
  assert J==list(range(j0,91))
  sf.J=J=[j for j in J if rx(G[j],c)!=rx(G[j],0)&C]
  sf.n=n=len(J)
  sf.T=[i for i in range(91,99)if rx(G[i],c)]
  sf.drop=[i for i,(p,a,b,z,u,v) in enumerate(M)if i>=82 and not (z & (F^mx[c]))]
  sf.keep=[i for i in range(82,len(M)) if i not in sf.drop]
  sf.outputs=span([S[i]for i in range(82,len(M))])
  sf.r=r=len(sf.outputs)
  sf.ds=[0]*(j0-17)+image(sf.outputs,S[j0-17:])
  H0=G[:12]+[i for i in G[12:j0]]
  sf.H0=H0
  sf.Y=Y=[rx(h,0)&C for h in H0]
  sf.P=span(Y)
  B=orth(Y,76)
  sf.B=B
  sf.gs=[]
  sf.K=[]
  sf.which=[]
  for j in J:
   i=j-17;pc,a,b,z,u,v=M[i]
   d=(rx(a,c)^rx(a,0)&C)==C
   if d:a,b=b,a
   assert rx(b,c)^rx(b,0)&C==C
   assert rx(a,c)^rx(a,0)&C==0
   assert (u|v)>>j0==0
   gg=rx(b,0)&C
   sf.gs.append(gg)
   sf.which.append(d)
   sf.K.append(orth(B+[h&gg for h in B],76))
  sf.from_C()
 def from_C(sf,drop=None,dec=None):
  k=sf.k;c=sf.c;J=sf.J;G=sf.G;S=sf.S;M=sf.M
  if drop is None:drop=sf.drop
  sf.keep=[i for i in range(82,len(M))if i not in drop]
  sf.keep_ix={i:l for l,i in enumerate(sf.keep)}
  sf.baseT=T=sf.T[:] if dec is None else dec
  sf.Gc=Gc=[rx(u,c) if j not in T else 0 for j,u in enumerate(G)]
  assert rank(Gc[:91])==76
  Q=0
  change=sum(1<<j for j in T)
  for j in T:Q^=spread(rx(G[j],c),sf.ds[j-17],76)
  for i in range(82,len(M)):
   p,a,b,z,u,v=M[i]
   gain=0 if i in drop else apply(Gc,u)&apply(Gc,v)
   Q^=spread(rx(z,c)^gain,sf.ds[i],76)
  sf.Q=Q
  sf.uv=uv=[M[i][-2:]for i in sf.keep]
  sf.masks=[(apply(Gc,u),apply(Gc,v))for u,v in uv]
  sf.out=[sf.ds[i]for i in sf.keep]
  # R(y)+sum A_i(y) d_i+sum B_ij d_i d_j
  sf.zlin=[]
  sf.zq=[]
  for j in J:
   dq=spread(C,sf.ds[j-17],76)
   for (u,v),(a,b),s in zip(uv,sf.masks,sf.out):
    dq^=spread((b if (u>>j)&1 else 0)^(a if (v>>j)&1 else 0)^(C if ((u&v)>>j)&1 else 0),s,76)
   sf.zlin.append(dq)
   sf.zq.append([XX(s for (u,v),s in zip(uv,sf.out)if ((u>>j&v>>l)^(v>>j&u>>l))&1)if j!=l else 0 for l in J])
  sf.targets=tomat(Q,sf.r)
  sf.L=[tomat(h,sf.r)for h in sf.zlin]
 def cost(sf):
  print(sf.k,sf.c,'J',sf.n,'T',sf.T,'drop',sf.drop,'B',len(sf.B),Counter(map(len,sf.K)),'r',sf.r,'cnt',len(sf.keep),'rhs',Counter(sf.targets).most_common(4),'kr',rank(sf.zlin))
 def file(sf):
  return f's{sf.k}x{sf.c}'
 def export(sf):
  p=here/f'{sf.file()}.in'
  f=open(p,'w')
  print(sf.n,sf.r,file=f)
  for q in sf.zq:print(*q,file=f)
  for t in range(76):
   print(sf.targets[t],*[x[t]for x in sf.L],file=f)
  f.close()
  return p
 def residual(sf,z):
  h=sf.Q
  for i,w in enumerate(z):
   h^=sf.zlin[i]&repeat(w,sf.r)
   for j,u in enumerate(z[:i]):
    h^=spread(w&u,sf.zq[i][j],76)
  return h
 def prefix(sf,z):
  G=sf.Gc[:]
  for i,m in zip(sf.J,z):G[i]^=m
  return G
 def system(sf,z):
  # On any disjoint group, both control shifts are constants per gate. Their product can be moved into the free affine correction on that group.
  G=sf.prefix(z)
  col=[spread(apply(G,w),s,76) for (u,v),s in zip(sf.uv,sf.out)for w in (v,u)]+[C<<(76*i)for i in range(sf.r)]
  return col,sf.residual(z)
def spread(w,s,n):return XX(w<<(n*i)for i in ids(s))
def repeat(w,r):return w*((1<<(r*76))-1)//C
def tomat(h,r):return mat([h>>(i*76)&C for i in range(r)],76)
def proj(m,x):return (m&x)
def getsol(k):
 p=here/f'shift{k}.pkl'
 if p.is_file():return Shift(k)
 return Shift(k)
if __name__=='__main__':
 for k in [9,2,3,4,6,8,10,12,13,14]:
  a=Shift(k);a.cost();a.export()
