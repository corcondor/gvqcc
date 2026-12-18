from apro import prepare,side
from prep import *
import subprocess
def build(k,q,path='wild.in',verbose=True,replay=None):
 s,f=get(k);n=s.n;s.exclude=q["ex"][2]
 pg=Program(k,s.G)
 for i in range(17,s.first):
  _,a,b,w,*_=s.M[i-17];pg.mul(a,b,'orig'+str(i-17))
 labels={int(y):z for y,z in q['labels'].items()};m=sum(1<<y for y in labels);z=mat([labels.get(y,0)for y in range(76)],n)
 care=F^mixmask(s.c,C^m);G=s.G[:91]
 for j,r in zip(s.J,z):G[j]^=mixmask(s.c,r)
 rng=random.Random(308)
 def lift(w):
  B=bs([a&care for a in pg.ix])
  return apply(pg.ix,express(B,w&care))
 for v in q['basis']:
  x=next(x for x,I in f.reg.items()if set(ids(v))<=set(I))
  t=f.extend(v,x,apply(f.HH,v)^apply(z,v),None,m,rng)
  _,h,g,x=t;pg.mul(high(h)^mx[x],high(g)^mx[s.c],f'h{v}')
  lift(apply(G[s.first:],v))
 q=dict(q,extra=[[],[]])
 trail=[]
 for ix,(x,I)in enumerate(f.reg.items()):
  while True:
   _,_,D,xx,T,bv=prepare(k,q,ix,path)
   u0=min(I)
   if len(bv)==len(I):break
   if replay is not None:
    ch,a,b,t,u,v=replay[len(trail)]
    assert ix==ch
   else:
    p=subprocess.run(['./wfree2'],stdin=open(path),capture_output=True)
    if verbose:print(ix,len(bv),p.stderr.decode().strip(),p.stdout.decode().strip(),flush=True)
    if not p.stdout:return None
    a,b,t,u,l,v,h=map(int,p.stdout.split());u|=l<<64;v|=h<<64
   J=side(s,x);nr=len(I)+len(J)
   full=(1<<len(I))-1
   def make(w,r):
    sel=(w&full)<<u0
    assert apply(f.π,r)==apply(f.A,sel)
    gx=(apply(f.G,sel)&C)^apply([rx(s.G[j],x)for j in J],(w>>len(I))&((1<<len(J))-1))
    cc=apply(D,sel)&m
    out=high(r)^mixmask(x,gx)^mixmask(s.c,cc)
    if w>>(nr+0)&1:out^=mx[x]
    if w>>(nr+1)&1:out^=mx[s.c]
    return out
   A=lift(make(a,u));B=lift(make(b,v))
   assert apply(f.π,u&v)==apply(f.A,(t&full)<<u0)
   assert not (A&B^make(t,u&v))&care
   pg.mul(A,B,f"late_{x}_{t}")
   q['extra'][ix].append(t&((1<<nr)-1))
   trail.append([ix,a,b,t,u,v])
 for j in range(91,len(s.G)):
  if j in s.T or j==s.exclude:continue
  x,=[x for x in s.ex if rx(s.G[j],x)]
  pg.selector(x,rx(s.G[j],x),f'x{x}_{j}');assert pg.ix[-1]==s.G[j]
 V=[lift(t)for t in G]
 z=[rx(V[i]^s.G[i],s.c)for i in s.J]
 for j in range(91,len(s.G)):
  V.append(0 if j in s.T else s.G[j])
 if q["ex"][0]=="pt":
  _,_,j,ug,uh,out=q['ex']
  x,=[x for x in s.ex if rx(s.G[j],x)]
  J=[j0 for j0 in range(91,95) if j0!=j]
  ext=V[:91]+[V[idx]for idx in J]
  g=apply(ext,ug);h=apply(ext,uh)
  v=(g&h)^mixmask(x,out^rx(s.G[j],x))
 else:
  _,_,j,d,p,e,e2,e3,extra=q['ex']
  x,=[x for x in s.ex if rx(s.G[j],x)]
  b,=[y for y in s.ex if y!=x and y!=s.c]
  B=bs([rx(v,x)for v in G])
  om=91+((j-91)^1)
  P=rx(s.G[j],x)^(rx(s.G[om],x) if d else 0)^(C if p else 0)
  u=express(B,P)
  g=apply(V,u)
  if e:g^=F^mx[b]^mx[x]^mx[s.c]
  if e2:g^=mx[b]
  if e3:g^=mx[s.c]
  J=[j0 for j0 in range(91,95) if j0!=j]
  g^=apply([s.G[l]for l in J if rx(s.G[l],b)],extra)
  ext=V[:91]+[V[idx]for idx in J]
  vals=ext+[g&v for v in ext]
  # find target correction on valid c labels
 req=s.residual(z)
 dq=spread(C,s.ds[j-17],76)
 for (a,bb),d0 in zip(s.uv,s.out):
  aa,bc=apply(V,a),apply(V,bb)
  dq^=spread((rx(bc,s.c) if (a>>j)&1 else 0)^(rx(aa,s.c) if (bb>>j)&1 else 0)^(C if ((a&bb)>>j)&1 else 0),d0,76)
 mask=0
 for y in ids(m):
  out=bitver([req>>(76*i) for i in range(s.r)],y)
  if out:
   assert out==bitver([dq>>(76*i) for i in range(s.r)],y)
   mask|=1<<y
 if q["ex"][0]!="pt":
  a=express(bs([v&care for v in vals]),s.G[j]^mixmask(s.c,mask))
  h=apply(ext,a>>len(ext));v=apply(vals,a)
 assert ((v^s.G[j])&care)==mixmask(s.c,mask)
 pg.mul(g,h,f'extend_{x}_{j}')
 V[j]=v
 cc=rx(v,s.c)
 assert (v^s.G[j])==mixmask(s.c,cc)
 import copy
 s=copy.copy(s)
 s.Gc=s.Gc[:];s.Gc[j]=cc
 s.Q=s.residual(z)^(dq&repeat(cc,s.r))
 assert not s.Q&repeat(m,s.r)
 s.zlin=[];s.zq=[]
 s.Gc=[rx(t,s.c)for t in V]
 s.J=[]
 return pg,s,f,V,[],m,trail

