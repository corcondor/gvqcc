"""Joint generator, live-space and schedule search for Bank 5.
Reads only the parent KMB+NPZ and the previously published generator sources.
No diagnostic circuit is written unless --diagnostic-out is set explicitly.
"""
from pathlib import Path
import argparse,sys,subprocess,hashlib,json
from tempfile import TemporaryDirectory
HERE=Path(__file__).resolve().parent
prior=HERE.parents[2]/'verified-3156-qrom'
sys.path[:0]=[str(prior/'experiments'/'bank5'),str(prior/'chemistry')]
import make5 as base
from make5 import *
from native_kmb import NativeKMB,Op
from emit import Emit

def initialize():
 global loc,adj,X,W,free,U,L,Z,old,m,UL,L0
 tr,orig,w,Y,T,free,init=base.parent()
 adj,U=base.adjoint(w,Y,T)
 W,X,loc,frozen,L,Z=base.labels(w,Y,adj,free,init)
 # Extend only the pure seed part of the earlier generation.
 old=Program(5,orig)
 for pc,h,a,b,p in tr[:4]:old.mul(a,b,'low')
 for a,b in init:old.mul(hy(a),hy(b),'seed')
 from itertools import islice
 for a,b in islice(base.high_products(U,L,frozen),15):old.mul(hy(a),hy(b),'high')
 m=len(L);UL=mat(L,144);L0=(1<<144)-1
def packed(x):return sum(t<<(64*i)for i,t in enumerate(x))
def proj(vals,x):return sum(dot(t,x)<<j for j,t in enumerate(vals))
def matproj(vals,n):return mat(vals,n)
def lam(t):return apply(UL,t&L0)
def zz(v):return apply(Z,v)
def lift(t):
 t&=L0
 return t+sum(dot(t,h)<<(144+i)for i,h in enumerate(U))
def mixed(t):
 z=zz(lam(t))
 return hy(t)^XX(((z>>(16*h))&65535)<<(128*h+80)for h in range(9))
def unique(ls,limit=None):
 out=[];B={}
 for v in ls:
  if add(B,v)[0]:out.append(v)
  if limit and len(B)>=limit:break
 return out
def intersection(A,B):
 return unique([apply(B,v>>len(A))for v in null(A+B)])
def swbasis(v,U):
 return apply(U,express(bs([lam(x)for x in U]),v))
def seed_p():
 ns=null([lam(x)for x in Z]);v=ns[0];p=lift(zz(v))
 assert not lam(p)
 return v,p
def pspace(r=100,n0=44,n=43,order=None):
 if order is None:order=loc
 v0,p=seed_p()
 seeds=free+[col(t,0)for t in old.ix[21:21+n0-14]]
 assert len(seeds)==n0
 base=seeds+[p]+[t for j in order[:n]for t in adj[2*j:2*j+2]]
 M=unique(base+[lift(1<<i)for i in range(144)],r+m)
 assert rank(base)<=len(M)
 if rank([lam(v)for v in M])!=m:raise ValueError('mix')
 assert all(not red(bs(M),v)[0]for v in base)
 H=unique(seeds+[p]+[apply(M,t)for t in null([lam(v)for v in M])])
 assert len(H)==r
 return M,H,seeds
def pure(H,seeds,projrows=None):
 spec=[f'{len(seeds)} {len(H)} {160-len(H)}']+[' '.join(str(t>>(64*i)&((1<<64)-1))for i in range(3))for t in seeds+(projrows or orth(H,160))]
 p=subprocess.run([EXEDIR/'pure'],input='\n'.join(spec)+'\n',capture_output=True,text=True,check=True,timeout=300)
 print('pure generators',len(p.stdout.splitlines()))
 return [(packed(y[:3]),packed(y[3:]))for y in map(lambda x:list(map(int,x.split())),p.stdout.splitlines())]
def fastblocks(M,H,cap=20000000):
 r=len(H);d=144-r
 v0,p=seed_p();reprs=bs([lam(v)for v in M])
 rep=[apply(M,express(reprs,1<<j))for j in range(m)]
 P0=apply(rep,v0)
 S=mat(orth([t&L0 for t in H],144),144)
 pi=lambda w:apply(S,w&L0)
 PI=mat(orth(H,160),160)
 b=bs([apply(PI,v&p)for v in H]);f0=apply(H,express(b,apply(PI,P0)))
 P0=f0&p;assert lam(P0)==v0
 B=[(v0,f0,p,None)];D=bs([v0])
 b1=bs([pi(t&p)for t in H])
 assert len(b1)==d
 ker=[apply(H,j)for j in null([pi(t&p)for t in H])]
 F0=apply(H,express(b1,pi(P0^p)))
 FH=[apply(H,express(b1,pi(z)))for z in Z]
 print('start fast',r,len(ker),flush=True)
 def pack(F,Y,u):
  return (pi(F&Y)^pi(u))|(((F>>144)|((lift(p&F)>>144)<<16)|((lift(Y&F)>>144)<<32))<<64)
 rng=random.Random(601)
 R=unique([rng.getrandbits(m)for _ in range(2*m)],m)
 def eq(v):
  v=apply(R,v)
  F=F0^apply(FH,v);y=zz(v)
  return pack(F,y,apply(rep,v))^((lift(y^p)>>144)<<80)
 def pair(w):return f'{w&((1<<64)-1)} {w>>64}'
 spec=[f'{m} {d} {len(ker)} {express(bs(R),v0)}',pair(eq(0))]
 for j in range(m):
  for i in range(j):spec.append(pair(eq((1<<i)^(1<<j))^eq(1<<i)^eq(1<<j)^eq(0)))
  spec.append(pair(eq(1<<j)^eq(0)))
  for t in ker:spec.append(pair(pack(t,zz(R[j]),0)^pack(t,0,0)))
 # contributions from ker to F, pF independent of v
 # store them implicitly as constants on all coefficient columns
 spec.extend(pair(pack(t,0,0))for t in ker)
 q=subprocess.run([EXEDIR/'mix',str(cap)],input='\n'.join(spec)+'\n',capture_output=True,text=True)
 print(q.stderr.split(' sec=')[0]);q.check_returncode()
 for line in q.stdout.splitlines():
  v,h,step=map(int,line.split());v=apply(R,v)
  F=F0^apply(FH,v)^apply(ker,h);Y=zz(v)
  G=lift(Y^p^(p&F))
  assert not red(bs(H),G^P0)[0]
  assert lam(F&G)==v and lift(F&G)==(F&G)
  assert not red(bs(M),F&G)[0]
  B.append((v,F,G,v0));add(D,v)
 assert len(B)==m
 return B
def verify(t):
 for a,b in [(4,5),(5,4)]:
  x=addr+getwords(a)+[0]*(t.header[1]-46);phase=0;z=0
  for o in t.ops:
   op=o.raw&127;w=o.wires
   if op==17:x[w[0]]^=F
   elif op==33:x[w[1]]^=x[w[0]]
   elif op==49:x[w[2]]^=x[w[0]]&x[w[1]]
   elif op==80:
    assert not phase
    phase=x[w[0]];x[w[0]]=0;z+=1
   elif op in (0,16,32):
    assert o.condition==0
    phase^=F if op==0 else x[w[0]] if op==16 else x[w[0]]&x[w[1]]
   else:raise ValueError(op)
  assert not phase and x==addr+getwords(b)+[0]*(len(x)-46)
  assert z==134
def extend(H,target,rng):
 P=mat(orth(H,160),160)
 for i in range(40000):
  v=apply(H,rng.getrandbits(len(H)))
  T=bs([apply(P,v&h)for h in H])
  e,w=red(T,apply(P,target))
  if not e:
   return v,apply(H,w)
 raise RuntimeError('extend')
def plan(inp,n=43,nseed=26,order=None):
 M,H,seeds,G,B=inp
 if order is None:order=loc
 r=len(H);v,p=seed_p();P0=B[0][1]&B[0][2]
 Y=free+[v for j in order[n:]for v in adj[2*j:2*j+2]]
 assert all(not red(bs(M),v)[0] for j in order[:n]for v in adj[2*j:2*j+2])
 R=intersection(M,Y)
 hret=intersection(H,Y)
 dx=P0^swbasis(v,R)
 pure=unique(seeds[:nseed]+[p]+hret+H,2*r-111)
 assert rank(pure+hret+[p])==len(pure)
 assert rank([u&v for u,v in combinations(pure[:nseed],2)]+pure[:nseed])==160
 assert rank([t&L0 for t in pure]+[t&p&L0 for t in pure])==144
 kept=unique(pure+[P0^dx]+R)
 assert len(kept)==len(pure)+m
 S=bs([lam(t)for t in kept])
 rng=random.Random(21323);more=[];live=kept[:]
 for t in Y:
  if not red(bs(live),t)[0]:continue
  aux=t^apply(kept,express(S,lam(t)))
  a,b=extend(pure,aux,rng)
  assert not red(bs(M+[a&b for a,b in more]+[a&b]),t)[0]
  more.append((a,b));live.append(a&b)
  assert not red(bs(live),t)[0]
 assert len(more)==111-r
 print('plan',len(M),len(R),len(pure),len(kept),len(more),flush=True)
 # Build first stage
 pg=Program(5,old.ix)
 for j,(x,y,nm)in enumerate(old.head[:len(seeds)-14+4]):
  pg.mul(apply(old.ix,x),apply(old.ix,y),nm)
 for a,b in G:pg.mul(hy(a),hy(b),'warm')
 for j,(key,a,b,q)in enumerate(B):
  h=hy(b) if q is None else mixed(b)
  pg.mul(hy(a)^xi(16),h,'m')
  assert pg.ix[-1]==mixed(a&b)
 assert len(pg.ix)==r+40
 for j in order[:n]:pg.pay(X[2*j]^mixed(adj[2*j]),X[2*j+1]^mixed(adj[2*j+1]),W[j],str(j))
 # CNOT basis change. Leave the initial 26 pure directions plus four low rows alone.
 liveW=pg.ix.copy()
 oldH=liveW[:]
 keep=liveW[:21]+[mixed(x)for x in kept[14:]]
 basis=unique(keep+liveW)
 assert len(basis)==len(liveW)
 trans=[express(pg.W,a)for a in basis]
 order0=trans[:]
 pre=[]
 def flip(i,j):pre.append((i,j));trans[j]^=trans[i]
 for j in range(1,len(basis)):
  if not trans[j]>>j&1:
   f=next(h for h in range(j+1,len(basis))if trans[h]>>j&1)
   flip(f,j)
  for h in range(1,len(basis)):
   if h!=j and trans[h]>>j&1:flip(j,h)
 for j in range(1,len(basis)):
  if trans[j]&1:flip(0,j)
 assert all(u==1<<j for j,u in enumerate(trans))
 pre.reverse()
 for i,j in pre:liveW[j]^=liveW[i]
 assert liveW==basis
 aft=Program(5,old.ix);aft.ix=keep.copy();aft.W=bs(aft.ix);aft.delta=pg.delta.copy()
 for a,b in more:aft.mul(hy(a),hy(b),'late')
 for j in order[n:]:aft.pay(X[2*j]^mixed(adj[2*j]),X[2*j+1]^mixed(adj[2*j+1]),W[j],str(j))
 # split free affine correction
 join=bs(pg.ix+aft.ix)
 eq=[express(join,t)for t in aft.delta];m0=len(pg.ix)
 pg.free=[t&((1<<m0)-1)for t in eq];aft.free=[t>>m0 for t in eq]
 assert len(pg.head)+len(aft.head)==134 and len(pg.tail)+len(aft.tail)==94
 return pg,aft,pre,basis,keep,len(pure)+7,nseed+7
def compile5(inp,n=43,nseed=26,order=None):
 pg,aft,pre,basis,keep,pureN,seedN=plan(inp,n,nseed,order)
 e=Emit();W=e.w;e.w.extend(range(128,46+len(pg.head)));O=e.ops
 def cnot(a,b):O.append(Op(33,(a,b)))
 def hmr(i):O.append(Op(80,(W[i],),0))
 def emit(pg,offset):
  for j,(x,y,t)in enumerate(pg.head):e.prod(x,y,W[offset+j])
  for j,z in enumerate(pg.free):
   if z&1:O.append(Op(17,(e.D[j],)))
   for i in ids(z&~1):cnot(W[i],e.D[j])
  for u,v,z,l in pg.tail:
   j=one(z);D=e.D
   fan=[Op(33,(D[j],D[h]))for h in ids(z^(1<<j))]
   O.extend(fan)
   e.prod(u,v,D[j]);O.extend(reversed(fan))
 def phase_basis(I,J):
  vs=[];g=[]
  for i in I:
   vs.append(keep[i])
   g.append(Op(128,(),None,0)if i==0 else Op(144,(W[i],),None,0))
  for i,j in J:
   vs.append(keep[i]&keep[j])
   g.append(Op(160,(W[i],W[j]),None,0))
  return bs(vs),g
 def erase(i,A):
  hmr(i);B,g=A
  O.extend(g[u]for u in ids(express(B,basis[i])))
 O.extend(e.tag);emit(pg,17)
 for i,j in pre:
  if i:cnot(W[i],W[j])
  else:O.append(Op(17,(W[j],)))
 P=[j for j in range(1,seedN)if keep[j]==hy(col(keep[j],0))]
 pureA=phase_basis([0]+P,combinations(P,2))
 assert len(pureA[0])==160
 for i in range(len(basis)-1,len(keep)-1,-1):erase(i,pureA)
 emit(aft,len(keep))
 for j in reversed(range(len(aft.head))):
  hmr(len(keep)+j);u,v,_=aft.head[j]
  e.prod(u,v,None,True)
 # Erase mixed directions using pure columns, x=5 and first mixed direction.
 Q=[j for j in range(1,pureN)if keep[j]==hy(col(keep[j],0))]
 A=[j for j in range(1,21)if j not in Q]
 B=phase_basis([0]+Q+A+[pureN],list(combinations(P,2))+[(q,j)for q in Q for j in A+[pureN]])
 for i in range(len(keep)-1,pureN,-1):erase(i,B)
 C=phase_basis([0]+Q+A,list(combinations(P,2))+[(q,j)for q in Q for j in A])
 erase(pureN,C)
 for i in range(pureN-1,seedN-1,-1):erase(i,pureA)
 for j in reversed(range(seedN-17)):
  hmr(j+17);u,v,_=pg.head[j]
  e.prod(u,v,None,True)
 O.extend(e.tag)
 t=load(5);t.ops=O
 t.header=tuple(1+max(max(g.wires,default=0)for g in O) if i==1 else z for i,z in enumerate(t.header))
 t=NativeKMB.parse(t.to_bytes());print(t.stats(),flush=True)
 verify(t);return t
if __name__=='__main__':
 parser=argparse.ArgumentParser()
 parser.add_argument('--diagnostic-out',type=Path)
 args=parser.parse_args()
 p=Path('parent/angle_k_5.kmb')
 assert hashlib.sha256(p.read_bytes()).hexdigest()=='65cfab97064747b69b4acda378ca8592d0aee2adeda5a57edb03d63f37952c72'
 assert hashlib.sha256(Path('parent/submission.npz').read_bytes()).hexdigest()=='b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0'
 with TemporaryDirectory()as td:
  EXEDIR=Path(td)
  for name,source in [('pure',Path(base.__file__).resolve().with_name('pure.cpp')),('mix',HERE/'mix.cpp')]:
   subprocess.run(['g++','-O3','-march=native','-std=c++17',source,'-o',EXEDIR/name],check=True)
  # base.high_products reads pure.cpp from the current directory.
  original=base.high_products
  def cached(U,L,frozen):
   return pure(frozen,frozen[:31],U+L)
  base.high_products=cached
  initialize()
  base.high_products=original
  V,H,seeds=pspace(96,46,41)
  B=fastblocks(V,H,cap=8000000)
  G=pure(H,seeds)
  t=compile5((V,H,seeds,G,B),41,22)
  assert t.header[1]==165 and t.stats()['toffoli']==228
  if args.diagnostic_out:
   with args.diagnostic_out.open('xb')as f:f.write(t.to_bytes())
  print('Exact forward and reverse check: 2438 transitions. Each of 134 HMR phase coefficients zero.')
  print('Diagnostic only. Width exceeds 128 by 37. No change to 3156.')
