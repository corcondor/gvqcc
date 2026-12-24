"""Search an additional group-constrained AND at one early Bank 1 cut.

The JSON input plan is never edited. Each success prints two 233-row
control truth vectors to append to that cut's stream_progress list.
"""
import json,random,sys,subprocess
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
SCR=Path(__file__).resolve().parent
sys.path.insert(0, str(SCR.parent))
from check import verify, apply, add, red, bs
slen,nr=126,233
ff=(1<<slen)-1
def ws(t):
    return ' '.join(f'{(t>>(64*i))&((1<<64)-1):x}' for i in range(4))
def log(*args):
    print(*args,flush=True)
def parity(x):
    return x.bit_count()&1
def getG(A):
 GG={}
 for i,v in enumerate(rows[slen:],slen):GG.setdefault(v[0]&~112,[]).append(i)
 G=sorted([sum(1<<i for i in v) for v in GG.values()],key=lambda x:-x.bit_count())
 def diff(x):return sum(h&(x^-bool(x&h&-h))for h in G)
 J=[];B={}
 for a in A:
  if add(B,diff(a))[0]:J.append(a)
 return G,J
def setup(A,T,pa):
 GG,J=getG(A)
 def diff(x):return sum(g&(x^-bool(x&g&-g))for g in GG)
 B={}
 K=[]
 for t in A:
  r,m=add(B,diff(t),t)
  if not r:K.append(m)
 assert len(K)+len(J)==len(A)
 B=bs(A)
 V=[v for v in T if add(B,v)[0]]
 return GG,J,K,V
def exact_class(ax,bx,z,mask,GG,K,A,rng):
 def split(w,mask,ref):
  B={};U=[]
  for t in K:
   r,v=add(B,t&mask,t)
   if not r:U.append(v)
  r,v=red(B,(w^ref)&mask)
  if r:return None
  return w^v,U
 ma=mb=mc=va=vb=vc=patch=patch_b=co=0
 free=ff
 for g in GG:
  g &= mask
  if not g:continue
  first=g&-g
  if g==first: free|=g;continue
  u,v,w=[g&(q^-bool(q&first))for q in [ax,bx,z]]
  if not u and not v:
   if w:return None
   free|=first;continue
  cases=[(i,j)for i in [0,1]for j in [0,1] if (u&v)^(-i&v)^(-j&u)==w]
  if not cases:return None
  i,j=rng.choice(cases)
  if u and not v:
   mb|=first;vb|=first&-j
   if j:patch|=first
   else:mc|=first
  elif v and not u:
   ma|=first;va|=first&-i
   if i:patch_b|=first
   else:mc|=first
  elif v==u:
   if i==j:patch|=first;patch_b|=first
   else:co|=first; mc|=first
  else:
   ma|=first;mb|=first;mc|=first
   va|=first&-i;vb|=first&-j;vc|=first&-(i&j)
 L=[split(x,m,v) for x,m,v in [(ax,ma,va),(bx,mb,vb),(z,mc,vc)]]
 if not all(L):return None
 (a,X),(b,Y),(c,Z)=L
 return a,b,c,X,Y,Z,free,patch,patch_b,co
def iter_class(A,T,pa,L,seed):
 GG,J,K,V=setup(A,T,pa)
 rng=random.Random(seed)
 for m,j,a,b,z in L:
  x=apply(J,int(a,16));y=apply(J,int(b,16));c=apply(V,j)^apply(J,int(z,16))
  mask=((1<<nr)-1)^sum(1<<i for i,M in pa.items() if any(parity(c&(p^M[0])) for p in M[1:]))
  assert mask.bit_count()==nr-m
  Kp=[v&mask for v in K];Ap=[v&mask for v in A]
  for u,v,w in [(x,y,c),(y,x,c),(x,y^x,c^x),(y^x,x,c^x),(y,y^x,c^y),(y^x,y,c^y)]:
   t=exact_class(u&mask,v&mask,w&mask,mask,GG,Kp,Ap,rng)
   if t:yield (sum(map(len,t[3:6]))-sum(x.bit_count() for x in t[6:]),t,mask,j,m)
def single(args):
 ix,w,A,T,pa,seed=args
 sc,(a,b,d,X,Y,Z,F,M,B,C),mask,j,m=w
 R=[x&mask for x in A];Q=[x&mask for x in T]
 inp=f"{len(X)} {len(Y)} {len(Z)} {len(R)} {seed+ix}\n"+'\n'.join(map(ws,[a,b,d,F,M,B,C]+X+Y+Z+R))+'\n'
 p=subprocess.run([str(SCR/'tight_joint')],input=inp,capture_output=True,text=True)
 if p.returncode==2:return None
 assert not p.returncode
 vals=[int(z,16) for z in p.stdout.split()]
 hit=tuple(sum(w<<(64*i)for i,w in enumerate(y))for y in (vals[:4],vals[4:]))
 if not hit:return None
 x,y=hit
 r=bs(R);q=bs(Q)
 assert not red(q,x&y)[0]
 va,vb=apply(A,red(r,x)[1]),apply(A,red(r,y)[1])
 act=va&vb
 vc=apply(T,red(q,act&mask)[1])
 H=vc&ff
 pn={i:[m for m in h if parity(H&(m^h[0]))==((act^vc)>>i)&1]for i,h in pa.items()}
 assert all(pn.values())
 return va,vb,pn
def launch(A,T,pa,n0,base):
 G,J,K,V=setup(A,T,pa)
 def f(t):return ' '.join(ws(t>>126).split()[:2])
 inp=[f'{len(V)} {len(J)} {len(G)} 0 0 {nr-slen}']+[f(t)for t in J+G+V]+[str(n0),str(base)]
 p=subprocess.run([str(SCR/engine)],input='\n'.join(inp)+'\n',capture_output=True,text=True,check=True)
 return sorted([(int(w),int(h,16),a,b,c,int(r))for w,h,a,b,c,r in [x.split()for x in p.stdout.splitlines()]],key=lambda t:t[-1])

def run(p,A,T,prior,u,n0,N):
 found=u.get('stream_progress',{}).get(str(p),[])
 for a,b in found:
    A=A+[a&b]
    prior=prior+[a&b]
 if len(A)==len(T):
    raise SystemExit('This cut is already complete.')
 pa={i:[0]for i in range(slen,nr)}
 gg,jj,kk,vv=setup(A,T,pa)
 if (engine=='selmany' and len(jj)+len(vv)>34) or len(jj)>62:
    raise SystemExit('This bounded sampler targets the early cuts only.')
 def diff(x):return sum(h&(x^-bool(x&h&-h))for h in gg)
 J=bs([diff(v) for v in jj])
 pre=[a&b for a,b in u['prefix_stage3']]
 p2,p3=u['p2_199'],u['p3_199']
 controls=[t for t in [p2^pre[0],p3]+pre if diff(t) and sum(bool(h&diff(t))for h in gg)<=15 ]
 if engine=='singlewide':
    controls=[p2^pre[0]]
    N=1
 S=[]
 for j in range(N):
  t=controls[(j+n0)%len(controls)]
  r,m=red(J,diff(t))
  assert not r
  L=launch(A,T,pa,n0+j,m)
  S.extend(L[:16])
  log('batch',j,m,sum(bool(h&diff(t))for h in gg),len(L),L[0][-1] if L else 'empty')
 X=sorted(S,key=lambda v:v[-1])[:80]
 V=sorted(iter_class(A,T,pa,[x[:5] for x in X],n0),key=lambda t:-t[0])
 log('patterns',len(V),Counter(t[0] for t in V))
 def val(x):
  sc,w,mask,i,m=x
  a,b,c,X,Y,Z,F,M,W,Co=w
  ka=len(X)-M.bit_count()
  kb=len(Y)-W.bit_count()
  kc=len(Z)
  return sc-0.12*abs(ka-42)-0.10*abs(kb-42)-0.11*abs(kc-45)
 V.sort(key=val,reverse=True)
 arg=[(j,w,A,T,pa,n0*1000)for j,w in enumerate(V[:100])]
 with ThreadPoolExecutor(max_workers=2) as ex:
  for ix,v in enumerate(ex.map(single,arg)):
   if ix%30==0:log('tried',ix)
   if v:
    a,b,pn=v
    assert not red(bs(A),a)[0] and not red(bs(A),b)[0]
    assert red(bs(prior),a&b)[0] and not red(bs(T),a&b)[0]
    log('hit',p,ix,a,b)
    return True
 return False

if __name__=='__main__':
 u=json.loads((SCR.parent/'plan1.json').read_text())
 rows=[{int(k):v for k,v in g.items()} for g in u['rows']]
 engine=sys.argv[4] if len(sys.argv)>4 else 'singlewide'
 if engine not in {'selmany','singlewide'}:raise ValueError(engine)
 cut,seed,attempts=map(int,sys.argv[1:4])
 jobs=verify(1)
 job=next(j for j in jobs if j[0]==cut)
 for i in range(attempts):
    if run(*job,u,seed+37*i,5):
        break
 else:
    log('Budget exhausted with no additional product.')
