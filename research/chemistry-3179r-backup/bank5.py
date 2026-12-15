from pair237 import *
from itertools import combinations
FULL=(1<<144)-1
def forced_pair(k=5,seed=37):
 a=relations(k)
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 assert k in [5,7]; assert len(mix)==95
 i,j=[t for t in range(144,160)if t not in dep];assert (i,j)==(144,146)
 rng=random.Random(seed)
 mask=cmasks[i];D={};null=[]
 for b in range(144):
  r,c=add(D,((flatv[b]&mask)<<14)|freev[b],1<<b)
  if not r:null.append(c)
 v=(((flatv[i]^flatv[j])&mask)<<14)|(freev[i]^freev[j])
 r,p=red(D,v);assert not r
 d=p^apply(null,rng.getrandbits(len(null)))
 dep[j]=d^(1<<i)^(1<<j)
 dt=apply(z,d)
 def Q(x):return XX(s for b,s in enumerate(S)if x>>(2*b)&3==3)
 def f0(y):return h[y]^Q(z[y])
 sy=apply(h,d)^f0(i)^f0(j)^Q(dt)
 cols=[(v&mask)|((S[l//2]if dt>>(l^1)&1 else 0)<<245)for l,v in enumerate(MM)]
 target=(flatv[i]&mask)|(sy<<245)
 B={};KK=[]
 for l,v in enumerate(cols):
  w,t=add(B,v,1<<l)
  if not w:KK.append(t)
 w,val=red(B,target);assert not w
 assert len(KK)==40
 return a,cols,target,dt,KK
def qbasis(G):
 # left-to-right quotient projection, onto the first 144 columns
 B=bs(x&FULL for x in G);ij=[j for j in range(144)if j not in B]
 p={h:1<<j for j,h in enumerate(ij)}
 def project(v):
  x=v&FULL;w=0
  while x:
   h=x.bit_length()-1
   if h in B:x^=B[h][0]
   else:w^=p[h];x^=1<<h
  return w
 return project,len(ij)
def select(a,seed=38,initial=23,sizes=(4,4,3,2,2,2),limit=2500):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 G=hi0[:];cr=[];rng=random.Random(seed);A=list(dep.values())
 assert len(A)==15 and initial+sum(k-1 for k in sizes)==34
 def group(u):
  x=apply(G,u);B={};gg=[]
  for i,w in enumerate(G):
   p=x&w; r,t=add(B,XX(1<<j for j,d in enumerate(A)if (d&p).bit_count()&1),1<<i)
   if not r and t&~1 and (t^u)&~1:gg.append((u,t,x&apply(G,t)))
  T=bs(v&FULL for v in G)
  return [r for r in gg if add(T,r[2]&FULL)[0]]
 def push(u,v,p):
  assert apply(G,u)&apply(G,v)==p and not any((d&p).bit_count()&1 for d in A)
  G.append(p);cr.append((u,v))
  assert rank(g&FULL for g in G)==len(G)
 def pushgroup(g,x):
  assert x
  push(g[0][0],XX(g[i][1]for i in ids(x)),XX(g[i][2]for i in ids(x)))
 while len(G)<initial:
  g=group(rng.getrandbits(len(G))&~1)
  if g:push(*rng.choice(g))
 # Adaptive information-set alignment of the first product group.
 def isd_first(k):
  t0=time.time();best=99;tries=0
  for rr in range(15):
   pool=[group(rng.getrandbits(len(G))&~1)for _ in range(140)]
   pool.sort(key=len,reverse=True)
   gs=pool[:k]
   R=G+[j[2]for g in gs for j in g];B={};sizes=[len(g) for g in gs]
   for i,x in enumerate(R):add(B,x&FULL,1<<i)
   if len(B)!=len(R):continue
   perm=list(range(95));km=sum(1<<(2*i)for i in perm)
   for _ in range(limit):
    rng.shuffle(perm);V=B.copy();null=[];tries+=1
    for j in perm:
     for l in (2*j,2*j+1):
      r,c=add(V,M[l]&FULL,1<<(l+len(R)))
      if not r:null.append(c)
     if len(null)>=6:break
    for c in null+[x^y for x,y in combinations(null,2)]:
     xv=c>>len(R);wt=((xv|xv>>1)&km).bit_count();best=min(best,wt)
     if wt>29:continue
     e=[i//2 for i in ids((xv|xv>>1)&km)]
     while len(e)<29:
      o=rng.choice(perm)
      if o not in e:e.append(o)
     Y=[M[2*j+b]for j in e for b in (0,1)]
     z=(c>>len(G))&((1<<sum(sizes))-1);masks=[]
     for q in sizes:masks.append(z&((1<<q)-1));z>>=q
     if not all(masks):continue
     prods=[XX(g[l][2]for l in ids(xx))for xx,g in zip(masks,gs)]
     if rank(u&FULL for u in G+Y)!=len(G)+58:continue
     if rank(u&FULL for u in G+Y+prods)!=len(G)+58+k-1:continue
     for xs,g in zip(masks,gs):pushgroup(g,xs)
     print('ISD',sizes,wt,'tries',tries,'time',round(time.time()-t0,3),'G',len(G),flush=True)
     return e
  raise ValueError(('no initial alignment',best,tries))
 early=isd_first(sizes[0]);E=[M[2*j+b]for j in early for b in (0,1)]
 for k in sizes[1:]:
  t0=time.time();p,dim=qbasis(G+E);r,res=qbasis(G)
  assert dim<=64
  if k==2:nt=7000 if len(G)<36 else 2400
  else:nt=1800
  pool=[];seen=set()
  for i in range(nt):
   u=rng.getrandbits(len(G))&~1
   if u in seen:continue
   seen.add(u);g=group(u)
   if g:pool.append(g)
  pool.sort(key=len,reverse=True)
  if k>2:
   # pick a homogeneous, high-dimensional set to maximize joint rank.
   sz=len(pool[35])
   pool=[g for g in pool if len(g)>=sz]
  seq=[f"{len(pool)} {k} 40000000 {rng.getrandbits(61)}"]
  for g in pool:
   vals=[]
   for _,_,x in g:
    w=r(x)
    vals.extend([p(x),(w^(w>>64))&((1<<64)-1)])
   seq.append(' '.join(str(j)for j in [len(g)]+vals))
  q=subprocess.run(['./fastjoint'],text=True,input='\n'.join(seq)+'\n',capture_output=True)
  if q.returncode:raise ValueError(('failed joint',len(G),k,Counter(map(len,pool)),q.stderr.strip()))
  ans=list(map(int,q.stdout.split()));print('joint',k,'at',len(G),'D',dim,'tries',ans[0],'groups',[len(pool[z])for z in ans[1::2]],'time',round(time.time()-t0,3),flush=True)
  for gi,xx in zip(ans[1::2],ans[2::2]):pushgroup(pool[gi],xx)
  assert rank(x&FULL for x in G+E)==144-dim+k-1
 assert rank(x&FULL for x in G+E)==92
 return G,cr,early
import json
def materialize(k,pr,aligned,seed=73):
 a,cols,target,dt,KK=pr;G,cr,early=aligned
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 # Restore the prefix from its integer masks. These are the authoritative coordinates.
 G=hi0[:]
 for l,r in cr:G.append(apply(G,l)&apply(G,r))
 # lift the full 144 basis projection to the two live paired columns
 D={};cond=[];V=cols[:]
 for x in G:assert add(D,x&FULL,((x>>144)&1)<<190)[0]
 for j in early:
  for i in (2*j,2*j+1):
   r,t=add(D,M[i]&FULL,1<<i)
   if not r:cond.append(t)
 assert len(D)==92
 for i,t in enumerate(cond):
  target|=(t>>190)<<(280+i)
  for b in ids(t&((1<<190)-1)):V[b]|=1<<(280+i)
 R={};null=[]
 for i,r in enumerate(V):
  w,v=add(R,r,1<<i)
  if not w:null.append(v)
 r,v=red(R,target);assert not r
 zz=z[:];hs=h[:];rng=random.Random(seed)
 zz[144]=v^apply(null,rng.getrandbits(len(null)));zz[146]=zz[144]^dt
 def Q(t):return XX(s for i,s in enumerate(S)if t>>(2*i)&3==3)
 for j in [144,146]:
  hs[j]=h[j]^Q(z[j])^Q(zz[j])
  assert not ((apply(MM,zz[j])^flatv[j])&cmasks[j])
 ms=[sum(((v>>i)&1)<<j for j,v in enumerate(zz))for i in range(190)]
 assert all(not apply(zz,m)and not apply(hs,m)for m in dep.values())
 E=[ms[2*j+b]for j in early for b in [0,1]]
 assert rank(hi0+ms)==145 and rank(G+E)==92
 print('lifted',k,'flags',len(null),'constraints',len(cond),'ann',len(dep),'T',rank(G+E),flush=True)
 return (G,cr,E,[],list(dep.values())),(ms,hs,zz,early)
def bp_profile(a,plan,order,verb=False):
 C,ms,hs,zz,cr,early=plan;G=C+LOW;K=rank(G+ms)
 comb=[x^z for x,z in zip(ms,lowrows(a))]
 assert len(C)==92 and K==152
 heights=[]
 for i,j in enumerate(order):
  old=rank(G);G+=ms[2*j:2*j+2]
  if rank(G)==old:continue
  T=C[:14]+PROTECT+[comb[2*l+b]for l in order[i:]for b in [0,1]]
  w=rank(G)+rank(T)-K
  assert rank(G+T)==K
  heights.append((i,w))
 return max(v for i,v in heights)
def schedule(k,a,mat,realfile=None,seed=556):
 (G,cr,E,flags,D),(ms,hs,zz,early)=mat
 if realfile:
  cr=readf(realfile);C=G[:14]
  for u,v in cr:
   C.append(apply(C,u)&apply(C,v))
 else:
  C=G[:];X=bs(C)
  for u in E:
   if add(X,u)[0]:C.append(u)
 assert len(C)==92 and rank(C+E+G)==92
 order=early[:];tail=list(sorted(set(range(95))-set(early)));random.Random(seed).shuffle(tail);order+=tail
 plan=C,ms,hs,zz,cr,early
 w=bp_profile(a,plan,order);assert w<=99
 return plan,order,w
def start(k,aligned):
 pr=forced_pair(k);a=pr[0];mat=materialize(k,pr,aligned)
 plan,order,w=schedule(k,a,mat)
 print('mock',w,'width',w-1+30,'closure',complete(plan[0],a[4])[0],flush=True)
 assert len(complete(plan[0],a[4])[1])==92
 write(a,mat[0],name='b'+str(k))
 p=Path('b'+str(k)+'.in')
 p.write_text(p.read_text().replace(' 87 0 0',' 92 0 0',1))
if __name__=='__main__':
 k=5;aligned=json.loads(Path('align5.json').read_text())
 start(k,aligned)
