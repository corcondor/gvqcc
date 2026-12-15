from scheme import *
from operator import itemgetter
def isdstep(C,M,done,rng,epochs=120):
 # Short dependency of paired controls modulo the already supplied high functions,
 # on the 144 fully observed columns. Its erased coordinates are restored afterwards.
 FULL=(1<<144)-1; A={h:(w,0)for h,(w,c)in bs(v&FULL for v in C).items()};Free=set(range(95))-set(done)
 for i in done:
  for j in [2*i,2*i+1]:add(A,M[j]&FULL)
 ids0=[j for j in Free]
 even=sum(1<<(2*i)for i in ids0);best=999;hit=0
 for _ in range(epochs):
  rng.shuffle(ids0);G=[];D=A.copy()
  for j in ids0:
   for m in [j*2,j*2+1]:
    u,t=add(D,M[m]&FULL,1<<m)
    if not u:G.append(t)
  for i,t in enumerate(G):
   a=((t|t>>1)&even).bit_count()
   if a<best:best=a;hit=t
   for j in range(i):
    v=G[j]^t;w=((v|v>>1)&even).bit_count()
    if w<best:best=w;hit=v
  if best<=1:break
 S=list(sorted({j//2 for j in ids(hit)}))
 return S
def isdorder(C,M,early,seed=0,epochs=100):
 rng=random.Random(seed);pref=early[:];tot=0;dist=[];FULL=(1<<144)-1
 while len(pref)<len(early)+30 and tot<7:
  nxt=isdstep(C,M,pref,rng,epochs);rng.shuffle(nxt);pref+=nxt
  tot=len(C)+2*(len(pref)-len(early))-rank(v&FULL for v in C+[M[2*j+b]for j in pref for b in [0,1]])
  dist.extend([len(pref)]*(tot-len(dist)))
 extra=list(sorted(set(range(95))-set(pref)));rng.shuffle(extra);pref+=extra
 return pref,dist
def plant(C,M,early,order,r=6):
 FULL=(1<<144)-1; B=bs(v&FULL for v in C);KK=len(C);extras=[]
 for i in order[len(early):]:
  for j in [2*i,2*i+1]:
   u,c=add(B,M[j]&FULL,1<<(j+KK))
   if not u:
    zmask=c>>KK;target=apply(C,c&((1<<KK)-1))
    extras.append((zmask,target))
    if len(extras)==r:return extras
 return extras
def qspace(b):return list(b)+[u&v for i,u in enumerate(b)for v in b[1:i]]
def complete(Q,bas):
 zs=Ech(Q); S=Ech(bas);tot=zs.n
 pr=Ech(qspace(bas));st=bas[:];sizes=[]
 while S.n<tot:
  J=intersect(list(zs.piv.values()),list(pr.piv.values()),160);sizes.append(len(J));old=S.n
  for v in J:
   if S.add(v):
    for u in st:pr.add(u&v)
    st.append(v)
  if old==S.n:break
 return sizes,st
def meet_basis(a,b):
 B=bs(a);out=[];n=len(a)
 for x in b:
  u,v=add(B,x,0)
  if not u and v:out.append(apply(a,v))
 return out
def independent(new,old):
 B=bs(old);return [x for x in new if add(B,x)[0]]
def anchors_first(W,base):
 return independent(meet_basis(qspace(base),W),base)
def widthcosts(C,ms,order,early):
 G=C[:];cost=[];H=rank(C+ms);stop=95
 for i,j in enumerate(order):
  old=rank(G)
  G+=ms[2*j:2*j+2]
  if rank(G)==old:continue
  t=C[:9]+[ms[2*l+b]for l in order[i:] for b in [0,1]]
  cost.append((i,87-(rank(G)+rank(t)-H),t))
  if rank(G)==H:stop=i;break
 return cost,stop
def sparse_stack(C,ms,order,early,seed=0,rounds=150,depth=6):
 W=C+ms; base=C[:9];pool=anchors_first(W,base)
 costs,stop=widthcosts(C,ms,order,early)
 assert min(x[1] for x in costs)>=0
 Ts=[];prefix=[]
 for j in range(1,depth+1):
  hits=[(i,t)for i,s,t in costs if s<j]
  if len(hits):i,t=hits[-1]
  else:i,t=-1,W
  Ts.append(t);prefix.append(i)
 rng=random.Random(seed);Ct=Counter()
 # Initial slots have no restriction other than membership in W.
 dd=prefix.count(-1);assert dd<=depth
 precomputed={}
 for j in range(dd,depth):
  t=Ts[j]
  D=bs(t);E={}
  def proj(v):
   m=0
   while v:
    h=v.bit_length()-1
    if h not in D:m^=1<<h;v^=1<<h
    else:v^=D[h][0]
   return m
  Q=qspace(base)
  for i,x in enumerate(Q):add(E,proj(x),1<<i)
  precomputed[j]=(D,E)
 def candidates(j,aa):
  # detect all elements of quadratic closure lying in T + anchors
  S=base+aa;Q=qspace(S)
  D,E=precomputed[j];D=D.copy();E=E.copy()
  M=len(qspace(base))
  for t in aa:add(D,t)
  # Derive intersection by populating earlier Q-basis (with all known trivial anchor inputs eliminated)
  B={h:(w,0)for h,(w,c)in D.items()};R=[]
  for v in Q:
   u,c=add(B,v,v)
   if not u and c:R.append(c)
  return independent(R,S)
 for it in range(rounds):
  aa=[]
  while len(aa)<dd:
   x=apply(pool,rng.getrandbits(len(pool)))
   if rank(base+aa+[x])>len(base)+len(aa):aa.append(x)
  def step(aa):
   k=len(aa);Ct[k]+=1
   if k>=depth:return aa
   vv=candidates(k,aa)
   if not vv:return None
   rng.shuffle(vv)
   for v in vv[:3]:
    q=step(aa+[v])
    if q:return q
   return None
  ans=step(aa)
  if ans:return ans,prefix,Ct
 return None,prefix,Ct
