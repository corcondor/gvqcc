from lift import *
def paired(a,left=149,right=152,n=27,seed=1,limit=78,verbose=True):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 assert left not in dep and right not in dep and cmasks[left]==cmasks[right]
 mask=cmasks[left];rng=random.Random(seed)
 C=hi0[:];cr=readf("run27.out")
 for u,v in cr:C.append(apply(C,u)&apply(C,v))
 assert rank(C)==87
 def lift(j,keep):
  return (XX(((c>>j)&1)<<(259+i)for i,c in enumerate(C[9:9+keep]))|((flatv[j]&mask)<<14)|freev[j])
 for kk in range(limit,-1,-1):
  D={};null=[]
  for j in range(144):
   r,t=add(D,lift(j,kk),1<<j)
   if not r:null.append(t)
  r,p=red(D,lift(left,kk)^lift(right,kk))
  if not r:break
 assert not r
 d=p^apply(null,rng.getrandbits(len(null)))
 delta=apply(z,d)
 def correction(q):return XX(s for i,s in enumerate(S)if(q>>(2*i)&3)==3)
 f0=lambda i:sum(int(WW[int(b0[i]),j])<<(7*j)for j in range(5))
 target=((flatv[left]&mask)<<35)| (apply(h,d)^f0(left)^f0(right)^correction(delta))
 B={};freeq=[]
 for i,col in enumerate(MM):
  v=((col&mask)<<35)|(S[i//2] if delta>>(i^1)&1 else 0)
  w,t=add(B,v,1<<i)
  if not w:freeq.append(t)
 w,v=red(B,target)
 if w:raise ValueError("invalid pair")
 v^=apply(freeq,rng.getrandbits(len(freeq)))
 z[left]=v;z[right]=v^delta
 h[left]=f0(left)^correction(z[left]);h[right]=f0(right)^correction(z[right])
 dep[right]=d^(1<<left)^(1<<right)
 assert apply(z,dep[right])==0 and apply(h,dep[right])==0
 M[:]=[sum(((v>>i)&1)<<j for j,v in enumerate(z))for i in range(190)]
 assert all(not apply(z,c)and not apply(h,c)for c in dep.values())
 G=C[:9+kk]
 assert not any((q&t).bit_count()%2 for q in G for t in dep.values())
 flags=[(1<<j)^(int(j==left)<<right)for j in range(144,160)if j not in dep]
 E=M[:2*n]
 if verbose:print("pair",left,right,"relation",hex(dep[right]),"retained",kk,"free relation",len(null),"free lift",len(freeq),"total",rank(hi0+M),"T",rank(G+E+flags),"maxT",87+len(flags))
 return G,cr[:kk],E,flags,list(dep.values())
def write(a,pr,name='p238'):
 C,cr,E,flags,A=pr
 t=[f"160 {len(C)} {len(A)} {len(E)} 87 0 {len(flags)}"]
 for v in C+A+E:t.append(' '.join(str((v>>(64*j))%2**64) for j in range(3)))
 t.append(' '.join(str(next(ids(f)))for f in flags))
 Path(f"{name}.in").write_text('\n'.join(t)+'\n')
 Path(f"{name}.prefix").write_text('78\n'+''.join(f'{u} 0 {v} 0\n'for u,v in cr))

def assign_pair(a,n=27,seed=1,extra=(),file='run238.out',early=None,left=149,right=152,mock=False):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 early=list(range(n))if early is None else early;el={2*i+b for i in early for b in [0,1]}
 fcols=[i for i in range(144,160)if i not in dep]
 FULL=(1<<144)-1
 C=hi0[:];cr=readf('run27.out' if mock else file)
 for x,y in cr:
  v=apply(C,x)&apply(C,y)
  C.append(v)
 if mock:C=[v^(((v&dep[right]).bit_count()&1)<<right)for v in C]
 assert not any((v&m).bit_count()&1 for v in C for m in dep.values())
 assert len(C)==87 and rank(v&FULL for v in C)==87
 B=bs(v&FULL for v in C)
 earlyval={}
 for j in el:
  r,t=red(B,M[j]&FULL);assert not r
  earlyval[j]=apply(C,t)
 rng=random.Random(seed)
 ms=M[:];zz=z[:];hs=h[:]
 delta=z[left]^z[right]
 pd=[S[i//2] if delta>>(i^1)&1 else 0 for i in range(190)]
 for col in fcols:
  A=cmasks[col];u=flatv[col]&A
  if col==left:u|=apply(pd,z[left])<<245
  for i,(zmask,value) in enumerate(extra):u|=((value>>col)&1)<<(280+i)
  D={};null=[];vec=0
  for j,v in enumerate(MM):
   p=v&A
   if col==left:p|=pd[j]<<245
   for i,(zmask,value) in enumerate(extra):p|=((zmask>>j)&1)<<(280+i)
   if j in earlyval:
    if earlyval[j]>>col&1:u^=p;vec^=1<<j
   else:
    r,t=add(D,p,1<<j)
    if not r:null.append(t)
  r,t=red(D,u)
  if r:raise ValueError(('solve failed',col,r))
  vec^=t^apply(null,rng.getrandbits(len(null)))
  zz[col]=vec
 zz[right]=zz[left]^delta
 for col in fcols+[right]:
  vec=zz[col]
  for j in range(190):ms[j]=(ms[j]&~(1<<col))|((vec>>j&1)<<col)
  hs[col]=sum(int(WW[int(b0[col]),j])<<(7*j)for j in range(5))^XX(s for j,s in enumerate(S) if vec>>(2*j)&3==3)
 assert all(earlyval[j]==ms[j]for j in el)
 assert rank(hi0+ms)==160-len(dep)
 assert all(not apply(zz,r) and not apply(hs,r)for r in dep.values())
 assert all(not (apply(ms,q)^v)for q,v in extra)
 return C,ms,hs,zz,cr,early
def sparseflags(C,ms,order,early,flags,seed=0,rounds=150,depth=6,maxbranches=4):
 W=C+ms; base=C[:9];pool=anchors_first(W,base)
 costs,stop=widthcosts(C,ms,order,early)
 assert min(x[1] for x in costs)>=0
 Ts=[];prefix=[]
 for j in range(1,depth+1):
  hits=[(i,t)for i,s,t in costs if s<j]
  if len(hits):i,t=hits[-1]
  else:i,t=-1,W
  Ts.append(t+flags);prefix.append(i)
 rng=random.Random(seed);Ct=Counter()
 dd=prefix.count(-1);assert dd<=depth
 precomputed=[]
 for j in range(depth):
  D=bs(Ts[j]);precomputed.append({h:(w,0)for h,(w,c)in D.items()})
 def candidates(j,aa):
  S=base+aa; Q=qspace(S)
  B=precomputed[j].copy();R=[]
  for a in aa:add(B,a)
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
   for v in vv[:maxbranches]:
    q=step(aa+[v])
    if q:return q
   return None
  ans=step(aa)
  if ans:return ans,prefix,Ct
 return None,prefix,Ct
def forceflags(C,ms,order,anchors,prefix):
 FULL=(1<<144)-1
 ex=[]
 for i,(a,p)in enumerate(zip(anchors,prefix)):
  if p<0:continue
  rows=C[:9]+anchors[:i];I=[2*j+b for j in order[p:]for b in [0,1]]
  Z=rows+[ms[j]for j in I];D=bs(v&FULL for v in Z);e,t=red(D,a&FULL)
  assert not e
  zmask=sum(1<<I[j] for j in ids(t>>len(rows)))
  target=a^apply(rows,t&((1<<len(rows))-1))
  ex.append((zmask,target))
 return ex
if __name__=='__main__':
 a=bank0();pr=paired(a);write(a,pr)
 t=Path('head/phase1bs5.cpp').read_text().replace('v.set(y); delta.push_back(v);','v.set(y); if (y==149) v.set(152); delta.push_back(v);')
 Path('phase1pair.cpp').write_text(t)
