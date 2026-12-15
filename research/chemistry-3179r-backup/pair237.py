from pair238 import *
def triple(a,kept=40,seed=1,prefix='run27.out',indices=(149,152,153),verbose=True):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 left,*others=indices
 assert all(i not in dep and cmasks[i]==cmasks[left] for i in indices)
 mask=cmasks[left];rng=random.Random(seed)
 C=hi0[:];cr=readf(prefix)
 for u,v in cr:C.append(apply(C,u)&apply(C,v))
 assert rank(C)==87
 def lift(j):
  return (XX(((c>>j)&1)<<(259+i)for i,c in enumerate(C[9:9+kept]))|((flatv[j]&mask)<<14)|freev[j])
 D={};null=[]
 for j in range(144):
  r,t=add(D,lift(j),1<<j)
  if not r:null.append(t)
 def correction(q):return XX(s for i,s in enumerate(S)if(q>>(2*i)&3)==3)
 f0=lambda i:sum(int(WW[int(b0[i]),j])<<(7*j)for j in range(5))
 Y=[m&mask for m in MM];target=flatv[left]&mask;deltas={}
 for ix,right in enumerate(others):
  r,p=red(D,lift(left)^lift(right))
  if r:raise ValueError(('retention impossible',kept))
  d=p^apply(null,rng.getrandbits(len(null)))
  dt=apply(z,d);deltas[right]=dt
  off=245+35*ix
  target|=(apply(h,d)^f0(left)^f0(right)^correction(dt))<<off
  for i in range(len(Y)):
   if dt>>(i^1)&1:Y[i]|=S[i//2]<<off
  dep[right]=d^(1<<left)^(1<<right)
 B={};freeq=[]
 for i,v in enumerate(Y):
  w,t=add(B,v,1<<i)
  if not w:freeq.append(t)
 w,v=red(B,target)
 if w:raise ValueError("invalid triple")
 v^=apply(freeq,rng.getrandbits(len(freeq)))
 z[left]=v
 for i,dt in deltas.items():z[i]=v^dt
 for i in indices:h[i]=f0(i)^correction(z[i])
 M[:]=[sum(((v>>i)&1)<<j for j,v in enumerate(z))for i in range(190)]
 assert all(not apply(z,c)and not apply(h,c)for c in dep.values())
 G=C[:9+kept]
 assert not any((q&t).bit_count()%2 for q in G for t in dep.values())
 flags=[1<<144,1<<145,sum(1<<j for j in indices)]
 E=M[:54]
 if verbose:print("triple",indices,"retained",kept,"free relation",len(null),"free lift",len(freeq),"total",rank(hi0+M),"T",rank(G+E+flags),"maxT",87+len(flags))
 assert rank(G+E+flags)==87+len(flags)
 Cmock=[v^XX((((v&dep[i]).bit_count()&1)<<i) for i in others)for v in C]
 assert rank(Cmock+M)==147 and rank(Cmock+flags)==90
 return G,cr[:kept],E,flags,list(dep.values()),deltas,target,Y,Cmock,freeq
def mockproj(a,pr):
 C=pr[8]
 M=a[13];FULL=(1<<144)-1;early=list(range(27))
 B=bs(v&FULL for v in C)
 ms=M[:]
 for i,x in enumerate(M[:54]):
  u,t=red(B,x&FULL);assert not u
  ms[i]=apply(C,t)
 return C,ms,early

def lowrows(a):return [v<<160 for j,x,y,m,n in a[5]for v in (x,y)]
LOW=[(v>>1)<<160 for v in [170,204,240,170&204,170&240,204&240,170&204&240]]
PROTECT=LOW[:3]+[LOW[5]]
def mixprofile(a,C,ms,early,order,anchors,show=False):
 comb=[u^v for u,v in zip(ms,lowrows(a))];H=rank(C+LOW+ms);G=C+LOW;peaks=[];n=0
 for i,j in enumerate(order):
  old=rank(G);G+=ms[2*j:2*j+2]
  if rank(G)==old:continue
  T=C[:9]+PROTECT+anchors+[comb[2*l+b]for l in order[i:]for b in [0,1]]
  assert rank(T+G)==H
  w=rank(G)+rank(T)-H
  peaks.append((i,w,rank(G),rank(T)))
  if show:print(peaks[-1])
 return max(x[1]for x in peaks),[(i,w-94)for i,w,_,_ in peaks if w>94]
def mixanchors(a,C,ms,order,early,flags,seed=0,rounds=150,depth=6,maxbranches=4):
 W=C+ms; base=C[:9];pool=anchors_first(W,base)
 FULL=(1<<144)-1
 costs=[];H=rank(W);G=C[:]
 comb=[u^v for u,v in zip(ms,lowrows(a))]
 for i,j in enumerate(order):
  old=rank(v&FULL for v in G);G+=ms[2*j:2*j+2];new=rank(v&FULL for v in G)
  if new==old:continue
  T=base+PROTECT+[comb[2*l+b]for l in order[i:]for b in [0,1]]
  s=94-((new+7)+rank(T)-(H+7))
  costs.append((i,s,T))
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
def forcemixflags(a,C,ms,order,anchors,prefix):
 comb=[u^v for u,v in zip(ms,lowrows(a))]
 FULL=((1<<144)-1)|(127<<160)
 ex=[]
 for i,(a,p)in enumerate(zip(anchors,prefix)):
  if p<0:continue
  rows=C[:9]+PROTECT+anchors[:i];I=[2*j+b for j in order[p:]for b in [0,1]]
  Z=rows+[comb[j]for j in I];D=bs(v&FULL for v in Z);e,t=red(D,a&FULL)
  assert not e
  zmask=sum(1<<I[j] for j in ids(t>>len(rows)))
  target=a^apply(rows,t&((1<<len(rows))-1))
  ex.append((zmask,target&((1<<160)-1)))
 return ex
def section(a,pr,col,early,extra,seed=12,realC=None,nplant=6):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 G=pr[0]if realC is None else realC
 FULL=(1<<144)-1
 B={};conditions=[]
 for v in G:
  assert add(B,v&FULL,((v>>col)&1)<<190)[0]
 def impose(x,mask):
  r,t=add(B,x&FULL,mask)
  if not r:conditions.append(t)
 for j in early:
  for i in [2*j,2*j+1]:impose(M[i],1<<i)
 for i,(zmask,val)in enumerate(extra):
  if i<nplant:impose(val,zmask)
  else:conditions.append(zmask|(((val>>col)&1)<<190))
 assert len(B)==87
 target=pr[6] if col==149 else (flatv[col]&cmasks[col])
 cols=pr[7][:] if col==149 else [v&cmasks[col]for v in MM]
 for i,c in enumerate(conditions):
  target|=(c>>190)<<(315+i)
  for j in ids(c&((1<<190)-1)):cols[j]|=1<<(315+i)
 D={};null=[]
 for i,v in enumerate(cols):
  r,t=add(D,v,1<<i)
  if not r:null.append(t)
 r,save=red(D,target)
 if r:raise ValueError(('section obstruction',col,hex(r)))
 rng=random.Random(seed+col);save^=apply(null,rng.getrandbits(len(null)))
 def beta(v):
  r,t=red(B,v&FULL);assert not r
  return (t&(save|(1<<190))).bit_count()&1
 return save,beta,len(null)
def planmix(a,pr,order,anchors,prefix,seed=12,realfile=None,depth=6):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 C,ms,early=mockproj(a,pr)
 extras=plant(C,ms,early,order,r=depth)+forcemixflags(a,C,ms,order,anchors,prefix)
 realC=None;cr=None
 if realfile:
  cr=readf(realfile);realC=hi0[:]
  for u,v in cr:realC.append(apply(realC,u)&apply(realC,v))
  assert len(realC)==87
  C=realC[:]
 zz=z[:];hs=h[:];beta={};slacks=[]
 for j in [149,144,145]:
  zz[j],beta[j],slack=section(a,pr,j,early,extras,seed,realC=None if j==149 else realC,nplant=depth)
  slacks.append(slack)
 for j,dt in pr[5].items():zz[j]=zz[149]^dt
 for j in [144,145,149,152,153]:
  hs[j]=sum(int(WW[int(b0[j]),b])<<(7*b) for b in range(5))^XX(s for b,s in enumerate(S)if (zz[j]>>(2*b)&3)==3)
 ms=[sum(((v>>i)&1)<<j for j,v in enumerate(zz))for i in range(190)]
 assert all(not apply(zz,r)and not apply(hs,r)for r in dep.values())
 FULL=(1<<144)-1
 def lift(v):
  x=v&FULL
  for j in beta:x|=beta[j](x)<<j
  for j,r in dep.items():x|=((x&r).bit_count()&1)<<j
  return x
 A=[lift(v)for v in C]
 if realfile:assert C==A
 assert all(v==A[i]for i,v in enumerate(pr[0]))
 assert rank(A+ms)==147 and rank(A+ms[:54])==87
 for i,(zmask,val)in enumerate(extras):
  expected=lift(val)if i<depth else val
  assert apply(ms,zmask)==expected,('planting',i)
 w,over=mixprofile(a,A,ms,early,order,anchors)
 if over:raise ValueError(('excess width',w,over))
 return (A,ms,hs,zz,cr,early),slacks,w,extras
def optimum(a,pr,seed=23,aseed=0,realfile=None):
 C,ms,early=mockproj(a,pr)
 order,dist=isdorder(C,ms,early,seed=seed,epochs=35)
 anchors,prefix,ct=mixanchors(a,C,ms,order,early,pr[3],rounds=180,seed=aseed)
 if not anchors:raise RuntimeError('anchor deficiency')
 plan,slacks,w,ex=planmix(a,pr,order,anchors,prefix,seed=12,realfile=realfile)
 print("anchored",dist,prefix,ct,"summary",slacks,w,len(ex),flush=True)
 return plan,order,anchors,prefix,dist,ex
def init(a,pr,plan,name='p237',hard=False):
 G,cr,E,flags,D=pr[:5]
 P=plan[1][:54]
 flags=flags[:0 if hard else 2]
 assert rank(G+P+flags)==87+len(flags)
 write(a,(G,cr,P,flags,D),name)
if __name__=='__main__':
 a=bank0();pr=triple(a);plan,*_=optimum(a,pr)
 init(a,pr,plan)
