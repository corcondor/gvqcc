from pair237 import *
FULL=(1<<144)-1
def basis146(a,kept=40,seed=1,prefix='run27_recover.out',indices=(149,152,153),verbose=True):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 left,right,last=indices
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
 deltas={};target={};Y={};parts={left:[144],right:[145],last:[144,145]}
 for i,src in parts.items():
  r,p=red(D,lift(i)^XX(lift(j)for j in src))
  if r:raise ValueError(('retention impossible',kept))
  d=p^apply(null,rng.getrandbits(len(null)))
  dt=apply(z,d);deltas[i]=dt
  dep[i]=d^(1<<i)^XX(1<<j for j in src)
  syndrome=apply(h,d)^f0(i)^XX(f0(j)for j in src)^correction(dt)
  if i!=last:
   l=src[0]
   target[l]=(flatv[l]&cmasks[l])|(syndrome<<245)
   Y[l]=[(v&cmasks[l])|((S[b//2] if (dt>>(b^1))&1 else 0)<<245)for b,v in enumerate(MM)]
  else:target['last']=syndrome;target['offset']=dt
 G=C[:9+kept];E=M[:54]
 assert not any((q&t).bit_count()%2 for q in G for t in dep.values())
 flags=[(1<<144)^(1<<left)^(1<<last),(1<<145)^(1<<right)^(1<<last)]
 def extend(v):
  x=v&((1<<146)-1)
  for j,r in dep.items():x|=((x&r).bit_count()&1)<<j
  return x
 Cmock=[extend(v)for v in C];Mm=[extend(v)for v in M]
 assert rank(Cmock+Mm)==146 and rank(Cmock+flags)==89
 assert rank(G+Mm[:54]+flags)==89
 return G,cr[:kept],E,flags,list(dep.values()),parts,target,Y,Cmock,Mm,deltas
def pre146(a,pr):
 C=pr[8];M=pr[9];early=list(range(27))
 B=bs(v&FULL for v in C)
 ms=M[:]
 for i,x in enumerate(M[:54]):
  u,t=red(B,x&FULL);assert not u
  ms[i]=apply(C,t)
 return C,ms,early

def sec146(a,pr,col,early,extra,seed=12,realC=None,nplant=6):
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
 target=pr[6][col]
 cols=pr[7][col][:]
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
 def beta(save,v):
  r,t=red(B,v&FULL);assert not r
  return (t&(save|(1<<190))).bit_count()&1
 return save,beta,null

def polar146(S,a,b):
 return XX(s for i,s in enumerate(S) if (((a>>(2*i))&(b>>(2*i+1)))^((a>>(2*i+1))&(b>>(2*i))))&1)
def solve146(S,t,offset,L,R):
 lv,lb,ln=L;rv,rb,rn=R
 x=lv^offset;y=rv^offset
 mat=[[polar146(S,z,w)for w in rn+[y]]for z in ln+[x]]
 u=mat[-1][:];u[-1]^=t
 for i in range(1<<len(ln)):
  if i:
   row=mat[(i&-i).bit_length()-1]
   for j,v in enumerate(row):u[j]^=v
  D={};v=0
  for j,w in enumerate(u[:-1]):add(D,w,1<<j)
  r,s=red(D,u[-1])
  if not r:
   l=lv^apply(ln,i^(i>>1));v=rv^apply(rn,s)
   assert polar146(S,l^offset,v^offset)==t
   return l,v,i+1
 return None
def paired146(a,pr,order,anchors,prefix,seed=12,realfile=None,depth=6):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 C,ms,early=pre146(a,pr)
 extras=plant(C,ms,early,order,r=depth)+forcemixflags(a,C,ms,order,anchors,prefix)
 L,R=[sec146(a,pr,col,early,extras,seed)for col in [144,145]]
 sol=solve146(S,pr[6]['last'],pr[6]['offset'],L,R)
 if not sol:return None
 zz=z[:];hs=h[:];zz[144],zz[145],trials=sol
 for i,src in pr[5].items():zz[i]=pr[10][i]^XX(zz[j]for j in src)
 for j in [144,145,149,152,153]:
  assert not ((apply(MM,zz[j])^flatv[j])&cmasks[j])
  hs[j]=sum(int(WW[int(b0[j]),b])<<(7*b) for b in range(5))^XX(s for b,s in enumerate(S)if (zz[j]>>(2*b)&3)==3)
 ms=[sum(((v>>i)&1)<<j for j,v in enumerate(zz))for i in range(190)]
 assert all(not apply(zz,r)and not apply(hs,r)for r in dep.values())
 def lift(v):
  x=v&FULL
  for j,q in zip([144,145],[L,R]):x|=q[1](zz[j],v)<<j
  for j,r in dep.items():x|=((x&r).bit_count()&1)<<j
  return x
 cr=None
 if realfile:
  cr=readf(realfile);C=hi0[:]
  for u,v in cr:C.append(apply(C,u)&apply(C,v))
 A=[lift(v)for v in C]
 if realfile:assert C==A
 assert all(v==A[i]for i,v in enumerate(pr[0]))
 assert rank(A+ms)==146 and rank(A+ms[:54])==87
 for i,(zmask,val)in enumerate(extras):
  expected=lift(val)if i<depth else val
  assert apply(ms,zmask)==expected,('planting',i)
 w,over=mixprofile(a,A,ms,early,order,anchors)
 if over:raise ValueError(('excess width',w,over))
 return (A,ms,hs,zz,cr,early),[len(L[2]),len(R[2]),trials],w,extras
def opt146(a,pr,seed=23,aseeds=range(20),realfile=None):
 C,ms,early=pre146(a,pr)
 order,dist=isdorder(C,ms,early,seed=seed,epochs=35)
 for aseed in aseeds:
  anchors,prefix,ct=mixanchors(a,C,ms,order,early,pr[3],rounds=180,seed=aseed)
  if not anchors:continue
  sol=paired146(a,pr,order,anchors,prefix,seed=12,realfile=realfile)
  if sol:
   plan,slacks,w,ex=sol
   print("anchored",aseed,dist,prefix,ct,"summary",slacks,w,len(ex),flush=True)
   return plan,order,anchors,prefix,dist,ex,aseed
 raise ValueError('no common bilinear lift')

def choose():
 for keep in range(40,31,-1):
  try:
   a=bank0();pr=basis146(a,kept=keep)
  except ValueError as e:print("prefix prune",keep,repr(e),flush=True);continue
  print("prefix",keep,'initial high rank',len(pr[0]),flush=True)
  for seed in [23,56,8,39,17,94,87,161]:
   try:
    out=opt146(a,pr,seed=seed,aseeds=range(24));plan=out[0];aseed=out[-1]
    init(a,pr,plan,name='p236R',hard=True)
    Path('p236R.setup').write_text(f'{keep} {seed} {aseed}\n')
    return
   except (ValueError,RuntimeError)as e:print("anchoring",seed,repr(e),flush=True)
 raise ValueError('No six-anchor solution in specified prefix range')
if __name__=='__main__':choose()
