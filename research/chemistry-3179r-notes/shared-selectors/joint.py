from solve9 import *
from collections import defaultdict
W77=2*C+1
def symS(d):
 return hex(d)
class Factor:
 def __init__(f,sf):
  f.s=sf
  f.B=[rx(h,0)for h in sf.H0]
  f.H=orth(f.B,77);f.π=mat(f.H,77)
  f.A=[];f.G=[];f.HH=[]
  f.reg=defaultdict(list)
  for it,j in enumerate(sf.J):
   pc,h,g,p,a,b=sf.M[j-17]
   if sf.which[it]:h,g=g,h
   x=[t for t in sf.ex if rx(h,t)^(rx(h,0)&C)==C]
   assert len(x)==1 and x[0]!=sf.c
   assert rx(g,sf.c)^rx(g,0)&C==C
   ht,gt=rx(h,0),rx(g,0)
   assert rx(p,0)==(ht&gt)
   assert not red(bs(f.B),ht)[0]and not red(bs(f.B),gt)[0]
   for t in range(3,16):
    assert rx(h,t)==(ht&C)^(C if t in x else 0)
    assert rx(g,t)==(gt&C)^(C if t==sf.c else 0)
   f.reg[x[0]].append(it)
   f.A.append(apply(f.π,ht&gt));f.G.append(gt);f.HH.append(ht)
  assert rank(f.A)==sf.n
  f.m=0
 def extend(f,v,reg,desired,Y,mask,rng):
  # h=desired on mask and h*g mod B=A. Solve two independent projections, including y=76
  g=apply(f.G,v)
  A=apply(f.A,v)
  h=desired&mask
  r=W77^mask
  f.m+=1
  for t in [g,W77^g]:
   # π(h)=π(h ∩ g) + π(h ∩ ~g) = 0
   B={}
   for i in ids(t&r):
    a,m=add(B,f.π[i],1<<i)
    if not a and rng.getrandbits(1):h^=m
   e,w=red(B,A^apply(f.π,h&t))
   if e:return None
   h^=w
  assert not apply(f.π,h) and apply(f.π,h&g)==A
  return (v,h,g,reg)
 def solve(f,mask,z,rng):
  rows=[]
  for x,I in f.reg.items():
   K=vals([1<<i for i in I])[1:]
   rng.shuffle(K);B={}
   for v in K:
    if not red(B,v)[0]:continue
    d=apply(f.HH,v)^apply(z,v)
    a=f.extend(v,x,d,z,mask,rng)
    if a is None:continue
    add(B,v);rows.append(a)
    if len(B)==len(I):break
   if len(B)<len(I):return None
  W=bs([v for v,h,g,x in rows])
  Z=[apply([h for v,h,g,x in rows],red(W,1<<i)[1])^f.HH[i] for i in range(f.s.n)]
  assert all(not apply(f.π,h)for h in Z)
  assert all((a^b)&mask==0 for a,b in zip(Z,z))
  return rows,[v&C for v in Z]
def pack(P,d,n,rng,old=False):
 y=list(d)
 if old:
  zero=[j for j in y if 0 in d[j]]
  B=zero+rng.sample([j for j in y if j not in zero],n-len(zero))
 else:B=rng.sample(y,n)
 mask=sum(1<<j for j in B)
 z=[(j,0 if old and 0 in d[j] else rng.choice(d[j])) for j in B]
 V=[sum(1<<i for i,v in z if v>>j&1)for j in range(P)]
 return mask,V
def save(sf,rows,z,g,mask,grp,where=None):
 obj=dict(k=sf.k,rows=rows,z=z,g=g,mask=mask,grp=grp)
 p=here/(where or f'sol{sf.k}.pkl')
 p.write_bytes(pickle.dumps(obj))
 print('save',p.name,hex(mask),g,'lens',[x.bit_count()for x,y in grp],flush=True)
 return obj
def search(k,seed=160933,fn='',limit=400):
 sf=Shift(k)
 sf.cost()
 f=Factor(sf)
 print('base',len(f.H),'groups',list(f.reg),'k',k)
 gam,Z=raw(sf,fn)
 rng=random.Random(seed);count=0;t0=time.time()
 for i in range(limit):
  q=i%len(gam)
  if len(Z[q])<32:continue
  mask,d=pack(sf.n,Z[q],32,rng,k!=9 and not gam[q] and i<4)
  res=f.solve(mask,d,rng)
  if not res:continue
  rows,z=res
  count+=1
  assert not (sf.residual(z)^spread(C,gam[q],76))&repeat(mask,sf.r)
  grp,cnt=part(sf,z,mask,gam[q],rng,13,[11]*4)
  if count<4 or count%25==0:print('try',i,q,count,cnt.most_common(4),'wall',round(time.time()-t0,2))
  if not grp:continue
  print('solution',i,'gamma',gam[q],'attempts',f.m,'wall',round(time.time()-t0,2))
  return save(sf,rows,z,gam[q],mask,grp)
 print('no solution',count,'attempts',f.m,'wall',round(time.time()-t0,2))
if __name__=='__main__':
 for k in map(int,sys.argv[1:]or ['9']):search(k)
