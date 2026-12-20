from core import *
from tail import choose
def alloc(G,targets,pin,hold=16):
 W=G[:];pin=W[:hold]+pin; rng=random.Random(12877);plans=[];fresh=[]
 def bitmask(vs,x):
  return sum(((x&v).bit_count()%2)<<j for j,v in enumerate(vs))
 I=G[:hold]
 L=span([a&b for a in I for b in I])
 end=targets[-(92-len(pin)):];assert len(span(pin+end))==92
 stats=Counter()
 for i,t in enumerate(targets):
  B=span(W);s,j=proj(B,t)
  if not s:
   plans.append((None,j));stats['read']+=1;continue
  R=targets[i:]+pin+end+([targets[i-1]] if i%2 else [])
  D=span(R)
  p=0
  if len(D)<160:
   for z in orth(R,160):
    p=bitmask(W,z)
    if p:break
  if not p:
   stats['swap']+=1;print('swap',i,len(D),len(span(W+R)),flush=True)
   P=pin+([targets[i-1]]if i%2 else [])
   A=orth([express(B,v)for v in P],len(W))
   p=min(A,key=int.bit_count)
  else:stats['grow']+=1
  j=next(ix(p));assert j>=hold
  for h in ix(p^(1<<j)):W[h]^=W[j]
  L=W[:];old=W[j];L[j]=0
  Y=W[:j]+W[j+1:];a,b,y=pairmake(Y,t,rng)
  def phys(m):
   f=(1<<j)-1;return m&f|(m&~f)<<1
  a,b,y=map(phys,[a,b,y])
  W[j]=t;fresh.append(t)
  assert len(span(W))==len(W)
  assert all(not proj(span(W),z)[0]for z in pin)
  plans.append(((p,j,a,b,y),1<<j))
 print('layout',stats,len(fresh),len(span(W)),flush=True)
 return plans,fresh,W
def form(k,n):
 F,R,U,T0=get()
 order,seq=json.load(open(f'witness{n}.json'))
 G=R[:14]
 for a,b in seq:G.append(val(a,G)&val(b,G))
 assert len(span(G))==len(G)==92
 order=choose(n,order,G,K0)
 print('order',order,flush=True)
 low=trans([0]+[(U[0]>>(30*j))&((1<<30)-1)for j in range(7)],30)
 P=json.load(open(f'shearmatch{k}.json'))
 pair=[];targets=[]
 for i in order:
  a,b,s=P[i];g,h=F[i*2+1],F[i*2];targets.extend([g,h]);pair.append((a,b,s))
  for t in ix(s):low[t]^=(a&b)<<1
 extra=[]
 plans,fresh,last=alloc(G,targets,R[14:16],HOLD)
 Q=span(G+fresh)
 print('dim',len(Q),flush=True);assert len(Q)==160-n and len(fresh)==len(Q)-92
 free=[express(Q,v)for v in T0]
 return G,seq,low,R[14:16],free,pair,extra,plans,targets,last
class Roll(Compile):
 def __init__(s,n=90):
  super().__init__();s.W=s.W[:14]+list(range(46,46+n-14))
  assert s.W[-1]<=123
  s.L=[None,4,5,6,124,125,126,127]
 def prod(s,A,B,Y=None,kind='prod'):
  A=set(A);B=set(B)
  assert Y is None or not (set(Y)&(A|B))
  if len(A-{None})==0 or len(B-{None})==0 or not ((A^B)-{None}):
   assert Y is None
   if A==B or A=={None}:Z=B
   elif B=={None}:Z=A
   else:Z=[]
   for w in Z:s.O.append(Op(128,(),None,0)if w is None else Op(144,(w,),None,0))
   return
  i=min(A-{None});d=i in B
  if d:B^=A
  j=min(B-{None})
  pre=len(s.O)
  s.aff(i,sorted(A-{i},key=lambda z:-1 if z is None else z));s.aff(j,sorted(B-{j},key=lambda z:-1 if z is None else z))
  if d:s.cx(i,j)
  back=s.O[pre:][::-1]
  if Y is None:s.O.append(Op(160,(i,j),None,0))
  else:
   q,*tail=Y
   for t in tail:s.cx(q,t)
   s.O.append(Op(49,(i,j,q)))
   for t in tail:s.cx(q,t)
   s.count[kind]+=1
  s.O.extend(back)
 def phase(s,j,M,W):
  # Erase via phase representation in W, including constants.
  B={};IX=list(M);n=len(IX)
  a=W[j]
  for r,i in enumerate(IX):
   add(B,W[i],1<<r)
  maps=[];r,t=proj(B,a)
  for i in IX[1:]:
   if not r:break
   h=len(maps)
   for b,o in enumerate(IX):add(B,W[i]&W[o],1<<(n*(1+h)+b))
   maps.append(i);r,t=proj(B,a)
  assert not r,(len(B),j,len(M))
  s.erase(s.W[j])
  for x in ix(t&((1<<n)-1)):
   w=s.W[IX[x]]
   s.O.append(Op(128,(),None,0)if w is None else Op(144,(w,),None,0))
  for h,i in enumerate(maps):
   m=t>>(n*(1+h))&((1<<n)-1)
   if m:s.prod([s.W[i]],[s.W[IX[x]]for x in ix(m)])
 def finish(s,W):
  # Choose a tower in the last resident space, then unwind without recreating discarded products.
  I=list(range(HOLD));J=list(range(HOLD,len(W)))
  while 1:
   L=span([W[i]&W[j]for i in I for j in I])
   if len(L)==160:break
   K=ker([remap(L,W[j])for j in J])
   assert K,(len(I),len(L))
   t=K[0];x=next(ix(t));i=J[x]
   for r in ix(t^(1<<x)):
    j=J[r];s.cx(s.W[j],s.W[i]);W[i]^=W[j]
   I.append(i);J.pop(x)
  print('cleanup',len(I),flush=True)
  for j in J:s.phase(j,I,W)
  while len(I)>14:
   j=I.pop();s.phase(j,I,W)
 def emit(s,G,seq,low,arms,free,P,extra,plans,targets,last):
  s.tag();W=G[:];n=len(W)
  for i,(a,b)in enumerate(seq):s.prod(s.h(a),s.h(b),[s.W[14+i]],'initial')
  for i,g in enumerate(arms):s.aff(4+i,s.h(express(span(W),g)))
  LT=[(4,5),(4,6),(5,6),(4,126)]
  for j,(a,b) in enumerate(LT):s.prod([a],[b],[124+j],'low')
  for y,m in zip(s.P,low):s.aff(y,s.low(m))
  for y,m in zip(s.P,free):s.aff(y,s.h(m&((1<<n)-1)))
  for a,b,y in extra:s.prod(s.h(a),s.h(b),s.out(y),'residue')
  data=n
  for i,(todo,j)in enumerate(plans):
   if todo:
    p,h,a,b,t=todo
    for x in ix(p^(1<<h)):
     s.cx(s.W[h],s.W[x]);W[x]^=W[h]
    s.phase(h,[x for x in range(n)if x!=h],W)
    s.prod(s.h(a),s.h(b),[s.W[h]],'live')
    s.aff(s.W[h],s.h(t));W[h]=targets[i]
    for y,m in zip(s.P,free):
     if m>>data&1:s.cx(s.W[h],y)
    data+=1
   assert val(j,W)==targets[i]
   if i%2:
    a,b,y=P[i//2];B=span(W)
    r=express(B,targets[i-1])
    s.prod(s.h(r)+s.low(a<<1),s.h(j)+s.low(b<<1),s.out(y),'paired')
  assert W==last
  for j in reversed(range(4)):
   a,b=LT[j];s.erase(124+j);s.prod([a],[b])
  for j,g in enumerate(arms):s.aff(4+j,s.h(express(span(W),g)))
  s.finish(W);s.tag()
def test(k,n):
 data=form(k,n);p=Roll(len(data[0]));p.emit(*data);save(k,p,'out%d'%n)
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):
  HOLD=14;K0=26 if n==4 else 32;test(1,n)
