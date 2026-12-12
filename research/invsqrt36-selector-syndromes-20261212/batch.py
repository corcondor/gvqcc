"""Compile disjoint pairs of prefix flags. Select switch patterns per input class."""
from double import *
from itertools import permutations
import sys
def insert(p,cuts,targets):
 u=sym.State();u.q=[sym.scalar(z)for z in S[:36]]
 M={};labels=[];start=0
 for cut in cuts+[len(p)]:
  u.apply(p[start:cut]);start=cut
  Z=[v.get(frozenset(),0)for v in u.q]+[sym.ALL]
  for a in range(37):
   for b in range(a,37):
    if a not in fq and b not in fq:continue
    v=Z[a]&Z[b]
    if not v:continue
    r=1<<len(labels)
    while v and v.bit_length()in M:
     t,w=M[v.bit_length()];r^=w;v^=t
    if v:
     M[v.bit_length()]=v,r
     labels.append((cut,'NEG'if a==36 else f'Z q{a}' if a==b or b==36 else f'CZ q{a} q{b}'))
  vs=[solve(M,x)for x,coins in targets]
  if all(v!=None for v in vs):
   sel=[(labels[j][0],labels[j][1]+f' if b{b}')for r,(_,bs)in zip(vs,targets)for j in inds(r)for b in bs]
   print('phase sites',len(sel),sel[:6],flush=True)
   for pos,r in sorted(sel,reverse=True):p.insert(pos,r)
   return p
 raise ValueError('phase not found')
Dbase=[json.loads(r)for fn in ['multi.jsonl','triple.jsonl']for r in Path(fn).read_text().splitlines()]
axes2=[30,51,102,120,390,408,480,771,816]
def bsol(H):
 from topo import apply
 lane=lanes[2];q,D=table(lane)
 T=[(0,1),(0,2),(0,1)]
 for perm in permutations(range(3)):
  a=choices([[w for w in range(8) if tuple(apply(x,T,w)[i] for i in perm)==y]for x,y in D],H)
  if a:return perm,a
def work():
 for n in [3,2,1]:
  for H in combinations(axes2,n):
   if len(set(sum([prefixes(j)for j in H],[])))!=2*n:continue
   b=bsol(H)
   if b:yield H,b
def wire(H,b,source=None):
 kind=H if source is None else source[0]
 # Map selector coordinates to a complement basis of the specified null space.
 W=[36,13,17,28,29,8,9,25,30,31,24]
 U=G[:5];p=[]
 def mask(a):return [W[i]for i in inds(a)]
 for a,d,z in reach(kind):
  p+=product(mask(a),mask(d),W[len(U)]);U.append(z)
 assert len(U)==11-len(kind)
 M=basis(U)[0]
 controls={};after={};ed={}
 for j,lane in enumerate(lanes):
  if j in [2,3]:
   perm,zs=b;q,D=table(lane);L=list(range(3));after[lane[-1]]=[]
   for k,t in enumerate(perm):
    if L[k]!=t:
     v=L.index(t);L[k],L[v]=L[v],L[k]
     after[lane[-1]].append(f'SWAP q{q[k]} q{q[v]}')
  elif j<2:zs=choices(enum(lane),kind)
  else:
   r=next((r for r in (Dbase if source is None else source[1]) if r['lane']==j and set(kind)<=set(r['masks'])),None)
   if r:
    zs=r['words'];q=r['q']
    for u,(a,d) in zip(lane,r['edges']):ed[u]=f'CSWAP q23 q{q[a]} q{q[d]}'
   else:
    zs=choices(enum(lane),kind)
    if not zs:return
  assert zs
  for k,i in enumerate(lane):controls[i]=sum(c for l,c in enumerate(classes)if zs[l]>>k&1)
 def ctrl(v):return pulse(mask(solve(M,v)),23)
 p+=ctrl(E[23])+s[19402:19424]+ctrl(E[23]);cuts=[]
 for i in range(19432,19830):
  if s[i].endswith('q23'):continue
  if i in controls:
   g=ctrl(controls[i]);cuts.append(len(p));p+=g+[ed.get(i,s[i])]+g
   p+=after.get(i,[])
  else:p.append(s[i])
 cuts.append(len(p))
 while len(U)<11-len(H):
  # Only if starting in a smaller selector space, recover missing independent
  # words after their final use in the routing network.
  modes=sorted(range(2,1<<len(U),2),key=lambda x:(x.bit_count(),x))
  for a,d in combinations(modes,2):
   z=lin(U,a)&lin(U,d)
   if rem(M,z) and not any(sum(int(bool(z&classes[t])) for t in inds(h))%2 for h in H):break
  else:raise ValueError("closure")
  p+=product(mask(a),mask(d),W[len(U)]);U.append(z);M=basis(U)[0]
 pairs=dict(prefixes(h) for h in H)
 avail=W[:len(U)];dest=[36];A=[f[-1]]
 for j in range(10):
  if j in pairs.values():continue
  dest.append(fq[j]);A.append(f[j]^(f[pairs[j]] if j in pairs else 0))
 for q in set(dest)-set(avail):
  u=min(set(avail)-set(dest));p.append(f'SWAP q{u} q{q}');avail[avail.index(u)]=q
 place.one=sym.ALL
 p+=place.change(U,A,avail)
 for i,j in enumerate(dest):
  if avail[i]==j:continue
  k=avail.index(j);p.append(f'SWAP q{avail[i]} q{j}');avail[i],avail[k]=j,avail[i]
 return p,cuts
rvars=[(3,0),(19,4),(5,6),(11,2),(33,10),(20,12),(35,26),(34,16),(18,21)]
def off(j,body):
 # Use a separate temporary so the original coin remains readable by body.
 toggle=bit(j+400,j)+bit(j+400)
 return toggle+on(j+400,body)+toggle[::-1]
def late(H):
 # At the start of the erasure for j: if f_j was the upper end of a pair
 # already consumed and absent, its phase has just been handled jointly.
 pairs=dict(prefixes(h)for h in H);up={b:a for a,b in pairs.items()}
 out=[];nextbit=iter(range(2500,2700))
 def branch(t,a,b):return on(t,a)+off(t,b)
 def fix(i,j,ms):
  # Sum m_k f_k, i<=k<=j. f_{j+1} is present.
  if i==j:return z3(*rvars[j],fq[j+1],ms[0])
  extra=[7,14,15,23]
  step=[];undo=[]
  for k in range(i,j+1):
   a,b=rvars[k];r=extra.pop(0);t=next(nextbit)
   step+=product([a,36],[b,36],r)
   undo=measure(r,t)+on(t,[f'X q{a}',f'X q{b}',f'CZ q{a} q{b}',f'X q{b}',f'X q{a}'])+undo
   if k==i:L=r;continue
   step+=[f'X q{L} if b{ms[k-i]}']
   if k==j:step+=[f'CCZ q{L} q{r} q{fq[j+1]}']
   else:
    v=extra.pop(0);u=next(nextbit)
    step+=product([L],[r],v);undo=measure(v,u)+[f'CZ q{L} q{r} if b{u}']+undo
   undo=[f'X q{L} if b{ms[k-i]}']+undo if k==j else undo
   if k!=j:
    undo=undo[:2]+[f'X q{L} if b{ms[k-i]}']+undo[2:];L=v
  return branch(ms[0],step+undo,fix(i+1,j,ms[1:]))
 # Emit a single HMR per direction and guard each correction by which upper
 # endpoints have actually been materialized. No dependence on future bits.
 for i in range(9):
  if i in up:
   if up[i]==0:continue
   out+=on(2399+up[i],measure(fq[i],2400+i))
  else:out+=measure(fq[i],2400+i)
  if i+1 in pairs:
   a=i+1;b=pairs[a];d=next(t for t in range(a+1,b)if t not in pairs and t not in up)
   assert i not in up
   out+=on(2400+i,product([fq[d]],[fq[a],36],fq[b])+pulse([fq[b]],fq[a])+[f'SWAP q{fq[a]} q{fq[b]}'])
  def cont(j):
   ms=[2400+i]+[2400+up[k]for k in range(i+1,j+1)]
   if j+1 not in up:return fix(i,j,ms)
   t=up[j+1]
   if t==0:return cont(j+1)
   return branch(2399+t,fix(i,j,ms),cont(j+1))
  w=cont(i)
  out+=on(2399+up[i],w)if i in up else w
 return out
def gen(H,b,source=None):
 T=wire(H,b,source)
 if not T:return
 p,c=T
 # Replace all earlier sign debts by equivalent free signs on live observables
 # at several cuts. Includes all inherited classical combinations.
 u=sym.State();u.q=[sym.scalar(z)for z in V[:36]]
 for j in [15,16,17,470,501,519,520,526,528]:u.bits['b'+str(j)]=sym.unknown(j)
 u.apply(s[19860:19884],True)
 targets=[(v,list(k))for k,v in u.sign.items()]
 try:insert(p,c,targets)
 except ValueError:return False
 return p+late(H)
def execute():
 parent=raw
 jobs=[]
 for H,b in work():
  print('mask',H,flush=True)
  try:p=gen(H,b)
  except (AssertionError,StopIteration) as x:
   print('not scheduled',H,type(x).__name__,flush=True);continue
  if p==None:print('no routing',H);continue
  if p==False:print('no phase',H);continue
  rows=raw[:23]+s[:19386]+p+s[19938:]
  path='alt'+'_'.join(map(str,H))+'.kmb'
  kickmix.Circuit('\n'.join(rows)+'\n').to_file(path,format='kmb')
  assert tape_local(path)==rows
  jobs.append(path)
 print(jobs,flush=True)
 sym.N=3133452;sym.ALL=(1<<sym.N)-1;sym.ONE=sym.scalar(sym.ALL)
 import certify
 certify.check(jobs)
def tape_local(name):return str(kickmix.Circuit.from_file(name)).splitlines()
if __name__=='__main__':execute()
