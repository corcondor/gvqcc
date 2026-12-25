"""Full rank-one input on the projected diagram. Bitsets are indexed by high row."""
from first import *
from pathlib import Path
import sys,time
def partition(a,n):
 L=[(0,(1<<n)-1)]
 for j,x in enumerate(a):
  L=[(r^(t<<j),m) for r,z in L for t in range(2) if (m:=(z&x if t else z&~x))]
 return L
def classes(parts,b):
 groups=[]
 for a,mask in parts:
  ref=mask&-mask
  u=v=0;c=d=z=0
  for j,y in enumerate(b):
   x=mask&y
   if x&ref:x^=mask;z|=1<<j
   if not x:continue
   if x==u or not u:u=x;c|=1<<j
   elif x==v or not v:v=x;d|=1<<j
   elif x==u^v:c|=1<<j;d|=1<<j
   else:return None
  groups.append((a,z,c,d))
 return groups
def low(groups,n):
 pivot=next(((a,c,d)for a,z,c,d in groups if d),None)
 if pivot:
  a,c,d=pivot
  choices=[(l,r^a)for l in [c,d,c^d]for r in [0,c,d,c^d] if r!=l and r]
 else:
  def pool():
   for l in range(1<<n):
    for a,z,c,d in groups:
     w=c if c and c!=l else z^(l&a)
     if w and w!=l:
      yield l,w^a
      if l: yield l,w^a^l
      break
    else:
     for r in range(1<<n):yield l,r
  choices=pool()
 for l,r in choices:
  for a,z,c,d in groups:
   p=(0,l,r^a,l^r^a)
   if c not in p or d not in p or z^(a&l) not in p:break
  else:yield l,r
def scan(k,idx,cache,m=None):
 o,n=cache
 if m is None:m=1<<idx
 a=comb(o,m)
 parts=partition(a,n)
 R=projA(o,m)
 assert m>>idx&1
 R[idx]=[0]*len(R[0])
 free=[j for j,x in enumerate(o) if any(x) and not any(R[j]) and j!=idx]
 assert len(free)<8
 sol,st=listall(R)
 sol.append(0)
 for i in free:sol+=[v^(1<<i) for v in sol]
 live=[];ct=0
 # Quotient and group-rank screens are invariant under B -> B + A.
 # Both representatives must then be tested at the anchored origin.
 for y in sol:
  if not y:continue
  b=comb(o,y)
  g=classes(parts,b)
  if g is None:continue
  ct+=1
  for rep in [y,y^m]:
   G=g if rep==y else [(aa,z^aa,c,d) for aa,z,c,d in g]
   val=list(low(G,len(o[0])))
   if val:live.append((list(ids(rep)),val))
 return dict(i=idx,src=list(ids(m)),rank=rank(a),projected=len(sol)-1,classes=ct,live=live)
def run(k):
 cache=setup(k);o,n=cache;start=time.time()
 L=[]
 for i,t in enumerate(o):
  if not any(t):continue
  v=scan(k,i,cache)
  if i%10==0:print(k,i,round(time.time()-start,2),v['projected'],v['classes'],len(v['live']),sum(len(j)for _,j in v['live']),flush=True)
  L.append(v)
 print('done',k,round(time.time()-start,2),sum(v['projected']for v in L),sum(v['classes']for v in L),sum(len(v['live'])for v in L),flush=True)
 Path(f'results/a{k}.json').write_text(json.dumps(L))
def extra(k):
 cache=setup(k);o,n=cache;L=[]
 for m in listall(o)[0]:
  if m.bit_count()==1:continue
  v=scan(k,next(ids(m)),cache,m)
  L.append(v)
 print('extra',k,len(L),sum(v['projected']for v in L),sum(v['classes']for v in L),sum(len(v['live'])for v in L),flush=True)
 Path(f'results/b{k}.json').write_text(json.dumps(L))
if __name__=='__main__':
 (extra if 'extra' in sys.argv else run)(int(sys.argv[1]))
