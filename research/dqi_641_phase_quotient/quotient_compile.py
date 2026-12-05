"""Compile actual phase-transparent tail into a dynamically pivoted quotient KMB.
The input/output are quotient charts, not a full DQI."""
from suffix_orbit import *
from collections import Counter
from array import array
import time
LO=158399218;ROOT_POP=159903468
class Emit:
 def __init__(self):self.s={1:bytearray(),**{i:array('I') for i in range(2,10)}};self.stats=Counter()
 def op(self,r,q=(),b=None,c=None):
  assert len(q)==((r>>4)&3) and bool(r&64)==(b is not None) and bool(r&128)==(c is not None)
  assert len(q)==len(set(q)) and all(0<=i<540 for i in q)
  self.s[1].append(r)
  for j,x in zip(((),(7,),(5,6),(2,3,4))[(r>>4)&3],q):self.s[j].append(x)
  if b is not None:self.s[8].append(b)
  if c is not None:self.s[9].append(c)
  self.stats[r&127]+=1
 def save(self,path,h):
  hh=struct.pack('<4I9Q',2,540,h[2],0,*[len(self.s[i]) for i in (1,2,5,7,8,9)],0,0,0)
  with open(path,'wb') as f:
   f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')+hh)
   for j in range(1,12):
    p=self.s[j] if j<10 else (bytes(8) if j==11 else b'');f.write(struct.pack('<QQ',j,len(p)*(p.itemsize if isinstance(p,array) else 1)));f.write(p)

def main():
 path=sys.argv[1];m,h,s,ops,arr=layout(path);z=json.load(open(f'maximal_basis_{LO}.json'));a=[int(v,16) for v in z['physical']];P=[i for i,v in enumerate(a) if v];Q=900;D=len(P);assert D==360
 rows=[0]*Q;piv={q:j for j,q in enumerate(P)}
 for q,j in piv.items():rows[q]=1<<j
 active=[q for q in range(Q) if q not in piv];slot={q:j for j,q in enumerate(active)};entry=slot.copy();em=Emit();parent=Counter();deleted=0;depth=1;changes=0
 def emit(r,qs=(),b=None,c=None):em.op(r,tuple(slot[q] for q in qs),b,c)
 def col(j,exclude=()):bit=1<<j;return [q for q in slot if rows[q]&bit and q not in exclude]
 def fan_cx(a,targets,c=None):
  for t in targets:assert a!=t;emit(33|(128 if c is not None else 0),(a,t),c=c)
 def fan_product(a,b,targets,c=None):
  nonlocal deleted
  if not targets:deleted+=1;return
  t=targets[0];assert a not in targets and b not in targets
  fan_cx(t,targets[1:]);emit(49|(128 if c is not None else 0),(a,b,t),c=c);fan_cx(t,targets[1:])
 def change_basis(j,u):
  bit=1<<j;assert not u&bit
  if u:
   for i,r in enumerate(rows):
    if r&bit:rows[i]=r^u
 A=list(active_revops(ops,arr,LO));start=time.monotonic()
 for i,raw,q,b,c,nested in reversed(A):
  z=raw&127;guard=nested or bool(raw&128);parent[z]+=1
  if z==1:
   if raw&128:depth+=1;emit(raw,c=c)
   else:
    if i!=ROOT_POP:emit(raw)
    else:assert depth==1
    depth-=1
   continue
  assert depth>=0
  if z==33:
   a,t=q
   if guard:
    assert rows[a]==0
    if t in piv:fan_cx(a,col(piv[t]),c)
    else:emit(raw,q,c=c)
   else:
    ra=rows[a];rt=rows[t];rows[t]=rt^ra
    if t not in piv:
     if a not in piv:emit(raw,q)
    else:
     j=piv[t];bit=1<<j;assert rt==bit
     if a in piv:assert not ra&bit;change_basis(j,ra)
     elif not ra&bit:
      change_basis(j,ra);fan_cx(a,col(j))
     else:
      del piv[t];piv[a]=j;P[j]=a;slot[t]=slot.pop(a);change_basis(j,ra^bit);fan_cx(t,col(j,(t,)));changes+=1
     assert rows[P[j]]==bit
  elif z==34:
   a,t=q
   if guard:
    assert rows[a]==rows[t]
    if a in piv or t in piv:
     if t in piv:a,t=t,a
     assert t not in piv;fan_cx(t,col(piv[a],(t,)),c)
    else:emit(raw,q,c=c)
   else:
    rows[a],rows[t]=rows[t],rows[a]
    pa=piv.pop(a,None);pt=piv.pop(t,None);sa=slot.pop(a,None);st=slot.pop(t,None)
    if pa is not None:piv[t]=pa;P[pa]=t
    else:slot[t]=sa
    if pt is not None:piv[a]=pt;P[pt]=a
    else:slot[a]=st
  elif z==17:
   a=q[0]
   if a in piv:
    for t in col(piv[a]):emit(raw,(t,),c=c)
   else:emit(raw,q,c=c)
  elif z==49:
   a,bq,t=q;assert rows[a]==rows[bq]==0
   if t in piv:fan_product(a,bq,col(piv[t]),c)
   else:emit(raw,q,c=c)
  elif z==50:
   a,bq,t=q;assert not rows[a] and rows[bq]==rows[t]
   if bq in piv or t in piv:
    if t in piv:bq,t=t,bq
    assert t not in piv;fan_product(a,t,col(piv[bq],(t,)),c)
   else:emit(raw,q,c=c)
  elif z in (16,32,48,18,80):
   assert not any(rows[v] for v in q);emit(raw,q,b,c)
  elif z in (0,64,65,66):emit(raw,q,b,c)
  else:raise ValueError((i,raw,q))
  if i%250000==0:print(i,'ops',len(em.s[1]),'deleted',deleted,'sec',round(time.monotonic()-start,2),flush=True)
 assert depth==0 and len(slot)==540 and set(slot.values())==set(range(540));assert all(rows[q]==1<<j for q,j in piv.items())
 assert deleted==1428 and parent[49]-em.stats[49]==1428
 em.save('phase_quotient_540Q.kmb',h)
 r=dict(parent_sha256='5c72489e412dbd961ef7d52ccddd6d24fcdbf71fc0c4505ea4614ef7f4960f33',lo=LO,root_guard_assumption='latched 692730 true',source_ops=len(A),Q=540,gauge_dimension=D,source_static_paid=parent[48]+parent[49]+parent[50],quotient_static_paid=em.stats[48]+em.stats[49]+em.stats[50],source_CCX=parent[49],quotient_CCX=em.stats[49],source_HMR=parent[80],quotient_HMR=em.stats[80],deleted_CCX=deleted,pivot_changes=changes,ops=len(em.s[1]),source_stats=dict(parent),quotient_stats=dict(em.stats),entry_slots=entry,exit_slots=slot,exit_pivots=P,exit_rows=[hex(r) for r in rows],sha256=hashlib.sha256(Path('phase_quotient_540Q.kmb').read_bytes()).hexdigest(),scope='actual compiled suffix, quotient input and output only; does not restore removed gauge values; not a complete DQI')
 Path('quotient_compile_receipt.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items() if k not in ('entry_slots','exit_slots','exit_pivots','exit_rows')},flush=True)
if __name__=='__main__':main()
