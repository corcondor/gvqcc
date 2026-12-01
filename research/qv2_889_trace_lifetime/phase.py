#!/usr/bin/env python3
"""GF64 trace-normalized inverse phase, six products. Local research."""
from itertools import combinations
from functools import reduce
from operator import xor
COLS=[29,5,60,7,8,58]
PATHS=[[(15,102,6),(6,51,2),(49,81,17)],[(15,51,3),(12,85,4),(51,81,17)]]
def add(xs):return reduce(xor,xs,0)
def parity(x):return x.bit_count()&1
def mul(a,b):
 z=0
 while b:
  if b&1:z^=a
  b>>=1;a<<=1
  if a&64:a^=0x43
 return z
def inv(a):return 0 if not a else next(b for b in range(1,64) if mul(a,b)==1)
INV=[inv(a) for a in range(64)]
def trace(a):
 z=0
 for _ in range(6):z^=a;a=mul(a,a)
 assert z in (0,1);return z
F=(1<<64)-1
def colsrows(cs):return [sum(((v>>i)&1)<<j for j,v in enumerate(cs)) for i in range(len(cs))]
def invert(rows):
 n=len(rows);a=[v|(1<<(n+i)) for i,v in enumerate(rows)]
 for i in range(n):
  j=next(j for j in range(i,n) if a[j]>>i&1);a[i],a[j]=a[j],a[i]
  for j in range(n):
   if j!=i and a[j]>>i&1:a[j]^=a[i]
 return [v>>n for v in a]
def apply(rows,x):return sum(parity(r&x)<<i for i,r in enumerate(rows))
def solve(vs,t):
 B={}
 for i,v in enumerate(vs):
  c=1<<i
  while v:
   p=v.bit_length()-1
   if p not in B:B[p]=(v,c);break
   x,y=B[p];v^=x;c^=y
 c=0
 while t:
  p=t.bit_length()-1
  if p not in B:return None
  x,y=B[p];t^=x;c^=y
 return c
def alpha(mask):
 return next(a for a in range(64) if all(trace(mul(a,1<<i))==((mask>>i)&1) for i in range(6)))
ALPHA=[alpha(m) for m in range(64)]
assert len(set(ALPHA))==64
CHANGE=colsrows(COLS);TO=invert(CHANGE)
MAPS=[list(1<<i for i in range(6)) if not a else colsrows([apply(TO,mul(INV[a],1<<i)) for i in range(6)]) for a in ALPHA]
def compile_plan():
 steps=[];fun=[sum(((x>>i)&1)<<x for x in range(64)) for i in range(6)]
 for side,path in enumerate(PATHS):
  vs=[255]+[sum(((x>>i)&1)<<x for x in range(8)) for i in range(3)]
  inds=list(range(3*side,3*side+3))
  for a,b,c in path:
   ca,cb=solve(vs,a),solve(vs,b);assert ca is not None and cb is not None and a&b==c
   def ctl(k):return (k&1,[j for i,j in enumerate(inds,1) if k>>i&1])
   target=len(fun);steps.append((ctl(ca),ctl(cb),target));vs.append(c);inds.append(target)
   fun.append(sum(((c>>((x>>(3*side))&7))&1)<<x for x in range(64)))
 fs=[F,*fun];keys=[(),*[(i,) for i in range(12)]];vs=fs[:]
 for i,j in combinations(range(12),2):keys.append((i,j));vs.append(fun[i]&fun[j])
 goal=sum(trace(INV[apply(CHANGE,x)])<<x for x in range(64));co=solve(vs,goal);assert co is not None
 return steps,[list(k) for j,k in enumerate(keys) if co>>j&1],goal
STEPS,PHASE,GOAL=compile_plan()
def lin_ops(q,rows):
 a=list(rows);ops=[]
 for i in range(len(q)):
  j=next(j for j in range(i,len(q)) if a[j]>>i&1)
  if i!=j:a[i],a[j]=a[j],a[i];ops.append(('SWAP',(q[i],q[j])))
  for j in range(len(q)):
   if j!=i and a[j]>>i&1:a[j]^=a[i];ops.append(('CX',(q[i],q[j])))
 assert a==[1<<i for i in range(len(q))]
 return list(reversed(ops))
def control_chart(a,b,target):
 c1,aa=a;c2,bb=b
 q=sorted(set(aa+bb));n=len(q)
 rows=[sum(1<<q.index(v) for v in ss) for ss in (aa,bb)]
 assert rows[0] and rows[1] and rows[0]!=rows[1]
 S={0,rows[0],rows[1],rows[0]^rows[1]}
 for i in range(n):
  v=1<<i
  if v not in S:rows.append(v);S|={v^x for x in S}
 assert len(rows)==n
 ops=lin_ops(q,rows)
 if c1:ops.append(('X',(q[0],)))
 if c2:ops.append(('X',(q[1],)))
 return ops,q[:2]
def fixed_rows():
 rows=[]
 for a,b,t in STEPS:
  ops,ct=control_chart(a,b,t)
  rows.extend((o,q,None) for o,q in ops);rows.append(('CCX',tuple(ct+[t]),None));rows.extend((o,q,None) for o,q in reversed(ops))
 for qs in PHASE:rows.append((['NEG','Z','CZ'][len(qs)],tuple(qs),None))
 for i,(a,b,t) in enumerate(reversed(STEPS)):
  ops,ct=control_chart(a,b,t)
  rows.append(('HMR',(t,),i));rows.extend((o,q,None) for o,q in ops);rows.append(('CZ',tuple(ct),i));rows.extend((o,q,None) for o,q in reversed(ops))
 return rows
FIXED=fixed_rows()
def prove_finite():
 for x in range(64):
  q=[(x>>i)&1 for i in range(6)]+[0]*6;p=[0]*7
  for op,qs,m in FIXED:
   if op=='X':q[qs[0]]^=1
   elif op=='CX':q[qs[1]]^=q[qs[0]]
   elif op=='CCX':q[qs[2]]^=q[qs[0]]&q[qs[1]]
   elif op=='SWAP':i,j=qs;q[i],q[j]=q[j],q[i]
   elif op=='HMR':p[m+1]^=q[qs[0]];q[qs[0]]=0
   else:
    v=1
    for i in qs:v&=q[i]
    p[0 if m is None else m+1]^=v
  assert q==[(x>>i)&1 for i in range(6)]+[0]*6 and p==[GOAL>>x&1]+[0]*6
 for m in range(64):
  for n in range(64):
   x=apply(MAPS[m],n)
   assert (0 if m==0 else GOAL>>x&1)==parity(m&INV[n])
   assert apply(invert(MAPS[m]),x)==n
 assert sum(o=='CCX' for o,_,_ in FIXED)==6
 return dict(mask_source_cases=4096,internal_history_coefficients=4096*6,paid_nonzero=6,paid_zero=0,mean_paid_uniform=6*63/64,static_paid=6,work=6,errors=0,fixed_ops=len(FIXED),phase_terms=len(PHASE))
CUBES=[(60,8,32),(60,24,16),(60,44,2),(62,16,52),(62,4,40),(58,2,2),(46,42,8),(54,38,2),(62,22,10),(62,62,6),(61,16,30),(61,40,3),(45,36,16),(61,4,52),(61,12,35),(61,28,36),(59,16,50),(59,8,53),(59,56,37),(63,48,57),(47,8,56),(31,8,49),(39,36,12),(55,36,15),(51,50,1),(27,18,8),(55,18,26),(47,34,39),(63,2,59),(47,10,17),(55,22,12),(63,46,22),(57,33,32),(61,41,13),(61,29,5),(51,33,16),(43,41,8),(55,49,38),(63,1,1),(63,33,58),(63,21,12),(63,53,10),(47,13,19),(59,19,32),(59,27,4),(55,51,16),(63,35,53),(31,19,1),(31,11,9),(63,7,3),(63,55,21),(47,15,4),(63,47,43)]
def powf(a,k):
 r=1
 while k:
  if k&1:r=mul(r,a)
  a=mul(a,a);k>>=1
 return r
EXP=[powf(2,k) for k in range(63)];assert len(set(EXP))==63
LOG={x:i for i,x in enumerate(EXP)}
EXPS=[0 if a==0 else LOG[INV[a]] for a in ALPHA]
SCALE=[colsrows([mul(EXP[1<<j],1<<i) for i in range(6)]) for j in range(6)]
for m in range(64):
 got=0
 for c,v,z in CUBES:
  if m&c==v:got|=z
 assert got==EXPS[m]
if __name__=='__main__':
 import json
 print(json.dumps(prove_finite(),indent=2))
