from chi63_replay import read
from discover599 import Model
from itertools import product,permutations
from pathlib import Path
import json
L=read('child726.kmb')
wires=[18,15,9,8,10]; pos={v:i for i,v in enumerate(wires)}; C=1<<5
import subprocess
care=eval(subprocess.check_output(['python','mio726_six_to_five_care_points.py'],text=True))
en=12235; be=12205; checkpoints=[12207,12209,12218,12220,12230,12235]
def trace(h,r):
 q={u:1<<i for i,u in enumerate(wires)}
 q[14]=C*h;q[28]=C*r
 H={}
 for k in range(be,en+1):
  if k in checkpoints:H[k]=q.copy()
  w=L[k-1].split();g=w[0]
  if g not in ('CX','X','CCX'):continue
  p=list(map(lambda a:int(a[1:]),w[1:]))
  if g=='X':q[p[0]]^=C
  if g=='CX':q[p[1]]^=q[p[0]]
  if g=='CCX':
   assert q[p[0]] in (0,C)
   if q[p[0]]:q[p[2]]^=q[p[1]]
 H[en+1]=q.copy()
 return H
T={l:trace(*l)for l in product((0,1),repeat=2)}
assert {k:t[15] for k,t in T[0,0].items()}
def run(ns,total=5,restrict15=True,lim=80000):
 s=Model()
 z=-1;o=1
 def xor(ts):
  w=z
  for t in ts:w=s.xor(w,t)
  return w
 def eq(v,a):s.S.add_clause([v if a else -v])
 # One suffix-joint witness per four guard labels. Logical q15 at entrance is exactly zero (HMR L12201).
 Q0=[[o if i==j else z for j in range(6)] for i in range(5)]+[[z,z,z,z,z,o]]
 if restrict15:Q0[1]=[z]*6
 hist={l:[[p[:]for p in Q0]]for l in T}
 gs=[]
 for d in range(total):
  r,h=s.v(),s.v()
  s.S.add_clause([r,h])
  guards={(0,0):z,(0,1):r,(1,0):h,(1,1):s.xor(r,h)}
  v=[s.v()for _ in range(5)];s.S.add_clause(v)
  a=[s.v()for _ in range(6)]
  eq(xor([s.prod(v[i],a[i])for i in range(5)]),False)
  for l in T:
   Q=hist[l][-1]
   u=[s.prod(guards[l],xor([s.prod(y,Q[i][j])for i,y in enumerate(a)]))for j in range(6)]
   hist[l].append([[s.xor(x,s.prod(v[i],y))for x,y in zip(q,u)] if i<5 else q for i,q in enumerate(Q)])
  gs.append([r,h,v,a])
 reads={}
 kmap=dict(zip([checkpoints[2*i+j] for i in order for j in range(2)],(ns[0],ns[0],ns[0]+ns[1],ns[0]+ns[1],total,total)))
 kmap[en+1]=total
 for k,t in kmap.items():
  ts=[9,8,10] if k==en+1 else [15]
  for i in ts:
   w=T[0,0][k][i]
   a=[o if w>>j&1 else z for j in range(6)] if k==en+1 else [s.v() for j in range(6)]
   ah,ar=(z,z) if k==en+1 else (s.v(),s.v())
   if k!=en+1: reads[k]=[a,ah,ar]
   for l in T:
    q=hist[l][t]
    want=T[l][k][i]
    if restrict15:want&=~2
    for bits in care[l]:eq(xor([s.prod(a[r],q[r][j]) for r in range(6) for j in range(6) if bits>>j&1]+[ah if l[0] else z,ar if l[1] else z]),(want&bits).bit_count()&1)
 s.S.conf_budget(lim)
 ok=s.S.solve_limited()
 print('order',order,'schedule',ns,'budget',lim,'sat',ok,'stats',s.S.accum_stats(),flush=True)
 if ok:
  m=s.S.get_model()
  b=lambda x:int(m[abs(x)-1]==x)
  out=[[b(r),b(h),[b(i)for i in v],[b(i)for i in w]]for r,h,v,w in gs]
  Path('mio726_reorder_readout.json').write_text(json.dumps(dict(schedule=ns,order=order,gates=out,restrict15=restrict15,reads={k:[list(map(b,v[0])),b(v[1]),b(v[2])] for k,v in reads.items()})))
  print('SOLUTION',out,flush=True)
 return ok

for order in permutations(range(3)):
 if order==(0,1,2): continue
 for a in range(6):
  for b in range(6-a):
   if run((a,b,5-a-b),5,True):raise SystemExit(0)
