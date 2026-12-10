"""Four mask-only chart projections, three exact and fourth partial-sort; cache reuse.
No shot labels or seeds enter the emitted selection. All public register transforms invert.
Preserve parent license and NOTICE. Requires exact parent and cached projection KMBs.
"""
import sys,json,math,subprocess
from pathlib import Path
sys.path[:0]=[str(Path(__file__).resolve().parent/'../paid_now'),str(Path(__file__).resolve().parent/'../chart_next')]
from emit_selector import K,Ops,mul,emit_file,sha,SHA
from emit_three_exact import row_ops,compare

def chart_parts(k, ce, cp, reset, put, charts=(0, 1, -1, 137)):
 B=694204;assert ce.h[2]==cp.h[2]==B+12+8292+1
 count=len(charts)
 bases=[B]*count;cnt=[2*B]*count;cache=[2*B+12]*count;winner=B+ce.h[2];best=winner+8292
 candidate,eq,diff,scratch=range(best+16,best+20)
 original_width=scratch+2
 N=original_width+count-4
 # The decoder uses original_width-1. Never allocate an extra chart flag in its address range.
 flags=list(range(best+12,best+16))+list(range(original_width,N))
 E=[k.reg[f'E{j}'] for j in range(4095)];S=[[v&0x7fffffff for v in k.reg[f'S{j}']] for j in range(70)];alpha=[1]
 for _ in range(4094):alpha.append(mul(alpha[-1],2))
 assert len(set(alpha))==4095
 log={v:i for i,v in enumerate(alpha)}
 frob=[alpha[(64*log[1<<t])%4095] for t in range(12)]
 qops=[];cops=[];preps=[];locals_=[]
 for index,sh in enumerate(charts):
  q=[];c=[];local=[];prep=Ops();base=bases[index]
  if sh!=-1:
   exponent,shift=(64,sh[1]) if isinstance(sh,tuple) else (1,sh)
   columns=frob if exponent==64 else [1<<t for t in range(12)]
   for j in range(4095):
    old=E[(exponent*j-shift)%4095]
    for t,mask in enumerate(columns):
     for i in range(12):
      if mask>>i&1:prep.cx(old[i],E[j][t]+base)
   if shift or exponent!=1:
    for i in range(70):
     scale=alpha[((i+1)*shift*exponent)%4095]
     rows=[sum(((mul(scale,v)>>t)&1)<<j for j,v in enumerate(columns)) for t in range(12)]
     for sw,a,b in row_ops(rows):q.append((34 if sw else 33,S[i][a],S[i][b]))
    if exponent!=1:
     operations=row_ops(columns)
     for word in E:
      for sw,a,b in operations:local.append((sw,word[a],word[b]))
    seen=set()
    for j in range(4095):
     if j in seen:continue
     cycle=[];v=j
     while v not in seen:cycle.append(v);seen.add(v);v=(exponent*(v+shift))%4095
     assert v==j
     for t in range(12):c.append([E[x][t] for x in cycle])
  else:
   q=[(34,a,b) for i in range(35) for a,b in zip(S[i],S[69-i])]
   for j in range(4095):
    rows=[mul(alpha[(-71*j)%4095],1<<i) for i in range(12)]
    assert mul(alpha[(-71*j)%4095],alpha[(71*j)%4095])==1
    for t,r in enumerate(rows):
     for i in range(12):
      if r>>i&1:prep.cx(E[j][i],E[(-j)%4095][t]+base)
    for sw,a,b in row_ops(rows):c.append((sw,E[j][a],E[j][b]))
   for j in range(1,2048):
    for a,b in zip(E[j],E[4095-j]):c.append((1,a,b))
  qops.append(q);cops.append(c);preps.append(prep);locals_.append(local)
 def copy(o,a,b,n):
  for j in range(n):o.set(b+j);o.cx(a+j,b+j)
 for i in range(count):
  r=Ops()
  if i:
   for j in reset:r.set(B+j)
  # All evaluations start in the same zero-on-read workspace.
  s=Ops()
  if i:
   compare(s,best,cnt[i],candidate,eq,diff);s.push(candidate)
  copy(s,cnt[i],best,12);copy(s,cache[i],winner,8292)
  for f in flags:s.set(f)
  s.set(flags[i],1)
  if i:s.pop()
  put(f'projection{i}.kmb',N,[r,preps[i],(cp if i==3 else ce,B),s])
 def branch(o,i,reverse=False):
  if i==0:return
  o.push(flags[i]);q,c=qops[i],cops[i]
  if not reverse:
   for op,a,b in q:o.op(op,a,b)
  if charts[i]!=-1:
   if not reverse:
    for sw,a,b in locals_[i]:
     if sw:o.swap(a,b)
     else:o.cx(a,b)
   for cycle in c:
    w=cycle[::-1] if reverse else cycle
    if len(w)<=1:continue
    o.set(scratch);o.cx(w[-1],scratch)
    for j in range(len(w)-1,0,-1):o.set(w[j]);o.cx(w[j-1],w[j])
    o.set(w[0]);o.cx(scratch,w[0]);o.set(scratch)
   if reverse:
    for sw,a,b in reversed(locals_[i]):
     if sw:o.swap(a,b)
     else:o.cx(a,b)
  else:
   for sw,a,b in (reversed(c) if reverse else c):
    if sw:o.swap(a,b)
    else:o.cx(a,b)
  if reverse:
   for op,a,b in reversed(q):o.op(op,a,b)
  o.pop()
 o=Ops()
 for i in range(1,count):branch(o,i)
 put('transform.kmb',N,[o]);o=Ops()
 for i in range(1,count):branch(o,i,True)
 for f in flags:o.set(f)
 put('restore.kmb',N,[o])
