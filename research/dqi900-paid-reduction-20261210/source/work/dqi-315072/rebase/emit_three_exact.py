'''Three exact estimator comparisons, not exact all-paid dominance.
Requires original parent and compact_projection. Maintains actual inverse transform on public masks.
The privately copied reciprocal mask is used only for forward conversion. Parent and reverse never use
projection garbage. No paid gates added. Preserve upstream NOTICE and LICENSE.
'''
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'../paid_now'))
from emit_selector import K,Ops,mul,emit_file,sha,SHA

def row_ops(rows):
 a=list(rows);o=[]
 for j in range(12):
  i=next(k for k in range(j,12) if a[k]>>j&1)
  if i!=j:a[i],a[j]=a[j],a[i];o.append((1,i,j))
  for i in range(12):
   if i!=j and a[i]>>j&1:a[i]^=a[j];o.append((0,j,i))
 assert a==[1<<j for j in range(12)]
 a=[1<<j for j in range(12)]
 for sw,i,j in reversed(o):
  if sw:a[i],a[j]=a[j],a[i]
  else:a[j]^=a[i]
 assert a==list(rows)
 return o[::-1]

def compare(o,a,b,flag,eq,diff):
 o.set(flag);o.set(eq,1);o.set(diff)
 for j in range(11,-1,-1):
  o.push(eq);o.push(a+j);o.x(b+j);o.op(193,m=flag,c=b+j);o.x(b+j);o.pop();o.pop()
  o.cx(a+j,diff);o.cx(b+j,diff);o.op(192,m=eq,c=diff);o.set(diff)
 o.set(eq)

def less_const(o,a,t,flag,eq):
 o.set(flag);o.set(eq,1)
 for j in range(11,-1,-1):
  if (t>>j)&1:
   o.x(a+j);o.push(eq);o.op(193,m=flag,c=a+j);o.pop();o.op(192,m=eq,c=a+j);o.x(a+j)
  else:o.op(192,m=eq,c=a+j)
 o.set(eq)

def main():
 parent=Path('/mnt/data/actual_parent.kmb') if len(sys.argv)<2 else Path(sys.argv[1]);assert sha(parent)==SHA
 k,p=K(parent),K('compact2.kmb');B=k.h[2];assert p.h[2]==B+12
 bases=[B+i*p.h[2] for i in range(3)];counts=[j+B for j in bases];backup=bases[-1]+p.h[2];sel=backup+49140;eq=sel+1;diff=sel+2;sb=sel+3;rb=sel+4;sf=sel+5;rf=sel+6;NEW=sel+7
 E=[k.reg['E'+str(j)] for j in range(4095)];S=[[v&0x7fffffff for v in k.reg['S'+str(j)]] for j in range(70)]
 assert len(set(sum(E,[])))==49140 and max(sum(E,[]))<B
 alpha=[1]
 for _ in range(4094):alpha.append(mul(alpha[-1],2))
 assert len(set(alpha))==4095
 prep=[Ops(),Ops(),Ops()]
 for sh in (0,1):
  for j in range(4095):
   for a,b in zip(E[(j-sh)%4095],E[j]):prep[sh].cx(a,b+bases[sh])
 recb=[]
 for j in range(4095):
  rows=[mul(alpha[(-71*j)%4095],1<<i) for i in range(12)]
  assert mul(alpha[(-71*j)%4095],alpha[(71*j)%4095])==1
  for t,r in enumerate(rows):
   for i in range(12):
    if r>>i&1:prep[2].cx(E[j][i],E[(-j)%4095][t]+bases[2])
  for sw,i,t in row_ops(rows):recb.append((sw,E[j][i],E[j][t]))
 for j in range(4095):
  for t,b in enumerate(E[j]):prep[2].cx(b+bases[2],backup+j*12+t)
 for j in range(1,2048):
  for a,b in zip(E[j],E[4095-j]):recb.append((1,a,b))
 shiftq=[];shiftb=[]
 for i in range(70):
  rows=[sum(((mul(alpha[i+1],1<<j)>>t)&1)<<j for j in range(12)) for t in range(12)]
  for sw,a,b in row_ops(rows):shiftq.append((34 if sw else 33,S[i][a],S[i][b]))
 for j in range(1,4095):
  for a,b in zip(E[0],E[j]):shiftb.append((1,a,b))
 recq=[(34,a,b) for i in range(35) for a,b in zip(S[i],S[69-i])]
 def branch(o,flag,q,b,rev=False):
  o.push(flag)
  if not rev:
   for op,a,z in q:o.op(op,a,z)
   for sw,a,z in b:
    if sw:o.swap(a,z)
    else:o.cx(a,z)
  else:
   for sw,a,z in reversed(b):
    if sw:o.swap(a,z)
    else:o.cx(a,z)
   for op,a,z in reversed(q):o.op(op,a,z)
  o.pop()
 def shift_cycle(o,flag,reverse=False):
  o.push(flag)
  if not reverse:
   for op,a,z in shiftq:o.op(op,a,z)
  for t in range(12):
   w=[e[t] for e in E];scratch=backup+t
   if reverse:w=w[::-1]
   o.set(scratch);o.cx(w[-1],scratch)
   for j in range(len(w)-1,0,-1):o.set(w[j]);o.cx(w[j-1],w[j])
   o.set(w[0]);o.cx(scratch,w[0]);o.set(scratch)
  if reverse:
   for op,a,z in reversed(shiftq):o.op(op,a,z)
  o.pop()
 def selector(approx):
  o=Ops();compare(o,counts[1],counts[2],sel,eq,diff)
  if approx:less_const(o,counts[1],4018,sb,eq);less_const(o,counts[2],4018,rb,eq)
  else:compare(o,counts[0],counts[1],sb,eq,diff);compare(o,counts[0],counts[2],rb,eq,diff)
  o.set(sf);o.set(rf);o.push(sel);o.op(193,m=rf,c=rb);o.pop();o.x(sel);o.push(sel);o.op(193,m=sf,c=sb);o.pop();o.x(sel)
  shift_cycle(o,sf)
  # Exact same reciprocal transform, but from the independent read-only copy.
  o.push(rf)
  for op,a,z in recq:o.op(op,a,z)
  for j in range(4095):
   for t,b in enumerate(E[j]):o.set(b);o.cx(backup+j*12+t,b)
  o.pop()
  return o
 restore=Ops();restore.push(rf)
 # Recompute the inverse map on the actual parent output, not the saved original input.
 for j in range(49140):restore.set(backup+j)
 for j in range(4095):
  rows=[mul(alpha[(71*j)%4095],1<<i) for i in range(12)]
  for t,r in enumerate(rows):
   for i in range(12):
    if r>>i&1:restore.cx(E[(-j)%4095][i],backup+j*12+t)
 for j in range(4095):
  for t,b in enumerate(E[j]):restore.set(b);restore.cx(backup+j*12+t,b)
 for op,a,z in reversed(recq):restore.op(op,a,z)
 restore.pop();shift_cycle(restore,sf,True)
 for j in [sel,sf,rf,eq,diff,sb,rb]:restore.set(j)
 # Extra private classical bits are disjoint from all original bits; no parent access.
 out=Path('exact');out.mkdir(exist_ok=True)
 for j in range(3):emit_file(out/f'projection{j}.kmb',k,(bases[j]+p.h[2] if j<2 else sel),[prep[j],(p,bases[j])])
 emit_file(out/'transform.kmb',k,NEW,[selector(False)]);emit_file(out/'transform_approx.kmb',k,NEW,[selector(True)]);emit_file(out/'restore.kmb',k,NEW,[restore]);
 parts=[K(out/n) for n in ['projection0.kmb','projection1.kmb','projection2.kmb','transform.kmb']]+[k,K(out/'restore.kmb')]
 ops=sum(z.h[4] for z in parts);paid=sum(z.h[5] for z in parts);assert paid==k.h[5]
 rec=dict(parent_sha256=SHA,projection_sha256=sha('compact2.kmb'),ops=ops,static_paid=paid,qubits=900,classical_bits=NEW,counts=counts,shift_flag=sf,reciprocal_flag=rf,selection='min three projected counts, identity preferred on ties',dummy_HMR_estimator=True,private_classical_bits_not_cleared_before_parent=True,parts=[z.h[4] for z in parts],reciprocal_backup=backup)
 print(rec,flush=True)
 assert ops<499_000_000,ops
 if '--no-full' not in sys.argv:
  h=emit_file(out/'full.kmb',k,NEW,[(z,0) for z in parts]);assert h[4]==ops;rec['child_sha256']=sha(out/'full.kmb');rec['bytes']=(out/'full.kmb').stat().st_size
 (out/'receipt.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':main()
