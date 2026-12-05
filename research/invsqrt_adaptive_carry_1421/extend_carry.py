"""Extend SHA-pinned 37Q carry candidate and optionally its 36Q parent.
Use only late blocks with independently certified clean scratch, and exact local phase equality.
"""
from native_kmb import *
from inv_guard import audit
from emit_carry import Emitter,dead_writes,prove
from block37 import simulate
from carry_dp_base import solve
from functools import lru_cache
from fractions import Fraction
import sys,json,contextlib,io
from pathlib import Path

@lru_cache(None)
def plan(n,s,H):
 with contextlib.redirect_stdout(io.StringIO()):return solve(n,s,H)

def write_target(o):
 c=o.raw&127;w=o.wires
 if c in (17,80):return w
 if c in (33,49):return w[-1:]
 if c in (34,50):return w[-2:]
 return ()

def known_clean(k,B,G,coins,lo,t):
 if t>=k.header[1]:return True
 for j in range(lo-1,-1,-1):
  o=k.ops[j]
  if G[j] and t in write_target(o):
   if o.raw&127==80 and G[j]==1:return True
   break
 else:return t>=22
 for j in range(lo-1,max(-1,lo-400),-1):
  o=k.ops[j]
  if o.raw&127==80 and o.wires==(t,) and G[j]==1:
   try:
    with contextlib.redirect_stdout(io.StringIO()):q,_,_,_=simulate(k,B,G,j+1,lo,{t},coins)
    return not q[t]
   except ValueError:return False
 return False

# Parent coordinates. All 14 original splices precede these blocks, shifting
# 37Q offsets by -1310 exactly. Do not substitute an older full circuit.
late=[(29910,30044,6,[26,22,24,25,31,0,1,2],23,[27,30,34,35],121),(30112,30277,7,[26,22,24,25,31,0,1,2,3],23,[27,30,34,35],114),(30350,30525,8,[26,22,24,25,31,0,1,2,3,4],23,[27,30,34,35],106),(30627,30818,9,[26,22,24,25,31,0,1,2,3,4,5],23,[27,30,34,35],97),(30943,31150,10,[26,22,24,25,31,0,1,2,3,4,5,6],23,[27,30,34,35],87),(31314,31489,8,[25,31,0,1,2,3,4,5,6,7],23,[27,30,34,35],79),(31652,31803,8,[31,0,1,2,3,4,5,6,7,8],26,[22,23,24,27,30,34,35],68)]
PARENTS={36:'546ebacdd602f9a41f8db1d53cabfdfca194940297873e346fe9fe90f65ae5f5',37:'4d489657071ed99fbacc596172ecf3cfa2af46735d3eb32c9a31cb01d625f7dc'}
def compile(src,dst):
 k=NativeKMB.read(src);Q=k.header[1];assert k.stats()['sha256']==PARENTS[Q];shift=-1310 if Q==37 else 0
 B,G,d,dead,cost=audit(k);coins={i:B.node(v,0,1) for v,i in enumerate(i for i,o in enumerate(k.ops) if o.raw&127==80 and G[i])};assert len(coins)==B.nvars
 patches=[];fresh=k.header[2];report=[]
 for lo,hi,n,D,c,free,bit in late:
  lo+=shift;hi+=shift;A=list(range(22-n,22));oldbits=list(range(bit,bit+n));free=[t for t in free if known_clean(k,B,G,coins,lo,t)];
  if Q==37:free.append(36) # q36 used only in early proven-clean-return blocks; original exact block certificate.
  assert len(set(A+D+[c]+free))==len(A+D+[c]+free)
  old=sum(B.prob(G[i]) for i in range(lo,hi) if k.ops[i].raw&127 in (48,49,50));H=25;pl=plan(n,len(free),H)
  rec=dict(lo=lo,hi=hi,n=n,free=free,old_paid=old,dp_paid=float(pl[3]));report.append(rec)
  if pl[3]>=old:print(rec,flush=True);continue
  safe,why=dead_writes(k,lo,hi,G)
  if not safe:rec['reject']=str(why);print(rec,flush=True);continue
  ext={}
  for o,g in zip(k.ops[lo:hi],G[lo:hi]):
   if o.raw==144 and o.condition in oldbits and o.condition not in ext:ext[o.condition]=g
  assert len(ext)==n
  e=Emitter(A,D,c,free,oldbits,fresh,pl,False);rr,new=e.build(H)
  qq,ph,paid,hmr=prove(k,B,G,coins,lo,hi,rr,free,oldbits,ext)
  rec.update(value_equal=qq,phase_equal=ph,paid=paid,hmr=hmr,ops=len(rr),old_ops=hi-lo)
  if qq and ph and paid<old:patches.append((lo,hi,rr));fresh=new
  print(rec,flush=True)
 out=[];pos=0
 for lo,hi,rr in patches:out+=k.ops[pos:lo]+rr;pos=hi
 out+=k.ops[pos:];head=list(k.header);head[2]=fresh;kk=NativeKMB(k.prefix16,tuple(head),k.sections,out);Path(dst).write_bytes(kk.to_bytes());newcost=audit(kk)[-1];res=dict(parent=k.stats(),candidate=kk.stats(),expected_before=sum(cost[x] for x in (48,49,50)),expected_after=sum(newcost[x] for x in (48,49,50)),blocks=report);Path(dst).with_suffix('.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
if __name__=='__main__':compile(*sys.argv[1:])
