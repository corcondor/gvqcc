"""Discover maximal gatewise guard-independent, phase-transparent terminal translation space."""
from suffix_orbit import *
from collections import Counter

def run(path,lo=158000000):
 m,h,s,ops,arr=layout(path);Q=h[1];D=840;free=(1<<D)-1;rows=[0]*Q;out=[1<<j for j in range(D)];ev=[];reasons=Counter()
 for j,q in enumerate(s):rows[q]=1<<j
 def restrict(z,i,why):
  nonlocal free
  if not z:return
  assert z&~free==0
  p=z&-z
  for a in (rows,out):
   for j,r in enumerate(a):
    if r&p:a[j]^=z
  free^=p;reasons[why]+=1;ev.append([i,free.bit_count(),why]);assert all(not r&p for r in rows)
 def dim():return free.bit_count()
 checks={len(ops),159747383,159744613,159728810,159167100,159157347,159000000,158500000,158000000};receipts=[]
 def checkpoint(i):
  x=dict(cut=i,dimension=dim(),physical_support=sum(bool(r) for r in rows),row_constraints=dict(reasons),free_indices=[j for j in range(D) if free>>j&1]);receipts.append(x);print({k:v for k,v in x.items() if k!='free_indices'},flush=True)
 checkpoint(len(ops))
 for i,raw,q,b,c,nested in active_revops(ops,arr,lo):
  if i+1 in checks and i+1!=len(ops):checkpoint(i+1)
  base=raw&127
  if base==33:
   if nested or raw&128:restrict(rows[q[0]],i,'guard_CX')
   rows[q[1]]^=rows[q[0]]
  elif base==34:
   if nested or raw&128:restrict(rows[q[0]]^rows[q[1]],i,'guard_SWAP')
   rows[q[0]],rows[q[1]]=rows[q[1]],rows[q[0]]
  elif base in (18,80):restrict(rows[q[0]],i,'HMR' if base==80 else 'R')
  elif base in (16,32,48):
   for t in q:restrict(rows[t],i,{16:'Z',32:'CZ',48:'CCZ'}[base])
  elif base==49:
   for t in q[:2]:restrict(rows[t],i,'CCX_control')
  elif base==50:
   restrict(rows[q[0]],i,'CSWAP_control');restrict(rows[q[1]]^rows[q[2]],i,'CSWAP_swap')
  elif base in (0,17,64,65,66,1):pass
  else:raise ValueError((i,raw,q))
  if dim()==0:checkpoint(i);break
  if i==lo:checkpoint(i)
  if i in (159167100,158399218,159157347):
   Path(f'maximal_basis_{i}.json').write_text(json.dumps(dict(cut=i,physical=[hex(r) for r in rows],terminal=[hex(r) for r in out],free=hex(free)),indent=2))
 Path('maximal_transport.json').write_text(json.dumps(dict(lo=lo,scope='gatewise constraints, not a general full-circuit invariant',checkpoints=receipts,rank_losses=ev),indent=2))
if __name__=='__main__':run(sys.argv[1])
