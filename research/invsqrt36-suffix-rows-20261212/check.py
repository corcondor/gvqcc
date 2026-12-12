"""Recompute expectations from guard BDDs, then bind verifier receipts to bytes."""
from expected import count
from inv_guard import NativeKMB, audit
from pathlib import Path
import math,json
def load(f):return json.loads(Path(f).read_text())
baseline=load('parent_default64.json')
eps=baseline['rotation_eps']
def cost(p,t,r):return 36*(p+(t+r*(0.56*math.log2(1/eps)+5.3))/4)
result={}
for name,receipts,expected in [('path36','parent_',1427.6875),('bridge',None,1426.9375),('pair/pair','pair/',1427.4375),('joined','',1426.6875)]:
 f=name+'.kmb';a=count(f)
 assert (a['qubits'],a['mean_rot'],a['mean_T'],a['mean_paid'])==(36,33,5.5,expected)
 a['score_at_expected_counts']=cost(expected,a['mean_T'],a['mean_rot'])
 k=NativeKMB.read(f);bdd,g,*_=audit(k)
 shift=208 if name in ('bridge','joined') else 0
 delta=12 if name in ('joined','pair/pair') else 0
 windows=[]
 for lo,hi,want in [(19596,20116+shift,24.25 if shift else 25.0),(21338+shift,21505+shift+delta,8.25 if delta else 8.5)]:
  x={u:sum(bdd.prob(g[t]) for t in range(lo,hi) if (k.ops[t].raw&127)==c) for c,u in [(49,'ccx'),(48,'ccz'),(50,'cswap'),(80,'hmr')]}
  paid=x['ccx']+x['ccz']+x['cswap']
  assert paid==want
  windows.append(dict(start=lo,stop=hi,paid=paid,**x))
 a['windows']=windows
 a['verifier']={}
 if receipts is not None:
  for salt in ('default','notebook'):
   r=load(receipts+salt+'64.json')
   assert r['circuit_sha256']==a['sha256'] and r['status']=='PASS'
   assert r['verified_shots']==64*3133452 and r['num_qubits']==36 and r['rotation_count']==33 and r['num_ops']==a['num_ops']
   for field in ('worst_x','worst_error_over_tolerance','rotation_eps'):assert r[field]==baseline[field]
   assert abs(cost(r['toffoli_count'],r['t_count'],33)-r['score'])<1e-8
   a['verifier'][salt]={i:r[i] for i in ('score','max_toffoli_count','reaction_depth','verified_shots')}
 result[f]=a
print(json.dumps(result,indent=2))
