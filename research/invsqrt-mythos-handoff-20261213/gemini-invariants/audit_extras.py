"""Reaggregate supplied logs and independently test early-release quadratic fits.
No new native simulation or submitted circuit.
Usage: python audit_extras.py --receipts-root PATH_TO_EXTRACTED_BUNDLES
The root contains previous/receipts and latest/receipts.
Keep both KMBs beside repro.py; NumPy required.
"""
from pathlib import Path
import argparse, json, math, numpy as np, hashlib
from itertools import combinations
def receipts(root):
 rec=[]
 for version in ['previous','latest']:
  for name in ['default','notebook']:
   d=root/version/'receipts';p=d/f'{name}-chunks.jsonl';ll=p.read_text().splitlines();h=json.loads(ll[0]);a=[json.loads(x) for x in ll[1:]];s=json.loads((d/f'{name}64.json').read_text());total=h['max_x']*h['shots'];size=h['batch']*64
   rows={}
   for r,z in a:
    if tuple(r) in rows:assert rows[tuple(r)]==z
    rows[tuple(r)]=z
   dup=len(a)-len(rows);a=sorted(rows.items());assert [(r[0],r[1]) for r,z in a]==[(i,min(i+size,total)) for i in range(0,total,size)]
   seed0=int(h['circuit'],16) if not h['salt'] else int(hashlib.sha256((h['circuit']+h['salt']).encode()).hexdigest(),16)
   seeds=np.random.SeedSequence(seed0,pool_size=8).generate_state(4*len(a),dtype=np.uint64).reshape(-1,4)
   assert all(int.from_bytes(seeds[i],'little')==r[2] for i,(r,z) in enumerate(a))
   minmargin=min(z[0] for _,z in a);worst=max(tuple(z[1]) for _,z in a);paid=sum(z[2] for _,z in a)/total;T=sum(z[3] for _,z in a)/total;R=sum(z[4] for _,z in a)/total;eps=math.pi*minmargin/2**64/R;cost=s['num_qubits']*(paid+(T+R*(.56*math.log2(1/eps)+5.3))/4)
   assert paid==s['toffoli_count'] and T==s['t_count'] and R==s['rotation_count'] and eps==s['rotation_eps'] and abs(cost-s['score'])<1e-8 and total==s['verified_shots'] and worst[0]==s['worst_error_over_tolerance'] and -worst[1]==s['worst_x']
   rec.append(dict(version=version,salt=h['salt'],sha=h['circuit'],verifier=h['verifier'],chunks=len(a),identical_duplicate_rows=dup,shots=total,mean_paid=paid,rotation_eps=eps,score=cost,chunk_sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
 return rec
def early_release():
 from repro import parse,trace,N
 p=Path(__file__).resolve().parent/'invsqrt36_1420_5000.kmb';raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()=='be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d'
 ops=parse(raw)[-1];x=np.unique(np.r_[np.arange(1,16385,dtype=np.uint32),np.random.default_rng(2136).integers(1,N+1,32768,dtype=np.uint32)]);A=(1<<len(x))-1
 st,*_=trace(ops,x,13527,13575)
 def state(t):
  assert all(set(f)<={0} for f in st[t])
  return [f.get(0,0) for f in st[t]]
 def fit(q,i):
  inds=[j for j in range(36) if j!=i and q[j]];cols=[A]+[q[j] for j in inds]+[q[j]&q[k] for j,k in combinations(inds,2)];labels=[()] +[(j,) for j in inds]+list(combinations(inds,2));B={}
  for j,v in enumerate(cols):
   m=1<<j
   while v:
    p=v.bit_length()-1
    if p not in B:B[p]=v,m;break
    w,k=B[p];v^=w;m^=k
  v=q[i];m=0
  while v:
   p=v.bit_length()-1
   if p not in B:break
   w,k=B[p];v^=w;m^=k
  return dict(rank=len(B),fit=not v,remainder_ones=v.bit_count(),terms=[labels[j] for j in range(len(cols)) if m>>j&1] if not v else None)
 q=state(13530);q[9]=0;first=fit(q,30)
 q=state(13547);q[9]=0;second=fit(q,7)
 q[9]=state(13566)[7];p2=fit(q,7)
 q[9]=state(13575)[9];p4=fit(q,7)
 return dict(sample=len(x),P10=first,p1=second,p1_with_p2=p2,p1_with_p4=p4)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--receipts-root',type=Path);a=ap.parse_args();r={'early_release':early_release()}
 if a.receipts_root:r['reaggregated_receipts']=receipts(a.receipts_root)
 print(json.dumps(r,indent=2))
