"""Causal lower bound on execution probabilities with new CCZ guards."""
from scan import R,trajectory,write,n,SHA,NCCZ,KMB
from inv_guard import NativeKMB,audit
from certificate import readproof
from pathlib import Path
from collections import defaultdict
import json,sys,zlib,base64
def problem():
 raw={}
 rows,terms=trajectory(raw)
 assert len(raw)==NCCZ
 cc=defaultdict(list);R2={v:t for t,v in rows}
 for t,j,m,x in terms:cc[j].append((t,j,m,x))
 assert set(cc)==set(raw)
 eligible=[]
 for j,z in cc.items():
  if len(z)!=1 or len(z[0][2])!=1:continue
  t,j,m,x=z[0]
  if any(t<=i<j for i in cc):continue
  eligible.append((t,j,m,x))
  for i,S in raw.items():
   if i<=j:continue
   for v in S:R2[v]=max(t,R2.get(v,0))
 return sorted(((t,x)for x,t in R2.items()),reverse=True),eligible
def check(rows,terms,proof):
 k=NativeKMB.read(KMB);B,guards,*_=audit(k)
 verified=[]
 for p in proof:
  t,j,m,x=terms[p['term']]
  assert t==p['cut'] and j==p['ccz'] and list(map(tuple,p['monomial']))==m
  a=int.from_bytes(zlib.decompress(base64.b64decode(p['parity_zlib_base64'])),'big')
  assert a.bit_length()<=n and ((a&x).bit_count()&1)
  assert all(not ((a&y).bit_count()&1) for u,y in rows if u>=t)
  assert B.prob(guards[j])==0.5
  verified.append(j)
 assert len(set(verified))==len(verified)==len(terms)
 return dict(status='PASS',circuit_sha256=SHA,inputs=n,checked=len(terms),tight_count=len(verified),
             lower_bound_on_these_ccz=len(verified)/2,tight_indices=sorted(verified),
             repeated_13x3=sum(9291<=j<=10805 for j in verified))
if __name__=='__main__':
 rows,terms=problem()
 if '--matrix' in sys.argv:write(rows,terms);sys.exit()
 make='--create' in sys.argv
 proof=readproof(rows,terms) if make else json.loads((R/'guard_witnesses.json').read_text())
 v=check(rows,terms,proof);print(v,flush=True)
 if make:
  (Path.cwd()/'guard_witnesses.json').write_text(json.dumps(proof,indent=2)+'\n')
  (Path.cwd()/'guard_summary.json').write_text(json.dumps(v,indent=2)+'\n')
 else:assert v==json.loads((R/'guard_summary.json').read_text())
