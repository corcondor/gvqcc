"""Build the exact phase-term test for every conditional CCZ in early36.
Use with eliminate.cpp. The JSON proof can be checked without compilation.
"""
import hashlib,sys,json,struct,os
from pathlib import Path
import kickmix
import numpy as np
R=Path(__file__).resolve().parent
root=next(p for p in R.parents if (p/'base'/'sym.py').is_file() and (p/'projection'/'early36.kmb').is_file() or (p/'result'/'base'/'sym.py').is_file())
if not (root/'base'/'sym.py').is_file():root=root/'result'
sys.path.insert(0,str(root/'base'))
import sym
SHA='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
KMB=root/'projection'/'early36.kmb'
NCCZ=66
if os.environ.get("DIRECT")=="1":
 KMB=R.parent/'direct'/'direct36.kmb'
 R=R/'direct'
 SHA='7a851e32682ecaf55aecab332c741eed9d9c9b9db400319ca4540fb1f43d007c'
 NCCZ=89
n=32768
def samples():
 return np.concatenate([np.arange(1,n//4+1),np.random.default_rng(804).choice(3133452-n//4,3*n//4,replace=False)+n//4+1])
def trajectory(raw_ccz=None):
 path=KMB
 assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
 s=str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
 chosen=samples()
 sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
 x=sym.State()
 for j in range(22):
  x.q[j]=sym.scalar(int.from_bytes(np.packbits((chosen>>j)&1,bitorder='little'),'little'))
 start=0
 rows={}
 terms=[]
 for j in range(start,len(s)):
  g,_,key=s[j].partition(' if ')
  fn,*args=g.split()
  if fn in ('CCX','CSWAP','CCZ'):
   qs=[int(a[1:]) for a in args]
   flag=x.stack[-1]
   if key:flag=sym.mul(flag,x.bits.get(key,{}))
   right=x.q[qs[1]] if fn!='CSWAP' else sym.add(x.q[qs[1]],x.q[qs[2]])
   delt=sym.mul(flag,sym.mul(x.q[qs[0]],right))
   if fn=='CCZ':
    expr=sym.mul(delt,x.q[qs[2]])
    if raw_ccz is not None:raw_ccz[j]=list(sym.mul(sym.mul(x.q[qs[0]],x.q[qs[1]]),x.q[qs[2]]).values())
    for m,w in expr.items():
     cut=max((k[1] for k in m),default=0)
     terms.append((cut,j,sorted(m),w))
   else:
    for w in delt.values():rows[w]=j+1
    for row in x.q:
     for w in sym.mul(delt,row).values():rows[w]=j+1
  try:x.apply(s[j:j+1])
  except ValueError as e:
   if str(e)!='unclosed condition':raise
 assert x.stack==[sym.ONE]
 cuts=sorted(set(t[0] for t in terms))
 print('terms',len(terms),'gates',len({z[1] for z in terms}),'earliest',cuts[0],flush=True)
 x=sym.State()
 for j in range(22):x.q[j]=sym.scalar(int.from_bytes(np.packbits((chosen>>j)&1,bitorder='little'),'little'))
 for cut in cuts:
  try:x.apply(s[x.clock:cut])
  except ValueError as e:
   if str(e)!='unclosed condition':raise
  rows[sym.ALL]=cut
  for i,a in enumerate(x.q):
   for b in x.q[i:]:
    for w in sym.mul(a,b).values():rows[w]=max(rows.get(w,0),cut)
 print('rows',len(rows),flush=True)
 return sorted([(cut,w) for w,cut in rows.items() if cut>=cuts[0]],reverse=True),sorted(terms,key=lambda t:(-t[0],t[1],t[2]))
def write(rows,terms):
 with open('matrix.bin','wb') as f:
  f.write(struct.pack('<iii',n,len(rows),len(terms)))
  for t,w in rows+[(t,w) for t,j,m,w in terms]:
   f.write(struct.pack('<i',t));f.write(w.to_bytes(n//8,'little'))
 Path('terms.json').write_text(json.dumps([dict(cut=t,ccz=j,monomial=m)for t,j,m,w in terms],indent=2)+'\n')
if __name__=='__main__':write(*trajectory())
