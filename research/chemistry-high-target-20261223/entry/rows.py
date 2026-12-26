"""Construct the cb correction equations from the serialized ANGLE bank."""
import json
import subprocess
from look import Bank,rx,C,apply,bs,red,tr,XX,ids,rank
from pathlib import Path
import hashlib
root=Path(__file__).resolve().parent
samples={4:[44,27,40,16,41,52,53,67,30,3,32,37,70,72,5,39,21,4,55,29,43,24,35],
 6:[55,51,69,59,56,12,73,32,33,31,40,36,47,62,18,21,19,60,75,25,28,35,67],
 8:[24,28,41,9,0,26,27,12,51,29,63,42,40,75,32,37,14,35,55,30,17,57,36]}
def create(k):
 b=Bank(k)
 cb={4:13,6:6,8:10}[k]
 assert len(b.zn)==2 and len(b.mix)==121
 assert tuple(b.S[i]for i in b.zn)==(0x2000002,4)
 assert all(b.G[17+i] and all(not rx(b.G[17+i],x)for x in range(16)if x!=cb)for i in b.zn)
 Y=[rx(v,cb)&C for v in b.B]
 Z=[rx(b.G[17+i],cb)&C for i in b.zn]
 colors=tr(Z,76)
 sel=samples[k];assert len(sel)==len(set(sel))==23 and max(sel)<76
 T=bs([b.S[i]for i in b.mix]);B=bs([v for v,m in T.values()])
 def F(v):
  r,m=red(B,v);assert not r;return m
 mixed=[(apply(Y,m),apply(Y,n),F(b.S[i]))for i,(m,n)in enumerate(b.uv) if i in b.mix]
 assert len(B)==24 and len(mixed)==121
 def point(y):
  R=XX(F(b.S[i]) for j,i in enumerate(b.zn) if Z[j]>>y&1)
  return tr([R]+[s if v>>y&1 else 0 for p,q,s in mixed for v in (p,q)]+[1<<i for i in range(24)],24)
 text='\n'.join(' '.join(f'{v>>(64*i)&((1<<64)-1):x}'for i in range(5))for y in sel for v in point(y))
 return dict(bank=k,column=cb,matrix_sha256=hashlib.sha256(text.encode()).hexdigest(),sample=sel,frequencies=[colors.count(i)for i in range(4)]),text
if __name__=='__main__':
 report=[]
 for k in (4,6,8):
  info,s=create(k)
  data=subprocess.check_output([root/'proof'],input=s,text=True)
  n,t,example=map(int,data.split())
  info['subsets']=n;info['passing']=t;info['last']=example
  report.append(info)
 print(json.dumps(report,indent=2))
