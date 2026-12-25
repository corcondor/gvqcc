from first import *
from pathlib import Path
from collections import Counter
import kickmix as km
import json,sys
def actual(path,k):
 old,new=word(k-1),word(k)
 q=[a|(a<<N)for a in addresses]+[a|(b<<N)for a,b in zip(old,new)]+[0]*128
 R=[]
 for line in str(km.Circuit.from_file(str(path))).splitlines():
  op,*a=line.split()
  if op in ('REGISTER','APPEND_TO_REGISTER','Z','CZ','NEG'):continue
  assert 'if'not in a
  i,*j=[int(x[1:])for x in a]
  if op=='X':q[i]^=M|(M<<N)
  elif op=='CX':q[j[0]]^=q[i]
  elif op=='HMR':q[i]=0
  elif op=='CCX':
   x,y=q[i],q[j[0]]
   assert x&M==x>>N and y&M==y>>N
   R.append((x&M,y&M));q[j[1]]^=x&y
  else:raise AssertionError(op)
 return R
def key(g):
 x,y=g;L=[v^(M if v&1 else 0)for v in (x,y,x^y)]
 return tuple(sorted(L))
def check(k):
 Q=actual(Path('cand')/f'angle_k_{k}.kmb',k)
 if k in BANKS:
  H,P,*_=ext(k);O=plane_data(k)
 else:
  d,H,P,V,D,O,profile=data(k)
 U=H+[v for v,z in zip(P,O)if not any(z)]
 B=bs(U)
 assert rank([x&y for x,y in Q]+U)==rank(U+P+[x&y for x,y in Q])==len(H)+len(P)
 assert all(not red(B,v)[0]for pair in Q for v in pair)
 if k==0:
  ref=actual(Path('zero/wide/bank0_130q.kmb'),k)
  missing=Counter(map(key,ref))-Counter(map(key,Q))
  assert not missing
 return {'bank':k,'paid':len(Q),'in_U':2*len(Q),'dim_G':rank(H+P),'matched220':True if k==0 else None}
if __name__=='__main__':print(json.dumps([check(k)for k in range(15)],indent=2))
