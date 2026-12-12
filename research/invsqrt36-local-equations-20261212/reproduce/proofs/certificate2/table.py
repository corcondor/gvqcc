"""Produce the required partial truth table for conditional restoration of q35."""
import hashlib, json, os, sys, subprocess
from collections import Counter
from pathlib import Path
from functools import reduce
from operator import and_
import kickmix
import numpy as np
from itertools import combinations

src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=='8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407'
raw=str(kickmix.Circuit.from_file(str(src))).splitlines()
here=Path(__file__).resolve().parent
def capture(xs):
 n=len(xs)
 assert np.all((xs>=1)&(xs<=3133452))
 m=(1<<n)-1
 q=[int.from_bytes(np.packbits(xs>>j&1,bitorder='little').tobytes(),'little') for j in range(22)]+[0]*14
 b=[0]*3000
 stack=[m]
 R={}
 for i,row in enumerate(raw[23:],24):
  if i in (12034,12853,20458):
   R[i]=[sum(((q[j]>>u)&1)<<k for k,j in enumerate([*range(15,22),30,35])) for u in range(n)] if n<=256 else np.sum([np.unpackbits(np.frombuffer(q[j].to_bytes(n//8,'little'),dtype=np.uint8),bitorder='little').astype(np.uint16)<<k for k,j in enumerate([*range(15,22),30,35])],axis=0).tolist()
  if i==20458:break
  g,*args=row.split();t=stack[-1]
  if 'if'in args:t&=b[int(args[-1][1:])];args=args[:-2]
  w=[int(u[1:])for u in args if u.startswith('q')]
  if g=='PUSH_CONDITION':stack.append(t)
  elif g=='POP_CONDITION':stack.pop()
  elif g=='BIT_INVERT':b[int(args[0][1:])]^=t
  elif g=='HMR':
   q[w[0]]&=~t
   b[int(args[-1][1:])]&=~t  # Fixed all-zero HMR branch
  elif g.endswith('SWAP'):
   a,d=w[-2:];v=(q[a]^q[d])&t
   if len(w)==3:v&=q[w[0]]
   q[a]^=v;q[d]^=v
  elif g.endswith('X'):q[w[-1]]^=reduce(and_,[q[a]for a in w[:-1]],t)
  else:assert g in ('Z','CZ','NEG','Z_POW','CCZ')
 assert R[12034]==R[12853]==R[20458]
 return R[12034]
if '--make'in sys.argv:
 rng=np.random.default_rng(71);xs=rng.integers(1,3133453,size=65536,dtype=np.uint32)
 xs[:32768]=np.arange(1,32769);xs[32768:]=rng.integers(32769,3133453,size=32768,dtype=np.uint32)
 C=capture(xs);X=sorted(set(C));assert len(X)==191
 (here/'witness.json').write_text(json.dumps([int(xs[C.index(x)]) for x in X]))
xs=np.array(json.loads((here/'witness.json').read_text()),dtype=np.uint32)
S=capture(xs);assert len(S)==191 and S==sorted(set(S))
care=sum(1<<(x%256) for x in S);f=sum(1<<(x%256) for x in S if x>>8)
def words(mask):
 return ' '.join(format((mask>>(64*j))%(1<<64),'x')for j in range(4))
print(words(care))
print(words(f))
