"""Synthesize zero-paid b534 cancellation from coexisting functions."""
from pathlib import Path
import json
from itertools import combinations
from collections import defaultdict
j=json.loads(Path(__file__).with_name('b534.json').read_text())
W=j['W']
T={int(i):{int(q):m for q,m in R.items()} for i,R in j['T'].items()}
ALL=(1<<len(W))-1
CCZ=T[8702][9]&T[8702][15]&T[8702][21]
class GF2:
 def __init__(self):
  self.b={};self.src=[]
 def reduce(self,x):
  y=0
  while x:
   k=x.bit_length()
   if k not in self.b:break
   z,r=self.b[k]
   x^=z;y^=r
  return x,y
 def add(self,x,src):
  x,y=self.reduce(x)
  if x:
   self.b[x.bit_length()]=(x,y^(1<<len(self.src)))
   self.src.append(src)
 def answer(self,x):
  r,y=self.reduce(x)
  if r:return None
  k=defaultdict(list)
  for j,(t,g) in enumerate(self.src):
   if (y>>j)&1:k[t].append(g)
  return dict(k)
 def extend(self,t,r):
  self.add(ALL,(t,'NEG'))
  for a,v in r.items():
   self.add(v,(t,f'Z q{a}'))
  for a,b in combinations(r,2):
   self.add(r[a]&r[b],(t,f'CZ q{a} q{b}'))
 def copy(self):
  f=GF2();f.b=self.b.copy();f.src=self.src.copy();return f

BASE=GF2()
for t,r in T.items():
 if t!=11978:BASE.extend(t,r)
if __name__=='__main__':
 print('No extras',len(BASE.b),BASE.answer(CCZ))
 b=BASE.copy();b.extend(11978,T[11978]);print('b1262',len(b.b),b.answer(CCZ))

def available(restore):
 r={i:T[11034][i] for i in (35,16,34,21,18,1,27,7)}
 r.update({i:0 for i in (9,14,15,30)})
 b=BASE.copy()
 depth=0
 for k,row in enumerate(restore):
  if row.startswith('PUSH_CONDITION'):depth+=1;continue
  if row.startswith('POP_CONDITION'):depth-=1;continue
  if depth or ' if b' in row:continue
  g,*args=row.split()
  a=[int(x[1:]) for x in args if x.startswith('q')]
  if g=='CCX':
   i,j,l=a;r[l]^=r[i]&r[j]
   b.extend(-k-1,r)
  elif g=='CX':r[a[1]]^=r[a[0]]
  elif g=='X':r[a[0]]^=ALL
  elif g=='SWAP':i,j=a;r[i],r[j]=r[j],r[i]
  elif g=='HMR':r[a[0]]=0
  elif g not in ('Z','CZ','CCZ','NEG','BIT_INVERT'):raise ValueError(row)
 return b
def solve(s,restore):
 assert s[8702]=='CCZ q9 q15 q21 if b534'
 b=available(restore)
 p=b.answer(CCZ)
 if p is None:raise ValueError(f'b534 outside available quadratic span of dimension {len(b.b)}')
 def add(k):
  return ['PUSH_CONDITION if b534']+p[k]+['POP_CONDITION'] if k in p else []
 prefix=s[:8735].copy();suffix=s[11034:].copy();new_restore=restore.copy()
 for k in sorted(p,key=abs,reverse=True):
  if k<0:new_restore[-k:-k]=add(k)
  elif k>=11034:suffix[k-11034:k-11034]=add(k)
  else:prefix[k:k]=add(k)
 prefix.remove(s[8702])
 return prefix,new_restore,suffix
