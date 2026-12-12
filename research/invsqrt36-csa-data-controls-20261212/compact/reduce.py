"""Commute and eliminate paired involutions. Preserve the relative order of all other gates.
Original InvSqrt builder Syed Asad Ali. Use from the compact directory."""
import sys,json,hashlib
from collections import Counter
from pathlib import Path
import kickmix
sys.path.insert(0,'../base')
from expected import count
from functools import cache
@cache
def parse(v):
 op,*s=v.split()
 b=tuple(a for a in s if a.startswith('b'))
 q=tuple(int(a[1:])for a in s if a.startswith('q'))
 if op in ['X','CX','CCX']:return op, b, q[:-1], q[-1:]
 if op in ['SWAP','CSWAP']:return op,b,q,q[-2:]
 if op in ['CZ','Z','NEG','CCZ','Z_POW']:return op,b,q,()
 return op,b,q,q
def commute(a,b):
 u,_,r,w=parse(a)
 v,_,s,y=parse(b)
 if u in barriers or v in barriers:return False
 return not(set(w).intersection(s) or set(y).intersection(r))
barriers={'POP_CONDITION','PUSH_CONDITION','BIT_INVERT','HMR'}
permitted={'X','CX','CCX','CZ','CCZ','Z','NEG','CSWAP','SWAP'}
def compact(S):
 T=[];D=Counter()
 for i,a in enumerate(S):
  op=parse(a)[0]
  assert op in permitted|barriers|{'Z_POW'}
  if op in permitted:
   for j in reversed(range(len(T))):
    b=T[j]
    if a==b:
     D[op]+=2;T.pop(j);break
    if not commute(a,b):T.append(a);break
   else:T.append(a)
  else:T.append(a)
 print('paired eliminations',sum(D.values()),dict(D));return T
def check(S,T):
 # independent validation on arbitrary inputs, before each HMR/control-flow barrier.
 def split(s):
  g=[]
  for a in s+['POP_CONDITION']:
   if a.split()[0]in barriers:yield g,a;g=[]
   else:g.append(a)
 # symbolic unknowns at each quantum input and conditional bit
 import sym
 sym.N=1;sym.ALL=1;sym.ONE=sym.scalar(1)
 def process(g):
  t=sym.State()
  t.q=[sym.unknown(k)for k in range(36)]
  t.bits={i:sym.unknown(i)for r in g for i in r.split()if i.startswith('b')}
  # a portion ending in general rotations can have data with input symbols
  # record full wire expression at each rotation and its unchanged gate and guard.
  rot=[]
  for a in g:
   if a.startswith('Z_POW'):
    rot.append((a,t.q[int(a.split()[1][1:])]))
   elif a.startswith(('CCX ','CSWAP ')):
    op,b,r,w=parse(a)
    # linearize matching products as shared fresh symbols
    l=t.q[r[0]]
    u=t.q[r[1]] if op=='CCX' else sym.add(t.q[w[0]],t.q[w[1]])
    rot.append((op,b,l,u))
    for i in w:t.q[i]=sym.add(t.q[i],sym.unknown(('gate',len(rot))))
   else:t.apply([a],True)
  return t.q,t.sign,rot
 n=k=0
 for (g,p),(h,q)in zip(split(S),split(T),strict=True):
  assert p==q
  n+=1
  if g==h:continue
  k+=1
  assert process(g)==process(h)
 print('checked all',n,'blocks and',k,'changed maps for arbitrary inputs and controls')
def run(name,out):
 p=str(kickmix.Circuit.from_file(name)).splitlines()
 S=p[23:];T=compact(S);print(name,len(S),len(T),flush=True)
 check(S,T)
 kickmix.Circuit('\n'.join(p[:23]+T)+'\n').to_file(out,format='kmb')
 assert str(kickmix.Circuit.from_file(out)).splitlines()==p[:23]+T
 print(count(out))
if __name__=='__main__':
 run('../signals/dynamic36.kmb','compact36.kmb')
