"""Exact bounded-depth branching for one residual measurement sign.
Original builder Syed Asad Ali. See NOTICE. Run from the archive root."""
from screen import *
from itertools import combinations
import json
M=0xcff0fcf0ff0f0ffffff0ffffff0f0f00
X,A,F,T=data(M)
_,r,y,p,s,a,c,d=X
P=c&d;R=P^A;S=((P^y)&(s^c^d^A))^A
assert S^(y&(s^c^d))^(R&(p^s))==T
local=[36,6,7,13,14,24,30,34,22,35]
L=X+[R,F]
# NEG, Z and CZ after HMR(S) but before HMR(R); one later CZ.
Z={}
for i,v in enumerate(L):
 for j,u in enumerate(L[:i+1]):
  e=v&u
  if not e or e in Z:continue
  w=sorted(set([local[i],local[j]])-{36})
  Z[e]=' '.join([['NEG','Z','CZ'][len(w)]]+['q%d'%k for k in w])+' if b1385'
assert T not in Z
Z[T]='after L24236: CZ q7 q22 if b1385'
def tree(L,maxd):
 # Every path adds one gate, with increasing indices. Identical masks can be
 # merged at a fixed depth at the join, since duplicates cancel mod two.
 A={0:()};sizes=[1];U={0:()}
 for d in range(1,maxd+1):
  A={}
  for ks in combinations(range(len(L)),d):
   h=reduce(xor,(L[k] for k in ks))
   if h not in U:A.setdefault(h,ks)
  U.update(A);sizes.append(len(A))
 return U,sizes
Y=list(Z)
B,sizes=tree(Y,3)
hits=[(len(t)+len(B[S^v]),sorted(set(t)^set(B[S^v])))for v,t in B.items()if S^v in B]
best,ks=min(hits)
assert best==len(ks) and best<=6
out={'dictionary':len(Y),'depths':sizes,'minimum':best,'gates':[Z[Y[k]]for k in ks]}
# Check the pre-target of the tapped CCX for ALL inputs and classical-bit histories.
tape=str(kickmix.Circuit.from_file('start.kmb')).splitlines()
from patch import patch
alt=patch(tape)
j=alt.index('HMR q30 b1387')+24236-23946
assert alt[j:j+3]==['CZ q7 q22 if b1385','CCX q13 q24 q22','CZ q7 q22 if b1385']
m=State();m.apply(alt[23:j]);assert not m.q[22]
out['pre_target_q22_zero']=True
alt.pop(j);kickmix.Circuit('\n'.join(alt)+'\n').to_file('minimal.kmb',format='kmb')
print(json.dumps(out,indent=2))
