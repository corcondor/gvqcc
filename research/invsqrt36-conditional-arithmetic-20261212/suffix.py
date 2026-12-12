"""Necessary test: only defer a measurement sign, never change data or HMR timing."""
from proto import *
import fast,kickmix
fast.ops=[None]+list(map(op,str(kickmix.Circuit.from_file('late/plus.kmb')).splitlines()))
tape=fast.ops[24:]
def check(start,coin):
 M={}
 for i,g,w,j,c,q,t,b,stack in replay(14000,seed=71,allzero=True):
  z=i-24
  if z==start:
   assert g=='HMR' and j==coin and t==q[36]
   target=q[w[0]]
  if z<=start:continue
  if z==start+1:
   for v in quad(q):add(M,v,0)
   first=len(M)
  elif tape[z-1][0] in ('CCX','CSWAP'):
   for h in tape[z-1][1][-2 if tape[z-1][0]=='CSWAP' else -1:]:
    for v in q:add(M,v&q[h],0)
 assert z+1==len(tape) and g not in ('CCX','CSWAP')
 assert solve(M,target)==None
 print('coin',coin,'initial rank',first,'all later quadratic signs rank',len(M),'with target',len(M)+1)
for z,j in [(19779,1986),(19968,2009)]:check(z,j)
