from pathlib import Path
from itertools import permutations
from dataclasses import replace
import json, hashlib, kickmix
from native_kmb import NativeKMB, Op
from synth5 import base, R, p, s, h, j, O, v, cv
A = (18392,18480)
B = (15873,15961)
labels = [None,5,6,10,11,12,20,26,33,23,7,15,9]
TABLE = [546,1318,20,288,546]
LAST = [1114,6464,2386]
def sha(x):
 return hashlib.sha256(x).hexdigest()
def slot(i):
 return labels.index(i)
def aff(mask, out):
 rows=[]
 if mask&1:rows.append(Op(17,(out,)))
 for i in range(1,len(labels)):
  if mask>>i&1:rows.append(Op(33,(labels[i],out)))
 return rows
def expose(a,b):
 best=None
 for i,j in permutations(range(1,len(labels)),2):
  if not ((a>>i&1)*(b>>j&1) ^ (a>>j&1)*(b>>i&1)):continue
  # Synthesize the 2x2 invertible map on the chosen pivot pair.
  ai,aj=(a>>i)&1,(a>>j)&1; bi,bj=(b>>i)&1,(b>>j)&1
  pending=[((1,2),[])]
  seen={(1,2)}
  want=(ai|(aj<<1),bi|(bj<<1))
  for (f,g), path in pending:
   if (f,g)==want:break
   for pair,gate in [((f^g,g),(j,i)),((f,g^f),(i,j))]:
    if pair not in seen:seen.add(pair);pending.append((pair,path+[Op(33,(labels[gate[0]],labels[gate[1]]))]))
  other=~((1<<i)|(1<<j))
  prep=path+aff(a&other,labels[i])+aff(b&other,labels[j])
  result=(len(prep),i,j,prep)
  if best is None or result[:3]<best[:3]:best=result
 if best is None:raise ValueError((a,b))
 return (labels[best[1]],labels[best[2]]),best[3]
def generate(table=TABLE,last=LAST):
 a,b,c,d,r0=table
 l,m,k=last
 G=cv(base,a)&cv(base,b); D=cv(base,c)&cv(base,d)
 assert R==G^D^cv(base,r0)
 assert h^j==(cv(base+[G,D],l)&cv(base+[G,D],m))^cv(base+[G,D],k)
 g3=(a,b,15)
 def make(a,b,t):
  wires,prep=expose(a,b);assert t not in wires and all(t not in o.wires for o in prep)
  return prep+[Op(49,(*wires,t))]+prep[::-1]
 pn=((1<<slot(5))^(1<<slot(6)),(1<<slot(5))^(1<<slot(10)),23)
 sn=((1<<slot(5))^(1<<slot(11)),(1<<slot(10))^(1<<slot(33)),7)
 def mask(*wires):return sum(1<<slot(w) for w in wires)
 def erase(a,b,t,key):
  wires,prep=expose(a,b);assert t not in wires and all(t not in o.wires for o in prep)
  return prep+[Op(80,(t,),measurement=key),Op(160,wires,condition=key)]+prep[::-1]
 ops=make(*pn)+make(*sn)+make(*g3)+make(c,d,9)+make(l,m,24)
 ops+=aff(k^r0^mask(23,7,15,9,12,20,26,33),24)
 ops+=aff(r0^mask(23,7,15,10,12,20,33),9)
 ops+=aff(1^mask(23,7,12,33),8)
 ops+=erase(*g3,1906)+erase(*sn,1907)+erase(*pn,1908)
 return ops
def build():
 pa=NativeKMB.read('path36.kmb')
 cur=NativeKMB.read('joined_merged36.kmb')
 assert sha(pa.to_bytes())=='48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4'
 assert sha(cur.to_bytes())=='64a11e7c7a6a66aae1269f7c672072a0f3c2e1b596d9c76fbbfb90a9c90e7533'
 assert pa.ops[slice(*A)]==cur.ops[slice(*B)]
 old=cur.ops[slice(*B)]; block=generate()
 before,after=cur.ops[:B[0]],cur.ops[B[1]:]
 scoped={o.measurement for o in old if o.measurement is not None}
 assert scoped.isdisjoint(o.condition for o in after)
 assert scoped.isdisjoint(o.measurement for o in before+after)
 out=replace(cur,ops=before+block+after)
 p=Path('csa5_merged36.kmb')
 p.write_bytes(out.to_bytes())
 assert NativeKMB.read(p).ops==out.ops
 print(json.dumps({'source':cur.stats(),'new':out.stats(),'old_block':len(old),'new_block':len(block),'old_depth':kickmix.Circuit.from_file('joined_merged36.kmb').reaction_depth(),'new_depth':kickmix.Circuit.from_file(str(p)).reaction_depth(),'used_slots':labels,'new_measurement_keys':[o.measurement for o in block if o.measurement is not None]},indent=2),flush=True)
if __name__=='__main__':build()

