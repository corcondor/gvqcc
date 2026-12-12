"""Write rank-peeling input from early36 and the unique first-five-level selector mask."""
from pathlib import Path
import sys,json
import numpy as np
from prefix_selector import vals,sel,w,sym,kickmix,rank
def generate(parent,mask_file):
 selectors=json.loads(Path(mask_file).read_text())['profiles_up_to_permutation_and_complement']
 assert len(selectors)==1
 masks=selectors[0]['gate_masks_levels_0_to_4']
 assert sum(masks.values())==13
 s=str(kickmix.Circuit.from_file(parent)).splitlines()[23:]
 x=sym.State();x.apply(s[:633])
 l=sum(vals(x.q[i]) for i in sel)
 def data():return sum(vals(x.q[q]).astype('i4')<<i for i,q in enumerate(w))
 u=data();x.apply(s[633:719],True);v=data()
 names=[sum((int(b)^int(m[0]))<<i for i,b in enumerate(m)) for m in masks]
 print(*names);print(*masks.values())
 domains=[];maps=[]
 for i in range(5):
  ok=(l==i)
  pairs=np.unique((u[ok]<<12)|v[ok])
  src=set(int(z>>12) for z in pairs);domains.append(src)
  assert len(src)==len(pairs)
  maps.append({int(z>>12):int(z&4095) for z in pairs})
 B=[]
 for i in reversed(range(5)):
  for y in sorted(domains[i]):
   if rank(B+[y])>len(B):B.append(y)
  assert len(B)==[10,10,9,8,7][i]
  span=[0];out=[0]
  for u0 in B:
   span+=[t^u0 for t in span];out+=[t^maps[i][u0] for t in out]
  assert dict(zip(span,out))==maps[i]
 for i in range(5):print(*(maps[i][y] if y in maps[i] else 0 for y in B))
if __name__=='__main__':generate(*sys.argv[1:])
