from sym import *
from itertools import combinations
import json
r=[]
for k in range(15):
 lines=str(km.Circuit.from_file(base/f'angle_k_{k}.kmb')).splitlines()
 cs,m,_,_=sym(lines)
 c=[int(l.split()[3][1:]) for l in lines if l.startswith('CCX')]
 sinks=[j for j,t in enumerate(c) if t<46 and not any(((a|b)>>(47+j))&1 for a,b in cs)]
 b={0:()};best=7;example=[]
 for n in [1,2,3]:
  for g in combinations(sinks,n):
   z=m[g[0]]
   if n>=2:z^=m[g[1]]
   if n>=3:z^=m[g[2]]
   if z in b:
    s=sorted(set(g)^set(b[z]))
    if s and len(s)<best:best=len(s);example=s
   else:b[z]=g
 print(k,len(sinks),best,example,flush=True)
 r.append(dict(k=k,terminal=len(sinks),minimum_dependency_capped_at_7=best,example=example))
Path('alt/distance.json').write_text(json.dumps(r,indent=2))
