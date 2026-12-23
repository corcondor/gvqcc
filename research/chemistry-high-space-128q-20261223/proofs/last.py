"""Upper bound on free phases after the last discarded direction outside S."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'final0'))
from select_tail import *
full=fixed+controls(range(33,94))
assert rank(full)==len(full)==139 and rank(full+[P])==140
S=fixed[:12]+[P]
while True:
    new=close_once(full,S)
    if len(new)==len(S):break
    S=new
assert len(S)==138 and rank(S)==138 and rank(S+full)==140
M=bs(S)
R=[v for v in full if add(M,v)[0]]
assert len(R)==2
M=bs(S)
Q=bs(products(S))
before=len(Q)
used=[]
for i in range(33,94):
    a,b=pairs[prior[i]]
    if red(M,a)[0] or red(M,b)[0]:continue
    used.append(prior[i])
    for w in S:add(Q,a&b&w)
remain=rank([w for w,m in Q.values()]+R)-len(Q)
assert (before,len(Q),remain,len(used))==(874,1153,2,8)
print(json.dumps(dict(ambient=140,initial=13,closure=len(S),intersection_with_full=len(S)-1,
        quadratic=before,eligible_gate_ids=used,with_deferred_products=len(Q),
        quotient=len(R),remaining=remain),indent=2))
