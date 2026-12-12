"""An independently checkable dual witness for op15764 dirty-q14 recovery."""
import inspect,json,random
from overwrite import *
from itertools import combinations
import overwrite
body=inspect.getsource(overwrite.replay).replace('def replay(xs,mode):','def custom(xs,mode):').replace('if o==49:yield i,q[:],ONE','if i in (15621,15764):yield i,q[:],ONE')
ns=vars(overwrite).copy();exec(body,ns)
rr=random.Random(190744);xs=list(range(1,4097))+rr.sample(range(4097,MOD+1),4096)
res={i:(q,ONE) for i,q,ONE in ns['custom'](xs,0)}
P=res[15621][0][7]
q,ONE=res[15764]
target=q[14]&q[15]
obs=q[:];obs[14]^=P
v=[i for i in range(36) if i!=30]
columns=[ONE]+[obs[i] for i in v]+[obs[a]&obs[b] for a,b in combinations(v,2)]
B=basis((0,x) for x in columns);r,_=reduce(target,B)
result=dict(site=15764,panel=len(xs),observable_degree_limit=2,parent_target='q14&q15',dirty_input='q14^P',exclude_output_wire=30,rank=len(B),can_compute_from_quadratics=not bool(r))
if r:
    u=1<<(r.bit_length()-1)
    for k,(v,_) in sorted(B.items()):
        if (v&u).bit_count()&1:u^=1<<(k-1)
    assert all((u&v).bit_count()%2==0 for v in columns)
    assert (u&target).bit_count()%2==1
    result.update(witness_size=u.bit_count(),witness_inputs=[x for i,x in enumerate(xs) if u>>i&1],target_odd=True)
print(json.dumps(result,indent=2))
