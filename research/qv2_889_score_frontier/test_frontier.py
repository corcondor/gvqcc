from pathlib import Path
import sys,json
P=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(P/'qv2_889_batched_norm'),str(P/'qv2_889_restricted19')]
from test_adapter import Builder,KM,F
from retained_core import mul
from frontier_native import open_cache,close_cache,choose,PAID
inv=[0]+[next(b for b in range(1,64) if mul(a,b)==1) for a in range(1,64)]
want=[sum(1<<x for x in range(64) if inv[x]>>i&1) for i in range(6)];res={}
for k in range(7):
    for h in [0]+[1<<i for i in range(18)]:
        b=Builder(h);old=b.q.copy();iv,ticket=open_cache(b,KM,list(range(6)),k);assert [b.q[i] for i in iv]==want
        live=len(b.q);close_cache(b,KM,list(range(6)),iv,ticket);assert b.q==old and not b.p and not b.b and b.stack==[F]
    assert b.paid==PAID[k]
    res[k]=dict(paid=b.paid,live=live,peak=b.peak,hmr=b.n,checks=64*19,errors=0)
assert choose(877)==0 and choose(871)==6 and choose(878)==-1
print(json.dumps(res,indent=2))
