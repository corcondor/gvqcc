from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import json,numpy as np
from phase_compare import capture,apply
from trace_kmb import target,N
p=Path('omit_sign_33.kmb')
_,_,_,w,B,z,s=capture(p);g,t=target(N)
e=(apply(z,B,w)-g).view(np.int64); out={}
v=np.zeros(N,np.uint64)
for j in range(B.shape[1]):v|=B[:,j].astype(np.uint64)<<j
for x in (1,3):
 j=x-1;k=np.flatnonzero(v==v[j])
 r=(e-e[j]).view(np.int64); bad=k[np.abs(r[k])>t[k]+t[j]]
 out[x]=dict(same_controls=len(k),conflicts=len(bad),examples=[
  dict(x=int(j)+1,y=int(i)+1,phase_gap_ticks=int(r[i]),sum_tolerance_ticks=int(t[j]+t[i])) for i in bad[:12]])
Path('collision.json').write_text(json.dumps(dict(source=sha256(p.read_bytes()).hexdigest(),rows=out),indent=2)+'\n');print(out,flush=True)
