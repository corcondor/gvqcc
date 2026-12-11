from pathlib import Path
import argparse,hashlib,json
import numpy as np
from trace_kmb import km,replay,N,target
p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('omit',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
c=km.Circuit.from_file(str(a.parent));l=str(c).splitlines();b=km.Circuit.from_file(str(a.omit));h=str(b).splitlines()
assert l[11499]=='CCX q28 q19 q18' and h==l[:11499]+l[11500:]
t,tol=target(N);rec={}
for s in (-1,17,31):
 v,x,_,_=replay(c,l,N,s,[],{11499})
 q=x[11499];act=np.flatnonzero(((q>>28)&1)&((q>>19)&1));w,*_,stat=replay(b,h,N,s,[],set())
 diff=(v-w).view(np.int64);r=(w-t).view(np.int64);bad=np.flatnonzero(np.abs(r)>tol)
 rec[s]=dict(active=(act+1).tolist(),invalid=(bad+1).tolist(),phase_diff_ticks=[int(diff[j]) for j in bad],checks=stat)
out=dict(parent=hashlib.sha256(a.parent.read_bytes()).hexdigest(),inputs=N,runs=rec)
a.out.write_text(json.dumps(out,indent=2)+'\n');print(out)
