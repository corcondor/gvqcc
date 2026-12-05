"""Diagnostic fitting only; no sample-derived gate is admitted as proof."""
import json
from pathlib import Path
names=['scales','shifts','amplitudes','replace','remove','pole_orbit','pole_only','random_weight']
def data(n):
 l=next(x for x in Path(n+'_reverse.log').read_text().splitlines() if x.startswith('SEAM'))
 return [tuple(int(x,16) for x in t.split(':')) for t in l.split()[2:]]
a=[data(n) for n in names];Q=900;W=64*len(names);M=(1<<W)-1
q=[sum(a[j][i][0]<<(64*j) for j in range(len(a))) for i in range(Q)]
d=[sum((a[j][i][0]^a[j][i][1])<<(64*j) for j in range(len(a))) for i in range(Q)]
T=[i for i in range(Q) if d[i]];g=0
for i in T:g|=d[i]
print('targets',T,'active lanes',g.bit_count());targets={'guard':g,**{str(i):d[i] for i in T}}
D={}
for i,x in enumerate(q):D.setdefault(x,(i,0));D.setdefault(x^M,(i,1))
D.setdefault(0,(-1,0));D.setdefault(M,(-1,1));X=list(D.items());results={}
for name,t in targets.items():
 out=[]
 if t in D:out.append(('direct',D[t]))
 for x,i in X:
  if (t^x) in D and i<=D[t^x]:out.append(('xor',i,D[t^x]))
 for j,(x,i) in enumerate(X):
  for y,k in X[j:]:
   z=x&y
   if z==t or z==(M^t):out.append(('and',i,k,int(z!=t)))
 results[name]={'matches':len(out),'examples':out[:8]}
 print(name,results[name],flush=True)
Y={}
for x,i in X:Y.setdefault(x&g,i)
conditional={}
for name,t in targets.items():
 hits=[]
 for x,i in Y.items():
  if t^x in Y and i<=Y[t^x]:hits.append((i,Y[t^x]))
 conditional[name]={'matches':len(hits),'examples':hits[:8]}
 print('conditional',name,conditional[name])
Path('fit_receipt.json').write_text(json.dumps({'panels':names,'lanes':W,'targets':T,'active_lanes':g.bit_count(),'direct_and_xor':results,'guard_assumed_affine':conditional,'scope':'empirical signatures only; guard is an oracle label, not a physical signal'},indent=2))
