"""Run from archive root. Input chemistry/base_3185 is read only.
Checks every legal forward/reverse word pair. This is neither a standalone
verifier nor a lower bound on non-linear resynthesis."""
from check import inspect,init,basis,ALL,base
from sym import sym
import hashlib,json
from pathlib import Path
rec=[]
for k in range(15):
 lines,c,indices,s=inspect(k)
 cs,m,_,_=sym(lines)
 initv=init(k)+[ALL]
 old=len(basis(initv))
 add=len(basis(initv+[t[2] for t in c]))-old
 sinks=[j for j,x in enumerate(c) if x[3]<46 and not any(((a|b)>>(47+j))&1 for a,b in cs)]
 assert all(m[j]!=0 for j in sinks)
 rec.append(dict(k=k,n_ccx=len(c),initial_rank=old,added_rank=add,affine_substitutions=len(s),output_products_no_children=len(sinks),distinct_masks=len(set(m[j]for j in sinks)),sha256=hashlib.sha256((base/f'angle_k_{k}.kmb').read_bytes()).hexdigest()))
 assert add==len(c) and not s
print([(j['k'],j['output_products_no_children'],j['distinct_masks']) for j in rec])
print(sum(j['n_ccx']for j in rec))
Path('alt/audit.json').write_text(json.dumps(rec,indent=2))
