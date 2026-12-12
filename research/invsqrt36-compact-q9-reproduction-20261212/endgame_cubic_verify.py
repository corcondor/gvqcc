from functools import reduce
from operator import xor
import json
from pathlib import Path
p=Path('endgame_parent_33cut.py').read_text()
exec(compile(p[:p.index('Q={}')],"endgame_exact_base","exec"))
J=json.load(open('endgame_cubic_search.json'))
t=sample(0);f=col(base(t))
needed={11034}|{k for row in J['verified'] for k,a,b in row['rows']}
A={}
for k in sorted(needed):
 t.apply(s[t.clock:k]);A[k]=[col(q) for q in t.q]+[sym.ALL]
X=[A[11034][j] for j in [35,16,34,21,18,1,27,7]]
def L(i):return reduce(xor,(x for j,x in enumerate(X) if i>>j&1),0)
for row in J['verified']:
 a,b,c=row['masks'];v=f^(L(a)&L(b)&L(c))
 for k,i,j in row['rows']:v^=A[k][i]&A[k][j]
 row['full_residual']=v.bit_count()
 print(row['masks'],row['n_terms'],row['full_residual'],flush=True)
Path('endgame_cubic_full.json').write_text(json.dumps(J['verified'],indent=2)+'\n')
