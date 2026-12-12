from identify import *
import sym
from build import prefix
def find():
 t=sym.State()
 t.q=[sym.scalar(v)for v in S[:36]]
 t.apply(prefix())
 vals=[];gs=[];L=19392
 V=P[19884];z=V[24]
 for i in [19392,19402,19432,19518,19519,19521,19522,19525,19526,19527,19528,19529]:
  t.apply(s[L:i]);L=i
  U=[v.get(frozenset(),0)for v in t.q]+[sym.ALL]
  for a in reversed(range(37)):
   for b in range(a,37):
    v=U[a]&U[b]
    if v==0 or v in vals:continue
    vals.append(v)
    r='NEG'if a==36 else f'Z q{a}' if a==b or b==36 else f'CZ q{a} q{b}'
    gs.append([i,r])
  R=basis(vals)[0]
  sol=[solve(R,z&V[w])for w in [22,32]]
  if all(sol):
   return [[gs[k] for k in inds(y)] for y in sol]
if __name__=='__main__':
 x=find()
 print(x);Path('split.json').write_text(json.dumps(x))
