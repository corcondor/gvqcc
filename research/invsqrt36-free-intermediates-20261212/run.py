from pivot import *
counts={i:Counter() for i in range(14,21,2)}
def rec(U,p):
 n=len(U);c=counts[n]
 c['tested']+=1
 if n<20:
  for t,ops in pairs(U,B[n+1],c):
   rec(U+[t,B[n+1]],p+ops)
 else:
  F=setup(U,B[20])
  if F is None:return
  c['quadratic']+=1
  m=next(low(*F,1),None)
  if m is None:return
  c['found']+=1
  a,b=trim(m)
  s=solve(basis(U)[0],B[20]^(lin(U,a)&lin(U,b)))
  assert s!=None
  paths.append(EQS[:3]+p+[(inds(a),inds(b),inds(s))]+EQS[-1:])

paths=[]
rec(B[:14],[])
for stage,cnt in counts.items():print('enter',stage,dict(cnt))
from unique import trace,canon,S
G=basis(S)[0];unique=set()
for path in paths:
 U=trace(path)
 assert len(basis(U)[0])==22 and all(U[k]==B[k] for k in range(22)if k not in [14,16,18])
 unique.add(canon([rem(G,U[j])for j in [14,16,18]]))
print('768 words. distinct T',len(unique))
assert len(paths)==len(unique)==926
Path('paths.json').write_text(json.dumps(paths))
