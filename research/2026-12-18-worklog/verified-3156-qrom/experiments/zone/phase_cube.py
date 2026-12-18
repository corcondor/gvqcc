"""Difference witness for two phase boundaries. Uses all-zero histories and three single-bit variants."""
from cube import *
from functools import reduce
X=xs+[t^(1<<(19-2*n)) for n in range(3,10)for t in xs]
assert len(set(X))==256 and max(X)<=N and min(X)>0
m32=(1<<32)-1
K=basis([m32,h,a,b,restrict(f[1]),restrict(f[2]),h&b&(i|a),i,j])
W0=red(K,h&(a^b))[0];assert W0
R=[r for r in trace(d)if 48918<=r[0]<=50757]
angles={'Z','CZ','CCZ','NEG'}
stops={l for l,o,_,_ in R if o in angles}|{48918,50406,50757}
def take(bits):return dict(sim(np.array(X,dtype=np.uint32),stops,bits=bits))
Y0=take(set())
for e in range(3,10):
 for k,z in enumerate(Y0[48918]):
  delta=(z^(z>>(32*(e-2))))&m32
  assert delta in (0,m32)
  assert not direct(K,z&m32)[0]
  assert k in u or not delta
def live(g,m):return sum(w<=m for w in g)%2
def coeff(b0,stop):
 bits={b0};Y1=take(bits);assert Y1==Y0
 V=0
 for l,o,args,g in R:
  if l>=stop:break
  if o not in angles or live(g,set())==live(g,bits):continue
  assert o!='CCZ'
  V^=reduce(int.__and__,[Y0[l][k]for k in args],(1<<len(X))-1)
 out=[red(K,(V^(V>>(32*l)))&m32)[0]for l in range(1,8)]
 assert all(z in (0,W0)for z in out)
 return sum((bool(z)<<k)for k,z in enumerate(out))
for stop in [50406,50757]:
 cs=[coeff(b0,stop)for b0 in [474,512,514]]
 print('stop before',stop,'b474 b512 b514 residual patterns with U3 at bit 0',list(map(hex,cs)),'rank',rk(cs))
 assert rk(cs)==(3 if stop==50406 else 0)
