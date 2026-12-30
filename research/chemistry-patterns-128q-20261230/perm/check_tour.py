"""Recompute directional edge weights with an independent Cholesky projection."""
from refit import *
def square(src,order):
    H,T,Y,ir=projection(*src,order)
    C=gram(Y)
    return src[-1]+np.sum(C*((H@C[None]@tr(H)).sum(1)-2*T))
src=prepare()
z=np.load("scan.npz")
base=z['base']**2
d=z['one']
rows=json.loads(Path('tour.json').read_text())
assert len(rows)==8
for v in rows:
    p=np.array(v['rows'])
    assert len(p)==v['length']==len(set(p//n))
    for a,b in zip(p,np.roll(p,-1)):
        q=ids.copy()
        q[a]=b
        assert abs(square(src,q)-base-d[a,b])<1.e-10
    q=ids.copy()
    q[p]=np.roll(p,-1)
    full=square(src,q)
    assert abs(full-v['start']**2)<1.e-10
    assert abs(full-base-v['additive']-v['joint_interactions'])<1.e-10
    print(len(p),np.sqrt(full),v['finish'])
