"""Check two-row pre-activation certificates against the unmodified 3150 bank 13."""
from hidden import *
from second import Second
import hashlib
def verify(D,old,a,b):
 assert D['bank']==13 and D['preimage_sha256']==hashlib.sha256(old.read_bytes()).hexdigest()
 assert a.x==D['Arow'] and b.x==D['Brow'] and a.I==D['IA'] and b.I==D['IB']
 rows={t.x:t for t in [a,b]}
 expected=delta(13)
 total=0
 for trial in D['rank22']:
  W=a.H[:20]
  for seed in ['seed1','seed2']:
   u,v,p=[int(z,16)for z in trial[seed]]
   assert apply(W,u)&apply(W,v)==p
   W.append(p)
  assert rank(W)==22
  A,B,P=[int(trial[k],16)for k in ['gA','gB','w']]
  assert P==A&B and all(A>>y&1 for y in a.I) and all(B>>y&1 for y in b.I)
  fixed=[express(a.B,h)for h in W+[A,B]];image=express(a.B,P)
  cells={(t.x,y)for t,g in [(a,A),(b,B)]for y in ids(g&C)}
  for cell in trial['labels']:
   x,y=cell['row'],cell['high'];t=rows[x];cells.remove((x,y))
   assert cell['options']
   for h in cell['options']:
    z=int(h,16)
    assert 0<=z<2**55 and z%(1<<20)==0
    assert all(not dot(z,k) for k in fixed) and dot(z,image)
    V=bitver(t.Y,16*y+x)^(z<<15)
    def prod(j):
     u,v=t.M[j][4:];return dot(V,u)&dot(V,v)
    for j in [*range(53,74),77]:
     if prod(j)^((V>>(17+j))&1):V^=1<<(17+j)
    out=sum(dot(V,h&((1<<98)-1))<<i for i,h in enumerate(t.R))
    for j in range(81,len(t.M)):
     if prod(j):out^=t.S[j]
    assert out==bitver(expected,16*y+x)
    total+=1
  assert not cells
 print("Verified local hypotheses",total,"in",sum(len(t['labels'])for t in D['rank22']),"row-column cells. No KMB claim.")
if __name__=='__main__':
 if not __debug__:raise RuntimeError("Assertions required")
 verify(json.loads(Path('evidence.json').read_text()),Path('parent/angle_k_13.kmb'),Hi(13),Second(13))
