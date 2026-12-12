"""Exact all-input cubic nullity and two-product restore obstruction on 36Q.
Usage: python cubic.py [early36.kmb [path-to-base]]
"""
import itertools, json, sys, pathlib, hashlib
import kickmix, numpy as np
sys.path.insert(0,sys.argv[2] if len(sys.argv)>2 else 'base')
import sym
src=sys.argv[1] if len(sys.argv)>1 else 'early36.kmb'
digest=hashlib.sha256(pathlib.Path(src).read_bytes()).hexdigest()
assert digest=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
ops=str(kickmix.Circuit.from_file(src)).splitlines()[23:]
def basis(vs):
 B={};K=[]
 for i,x in enumerate(vs):
  r=1<<i
  while x and (k:=x.bit_length()) in B:
   y,z=B[k];x^=y;r^=z
  if not x: K.append(r)
  else:B[x.bit_length()]=x,r
 return B,K
def sample(q):
 rng=np.random.default_rng(1222)
 def bits(v):return np.unpackbits(np.frombuffer(v.to_bytes((sym.N+7)//8,"little"),dtype=np.uint8),bitorder="little")
 ix=np.concatenate((rng.choice(np.where(bits(q[17]&q[28]))[0],100),rng.choice(np.where(bits(q[28]))[0],800),rng.choice(np.where(bits(q[17]))[0],700),rng.integers(0,sym.N,7600)))
 return [int.from_bytes(np.packbits(bits(z)[ix],bitorder='little'),'little') for z in q]
def test(cut,state):
 state.apply(ops[state.clock:cut])
 assert all(not k for u in state.q for k in u)
 full=[u.get(frozenset(),0) for u in state.q]
 L=[i for i,v in enumerate(full) if v]
 assert len(L)==32
 q=sample(full)
 P=[()]+[(i,) for i in L]+list(itertools.combinations(L,2))+list(itertools.combinations(L,3))
 X=[(1<<9200)-1]+[q[i] for i in L]+[q[i]&q[j] for i,j in itertools.combinations(L,2)]+[q[i]&q[j]&q[k] for i,j,k in itertools.combinations(L,3)]
 B,K=basis(X); assert len(K)==1,(cut,len(B),len(K))
 terms=[t for i,t in enumerate(P) if K[0]>>i&1]
 assert max(map(len,terms))==3
 # Exact upper bound complements the rank witness from selected rows.
 err=0
 for t in terms:
  z=sym.ALL
  for j in t:z&=full[j]
  err^=z
 assert not err
 # A product circuit on 31 surviving affine coordinates recovers
 # the last coordinate only if some constant direction has derivative 1.
 # Test all shifts in the support of this unique relation.
 axes=sorted({i for t in terms for i in t}); assert len(axes)<=6
 def value(x):return sum(all(x>>axes.index(j)&1 for j in t) for t in terms)%2
 T=[value(i)for i in range(1<<len(axes))]
 dirs=[d for d in range(len(T)) if all(T[x]^T[x^d] for x in range(len(T)))]
 assert not dirs
 return dict(cut=cut,live=L,degree2_rank=529,degree3_rank=len(B),cubic_nullspace_generator=terms,full_input_errors=err.bit_count(),constant_one_directions=dirs)
if __name__=='__main__':
 st=sym.State()
 out=[]
 for i in sorted(set([9216,9313,9454,9829]+[9436+125*j for j in range(12)]+[10829])):
  out.append(test(i,st)); print(i,out[-1]['cubic_nullspace_generator'],file=sys.stderr,flush=True)
 print(json.dumps(dict(sha256=digest,N=sym.N,sample_rows=9200,results=out),indent=1))
