"""Search dual witness on true early36.kmb inputs against all row14 carry products."""
from pathlib import Path
import sys, numpy as np, json, contextlib, io
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'base'))
import sym,kickmix
with contextlib.redirect_stdout(io.StringIO()):
 import d14_obstruction as D
def array(q):
 y=q;assert not any(y)
 return np.unpackbits(np.frombuffer(y.get(frozenset(),0).to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N]
def vec(ar,indices):
 return int.from_bytes(np.packbits(ar[indices],bitorder='little'),'little')
def table(w):return np.array([(w>>D.W.index(k)&1) if k in D.W else 0 for k in range(256)],dtype='u1')
def go(path):
 ops=str(kickmix.Circuit.from_file(path)).splitlines()[23:];assert ops[11077]=='CX q9 q23'
 x=sym.State();x.apply(ops[:11077]);wires=[array(q) for q in x.q]
 labels=sum(wires[q]<<j for j,q in enumerate(D.A+[7]))
 assert np.unique(labels).tolist()==D.W
 assert np.array_equal(wires[9],table(D.q9)[labels])
 # Real input restriction. It is enough to find any exact counterexample to membership.
 words=D.receipt['parity_witness_words']
 rng=np.random.default_rng(21133)
 ids=np.concatenate([rng.choice(np.where(labels==w)[0],256,replace=False) for w in words])
 L=labels[ids];alls=(1<<len(L))-1
 def mask(w):return int.from_bytes(np.packbits(table(w)[L],bitorder='little'),'little')
 a=[alls]+[vec(v,ids) for v in wires if np.any(v)]
 a+=[mask(w) for w in [D.out,D.f,D.p6,D.h,D.p2]]
 extra=[]
 for i in range(11077,11150):
  x.apply([ops[i]])
  if ops[i].startswith('CCX'):
   t=int(ops[i].split()[3][1:]);extra.append(vec(array(x.q[t]),ids))
 assert len(extra)==8
 q9=mask(D.q9)
 eq=L.astype('i4')%128+128*table(D.q9)[L].astype('i4')
 sup=[int.from_bytes(np.packbits(eq==v,bitorder='little'),'little') for v in set(eq)]
 debt=mask(D.d)
 def rank(rows):
  B=D.basis(rows);return [len(B),len(D.basis(rows+[debt]))]
 ranks=[]
 for j in (0,1,2,4,8):
  V=a+extra[:j]
  rows=[x&y for x,y in D.combinations_with_replacement(V,2)]+sup
  ranks.append([j,*rank(rows)])
 assert ranks[-1][1]<ranks[-1][2]
 z=D.dual(rows,debt)
 assert (debt&z).bit_count()%2 and not any((v&z).bit_count()%2 for v in rows)
 print(json.dumps(dict(words=words,restricted_inputs=len(L),rank_by_number_of_products_rank_with_debt=ranks,
     dual_hamming_weight=z.bit_count(),dual_input_x=[int(ix)+1 for k,ix in enumerate(ids) if z>>k&1],
     status="REJECTED even with all 8 row14 carry products and arbitrary pairwise products over initial wires, selector outputs and carries"),indent=2))
if __name__=='__main__':go(sys.argv[1])
