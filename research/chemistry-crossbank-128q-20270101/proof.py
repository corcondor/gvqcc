"""Conditional minimum over all products whose two mixed columns lie in C."""
from group import *
def proof(k,st,extra_cols=()):
 D,atoms=all_atoms(st,extra_cols);B,K=maketable(D);G=st[2];S=[s for a,b,s in G]
 assert len(S)==len(set(S)) and set(S)<=set(atoms)
 r,dd,H,Y=params(st)
 # Use reference row 5 and compare rows 6..75 only. The first 80 addresses may change.
 H=[(x>>5)^(((x>>4)&1)*((1<<70)-1)) for x in H]
 original={s:[parityrow(x,st[0]['ordinary'])for x in (b,a)]for a,b,s in G}
 assert all(len(basis(v))>=1 for v in original.values())
 assert all(len(atoms[s])==1 for s,v in original.items() if len(basis(v))==1)
 J=[i for i,s in enumerate(S) if len(atoms[s])==7]
 extra=[]
 for s,ls in atoms.items():
  assert len(ls)in (1,3,7)
  L=maketable(original.get(s,[]))[0]
  for l in ls:
   if put(L,l)[0]:
    rem,m=reduce(B,tensor(l,s))
    assert not rem
    extra.append(m)
 g=sum(len(v)>=3 for s,v in atoms.items() if s not in S)+len(J)
 assert g<=6
 # Group j may be absent only if its two high rows are representable
 # on the projected lifts of all extra columns and the old kernel.
 R=[]
 for j in range(len(G)):
  pairs=[(v>>(2*j))&3 for v in extra+K]
  if all(not comb(H[2*j:2*j+2],x)for x in orthogonal(pairs,2)):R.append(j)
 assert set(J)<=set(R)
 # Charge any projected kernel dimension explicitly.
 loss=sum(any((u>>(2*j))&3 for j in R) for u in K)
 assert loss<=1 and g+loss<=6
 L=[i for i in R if i not in J]
 blocks=[L[::2],L[1::2]]
 def test(P,Q):
  C=maketable([H[2*i+b] for i in J+P for b in range(2)])[0]
  assert len(C)==2*(len(J)+len(P))
  count=0
  for group in itertools.combinations(Q,3):
   A=C.copy()
   assert all(put(A,H[2*i+b])[0]for i in group for b in range(2))
   count+=1
  assert len(Q)>=3
  return count
 checks=sum(test(blocks[i],blocks[i^1]) for i in (0,1))
 return dict(bank=k,minimum=len(G),dimC=len(B),r=r,atoms=sum(map(len,atoms.values())),directions=len(atoms),new=len(atoms)-len(G),dim3=J,possible_omissions=R,loss=loss,g=g,blocks=blocks,independence_tests=checks)
if __name__=='__main__':
 w,T=data('cbopt')
 result=[]
 for k,st in enumerate(T):
  if len(st[0]['ordinary'])==1:continue
  p=proof(k,st);print(k,len(p['possible_omissions']),p['g'],p['independence_tests'],flush=True)
  result.append(p)
 Path('cross/proof.json').write_text(json.dumps(result,indent=1))
