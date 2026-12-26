"""Prefer triangular phase corrections that do not depend on p1.
Slot 17 denotes the virtual p1, while -1 is its linear factor.
Each stuck step consumes a digit of seed as an XOR mask on available rows.
"""
from inner import *
from greedy import greedy
def schedule(F,P2,T,seed=0):
  U=F+[P2]+T
  R,rec,marks=greedy(U,19,18,first_mask=3)
  assert marks==[22]
  vals=[apply(U,r&~(1<<17) if j!=17 else r) for j,r in enumerate(R) if j!=18]
  # Include forced triangular seed (same physical basis for rows 18..21).
  a=list(vals[:22]); recipes=[]; cubic=[]
  for i in range(19,23):
    use=[]
    for u,v in rec[i-19]:
        w=tuple(j-(j>18)for j in (u,v))
        if 18 in (u,v):
            assert i==22
            cubic.append(w[int(u==18)])
        else: use.append(w)
    if R[i]>>17&1:use.append((8,-1))
    recipes.append(use)
  assert all(17 not in ij for use in recipes[:3] for ij in use)
  assert len(vals)==rank(vals)
  q=0; B=bs(vals);sp=bs([1<<i for i in range(22)])
  E=[];marks=[21]
  def attempt(i,j,B,E,sp):
    z,m=add(B,a[i]&a[j],1<<(len(vals)+len(E)))
    if z:E.append((i,j));return
    m^=1<<(len(vals)+len(E))
    x=m&((1<<len(vals))-1)
    if not add(sp,x)[0]:return
    return x,[(i,j)]+[E[y]for y in ids(m>>len(vals))]
  def put(x,use):
    if x>>17&1:
        x^=1<<17;use=use+[(8,-1)]
    assert (17 in {i for ij in use for i in ij})==(len(a) in marks)
    a.append(apply(vals,x));recipes.append(use)
  while len(a)<len(vals):
    if q<len(a):
        i=q;q+=1
        if i==17:continue
        for j in range(i):
            if j==17:continue
            w=attempt(i,j,B,E,sp)
            if w:put(*w)
    else:
        alt=B.copy();pairs=E[:];s=sp.copy();choices=[]
        for j in range(1,len(a)):
            if j==17:continue
            w=attempt(17,j,alt,pairs,s)
            if w:choices.append(w)
        assert choices
        mask=seed%((1<<len(choices))-1)+1;seed//= (1<<len(choices))-1
        x=XX(choices[i][0]for i in ids(mask))
        use=[p for i in ids(mask)for p in choices[i][1]]
        marks.append(len(a))
        assert add(sp,x)[0]
        put(x,use)
  assert rank(a)==len(a)==len(vals)
  return a,recipes,marks,cubic
