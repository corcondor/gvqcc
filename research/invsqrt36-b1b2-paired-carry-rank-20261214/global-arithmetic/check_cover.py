from pathlib import Path
from fractions import Fraction
import json
D=Path(__file__).resolve().parent
z=json.loads((D/'cut_cover_certificate.json').read_text())
a=json.loads((D/'joint_switch_input.json').read_text())
n=len(z['keys'])
assert a['keys']==z['keys']
def span(B):
    S=[0]
    for x in B:S += [y^x for y in S]
    return set(S)
def rank(xs):
    b={}
    for x in xs:
        while x:
            j=x.bit_length()-1
            if j not in b:b[j]=x;break
            x^=b[j]
    return len(b)
def perm(p,x):return sum(((x>>j)&1)<<i for i,j in enumerate(p))
S=[span(s) for s in a['support']];P=a['permutations']
R={tuple(p):d for p,d in zip(z['pairs'],z['rank_distances'])}
assert all(rank(perm(P[i],x)^perm(P[j],x) for x in S[i]&S[j])==d for (i,j),d in R.items())
def split(m,i,j):return ((m>>i)^(m>>j))&1
w=z['integer_witness'];y=[(i,j,Fraction(v)) for i,j,v in z['lp_dual']]
assert sum(c for m,c in w)==13
assert all(sum(c*split(m,i,j) for m,c in w)>=d for (i,j),d in R.items())
assert all(v>=0 for _,_,v in y)
assert all(sum(v*split(m,i,j) for i,j,v in y)<=1 for m in range(1,1<<n))
assert sum(v*R[i,j] for i,j,v in y)==13
print('exact pair-cut cover optimum = 13; physical factorization not certified')
