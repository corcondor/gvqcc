from csidh_rect import *
SIGN = -1
def a(A,l,c=False): return act(A,l,c,SIGN)

# determinism of the action (kernel generator is random each call)
for A in verts:
    for l in (3,5):
        for c in (False,True):
            vals={a(A,l,c) for _ in range(5)}
            assert len(vals)==1, (A,l,c,vals)
print("action well-defined (5 random kernel generators agree everywhere)")

# l and lbar are inverse
inv_ok = all(a(a(A,l),l,True)==A and a(a(A,l,True),l)==A for A in verts for l in (3,5))
print("l_l and l_lbar inverse at every vertex:", inv_ok)

def orbit(A,l,c=False):
    o=[A]; B=a(A,l,c)
    while B!=A: o.append(B); B=a(B,l,c)
    return o
from collections import Counter
for l in (3,5):
    lens=Counter(len(orbit(A,l)) for A in verts)
    print(f"l_{l}: orbit lengths {dict(lens)}")

# order of the action = orbit length: applying that many times returns
for l in (3,5):
    for A in verts:
        n=len(orbit(A,l)); B=A
        for _ in range(n): B=a(B,l)
        assert B==A

closed=[]; open_=[]
for A in verts:
    x=a(a(A,3),5); y=a(a(A,5),3)
    (closed if x==y else open_).append((A,x,y))
print(f"vertices {len(verts)}; rectangle closes {len(closed)}; fails {len(open_)}")
for A,x,y in open_: print("  FAIL A=",A,"j=",jinv(A),x,y)

# is the class group action here cyclic / are l3 and l5 independent?
o3=orbit(verts[0],3); o5=orbit(verts[0],5)
print("example vertex",verts[0],"l3 orbit",o3)
print("example vertex",verts[0],"l5 orbit",o5)
# express l5 as a power of l3 if l3 generates
if len(o3)==len(verts):
    k=o3.index(a(verts[0],5)); print(f"l_5 = l_3^{k} on the whole set:",
        all(a(A,5)==__import__('functools').reduce(lambda B,_: a(B,3), range(k), A) for A in verts))
# reachable set from one vertex under <l3,l5>
seen={verts[0]}; st=[verts[0]]
while st:
    B=st.pop()
    for C in (a(B,3),a(B,3,True),a(B,5),a(B,5,True)):
        if C not in seen: seen.add(C); st.append(C)
print("vertices reachable from one vertex under l3,l5:",len(seen),"of",len(verts))
print("j of the two A with j=0:",[ (A,jinv(A)) for A in verts if jinv(A) in (0,1728)])
