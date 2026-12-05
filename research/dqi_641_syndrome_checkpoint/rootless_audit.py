"""Independent certificate checker. Optional arguments: #644 exported chart JSON and S map."""
import json,sys
from pathlib import Path
G=json.loads(Path(__file__).with_name("receipt.json").read_text())["filter"]["coefficients"]
assert len(G)==31 and G[-1]==1 and G[0]
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return z
def ev(f,x):
    y=0
    for a in f[::-1]:y=mul(y,x)^a
    return y
def rem(f):
    f=f[:]
    for j in range(len(f)-1,29,-1):
        a=f[j]
        if a:
            for k,b in enumerate(G):f[j-30+k]^=mul(a,b)
    return f[:30]+[0]*max(0,30-len(f))
def square(f):
    p=[0]*(2*len(f)-1)
    for j,a in enumerate(f):p[2*j]=mul(a,a)
    return rem(p)
assert all(ev(G,x) for x in range(4096))
x=[0,1]+[0]*28;y=x[:]
for _ in range(24):y=square(y)
assert y==x
print("G: no roots, 15 distinct irreducible quadratics")
if len(sys.argv)==3:
    z=json.loads(Path(sys.argv[1]).read_text())
    R=[int(v,16) for v in z["exit_rows"]];P=z["exit_pivots"]
    S=list(map(int,Path(sys.argv[2]).read_text().split()))
    assert len(P)==360 and len(S)==840 and len(set(S))==840
    assert set(P)<=set(S) and all(R[q]==1<<j for j,q in enumerate(P))
    assert all(not R[q] for q in set(range(900))-set(S))
    for j in range(360):
        w=[sum(((R[S[12*i+b]]>>j)&1)<<b for b in range(12)) for i in range(70)]
        for i in range(40):
            v=0
            for k,a in enumerate(G):v^=mul(a,w[i+k])
            assert v==0
    print("14400 exact physical filter checks; rank 360 by pivot identity and filter rank 480 by monicity")
else:
    print("Physical chart not supplied; only polynomial verified")
