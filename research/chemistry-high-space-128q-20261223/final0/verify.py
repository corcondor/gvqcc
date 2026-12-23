"""Verify terminal dimensions and the active stream without running the search."""
from select_tail import *
import hashlib

L,W,P,x,y,z = json.loads((src/'cut.json').read_text())
tail=fixed+[v for i in D['ord_full'][56:] for v in pairs[i]]
M=fixed+controls(range(94))
assert rank(M)==141 and rank(M+[P])==142
assert rank(tail)==rank(tail+L)==93
assert rank(tail+[P])==94
G=fixed+controls(range(33,94))
assert len(close(G))==85
assert len(close(tail))==39
Y,_,n,needs,_=decompose(L,P,x,y,z)
assert n==90 and needs==[39,63]
F=[apply(L,m)for m in Y[:n]]
B=bs(F)
R=[v for v in L if add(B,v)[0]]
Q=bs(products(F))
assert len(Q)==560 and rank(products(F)+R)==563
print('mixed',rank(M),'with P',rank(M+[P]),'tail',rank(tail),'high correction basis',n)
hits=json.loads((src/'solS.json').read_text())
BF=bs(F)
for m in range(1,8):
    a,b=hits[str(m)]
    assert not red(BF,a)[0] and not red(BF,b)[0]
    assert not red(Q,apply(R,m)^(a&b&x))[0]
print('all seven conditional corrections verified')
if len(sys.argv)>1:
    test=json.loads((src/'test.json').read_text())
    assert hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()==test['sha256']
    print('matched verified KMB')
# The first two terminal measurement outcomes can be corrected by the
# remaining seven genuine output multiplications with no extra paid gate.
G=F+[R[2]]
BG=bs(G)
QG=bs(products(G))
initial=len(QG)
used=[]
for i in D['ord_full'][56:]:
    a,b=pairs[i]
    if red(BG,a)[0] or red(BG,b)[0]:continue
    used.append(i)
    for v in G:add(QG,v&a&b)
assert used==[19,37,46,27,12,20,49]
assert all(not red(QG,v)[0]for v in R[:2])
print('retained',len(G),'products',used,'phase rank',initial,'extended',len(QG))
