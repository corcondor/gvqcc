"""Actual norm chart certificate from pinned 3185 gate slice, not a full-circuit optimization."""
src=[33,70,204,355,356,468,550,571,587,635,751,796]
dst=[70,550,468,571,33,751,356,635,796,204,355,587]
masks=[2067,192,32,128,2081,1600,56,964,2056,1668,8,324]
gates=[(2,8),(11,0),(5,4),(5,0),(7,8),(7,9),(7,6),(4,1),(0,1),(9,10),(10,2),(6,8),(6,10),(8,9),(3,11),(3,4)]
def replay(s,g):
    for i,j in g:s[j]^=s[i]
    return s
assert [replay([1<<i for i in range(12)],gates)[src.index(w)] for w in dst]==masks
for x in range(4096):
    old=[(x>>i)&1 for i in range(12)]
    new=replay(old[:],gates)
    assert [new[src.index(w)] for w in dst]==[(x&m).bit_count()%2 for m in masks]
    assert replay(new,gates[::-1])==old
print("4096 actual chart inputs, coefficients and reverse PASS; 16 CX each way, no new wires or paid")
