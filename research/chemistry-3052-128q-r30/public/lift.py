"""Finite checks for JOINT_LIFT.md. Standard Python 3.10+, no table data."""
from itertools import product

def rank(v):
    pivots = {}
    for x in v:
        while x:
            j = x.bit_length()
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)

def count():
    # Two groups of two rows. One kernel direction on the complete rows.
    groups = [3, 12]
    K = [i * 3 ^ j * 12 ^ k * 16 for i,j,k in product(range(2),repeat=3)]
    n = hits = 0
    for a,b,c in product(range(16),repeat=3):
        d = c ^ (a & b)
        A = 0
        ok = True
        for g in groups:
            t = [g, a & g, b & g]
            r = rank(t)
            ok &= rank(t + [d & g]) == r
            A += r
        direct = sum(((((a^x)&(b^y))^(c^z)) & 15) == 0 for x,y,z in product(K,repeat=3))
        assert direct == (1 << (9-A) if ok else 0)
        n += 1
        hits += bool(direct)
    print('K', n, hits)
    # Same short rows, different complete row extension. In both trials
    # there are 2 short solutions for 4 further equations.
    for target in [0, 1 << 3]:
        a,b = 1 | 4, 1 | 8
        c = 1 | target
        vals = [((a^x)&(b^y))^(c^z) for x,y,z in product([0,63],repeat=3)]
        print('full', sum(z&3 == 0 for z in vals), sum(z==0 for z in vals))

def joint():
    # Each row offers a subset of the four joint values, encoded as bits.
    n = hits = marginal = 0
    for sets in product(range(1,16),repeat=3):
        shared = sets[0]&sets[1]&sets[2]
        direct = any(all((s>>q)&1 for s in sets) for q in range(4))
        assert bool(shared)==direct
        marg = all(any(all(s&mask for s in sets) for mask in pair)
                   for pair in [(3,12),(5,10)])
        n += 1
        hits += direct
        marginal += marg
    print('L', n, marginal, hits, marginal-hits)

def span(L):
    return {a&b for a,b in product(L,repeat=2)}
def close(v):
    S={0}
    for x in v:
        S |= {y^x for y in S}
    return S
def first():
    # Independent direct checks of the first-step obstruction in F2^6.
    F=close([63, 7, 21])
    Q=close(span(F))
    R=close(F|{3,8})
    D=close([16,32])
    V=D & close(Q|R)
    count=0
    for x,y in product(D,repeat=2):
        T=close(F|{3^x,8^y})
        for a,b in [(1,0),(0,1),(1,1)]:
            w=(3*a)^(8*b)
            z=(x*a)^(y*b)
            if w^z in Q:
                assert w^z in T and z in V
                if z==0:
                    assert w in R&Q
                count+=1
    print('M', len(F),len(Q),len(V),count)
if __name__ == '__main__':
    count()
    joint()
    first()
