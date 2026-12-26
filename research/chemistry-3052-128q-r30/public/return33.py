"""R33. Integer bitsets over GF(2); only four-dimensional incidence data are public.
run() recomputes the bound conditional on isolation. certify() checks isolation
on user-supplied private truth tables and needs no search log or selected ordering.
"""
from collections import Counter

DATA = {
 1: [(0,0,1),(0,0,2),(0,0,4),(0,0,8),(12,10,5),(13,5,7),(3,15,0),(10,13,2),
     (13,14,1),(10,7,9),(12,11,8),(14,4,12),(8,3,12),(10,12,3),(3,8,15),
     (4,14,10),(14,7,14),(2,4,7),(7,3,1),(15,5,11),(15,3,13)],
 5: [(0,0,1),(0,0,2),(0,0,4),(0,0,8),(4,11,5),(6,14,8),(13,13,3),(5,3,12),
     (10,10,3),(4,2,11),(7,14,12),(8,8,7),(6,3,8),(1,11,8),(1,11,9),
     (13,5,4),(12,2,7),(11,7,4),(4,12,4),(2,10,4),(12,2,13),(5,8,15)]
}

def rank(xs):
    p = {}
    for v in xs:
        while v:
            j = v.bit_length()
            if j not in p:
                p[j] = v
                break
            v ^= p[j]
    return len(p)

def space(xs):
    z = [0]
    for x in xs:
        z += [w ^ x for w in z]
    return z

def subspaces(e):
    row = {frozenset([0])}
    for k in range(e+1):
        yield k, row
        row = {s.union(x ^ y for y in s) for s in row for x in range(1,1<<e) if x not in s}

def certify(bank, one, T, E, pairs):
    L = T + E
    blocks = DATA[bank]
    assert len(E)==4 and len(blocks)==len(pairs)
    assert rank(L)==len(L) and rank(T+[one])==len(T)
    assert all(x & ~one == 0 for x in L)
    ex = space(E)
    seen = set()
    for (a,b), (i,j,k) in zip(pairs,blocks):
        assert rank(T+[a^ex[i], b^ex[j], (a&b)^ex[k]])==len(T)
        assert all((a&b, a^(a&b), b^(a&b), one^a^b^(a&b)))
        for u,w in [(a,i),(b,j),(a^b,i^j)]:
            p = u ^ ex[w]
            assert p not in (0,one)
            cut = min(p,p^one)
            assert cut not in seen
            seen.add(cut)
            for m,v in enumerate(ex):
                h = p ^ v
                left = len(L)-rank(x & h for x in L)
                right = len(L)-rank(x & (one^h) for x in L)
                if m==w:
                    assert (left,right)==(2,2)
                else:
                    assert min(left,right)<=1
    return len(seen), len(seen)*len(ex)

def run(bank):
    A = DATA[bank]
    print('Bank',bank,'dimensions',dict(sorted(Counter(rank(g) for g in A).items())))
    for k, spaces in subspaces(4):
        count, witness = max((sum(set(t)<=s for t in A),sorted(s)) for s in spaces)
        print('dim',k,'spaces',len(spaces),'max reusable',count,'at',witness,
              'min new',len(A)-count)
    print('backwards ranks', [rank(sum(A[i:],())) for i in range(len(A))])

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    for bank in DATA: run(bank)
