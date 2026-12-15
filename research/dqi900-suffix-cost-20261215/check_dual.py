"""Six-variable truth tables. The input order is fixed throughout a cut.
Check the causal split of the CCZ phase table, with a lower bound in the
fixed schedule model. Requires check_last, check_bridge and their imports.
"""
from check_bridge import columns
from check_last import ONES, basis, products, rank, linear, reduce_mod
from check_suffix import solve

# Low bit first. Each integer is the phase function on all 64 assignments.
P = [
    0, 0x4400252040020000, 0x4900a14000400010, 0x090080b24400a070,
    0x3400200010420000, 0x08000480eb200622, 0x54002de2402a0c04,
    0x100008c200280c04,
]
L = [
    0xdd499318ac771fa0, 0x2cf4c57b1165b790, 0x0438a2fa7f3265ec,
    0x46757f3056838f26, 0x019f1b358b26f3c6, 0xca0834fd913f8676,
    0x02fc5acb22c12f56, 0x7b04e59f275debdb, 0x5555aaaa5555aaaa,
    0xd956ddcc976c7df6, 0xe8fff6eee8fff6ee, 0x5113c78a7691b5a2,
]
A = (4,50,283)
B = (4,280,592)
C = (14,273,562)
D = (3,56,260)
factors = [None,None,A,A,B,C,D,D]


def test():
    assert __debug__
    # Initial classical parities are arbitrary and XOR into the selector.
    for n in range(1024):
        m = linear(columns,n)
        for before,after in [(608,6), (656,64), (912,192)]:
            assert ((m&before).bit_count() ^ (n&after).bit_count()) % 2 == 0
    q6,q7,q8 = [products([ONES]+L[:k]) for k in (12,11,10)]
    assert [rank(q) for q in (q6,q7,q8)] == [64,57,47]
    early = solve(basis(q6),P[1])
    assert early is not None and linear(q6,early)==P[1]
    print("Early quadratic",hex(early))

    # With the low selector bit already known, any *one* correction chosen
    # before the seventh HMR can match at most one of four distinct cosets.
    for low in (0,1):
        assert len({reduce_mod(P[i],basis(q7)) for i in range(low,8,2)}) == 4

    for h,t in enumerate(factors):
        cubic = 0
        if t is not None:
            assert rank(list(t))==3 and max(t)<1024
            a,b,c = (linear(L[:10],v) for v in t)
            cubic = a & b & c
        target = P[h] ^ P[h&1] ^ cubic
        late = solve(basis(q8),target)
        assert late is not None
        assert linear(q8,late)^cubic^P[h&1] == P[h]
        print("Selector",h,"triple",t,"late quadratic",hex(late))
    base = [0,1,2,2,2,2,3,2]
    assert len(set(factors)-{None})==4
    new = [int(x is not None) for x in factors]
    assert sum(new)==6 and sum(base)==14 and all(a<=b for a,b in zip(new,base))
    print("CCZ means under uniform selectors",sum(base)/8,sum(new)/8)


if __name__=='__main__':
    test()
