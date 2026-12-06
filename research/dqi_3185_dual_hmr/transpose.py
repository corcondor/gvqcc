"""Local transpose of a physical output frame. No exact zero-predicate claim."""
from functools import reduce
def transport(output, coins, guard, reverse=False):
    """output: (source_index, target_index, seed_bit_or_minus_one) in quantum order.
    reverse=False: m_y=A^-T m_x, for coupled replay.
    reverse=True: m_x=A^T m_y, for physical classical output."""
    x=list(coins)
    for a,b,c in (reversed(output) if reverse else output):
        if c<0 or guard(c):
            x[a]^=x[b]
    return x

def verify(output,guard,n=24):
    F=[1<<i for i in range(n)]
    for a,b,c in output:
        if c<0 or guard(c):F[b]^=F[a]
    J=transport(output,[1<<i for i in range(n)],guard)
    K=transport(output,[1<<i for i in range(n)],guard,True)
    for i in range(n):
        assert K[i]==sum(((x>>i)&1)<<j for j,x in enumerate(F))
        assert reduce(int.__xor__,(J[j] for j in range(n) if K[i]>>j&1),0)==1<<i
    return 2*n
