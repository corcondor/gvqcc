"""Exact two-product serial branch over a finite Boolean domain.
Run in directory containing core.py and base. No floating point arithmetic.
"""
from core import basis, solve, span, lin, trim, quad, inds, B


def filter_masks(U,y,M=None):
    """Return (basis for w with w*y in D2(U), all valid (lambda,s) modulo r).
    U[0] is one, and all U columns are independent. M, when supplied, is
    basis(quad(U))[0] (only the pivot column of each pair is used).
    """
    if M is None: M=basis(quad(U))[0]
    # Incremental elimination against the shared quadratic pivot table.
    A={}; K=[]
    for i,x in enumerate(U):
        e=x&y
        a=1<<i
        while e:
            p=e.bit_length()
            if p in M: e ^= M[p][0]
            elif p in A:
                d,c=A[p];e^=d;a^=c
            else:
                A[p]=e,a
                break
        else: K.append(a)
    passed=[]
    for w in span(K):
        if w<=1:continue
        z=lin(U,w)
        s=solve(basis([z&x for x in U])[0],z&y)
        if s is not None: passed.append((w^1,s))
    return K,passed


def serial(U,y,M=None):
    """All t=ab for y=lambda*(ab+r)+s, modulo span(U,y).
    Keys are 768-bit remainders in the basis(U+[y]) convention. Values
    are masks (a,b,lambda,r,s) relative to U. Includes redundant t if
    representable. Constant lambda is a zero/one-product case handled
    separately. Worst-case exponential; no heuristic truncation.
    """
    K,passed=filter_masks(U,y,M)
    if not passed:return {}
    from core import rem
    n=len(U);full=(1<<n)-1;out={}
    D=basis(U+[y])[0]
    for ell,s in passed:
        lam=lin(U,ell); V=[x&lam for x in U]
        target=y^lin(U,s)
        assert lam&target==target
        # a+1 is equivalent to a by modifying r, and changes ab by b.
        for a in range(0,1<<n,2):
            x=lin(U,a)
            A,N=basis(V+[x&z for z in V])
            h=solve(A,target)
            if h is None:continue
            # Columns of r precede b. Dependencies involving b therefore
            # have distinct b pivots. The other dependencies change only r.
            for offset in span([u for u in N if u>>n]):
                u=h^offset;b=u>>n
                if b&1 or b<a:continue  # complement b, or exchange factors
                t=x&lin(U,b)
                r=u&full
                assert y==(lam&(t^lin(U,r)))^lin(U,s)
                out.setdefault(rem(D,t),(a,b,ell,r,s))
    return out


if __name__=='__main__':
    for n in (14,16,18):
        U=B[:n];y=B[n+1]
        K,P=filter_masks(U,y)
        print('target',n+1,'prefix',n,'kernel',[inds(k) for k in K],
              'nonconstant masks',len(P),'serial classes',len(serial(U,y)))
        assert K==[1] and not P
    # Positive tests on all 16 words and on a strict subset. Compare with
    # enumerating every t and every nonconstant lambda independently.
    from core import rem
    for support in (65535,0x7fdf,0xfffe):
        U=[q&support for q in (65535,43690,52428,61680,65280)]
        y=U[1]&U[2]&U[3]^U[4]  # 3-way product plus an affine term
        got=serial(U,y)
        D=basis(U+[y])[0]
        products={x&z for x in span(U) for z in span(U)}
        want=set()
        for ell in span(U)[2:]:
            F=basis(U+[x&ell for x in U])[0]
            for t in products:
                if solve(F,y^(t&ell)) is not None:want.add(rem(D,t))
        assert set(got)==want and want
        print('brute force positive check',support.bit_count(),'words',len(got),'classes OK')
