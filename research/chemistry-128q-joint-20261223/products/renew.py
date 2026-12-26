"""Regenerate all products after the first split-specific equations.
Use archived controls only as equality checks after the split prefix.
"""
from factor import factor
from inner import bs,red

def extend(D, seed_basis, first, k):
    # The split-specific jump is saved, 6, 7 or 8 pairs per bank.
    count={0:6,1:8,5:8,7:7,11:8}[k]
    cols=[D[key][i] for i in first for key in ('hu_199','hv_199')]
    target=[v for v,_ in bs(seed_basis+cols+([D['partial']] if k else [])).values()]
    assert len(target)==(92 if k else 90)
    U=seed_basis.copy()
    for j,(x,y) in enumerate(D['stage3']):
        if j>=count:
            x2,y2=factor(U,target,U,246810+1000*k+len(U))
            assert (x,y)==(x2,y2)
        assert all(not red(bs(U),v)[0] for v in (x,y))
        assert red(bs(U),x&y)[0] and not red(bs(target),x&y)[0]
        U.append(x&y)
    assert len(U)==len(target)

def next_pair(k,i,j,U,T,A):
    key=600000+1000*k+len(A) if k else 610000+i*10+j
    return factor(U,T,A,key)
