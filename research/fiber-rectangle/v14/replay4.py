"""Independent replay of dual4.txt via real 8-by-8 matrices. Python 3.10+.

Derive translation permutations by comparing the projectors themselves,
then transform each witness rather than assuming covariance of the bounds.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path


def times_i(v):
    return tuple((-1 if k%2==0 else 1)*v[k^1] for k in range(8))


def group(v):
    for _ in range(4):
        for _ in range(4):
            yield v
            z=times_i(v)
            v=v[:2]+z[2:4]+tuple(-k for k in v[4:6]+z[6:])
        v=v[-2:]+v[:-2]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def matrix(cols):
    terms=cols+[times_i(v) for v in cols]
    return tuple(tuple(sum(v[i]*v[j] for v in terms) for j in range(8)) for i in range(8))


def main():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    x=449,-186,186,727,77,186,186,-355
    D=dot(x,x)
    rays=tuple(group(x))
    projectors=tuple(matrix([v]) for v in rays)
    assert len(set(projectors))==16
    assert matrix(list(rays))==tuple(tuple(4*D*int(i==j) for i in range(8)) for j in range(8))
    moves=[[projectors.index(matrix([v])) for v in group(u)] for u in rays]
    assert all(sorted(row)==list(range(16)) for row in moves)
    seen=set(); counts=Counter(); least=1; tests=0
    for line in Path(__file__).with_name('dual4.txt').read_text().splitlines():
        key,*data=line.split()
        ids=[int(c,16) for c in key]; nums=list(map(int,data))
        assert len(nums) in {8,16,24,32}
        cols=[tuple(nums[i:i+8]) for i in range(0,len(nums),8)]
        transforms=list(zip(*map(group,cols)))
        cover=set()
        for p in range(16):
            A=matrix(list(transforms[p]))
            norm=sum(A[i][i] for i in range(8))//2
            assert norm>0
            S=tuple(sorted(moves[j][p] for j in ids))
            cover.add(S)
            for l in S:
                v=rays[l]; num=dot(v,[dot(row,v) for row in A]); tests+=1
                assert 109*num>41*D*norm
                least=min(least,Fraction(num,D*norm))
        assert not (cover & seen)
        seen.update(cover); counts[len(cover)]+=1
    assert seen==set(combinations(range(16),6))
    assert counts=={16:490,8:21} and tests==49056
    print('Orbits by size:',sorted(counts.items()))
    print('Distinct supports:',len(seen),'checks including stabilizers:',tests)
    print('Least ratio:',least)


if __name__=='__main__':
    main()
