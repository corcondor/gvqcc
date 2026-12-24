"""Enumerate the possible short-fiber derivatives of the two gate controls.

The test is necessary on fixed short fibers. It never certifies a full product.
The singleton rows contribute no derivative and are relaxed during this test.
"""
from pathlib import Path
import sys,json
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'solver'))
from inner import add,red,bs,rank,apply,ids,null
HERE=Path(__file__).resolve().parent
def independent(items):
    B={}
    return [v for v in items if add(B,v)[0]]
def planes(j):
    # Canonical bases of 2-dimensional subspaces, in addition to ranks 0,1.
    yield 0,0
    for y in range(1,1<<j):
        yield 0,y
        for x in range(1,1<<(y.bit_length()-1)):
            if not (y>>(x.bit_length()-1))&1:
                yield x,y

def audit(d,full_scan):
    F=d['dimH']-4
    ff=(1<<F)-1
    groups={}
    for i,r in enumerate(d['rows'][F:],F):
        if len(r)>1:
            groups.setdefault(r['0']&~112,[]).append(i)
    gs=[sum(1<<j for j in h)for h in groups.values()]
    def diff(v):
        return sum(g&(v^-bool(v&g&-g)) for g in gs)
    early=d['ord_full'][:d['min_m0']]
    U=d['U81_199']+[d['p2_199'],d['p3_199']]
    T=independent(U+[d[t][i] for i in early for t in ['hu_199','hv_199']])
    def K(A):return rank(A)-rank(map(diff,A))
    tt=bs(T)
    path=[K(U)]
    prefix=d.get('stage3',d['prefix_stage3'])
    for a,b in prefix:
        assert not red(bs(U),a)[0] and not red(bs(U),b)[0]
        assert not red(tt,a&b)[0] and red(bs(U),a&b)[0]
        U.append(a&b)
        path.append(K(U))
    J=independent(map(diff,U))
    R=independent(J+list(map(diff,T)))
    assert len(J)+path[-1]==len(U)
    assert len(R)+K(T)==len(T)
    result=dict(bank=d['bank'],F=F,short=d['nr']-F,groups=len(gs),
        T=len(T),T_full=rank(v&ff for v in T),U=len(U),K_path=path,
        K_limit=K(T),difference_U=len(J),difference_T=len(R),
        selected_full_rows=sorted({(r['0']//128)*16+r['0']%16 for r in d['rows'][F:] if r['0']<1024}),
        first_mixed=early,n_tail=d['n_tail_keep'])
    if not full_scan:return result
    assert K(U)==K(T)
    assert len(J)<12
    enum=0
    viable=Counter()
    A=[apply(J,t) for t in range(1<<len(J))]
    base=bs(R)
    def outside(s):
        return s% (1<<len(R)) >= 1<<len(J)
    for i,j in planes(len(J)):
        x,y=A[i],A[j]
        enum+=1
        B=base.copy()
        has_change=False
        for g in gs:
            for v in (x&g,y&g):
                if not v:continue
                r,m=add(B,v)
                if not r and outside(m):has_change=True
        r,m=red(B,x&y)
        if r or not (has_change or outside(m)):continue
        s=sum(bool(x&g)+bool(y&g and (x&g)!=(y&g)) for g in gs)
        viable[s]+=1
    k=1<<len(J)
    assert enum==1+(k-1)+(k-1)*(k-2)//6
    result.update(planes=enum,passing_planes=sum(viable.values()),
                  variation_rank_sum_histogram=dict(sorted(viable.items())))
    if viable:
        result['min_variation_rank_sum']=min(viable)
        result['dimension_balance_at_minimum']=3*K(U)-F-len(gs)-min(viable)
    return result
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    root=HERE.parents[1]/'chemistry-h130-128q-3064-20261224'/'certs'
    if len(sys.argv)>1:root=Path(sys.argv[1])
    def read(p):return json.loads(p.read_text())
    banks=[1,5,7,11]
    res={'PR704':[audit(read(root/f'angle_k_{i}_h130_replay.json'),False)for i in banks],
         'H129':[audit(read(HERE.parent/'plans'/f'plan{i}.json'),True)for i in banks]}
    print(json.dumps(res,indent=2))
