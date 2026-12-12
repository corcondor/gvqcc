"""Joint width, output and HMR synthesis. InvSqrt original builder Syed Asad Ali.
Run in this directory. pair2, pair3 are fixed inputs from the older product scan.
We do not claim completeness outside the explicit transition family.
"""
from gf import *
from functools import lru_cache
from collections import Counter, defaultdict
from itertools import combinations
from build import load
import json

M=0xcff0fcf0ff0f0ffffff0ffffff0f0f00
V,A,F,T=data(M)
m,r,y,p,s,a,c,d=V
W=V+[A]
u=span(W[1:])

def dot(x,y):
    return (x&y).bit_count()&1

def hyper(w,e):
    """Basis for the retained kernel, with the lowest pivot removed."""
    k=(e&-e).bit_length()-1
    return [v^(w[k] if e>>j&1 else 0) for j,v in enumerate(w) if k!=j]

def generate():
    seen=set()
    for j in ['pair2','pair3']:
        for line in Path(j).read_text().splitlines():
            aa,b,h,i,*_=map(int,line.split())
            key=(aa,b,h,i,j)
            if key in seen:continue
            seen.add(key)
            P=u[aa]&u[b]
            B=u[h]^(P if j=='pair3' else 0)
            Q=B&u[i]
            yield key,P,Q,h+(256 if j=='pair3' else 0),i

def observed():
    _,rows=load()
    st=State()
    st.apply(rows[:15750])
    # Before q9 is erased, p is q20 XOR q8. The last bit is G.
    assert wire(st,9)==wire(st,23)&wire(st,8)
    cells=[ALL]
    for i in [2,11,20,8,24,7,14,19,9]:
        w=wire(st,i)^(wire(st,8) if i==20 else 0)
        cells=[x&~w for x in cells]+[x&w for x in cells]
    keys=[k for k,z in enumerate(cells) if z]
    assert sum(1<<j for j in set(k%128 for k in keys))==M and len(keys)==130
    def lift(v):
        return sum(1<<j for j in keys if v>>(j%128)&1)
    Z=list(map(lift,V))
    L=[sum(1<<j for j in keys if j>>z&1) for z in [7,8]]
    return Z,L,lift

def contract(basis):
    b={}
    for x in basis:
        for i in sorted(b,reverse=True):x=min(x,x^b[i])
        if x:b[x.bit_length()]=x
    piv=sorted(b,reverse=True)
    def norm(x):
        for i in piv:x=min(x,x^b[i])
        return x
    return norm

def triple(Y,U,extra):
    """Try every binary 2-plane. For each pair, the third factor is a linear solve."""
    red=contract(quad(Y)+extra)
    v=red(U)
    assert v
    sp=span(Y[1:])
    for i in range(1,len(sp)):
        table=[span([red(x&y&sp[i]) for x in Y[1:]]) for y in Y[1:]]
        for j in range(i+1,len(sp)):
            if j>(i^j):continue
            g=solve(mat([t[j] for t in table]),v)
            if g is not None:
                assert not red(U^(sp[i]&sp[j]&sp[g]))
                return (i,j,g)
    return None

def arithmetic():
    """Four mutable coordinates, two successive hyperplane choices.
    End on three helpers plus F. Require a normal annihilating both control pairs.
    """
    stats=Counter()
    ends={}
    for key,P,Q,B,H in generate():
        stats['product_templates']+=1
        S=W+[P]
        for e in range(32,512,32):
            if dot(e,B) or dot(e,H):continue
            for offset in [0,1]:
                kept=hyper(S,e*2)
                old=S[(e&-e).bit_length()]
                U=kept+[Q^(old if offset else 0)]
                if not offset and solve(mat(quad(list(map(lift,kept))+L)+[T1,C,D]),lift(old)) is None:continue
                stats['first_transitions']+=1
                if solve(mat(quad(U)),F) is None:continue
                stats['quadratic_output']+=1
                forms=list(decompose(U[1:],F))
                if not forms:continue
                stats['polar_rank_at_most_4']+=1
                for bits in range(32,512,32):
                    good=[f for f in forms if not any(dot(x,bits) or dot(y,bits) for x,y in f[0])]
                    if not good:continue
                    stats['common_target_normal']+=1
                    old2=U[(bits&-bits).bit_length()]
                    end=hyper(U,bits*2)
                    E=X+list(map(lift,end[6:]))
                    valid=[f for f in good if dot(f[1],bits) or solve(mat(quad(E)+[T1,C,D]),lift(old2)) is not None]
                    if not valid:continue
                    stats['output_transitions']+=1
                    ends[tuple(E)]=(key,e,offset,bits,valid[0])
    stats['distinct_ordered_ends']=len(ends)
    return ends,stats

def discharge(ends,counts):
    """Relaxed phase screen. Grant R0 and linear access to the three old sign obligations.
    Charge one additional cubic at most. Independently verify the physical candidate later.
    """
    @lru_cache(None)
    def children(E):
        for_res=[]
        for bits in range(1,1<<(len(E)-n)):
            w=tuple(hyper(E,bits<<n))
            z=E[n+(bits&-bits).bit_length()-1]
            Y=list(w)+[R0,F1]
            free=solve(mat(quad(Y)+[T1,C,D]),z) is not None
            for_res.append((bits,w,z,free))
        return for_res
    @lru_cache(None)
    def clean(E):
        if len(E)==n:return ()
        for k,w,z,free in children(E):
            if free and (rest:=clean(w)) is not None:return (k,)+rest
    tasks=defaultdict(list)
    def traverse(root,E,path):
        if len(E)==n:return
        for k,w,z,free in children(E):
            if free:traverse(root,w,path+(k,))
            elif (last:=clean(w)) is not None:
                tasks[(w,z)].append((ends[root],path+(k,)+last))
    counts['ends_with_free_path']=sum(clean(E) is not None for E in ends)
    for E in ends:traverse(E,E,())
    counts['distinct_one_debt_tasks']=len(tasks)
    found=[]
    for (w,z),paths in tasks.items():
        Y=list(w)+[R0,F1]
        red=contract(quad(Y)+[C,D,T1])
        col=[red(a&b&c) for a,b,c in combinations(Y[1:],3)]
        if solve(mat(col),red(z)) is None:continue
        counts['passes_cubic_span']+=1
        factors=triple(Y,z,[C,D,T1])
        if not factors:continue
        counts['single_ccz_tasks']+=1
        found.append(dict(factors=factors,paths=paths))
    return found

if __name__=='__main__':
    Z,L,lift=observed()
    X=Z[:6]+L
    n=len(X)
    R0=(L[1]^Z[0])&(Z[3]^Z[4]^Z[5])
    T1,F1,C,D=map(lift,[T,F,c,d])
    ends,stats=arithmetic()
    found=discharge(ends,stats)
    assert any(entry['factors']==(36,128,260) and
               any(h[:4]==((96,168,66,232,'pair3'),352,0,448) and path==(4,2,1)
                   for h,path in entry['paths']) for entry in found)
    print(json.dumps(dict(support7=M.bit_count(),support9=Z[0].bit_count(),counts=stats,solutions=found),indent=2))
