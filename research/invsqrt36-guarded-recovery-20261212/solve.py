"""Guard-dependent erasure and nonlinear reconstruction.
Original InvSqrt builder Syed Asad Ali. See NOTICE.
Run from this folder. Fast screen, then certify.py verifies the emitted circuit.
"""
from packed import *
from fractions import Fraction
from functools import reduce
from operator import and_
from build import r,window,emit
from cut7 import terms
from cost import cost
from itertools import product
rare=[72906,270495,270499,287331,291624,1049070,1049086,1065461,1065477,1081980,1081996,1098625,1098642,1115398,1115415,1132298,1132315,1149324,1149325,1149342,1166478,1166496,1183759,1183777]
def remove(q,k):
    p=q.copy()
    p[k]=0
    return p
def screen(rows):
    xs=np.unique(np.r_[sample(5600,261),rare,72905,72907])
    m=(1<<len(xs))-1
    result=[]
    for bit in (0,1):
        coins={b:m for o,w,b,c,y in rows if o&127==80} if bit else {}
        hits=[]
        def cb(j,w,q,g):
            if not g or rows[j][0]&127!=49:return
            k=w[-1]
            if not q[k]:return
            L=remove(q,k)
            B,T=phase_basis(L,m)
            a=solve(B,q[k])
            if a is not None:hits.append((j,k,a.bit_count()))
        execute(rows,inputs(xs),m,coins=coins,paid_hook=cb)
        result.append(dict(coin=bit,inputs=len(xs),potential_targets=hits))
    return result
def recovery(q,m):
    # quotient by affine terms. Find a product of two independent
    # linear forms producing the target up to affine terms.
    alive=[i for i,x in enumerate(q) if x and i!=7]
    L=[m]+[q[i]for i in alive]
    B=basis(L)
    assert solve(B,q[7]) is None
    nz=[]
    for k in (1,2):
        for S in combinations(alive,k):nz.append((S,reduce(int.__xor__,[q[i]for i in S])))
    res=[]
    for (s,u),(t,v) in combinations(nz,2):
        z=solve(B,q[7]^(u&v))
        if z is not None:
            aff=[k for i,k in enumerate(['one']+alive) if z>>i&1]
            res.append((s,t,aff))
    assert ((23,34),(34,35),['one',16,21,23,34,35]) in res
    return dict(test_pairs=len(nz)*(len(nz)-1)//2,affine_possible=False,solutions=res)
def solve_guard(rows):
    xs=np.unique(np.r_[sample(32000,162),rare])
    m=(1<<len(xs))-1
    out={}
    def cb(i,q,g):
        if i in [15416,15531,15570]:out[i]=q[:]
    execute(rows,inputs(xs),m,cut_hook=cb)
    q=out[15416]
    B,T=phase_basis(remove(q,7),m)
    z=solve(B,q[7]);assert z is not None
    eq=[w for j,w in enumerate(T)if z>>j&1]
    assert eq==terms
    # With q7 retired the b1180 sign would also need a free expression.
    p=out[15570]
    F=m^p[34]^p[18]^(p[16]&p[21])^((p[16]^p[21])&p[7])
    a=remove(out[15531],7)
    B2=basis([v for v,_ in B.values()]+[x&y for i,x in enumerate([m]+a) for y in ([m]+a)[:i+1]])
    assert solve(B2,F)==None
    # Solve a 2-stage policy. Enumeration includes paying to restore
    # the late q7 even if unneeded, and all first-stage guards on the
    # two prior coins. Only change the simple arithmetic branch.
    options=[]
    for mask in range(16):
        if any(mask>>i&1 and i in [1,2] for i in range(4)):continue
        # i = 2*b1180 + b326. b1359 is the equality of these two coins.
        # i=3 has b1180=1 and needs q7 even on the b1380=0 branch.
        for policy in range(256):
            if any(policy>>(2*i+j)&1 and not(mask>>i&1) for i in range(4) for j in range(2)):continue
            if any((mask>>i&1) and (j or i==3) and not(policy>>(2*i+j)&1)
                   for i in range(4) for j in range(2)):continue
            gain=Fraction(mask.bit_count(),4)-Fraction(policy.bit_count(),8)
            options.append((gain,-mask.bit_count(),mask,policy))
    gain,_,mask,policy=max(options)
    assert (gain,mask,policy)==(Fraction(1,8),1,2)
    return dict(inputs=len(xs),cut=15416,free_rank=len(B),solution=eq,late_cut=15531,
            reconstruction=recovery(out[15531],m),two_cut_rank=len(B2),
            rank_with_extra_sign=len(B2)+1,policies=len(options),best_saving=str(gain),
            best_guard_mask=mask,best_restore_mask=policy)
def row_costs(rows):
    # Evaluate each window on its actual classical prefix. Reuse the
    # row controls and COIN guards of the original circuit.
    from build import raw,kickmix,save
    import tempfile
    ans=[]
    for z in range(14):
        l,h=window(z)
        # Temporary KMB with isolated row. Only the phase signs depend on
        # external coins. Compare old expected paid with prefix in place.
        old=Fraction(cost(rows[:h])['paid'])-Fraction(cost(rows[:l])['paid'])
        with tempfile.TemporaryDirectory() as tmp:
            f=tmp+'/row.kmb'
            save(emit(z),f)
            new=Fraction(cost(read(Path(f).read_bytes())[2])['paid'])
        assert old==new==Fraction(41,4)
        ans.append(dict(lo=l,hi=h,paid=str(new),ops_old=h-l,ops_new=len(emit(z))))
    return ans
if __name__=='__main__':
    rows=read(Path('combined36.kmb').read_bytes())[2]
    print(json.dumps(dict(screen=screen(rows),selected=solve_guard(rows),carry=row_costs(rows)),indent=2))
