"""Classical GF(4096) screen of ordered normalized modular transfer products.
Run python3 fma_screen.py. Standard library only. No gate or score claim.
"""
import random, json, math, collections
from functools import lru_cache, reduce
from operator import xor
LOG=[-1]*4096
EXP=[]
z=1
for i in range(4095):
    assert LOG[z]<0
    LOG[z]=i
    EXP.append(z)
    z<<=1
    if z&4096: z ^= 0x1053
assert z==1
EXP*=2
def mul(a,b):
    return EXP[LOG[a]+LOG[b]] if a and b else 0
def inv(x):
    if not x: raise ZeroDivisionError
    return EXP[4095-LOG[x]]
def fpow(x,p):
    return EXP[(LOG[x]*p)%4095] if x else int(p==0)
def dot(a,b):
    return reduce(xor,(mul(x,y) for x,y in zip(a,b)),0)
def trim(a):
    while a and a[-1]==0:a.pop()
    return a
def add(a,b):
    c=[0]*max(len(a),len(b))
    for i,x in enumerate(a):c[i]=x
    for i,x in enumerate(b):c[i]^=x
    return trim(c)
def times(a,b):
    if not a or not b:return []
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]^=mul(x,y)
    return trim(c)
def val(a,x):
    t=0
    for c in reversed(a):t=mul(t,x)^c
    return t
def poly(roots):
    return reduce(lambda p,u:times(p,[u,1]),roots,[1])
def coef(p,i):
    return p[i] if 0<=i<len(p) else 0
@lru_cache(None)
def lagrange(nodes):
    out=[]
    for j,x in enumerate(nodes):
        q=poly(nodes[:j]+nodes[j+1:])
        out.append(times(q,[inv(val(q,x))]))
    return out
def interp(nodes,v):
    return reduce(add,(times(p,[y]) for p,y in zip(lagrange(nodes),v)),[])
def lens(n):
    return [(n+1)//2,n//2,n//2,(n-1)//2]
def fixed(n):
    return [[0]*k+[1] if (i//2+i%2+n)%2==0 else [] for i,k in enumerate(lens(n))]
def ordinary(a,b,s):
    """a diag(1,X+s) b, row-major reduced matrices."""
    return [add(times(a[i],b[j]),times([s,1],times(a[i+1],b[2+j])))
            for i in [0,2] for j in [0,1]]
def mergecost(l,r,top):
    if r==1: return l
    if l==1: return (r+1)//2+(0 if top else r//2)
    n=l+r
    return (4 if top else 7)*(n//2-2)+(2 if top else 4)+(1 if n%2==0 else (3 if top else 4))
def actcost(l,r,unit,jet):
    if jet:
        return sum(t+r-1 for j,t in enumerate(lens(l)) if t and (j%2==0 or not unit))
    return min(l*r,r*(2 if unit else 4))
@lru_cache(None)
def dp(n,top,unit,jet):
    if n==1:return (0,0,0,0)
    options=[]
    for l in range(1,n):
        r=n-l
        _,a,b,_=dp(l,False,unit,jet)
        _,c,d,_=dp(r,top,False,jet)
        u=a+c+actcost(l,r,unit,jet)
        v=b+d+mergecost(l,r,top)
        options.append((u+v,u,v,l))
    return min(options)
def charged(a,b,label="merge"):
    counts[label]+=1
    return mul(a,b)
def strassen(a,b):
    A,B,C,D=a
    E,F,G,H=b
    p=charged(A^D,E^H)
    q=charged(C^D,E)
    r=charged(A,F^H)
    s=charged(D,G^E)
    t=charged(A^B,H)
    u=charged(A^C,E^F)
    v=charged(B^D,G^H)
    return [p^s^t^v,r^t,q^s,p^q^r^u]
def merge(left,right,l,r,s,top,locator=False):
    """Uncounted operations in the construction have at least one public input.
    The separate equality assertion uses a dense reference, outside the tally.
    """
    n=l+r
    k=n//2
    start=counts['merge']
    outn=1 if locator else 2 if top else 4
    columns=[0] if locator else [0,1]
    a=[add(x,y) for x,y in zip(right,fixed(r))]
    b=[add(x,y) for x,y in zip(left,fixed(l))]
    na,nb=lens(r),lens(l)
    # Remove all publicly-known affine parts before bilinear interpolation.
    affine=[add(x,y) for x,y in zip(ordinary(fixed(r),left,s),ordinary(a,fixed(l),s))]
    def high(t,u,h):
        return reduce(xor,(charged(coef(a[t],i),coef(b[u],h-i))
                         for i in range(na[t]) if 0<=h-i<nb[u]),0)
    def coeff(i,j,h):
        return high(i,j,h)^high(i+1,j+2,h-1)^mul(s,high(i+1,j+2,h))
    if l==1 or r==1:
        bil=[[coeff(i,j,h) for h in range(k)] for i in range(0,outn,2) for j in columns]
    else:
        # Leading coefficient at infinity, singular midpoint at s, then ordinary points.
        lead=[coeff(i,j,k-1) for i in range(0,outn,2) for j in columns]
        nodes=tuple(s^j for j in range(k-1))
        values=[]
        for t in nodes:
            A,B,C,D=(val(p,t) for p in a)
            E,F,G,H=(val(p,t) for p in b)
            B,D=mul(t^s,B),mul(t^s,D)
            if locator:
                ys=[charged(A,E)^(0 if t==s else charged(B,G))]
            elif t==s:
                ys=[charged(A,E),charged(A,F)]
                if not top:ys+=[charged(C,E),charged(C,F)]
            elif top:
                ys=[charged(A,E)^charged(B,G),charged(A,F)^charged(B,H)]
            else:ys=strassen([A,B,C,D],[E,F,G,H])
            values.append([y^mul(h,fpow(t,k-1)) for y,h in zip(ys,lead)])
        bil=[add(interp(nodes,col),[0]*(k-1)+[h]) for col,h in zip(zip(*values),lead)]
    out=[add(v,w) for v,w in zip(affine,bil)]
    assert out==ordinary(right,left,s)[:outn]
    assert counts['merge']-start==(n-2 if locator else mergecost(l,r,top))
    return out+[[] for _ in range(4-outn)]
def middle(c,t,x,start,r):
    """r consecutive coefficients of c*x via transposed interpolation."""
    if not t:return [0]*r
    window=x[start-t+1:start+r]
    assert len(window)==r+t-1
    nodes=tuple(range(r+t-1))
    weights=[dot(p,window) for p in lagrange(nodes)]
    rev=[coef(c,i) for i in reversed(range(t))]
    scaled=[charged(w,val(rev,u),'action') for w,u in zip(weights,nodes)]
    return [dot(scaled,[fpow(u,i) for u in nodes]) for i in range(r)]
def act(mat,tape,nodes,d,g,l,unit,jet):
    r=len(nodes)-l
    if jet:
        fields=[]
        for j,(p,t,known) in enumerate(zip(mat,lens(l),fixed(l))):
            x=g if j%2 else d
            start=l-j//2
            q=times(known,x)
            z=middle(add(p,known),t,x,start,r) if j%2==0 or not unit else [0]*r
            # g=1 has no coefficient at index l or higher after the left transfer,
            # except the public lower monomial for a one-step no-growth case.
            if j%2 and unit:q=times(p,x)
            z=[a^coef(q,i+start) for i,a in enumerate(z)]
            fields.append(z)
        return tuple([x^y for x,y in zip(fields[i],fields[i+1])] for i in (0,2))
    ds=[];gs=[]
    for x,u,v in zip(nodes[l:],d[l:],g[l:]):
        if l<=(2 if unit else 4):
            for a,t in zip(nodes[:l],tape):
                u,v=charged(t,u,'action')^v,mul(x^a,u)
        else:
            A,B,C,D=(val(p,x) for p in mat)
            f=lambda y: y if unit else charged(y,v,'action')
            u,v=charged(A,u,'action')^f(B),mul(x^nodes[l-1],charged(C,u,'action')^f(D))
        ds.append(u);gs.append(v)
    return ds,gs
def solve(nodes,d,g,top,unit,jet,locator=False):
    n=len(nodes)
    if n==1:
        counts['inv']+=1
        a=inv(d[0])
        if unit:assert g[0]==1
        t=a if unit else charged(a,g[0],'ratio')
        return [[t],[1],[1],[]],[t]
    cost,actc,mc,l=dp(n,top,unit,jet)
    left,seq=solve(nodes[:l],d[:l],g[:l],False,unit,jet)
    dd,gg=act(left,seq,nodes,d,g,l,unit,jet)
    right,tt=solve(nodes[l:],dd,gg,top,False,jet)
    return merge(left,right,l,n-l,nodes[l-1],top,locator),seq+tt
def moments(xs,ys):
    s=[0]*70
    for x,y in zip(xs,ys):
        v=y
        for i in range(70):
            v=mul(v,x)
            s[i]^=v
    return s
def samples(s,nodes,jet):
    if jet:return list(reversed(s))
    U=poly(nodes)
    f=[dot(U[i+1:],s) for i in range(70)]
    return [val(f,u) for u in nodes]
def target(xs,ys,U):
    P=poly(xs)
    N=[]
    for j,(x,y) in enumerate(zip(xs,ys)):
        N=add(N,times([mul(mul(x,y),val(U,x))],poly(xs[:j]+xs[j+1:])))
    return P,N
def rank_flexible(nodes,d,jet):
    """Separate classical reference with both rank branches, no cost claim."""
    g=([1]+[0]*69 if jet else [1]*70)
    a,b=[1],[];c,e=[],[1]
    h,k=0,1
    skips=0
    for j,x in enumerate(nodes):
        p,q=d[0],g[0]
        assert p or q
        if not (not q or (p and h<k)):
            d,g=g,d
            a,b,c,e=c,e,a,b
            p,q=q,p
            h,k=k,h
            skips+=1
        t=mul(q,inv(p))
        a,b,c,e=add(times([t],a),c),add(times([t],b),e),times([x,1],a),times([x,1],b)
        h,k=k,h+2
        if jet:
            d,g=[mul(t,u)^v for u,v in zip(d[1:],g[1:])],d[:-1]
        else:
            d,g=[mul(t,u)^v for u,v in zip(d[1:],g[1:])],[mul(w^x,u) for u,w in zip(d[1:],nodes[j+1:])]
    if h>k:a,b=c,e
    z=inv(a[-1])
    return times(a,[z]),times(b,[z]),skips
def raw_numerator(P,s):
    # Reverse the high coefficients of P. The leading one is a linear
    # contribution. The last S input and the constant term of P need no product.
    w=len(P)-1
    assert P[-1]==1
    if w<=1:return trim(s[:w])
    a=P[1:w][::-1]
    b=s[:w-1]
    nodes=tuple(range(2*w-3))
    y=[charged(val(a,x),val(b,x),'numerator') for x in nodes]
    q=interp(nodes,y)
    return trim([s[i]^coef(q,i-1) for i in reversed(range(w))])
def recover(P,N):
    # Laurent series at infinity. Validation only, excluded from cost.
    den=P[::-1]
    num=(N+[0]*(len(P)-1-len(N)))[::-1]
    s=[]
    for j in range(70):
        s.append(coef(num,j)^dot(den[1:],reversed(s)))
    return s
def main():
    global counts
    rng=random.Random(20261212)
    result={}
    for jet,locator in ((False,False),(False,True),(True,False)):
        rng.seed(20261212)
        nodes=[0]*70 if jet else list(range(70))
        U=poly(nodes)
        total,actc,mc,l=dp(70,True,True,jet)
        counters=collections.Counter()
        if locator:mc=mc-mergecost(l,70-l,True)+68
        for w in list(range(36))*2+[35]*96:
            xs=rng.sample(range(1,4096),w)
            if w==35 and counters['weight35']%3==1:xs=rng.sample(range(70,4096),w)
            if w==35 and counters['weight35']%3==2:xs=[rng.randrange(1,70)]+rng.sample(range(70,4096),w-1)
            ys=[rng.randrange(1,4096) for x in xs]
            s=moments(xs,ys)
            d=samples(s,nodes,jet)
            P,N=target(xs,ys,U)
            PP,NN,skips=rank_flexible(nodes,d,jet)
            assert (P,N)==(PP,NN)
            if locator:
                counts=collections.Counter()
                Z=raw_numerator(PP,s)
                assert (PP,Z)==target(xs,ys,[1])
                assert recover(PP,Z)==s
                counters['raw_roundtrip']+=1
            counters['checked']+=1
            collision=bool(set(xs).intersection(nodes))
            if w==35:
                counters['weight35']+=1
                counters['weight35_collision' if collision else 'weight35_no_collision']+=1
            if skips:
                counters['irregular']+=1
                if w==35:counters['weight35_irregular']+=1
                continue
            counts=collections.Counter()
            mat,seq=solve(nodes,d,[1]+[0]*69 if jet else [1]*70,True,True,jet,locator)
            if locator:
                assert mat[0]==P
                assert raw_numerator(mat[0],s)==Z
            else:
                assert mat[:2]==[P,N]
            expected={'inv':70,'ratio':69,'action':actc,'merge':mc}
            if locator:expected['numerator']=67
            assert counts==expected
            counters['regular']+=1
            if collision:counters['regular_collision']+=1
        modeled=42*(total+69)+66*70
        result['jet' if jet else 'locator_plus_raw' if locator else 'split']={
            'tests':dict(counters),'dp_cost':{'left_root_size':l,'action':actc,'merge':mc,
            'ratio_products':69,'raw_numerator':67 if locator else 0,'total_products':total+69,'inversions':70,
            'one_way_proxy':modeled,'return_plus_671_proxy':modeled*2+190871,
            'left_matrix_and_pristine_tail_bits':12*(2*l-1+70-l),
            'left_matrix_and_pair_tail_bits':12*(2*l-1+2*(70-l))}}
    nodes=list(range(70)); U=poly(nodes)
    xs=[1]+list(range(70,104))
    a=[mul(x,x) for x in xs];b=[2]+a[1:]
    P,N=target(xs,a,U)
    assert target(xs,b,U)==(P,N)
    assert moments(xs,a)!=moments(xs,b)
    assert target(xs,a,[1])!=target(xs,b,[1])
    skipped=[rank_flexible(nodes,samples(moments(xs,y),nodes,False),False)[-1] for y in (a,b)]
    assert skipped==[0,0]
    result['collision']={'x':1,'amps':[1,2],'first_moment_xor':moments(xs,a)[0]^moments(xs,b)[0],
       'identical_weighted_pair':True,'skipped_pivots':skipped,'raw_pairs_differ':True,'uniform_weight35_overlap_probability':1-math.comb(4095-69,35)/math.comb(4095,35)}
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
