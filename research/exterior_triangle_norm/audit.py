"""Exact finite-field exterior-span norm reuse, synthetic interface only."""
import random, json
N=12; MOD=0x1053; MASK=(1<<N)-1

def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        b>>=1; a<<=1
        if a>>N:a^=MOD
    return r
def power(a,n):
    r=1
    while n:
        if n&1:r=mul(r,a)
        a=mul(a,a);n>>=1
    return r
def sq(a):return mul(a,a)
def dot(a,b):
    r=0
    for x,y in zip(a,b):r^=mul(x,y)
    return r
def form(f,z):
    r,s,e,g,A,B=f
    x=dot(r,z)^e;y=dot(s,z)^g
    return mul(A,sq(x))^mul(x,y)^mul(B,sq(y))
def wedge(f):
    r,s,*_=f
    return [mul(r[i],s[j])^mul(r[j],s[i]) for i in range(len(r)) for j in range(i+1,len(r))]
def axpy(v,w,a):return [x^mul(a,y) for x,y in zip(v,w)]
def solve(cache,target):
    """Target exterior row = sum coeff[i] * cache exterior rows, or None."""
    basis={};k=len(cache)
    for i,f in enumerate(cache):
        v=wedge(f); c=[int(j==i) for j in range(k)]
        for p,(w,d) in sorted(basis.items()):
            a=v[p];v=axpy(v,w,a);c=axpy(c,d,a)
        if any(v):
            p=next(j for j,a in enumerate(v) if a);a=power(v[p],(1<<N)-2)
            basis[p]=([mul(a,x) for x in v],[mul(a,x) for x in c])
    v=wedge(target);c=[0]*k
    for p,(w,d) in sorted(basis.items()):
        a=v[p];v=axpy(v,w,a);c=axpy(c,d,a)
    return None if any(v) else c
def compile_xor(cache,target):
    coeff=solve(cache,target)
    if coeff is None:return None
    m=len(target[0]); k=len(cache);dst=(m+k)*N
    def residual(z):return form(target,z)^dot(coeff,[form(f,z) for f in cache])
    K=residual([0]*m)
    cols=[]
    for i in range(m*N):
        z=[0]*m;z[i//N]=1<<(i%N);cols.append(residual(z)^K)
    cols += [mul(c,1<<j) for c in coeff for j in range(N)]
    ops=[('X',dst+j) for j in range(N) if (K>>j)&1]
    ops += [('CX',i,dst+j) for i,c in enumerate(cols) for j in range(N) if (c>>j)&1]
    return coeff,ops
def replay(ops,state):
    for op,*a in ops:
        if op=='X':state^=1<<a[0]
        elif (state>>a[0])&1:state^=1<<a[1]
    return state
def pack(words):return sum(x<<(N*i) for i,x in enumerate(words))
def main():
    rng=random.Random(647650); rand=lambda:rng.randrange(1<<N)
    m=5; e=[[int(i==j) for i in range(m)] for j in range(m)]
    def mk(r,s):return (r,s,rand(),rand(),rand(),rand())
    # Cache planes are distinct. Their span covers x0 wedge (x1+x2), not x3 wedge x4.
    fixed=[mk(e[0],e[1]),mk(e[0],e[2])]
    target=mk(e[0],axpy(e[1],e[2],1))
    assert solve(fixed,target)==[1,1]
    assert solve(fixed,mk(e[3],e[4])) is None
    total=0; coeff_checks=0; phase_checks=0; counts=[]
    for t in range(64):
        # Full random field constants and affine offsets, two shared-line forms.
        r,s,u=([rand() for _ in range(m)] for _ in range(3))
        a,b=rand(),rand()
        cache=[mk(r,s),mk(r,u)]
        target=mk(r,[mul(a,x)^mul(b,y) for x,y in zip(s,u)])
        c,ops=compile_xor(cache,target)
        assert wedge(target)==[dot(c,[wedge(f)[j] for f in cache]) for j in range(m*(m-1)//2)]
        coeff_checks+=m*(m-1)//2
        counts.append(len(ops));dst=(m+len(cache))*N
        for _ in range(128):
            z=[rand() for _ in range(m)];vals=[form(f,z) for f in cache];dirty=rand();coin=rand()
            state=pack(z+vals+[dirty]); got=replay(ops,state)
            assert got==state^(form(target,z)<<dst)
            debt=((got>>dst)&coin).bit_count()&1
            pulled=(dirty&coin).bit_count()&1
            for op,*args in ops:
                if (coin>>(args[-1]-dst))&1:
                    pulled^=1 if op=='X' else ((state>>args[0])&1)
            assert debt==pulled
            assert replay(ops,got)==state
            total+=1;phase_checks+=1
    assert all(mul(x,power(x,4094))==1 for x in range(1,4096))
    print(json.dumps(dict(field_nonzero_inverse_checks=4095,synthetic_instances=64,exterior_coefficient_checks=coeff_checks,dirty_target_replays=total,phase_pullback_replays=phase_checks,involutive_restore_replays=total,negative_span_witnesses=1,ops_min=min(counts),ops_max=max(counts),emitted_CCX=0,emitted_CCZ=0,scope='synthetic; caches externally supplied; not KMB, native, or whole DQI'),indent=2))
if __name__=='__main__':main()
