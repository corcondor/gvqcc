"""Synthesize a 35-bit XOR oracle from a 1219-row ANGLE table without reading the payload."""
import numpy as np
import kickmix as km
from pathlib import Path
import random,sys
from drop import add,ids,reduce2,app
from itertools import combinations
FULL=(1<<30)-1

def kernel(x):
    b={};u=[]
    for i,v in enumerate(x):
        z,m=add(b,v,1<<i)
        if not z:u.append(m)
    return u

def convert(data,n):
    return [sum(((x>>i)&1)<<j for j,x in enumerate(data)) for i in range(n)]

def scale(low,output):
    return sum(output<<(30*j)for j in ids(low))

def solve(data,rng):
    # A basis of pairs (p x s,q x s) in a 78-dimensional superspace
    # of the given 90-bit rows. The gap above dimension 75 is shared.
    orth=kernel(convert(data,90))
    for dim in (12,10,8,6,4,2,0):
        if dim>len(orth):continue
        for _ in range(5):
            b={}
            while len(b)<dim:
                v=app(orth,rng.getrandbits(len(orth)))
                add(b,v)
            rules=[v for v,m in b.values()]
            cand=[]
            for p in range(1,8):
                for q in range(p+1,8):
                    if p^q<q:continue
                    equations=[app([(r>>(30*j))&FULL for j in range(3)],l) for r in rules for l in (p,q)]
                    vec=kernel(convert(equations,30))
                    for s in vec:cand.append((p,q,s))
                    for i in range(8):cand.append((p,q,app(vec,rng.getrandbits(len(vec)))))
            for attempt in range(16):
                rng.shuffle(cand)
                B={};res=[]
                for p,q,s in cand:
                    if not s:continue
                    r,m=add(B,scale(p,s),1<<(2*len(res)))
                    if not r:continue
                    t,m=add(B,scale(q,s),1<<(2*len(res)+1))
                    if not t:
                        del B[r.bit_length()];continue
                    res.append((p,q,s))
                    if len(B)==90-dim:break
                if len(B)==90-dim:
                    coeff=[reduce2(B,x) for x in data]
                    assert all(x==0 for x,y in coeff)
                    z=convert([m for x,m in coeff],len(B))
                    return [(p,q,s,z[2*i+1],z[2*i]) for i,(p,q,s) in enumerate(res)]
    raise RuntimeError('pair basis not found')

def terms(w,k):
    f=w[:,k*5:k*5+5].astype(int)
    if k:f=f^w[:,(k-1)*5:k*5].astype(int)
    packed=[sum((int(x)&63)<<(6*j) for j,x in enumerate(r))for r in f]
    tags=[sum((((int(x)>>5)^(int(x)>>6))&1)<<j for j,x in enumerate(r))for r in f]
    assert all(z==tags[i%16]for i,z in enumerate(tags))
    low=packed[:16]
    high=[packed[i]^low[0]for i in range(0,len(packed),16)]
    mat=[[packed[16*y+x]^low[x]^high[y] if 16*y+x<len(packed) else 0 for x in range(16)]for y in range(77)]
    rng=random.Random(17000+k)
    gates=[]
    for i in range(1,16,3):
        t=[sum(row[i+j]<<(30*j)for j in range(3))for row in mat]
        for p,q,s,a,b in solve(t,rng):
            p<<=i;q<<=i
            for j in ids(a&b):high[j]^=s
            for j in ids(p&q):low[j]^=s
            gates.append((p,q,s,a,b))
    for i,x in enumerate(packed):
        h,l=divmod(i,16)
        z=high[h]^low[l]
        for p,q,s,a,b in gates:
            if (a>>h^p>>l)&(b>>h^q>>l)&1:z^=s
        assert x==z
    return gates,low,high,tags[:16]

def ancilla(Q,log):
    wires=list(range(11))
    products=[]
    def anc(n,offset):
        lut={1<<j:offset+j for j in range(n.bit_length()) if 1<<j<n}
        for t in range(1,n):
            if t in lut:continue
            bit=t&-t
            a,b=lut[bit],lut[t^bit]
            dest=46+len(products)
            products.append((a,b,dest))
            Q.append(f'CCX q{a} q{b} q{dest}')
            lut[t]=dest
        def anf(u):
            for j in range(n.bit_length()):
                for m in range(n):
                    if m>>j&1 and u>>(m^(1<<j))&1:u^=1<<m
            return (u&1)<<128|sum(1<<lut[m]for m in ids(u&~1))
        return anf
    low=anc(16,0)
    high=anc(77,4)
    assert len(products)==80
    log.extend(products)
    return low,high

def compile_bank(src,k,w):
    gates,l,h,t=terms(w,k)
    Q=[x for x in str(km.Circuit.from_file(str(src/f'angle_k_{k}.kmb'))).splitlines() if x.startswith(('REGISTER ','APPEND_TO_REGISTER '))]
    products=[]
    low,high=ancilla(Q,products)
    out=[11+7*(j//6)+j%6 for j in range(30)]
    def act(m,dest):
        for i in ids(m):Q.append(f'CX q{i} q{dest}' if i<128 else f'X q{dest}')
    for j in range(5):Q.append(f'CX q{16+7*j} q{17+7*j}')
    for j,f in enumerate(convert(t,5)):act(low(f),17+j*7)
    for a,b,dest in zip(convert(l,30),convert(h,30),out):
        act(low(a)^high(b),dest)
    todo=[(low(p)^high(a),low(q)^high(b),s)for p,q,s,a,b in gates]
    u=v=0
    while todo:
        _,i,x,y=min((((u^x)|(v^y)).bit_count(),i,x,y)
                     for i,(p,q,s)in enumerate(todo) for x,y in ((p,q),(q,p)))
        s=todo.pop(i)[2]
        a,b=u^x,v^y
        if (a&b).bit_count()>2:
            Q.append('CX q126 q127');act(a,126);Q.append('CX q126 q127');act(a^b,127)
        else:act(a,126);act(b,127)
        u,v=x,y
        j=(s&-s).bit_length()-1
        scatter=[f'CX q{out[j]} q{out[i]}'for i in ids(s)if i!=j]
        Q.extend(scatter);Q.append(f'CCX q126 q127 q{out[j]}');Q.extend(scatter[::-1])
    act(u,126);act(v,127)
    for j in range(5):Q.append(f'CX q{16+7*j} q{17+7*j}')
    for a,b,d in reversed(products):
        Q.append(f'HMR q{d} b0');Q.append(f'CZ q{a} q{b} if b0')
    return km.Circuit('\n'.join(Q))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    src=Path(sys.argv[1]);dst=Path(sys.argv[2]);dst.mkdir(exist_ok=True)
    w=np.load(src/'submission.npz',allow_pickle=False)['angle_words']
    for k in [0,1,5,7,11]:
        c=compile_bank(src,k,w)
        c.to_file(str(dst/f'angle_k_{k}.kmb'),format='kmb')
        print(k,str(c).count('CCX '),len(c),c.num_qubits,c.reaction_depth(),flush=True)
