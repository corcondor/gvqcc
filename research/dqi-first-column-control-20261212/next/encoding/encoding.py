"""Zero-last modular decoder -> 840-bit canonical pair. CPU GF arithmetic only."""
from collections import Counter
from pathlib import Path
from random import Random
from statistics import mean
import hashlib,json,sys
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'dqi'),str(ROOT/'inputs/runtime_native'),str(ROOT/'inputs/official_verifiers/dqi')]
import audit as a
import bezout_zero_last as zl
from bezout_pair import mul,divrem,total,stats
from audit import inverse,value,m,trim,add,moments,C,variable
POINTS=a.EX[:4095:117]
assert len(POINTS)==len(set(POINTS))==35 and all(a.EX[(35*a.LG[x])%4095]==1 for x in POINTS)
INVERSE_DFT=[[a.EX[(-117*i*j)%4095] for j in range(35)] for i in range(35)]

def xor(xs):
    z=0
    for x in xs:z^=x
    return z

def pad(f,n):
    assert len(f)<=n
    return f+[0]*(n-len(f))

def slow(d,u,p):
    C.clear()
    if p==35:return []
    _,r=divrem(u,d,True)
    if p:
        inv=inverse(d[0]);C['inv']+=int(d[0]!=1)
        for _ in range(p):
            c=variable(r[0] if r else 0,inv,'left')
            r=add(r,[variable(c,v,'left') for v in d])[1:]
    return r

def edge_q(d,u,p):
    # Solve low and high triangular systems of size p from opposite ends.
    w=len(d)-1
    assert 0<p<35 and w==35-p and len(u)==35+p
    q=[0]*(2*p)
    inv=inverse(d[0]);C['inv']+=int(d[0]!=1)
    for i in range(p):
        z=u[i]
        for j in range(1,min(i,w)+1): z^=variable(d[j],q[i-j],'low')
        q[i]=variable(z,inv,'low')
        z=u[34+p-i]
        for j in range(1,min(i,w)+1): z^=variable(d[w-j],q[2*p-1-i+j],'high')
        q[2*p-1-i]=z
    return q

def middle(d,q,p,n=35):
    assert n==35
    # Product mod X^35+1. No invertibility assumption on either input.
    y=[variable(value(d,x),value(q,x),'cyclic') for x in POINTS]
    return [xor(m(t,v) for t,v in zip(row,y)) for row in INVERSE_DFT[p:]]

def canonical(d,u,p):
    C.clear()
    if p==35:return []
    if p==0:return u[:]
    u=pad(u,35+p)
    q=edge_q(d,u,p)
    r=middle(d,q,p)
    c=trim([x^y for x,y in zip(u[p:35],r)])
    assert add(u,mul(q,d))==trim([0]*p+c)
    return c

def pack(d,c):
    w=len(d)-1
    p=35-w
    assert len(c)<=w and d[0] and d[-1]==1
    words=[0]*p+d[:-1]+pad(c,35)
    assert len(words)==70
    return sum(t<<(12*i) for i,t in enumerate(words)).to_bytes(105,'little')

def unpack(data):
    assert len(data)==105
    z=int.from_bytes(data,'little')
    words=[(z>>(12*i))&4095 for i in range(70)]
    return words[:35]+[1],trim(words[35:])

def encode(s,first_column=zl.encode):
    raw,cost=first_column(s)
    d,A=zl.unpack(raw)
    p=36-len(d)
    u=A[1:]
    check=slow(d,u,p);slow_cost=total()
    c=canonical(d,u,p)
    assert check==c
    assert divrem(add(u,[0]*p+c),d)[1]==[]
    wire=pack(d,c)
    count=dict(first=cost['first_column'],long_reduction=slow_cost,low_quotient=C['low'],
               high_quotient=C['high'],middle=C['cyclic'],fast_reduction=total(),
               original_plus_long=cost['first_column']+slow_cost,
               original_plus_fast=cost['first_column']+total(),
               inversions=cost['inversions']+C['inv'])
    return wire,count

def read(data,scan):
    ds,c=unpack(data)
    roots=scan(ds)
    # Formal derivative over GF(2^12). Never use 0 as a code position.
    der=[ds[i] if i&1 else 0 for i in range(1,36)]
    amps=[inverse(m(m(x,x),m(value(c,x),value(der,x)))) for x in roots]
    return roots,amps

def run(standalone,first_column=zl.encode):
    if not standalone:
        import numpy as np
        from official_panel import km,vd,sha
        from mask_kmb import powers_eval,EXA
        def scan(d):return EXA[:4095][powers_eval(d,EXA[:4095])==0].tolist()
    else:
        def scan(d):return [x for x in range(1,4096) if value(d,x)==0]
    out=dict(scope='CPU canonical GF pair. Not a circuit. Forward products exclude inversions, controls, constants, operand 0/1, all checks and recovery.',
             node_order='1 through 69 then 0',payload_bytes=105,points=POINTS)
    rng=Random(12026671)
    counts=Counter(); rec=[]; digest=hashlib.sha256()
    def test(xs,es,label):
        s=moments(xs,es)
        data,r=encode(s,first_column);rec.append(r)
        digest.update(data)
        rx,re=read(data,scan)
        assert dict(zip(xs,es))==dict(zip(rx,re)) and moments(rx,re)==s
        counts.update({label:1,'tests':1,'roots':len(xs),'restore':1})
    for w in range(36):
        for repeat in range(2):
            for label,t in [('all_anchors',w),('none',0),('mixed',(w+1)//2)]:
                xs=rng.sample(range(1,70),t)+rng.sample(range(70,4096),w-t)
                es=[rng.randrange(1,4096) for _ in xs]
                test(xs,es,label)
        xs=POINTS[:w]
        test(xs,[1]*w,'cyclic_shared_roots')
        xs=list(range(70-w,70))
        test(xs,[rng.randrange(1,4096) for x in xs],'last_anchors')
    out['structured']=dict(weights=[0,35],counts=counts,sha256=digest.hexdigest(),arithmetic=stats(rec))
    if standalone:return out
    spec=vd.ProblemSpecDQI.benchmark_instance()
    tables=vd.FieldTables(km.GF2Field(12))
    assert tables.antilog.tolist()==a.EX[:4095]
    rng=np.random.default_rng(20261212);digest=hashlib.sha256()
    counts=Counter();rec=[]
    for _ in range(4):
        S,M,Y=vd.sample_shots(spec,tables,rng,256)
        for s,mask,y in zip(S,M,Y):
            wire,r=encode(s.tolist(),first_column);rec.append(r)
            digest.update(wire)
            xs,es=read(wire,scan)
            restored=moments(xs,es)==s.tolist()
            ph=a.phase([int(mask[a.LG[x]]) for x in xs],es)
            counts.update(shots=1,roots=len(xs),restored=int(restored),phase_errors=int(ph!=y),
                          anchors=int(any(x<70 for x in xs)),shared_cyclic=int(bool(set(xs)&set(POINTS))),
                          long_same=1,over1477=int(r['original_plus_fast']>1477))
    out['panel']=dict(seed=20261212,batch=256,counts=counts,arithmetic=stats(rec),sha256=digest.hexdigest(),
                      verifier_sha256=sha(vd),kickmix_sha256=sha(km))
    return out

if __name__=='__main__':
    print(json.dumps(run('--standalone' in sys.argv),indent=2))
