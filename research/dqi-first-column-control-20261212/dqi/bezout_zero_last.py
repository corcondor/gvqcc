"""Pack the unreduced first column into 70 GF words plus six bits.
No circuit generation. The two recoveries use only the encoded integer.
"""
import json,sys
from random import Random
from collections import Counter
import audit as a
from audit import U,C,transform,add,value,m,inverse,divide,moments
from bezout_pair import total,stats

def encode(s):
    C.clear()
    f=transform(s,U)
    nodes=[(x,[value(f,x),1]) for x in [*range(1,70),0]]
    shift=[0,1]
    L=a.solve(nodes[:35],shift,32,False)
    rem=[(x,[a.rowdot(row,x,v) for row in L]) for x,v in nodes[35:]]
    R=a.solve(rem,shift,32,False)
    def first(i):
        return add(a.convolution(R[i][0],L[0][0]),a.convolution(R[i][1],L[1][0]))
    d,A=first(0),first(1)
    w=len(d)-1
    assert d[-1]==1 and shift==[w,71-w] and len(A)<=71-w and 0<=w<=35
    assert not A or A[0]==0
    reduced=A[1:]
    words=d[:-1]+reduced+[0]*(70-w-len(reduced))
    assert len(words)==70
    packed=(w<<840)|sum(z<<(12*i) for i,z in enumerate(words))
    assert 0<=packed<(1<<846)
    if w==35:
        payload=packed&((1<<840)-1)
        assert unpack((35<<840)|payload)==(d,A)
    return packed,dict(first_column=total(),inversions=C['inv'],deg_D=w,deg_A=len(A)-1)

def unpack(packed):
    w=packed>>840
    assert 0<=w<=35
    words=[(packed>>(12*i))&4095 for i in range(70)]
    return words[:w]+[1],a.trim([0]+words[w:])

def read_roots(packed,scan):
    d,A=unpack(packed)
    roots=scan(d)
    assert len(roots)==len(d)-1
    # No use of A mod D in the decoding or in the phase path.
    es=[inverse(m(x,m(value(A,x),value(divide(d,x),x)))) for x in roots]
    return roots,es

def direct():
    rng=Random(12026671)
    records=[]
    for w in range(36):
        for repeat in range(2):
            for t in (w,0,(w+1)//2):
                xs=rng.sample(range(1,70),t)+rng.sample(range(70,4096),w-t)
                es=[rng.randrange(1,4096) for x in xs]
                s=moments(xs,es)
                packed,info=encode(s)
                rx,re=read_roots(packed,lambda d:[x for x in range(1,4096) if not value(d,x)])
                assert dict(zip(xs,es))==dict(zip(rx,re)) and moments(rx,re)==s
                records.append(info)
    return dict(tests=len(records),all_pass=True,fixed_w35=sum(x["deg_D"]==35 for x in records),stats=stats(records))

def panel():
    import numpy as np
    from official_panel import km,vd
    from mask_kmb import powers_eval,EXA
    spec=vd.ProblemSpecDQI.benchmark_instance()
    tables=vd.FieldTables(km.GF2Field(12))
    assert tables.antilog.tolist()==a.EX[:4095]
    rng=np.random.default_rng(20261212)
    rows=[]
    counts=Counter()
    def scan(d): return EXA[:4095][powers_eval(d,EXA[:4095])==0].tolist()
    for block in range(4):
        S,M,Y=vd.sample_shots(spec,tables,rng,256)
        for si,mask,y in zip(S,M,Y):
            packed,info=encode(si.tolist())
            roots,es=read_roots(packed,scan)
            ref=a.phase([int(mask[a.LG[x]]) for x in roots],es)
            s2=moments(roots,es)
            counts.update(shots=1,A0_zero=1,fixed_w35=int(len(roots)==35),anchor_hits=int(any(x<70 for x in roots)),
                          restored=int(s2==si.tolist()),phase_errors=int(ref!=y),roots=len(roots))
            rows.append(info)
    return dict(counts=counts,seed=20261212,batch=256,stats=stats(rows))

if __name__=='__main__':
    out=dict(scope='Classical first-column packing. Output payload bits only, not the width of a circuit. No cost assigned to root recovery.',
             node_order='1 to 69 followed by zero',payload_bits=846,fixed_w35_bits=840,structured=direct())
    if '--standalone' not in sys.argv: out['sampled']=panel()
    print(json.dumps(out,indent=2))
