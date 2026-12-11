#!/usr/bin/env python3
"""Gauge-normalized first WB/FMA update, actual KMB, not a full decoder."""
from wb70 import *
import sys

SUB8=tuple(pw(2,585*k) for k in range(3))
SUB8INV={apply(SUB8,i):i for i in range(8)}
assert len(SUB8INV)==8
PHI=next(x for x in SUB_INV if pw(x,8)^x==1)
C8=mul(PHI,PHI)^PHI
B8=SUB8+tuple(mul(PHI,x) for x in SUB8)
TO8={apply(B8,i):i for i in range(64)}
G8ANF=[SUB8INV[inv(apply(SUB8,x))] for x in range(8)]
for i in range(3):
    for x in range(8):
        if x>>i&1:G8ANF[x]^=G8ANF[x^(1<<i)]

def xor_norm(g,a,b,output,sub,chart,c):
    cross(g,a,output,[chart[mul(x,x)] for x in sub])
    cross(g,b,output,[chart[mul(c,mul(x,x))] for x in sub])
    prod(g,a,b,output,sub,sub,chart.__getitem__)

def xor_inv6(g,src,dst):
    cv=[];in_place(cv,src,[TO8[x] for x in SUB]);g.extend(cv)
    n,r=[],[]
    norm,tmp=TEMP[:3],TEMP[3:6]
    a,b=src[:3],src[3:]
    xor_norm(n,a,b,norm,SUB8,SUB8INV,C8)
    for x,f in enumerate(G8ANF):control_xor(r,tuple(norm[j] for j in bits(x)),tmp,f,ANC)
    g.extend(n);g.extend(r)
    g.extend((33,y,x) for x,y in zip(a,b))
    prod(g,tmp,a,dst,SUB8,SUB8,SUB_INV.__getitem__)
    prod(g,tmp,b,dst,SUB8,B8[3:],SUB_INV.__getitem__)
    g.extend((33,y,x) for x,y in zip(a,b))
    g.extend(reversed(r));g.extend(reversed(n));g.extend(reversed(cv))

def inverse_ip(g,x):
    cv=[];in_place(cv,x,[POLY2TOWER[i] for i in I12]);g.extend(cv)
    a,b=x[:6],x[6:];t=TEMP[:6]
    xor_norm(g,a,b,NORM,SUB,SUB_INV,C)
    xor_inv6(g,NORM,GREC)
    g.extend((33,v,u) for u,v in zip(a,b))
    for row in (a,b):
        prod(g,GREC,row,t,SUB,SUB,SUB_INV.__getitem__)
        prod(g,NORM,t,row,SUB,SUB,SUB_INV.__getitem__)
        g.extend((34,u,v) for u,v in zip(row,t))
    xor_inv6(g,GREC,NORM)
    xor_norm(g,a,b,GREC,SUB,SUB_INV,C)
    g.extend(reversed(cv))

def gauge_net():
    p=word(0);g=[]
    cross(g,p,INV,I12)
    q=[];inverse_ip(q,INV);g.extend(q)
    for j in range(1,70):
        inverse_ip(g,word(j))
        cross(g,INV,word(j),I12)
    g.extend(reversed(q));cross(g,p,INV,I12)
    return g

def remap(ops):
    ancillary=sorted(set(q for op in ops for q in op[1:] if q>=QBASE))
    layout=dict(zip(ancillary,range(QBASE,QBASE+len(ancillary))))
    h=lambda q:layout.get(q,q)
    return [tuple([op[0]]+[h(q) for q in op[1:]]) for op in ops],QBASE+len(ancillary)

def ref(y):
    z=inv(y[0]);return [y[0]]+[inv(a)^z for a in y[1:]]

def main():
    g=[];inverse_ip(g,word(0));inp=[[x] for x in range(GF)]
    xx=pack(inp,QNONLIN)
    sim(g,xx,(1<<GF)-1);assert xx==pack([[inv(x)] for x in range(GF)],QNONLIN)
    stage,q=remap(gauge_net())
    ops=raw_net()+stage
    p=Path('artifacts')
    forward=save_tape(p,'wb_eval_and_first_rank_step_gauge',ops,q)
    reverse=save_tape(p,'wb_eval_and_first_rank_step_gauge_inverse',list(reversed(ops)),q)
    files=[p/forward['name'],p/reverse['name']]
    fwd,rev=[parse(f)[1] for f in files]
    mod=__import__('kickmix')
    ks=[mod.Circuit.from_file(str(f),format='kmb') for f in files]
    rng=random.Random(0x9F0E70)
    ss=[]; ys=[]
    for w in range(36):
        for _ in range(7):
            s=moments(rng.sample(range(1,4096),w),[rng.randrange(1,4096) for _ in range(w)])
            ss.append(s);ys.append(reference_y(s))
    Vp=[v if i%2==0 else 0 for i,v in enumerate(vanish(A)[1:])]
    cases=dict(pivot_zero=0,tail_contains_zero=0,pivot_nonzero_and_tail_contains_zero=0)
    for v in (0,1,2,4095):
        y=[v]+[0 if i%4==0 else rng.randrange(1,4096) for i in range(69)]
        ss.append(moments(A,[mul(x,inv(mul(ev(Vp,a),a))) for a,x in zip(A,y)]));ys.append(y)
        assert reference_y(ss[-1])==y
    for y in ys:
        p0=y[0];v=ref(y)
        cases['pivot_zero']+=not p0
        cases['tail_contains_zero']+=0 in y[1:]
        cases['pivot_nonzero_and_tail_contains_zero']+=bool(p0) and 0 in y[1:]
        # Check projective identity for finite lanes and the infinity code.
        for a,x,z in zip(A[1:],y[1:],v[1:]):
            t=a^A[0]
            if p0:
                d,n=mul(t,x),p0^x
                assert (not d and z==inv(p0)) or (d and mul(d,mul(mul(p0,inv(t)),z))==n)
            else:
                d,n=x,t
                assert (not d and not z) or (d and mul(d,mul(t,z))==n)
    if len(sys.argv)>1 and sys.argv[1]=='--print':
        print(q, forward['paid_ccx'])
    api=[mod.q(i) for i in range(q)]
    for ix in range(4):
        rows=ss[64*ix:64*(ix+1)];refrows=ys[64*ix:64*(ix+1)]
        inp=pack(rows,q);expected=pack([ref(y) for y in refrows],q)
        z=list(inp)
        sim(fwd,z,(1<<64)-1);assert z==expected
        sim(rev,z,(1<<64)-1);assert z==inp
        s=mod.Simulator(batch_size=64,counting_operations=True,seed=0x4900+ix)
        s.use_same_registers_as(ks[0]);s.write_across_shots(api,inp)
        s.do(ks[0]);assert list(s.read_across_shots(api,out=int))==expected
        assert not s.read_phase_flipped_across_shots().any()
        assert s.operation_statistics().num_toffoli_like==64*forward['paid_ccx']
        s.do(ks[1]);assert list(s.read_across_shots(api,out=int))==inp
        assert not s.read_phase_flipped_across_shots().any()
        assert s.operation_statistics().num_toffoli_like==128*forward['paid_ccx']
    receipt={'binding_version':str(mod.__version__),'runtime_sha256':hashlib.sha256(Path(mod.__file__).read_bytes()).hexdigest(),
       'native_and_independent_shots':256,'first_in_place_inverse_inputs':4096,'special_cases':cases,
       'value_ancilla_phase_errors':0,'official_shots':0,'tapes':[forward,reverse],
       'scope':'raw syndrome to one projectively encoded rank-pivot update and exact inverse; not a decoder or a phase implementation'}
    (p/'gauge_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))
if __name__=='__main__':main()
