"""Two-anchor WB basis, actual four-pivot update, carry/share/erase D34."""
import hashlib, json
from pathlib import Path
import kickmix as km
from wb70 import (A,I12,bits,mul,inv,diag_cols,control_xor,raw_net,word,
                  reference_y,pack,save_tape,parse,sim,in_place,ma,ev,polmul,fold_add,moments,vanish)
from pairwb import center,residual,sets,row_basis

R0=tuple(range(840,852))
R1=tuple(range(852,864))
V=tuple(range(864,876))
C3,C4,EQ,PZ,H=range(876,881)
WORK=tuple(range(881,887))
Z1,Z2=887,888
D=A[0]^A[1]
DI=inv(D)
Q=889

def gate(g, srcs, dest, val=1):
    control_xor(g,tuple(srcs),tuple(dest),val,WORK)

def xors(g,src,dest,cols,ctrl=()):
    for q,c in zip(src,cols):gate(g,tuple(ctrl)+(q,),dest,c)

def mask(g, src,dest,scale,ctrl=()):
    xors(g,src,dest,diag_cols(scale),ctrl)

def flip(g,q):g.append((17,q))

def zero(g,r,q):
    h=[]
    for i in range(3):control_xor(h,r[4*i:4*i+4],(WORK[i],),1,WORK[3:])
    g.extend((17,j) for j in r)
    g.extend(h)
    control_xor(g,WORK[:3],(q,),1,WORK[5:])
    g.extend(reversed(h))
    g.extend((17,j) for j in r)

def equal():
    h=[]
    for j in (0,1):mask(h,word(j),V,1)
    g=h.copy();zero(g,V,EQ);g.extend(reversed(h));zero(g,word(0),PZ)
    return g

def prod(g,L,R,output,scale=1,ctrl=()):
    for i,p in enumerate(L):
        for j,q in enumerate(R):
            assert p!=q
            gate(g,tuple(ctrl)+(p,q),output,mul(scale,mul(I12[i],I12[j])))

def v_xor(j, g):
    """xor v_j into V; H is one borrowed clean parity wire, returned zero."""
    t=A[j]^A[0];dz=mul(t,t^D);r=mul(t^D,DI)
    aa=diag_cols(1^r); bb=diag_cols(r)
    ps=tuple(mul(dz,mul(mul(DI,c),mul(DI,c))) for c in I12)
    for source in (word(0),word(1)):xors(g,source,V,ps)
    mask(g,word(0),V,dz,(EQ,))
    gate(g,(EQ,PZ),V,dz)
    for k in range(12):
        h=[]
        for source,cols in ((word(0),aa),(word(1),bb)):
            for src,c in zip(source,cols):
                if (c>>k)&1:h.append((33,src,H))
        h.append((49,EQ,word(0)[k],H))
        if (dz>>k)&1:
            h.extend([(17,PZ),(49,EQ,PZ,H),(17,PZ)])
        g.extend(h)
        for i,z in enumerate(word(j)):gate(g,(H,z),V,mul(I12[k],I12[i]))
        g.extend(reversed(h))

def with_v(j,g,body):
    # Involutory XOR evaluator; after use reverse the same gate list.
    t=[]; v_xor(j,t);g.extend(t);body();g.extend(reversed(t))

def det_xor(i,j,g,out,ctrl=()):
    with_v(i,g,lambda:prod(g,V,word(j),out,ctrl=ctrl))
    with_v(j,g,lambda:prod(g,word(i),V,out,ctrl=ctrl))

def linprod(g,cols,in_q,out,ctrl=(),eq_p=False):
    for k in range(12):
        h=[]
        for j in (0,1):
            for wi,c in zip(word(j),cols):
                if c>>k&1:h.append((33,wi,H))
        if eq_p:h.append((49,EQ,word(0)[k],H))
        g.extend(h)
        for i,w in enumerate(in_q):
            gate(g,tuple(ctrl)+(H,w),out,mul(I12[k],I12[i]))
        g.extend(reversed(h))

def det_fast(i,j,g,out,ctrl=()):
    ti,tj=A[i]^A[0],A[j]^A[0]
    di,dj=mul(ti,ti^D),mul(tj,tj^D)
    delta=A[i]^A[j]
    h=[]
    prod(h,word(i),word(j),V,delta)
    g.extend(h)
    sl=diag_cols(DI)
    linprod(g,sl,V,out,ctrl)
    flip(g,PZ)
    mask(g,V,out,delta^D,tuple(ctrl)+(EQ,PZ))
    flip(g,PZ)
    g.extend(reversed(h))
    h=[]
    mask(h,word(i),V,dj);mask(h,word(j),V,di)
    g.extend(h)
    linprod(g,tuple(mul(x,x) for x in sl),V,out,ctrl,eq_p=True)
    mask(g,V,out,1,tuple(ctrl)+(EQ,PZ))
    g.extend(reversed(h))

def third_choice(i,g):
    zero(g,word(i),Z1)
    # Normally choose A iff v_i is zero. Equal anchors reverse the
    # ranks, so the selected A flag becomes !u_i_zero.
    def body():
        zero(g,V,Z2)
        g.extend([(33,Z2,C3),(33,EQ,C3),(49,EQ,Z1,C3),(49,EQ,Z2,C3)])
        zero(g,V,Z2)
    with_v(i,g,body)
    zero(g,word(i),Z1)

def fourth_choice(j,g):
    zero(g,word(j),Z1);zero(g,R0,Z2)
    g.extend([(17,C3),(17,Z2),(49,C3,Z2,C4),(17,Z2),(17,C3),(17,Z1)])
    gate(g,(C3,Z1,EQ),(C4,))
    flip(g,EQ);gate(g,(C3,Z1,EQ,Z2),(C4,));flip(g,EQ);flip(g,Z1)
    zero(g,R0,Z2);zero(g,word(j),Z1)

def w_times(k,other,result,scale,g):
    # add scale*w(k)*other, w(k)=u(k) if C3 else v(k).
    prod(g,word(k),other,result,scale,(C3,))
    flip(g,C3)
    with_v(k,g,lambda:prod(g,V,other,result,scale,(C3,)))
    flip(g,C3)

def cond_scale(g,qs,c,ctrl):
    ops=[];in_place(ops,qs,diag_cols(c))
    for op,a,b in ops:
        if op==33:gate(g,(ctrl,a),(b,))
        else:
            gate(g,(ctrl,a),(b,));gate(g,(ctrl,b),(a,));gate(g,(ctrl,a),(b,))

def build(base,x,rematerialize=False,optimized=False):
    det=det_fast if optimized else det_xor
    i,j=2,3
    g=list(base); e=equal();g.extend(e)
    third_choice(i,g)
    det(i,j,g,R0)
    fourth_choice(j,g)
    if rematerialize:
        # Identical input/output interface; discard D34 immediately
        # after choosing C4, then reconstruct to apply next point.
        det(i,j,g,R0);det(i,j,g,R0)
    w_times(x,R0,R1,A[x]^A[i],g)
    det(i,j,g,R0)  # last use of D34, erase before reusing the bank
    det(i,x,g,R0)
    w_times(j,R0,R1,A[j]^A[i],g)
    # R0 now holds D35. Keep and scale if the pivot changes slots,
    # otherwise replace it with the already known w(x) scaled twice.
    g.extend([(17,Z1),(33,C3,Z1),(33,C4,Z1)])  # SAME
    det(i,x,g,R0,(Z1,))
    b=mul(A[x]^A[j],A[x]^A[i])
    mask(g,word(x),R0,b,(Z1,C3))
    flip(g,C3)
    with_v(x,g,lambda:mask(g,V,R0,b,(Z1,C3)))
    flip(g,C3)
    flip(g,Z1)
    cond_scale(g,R0,A[x]^A[j],Z1)
    g.extend([(33,C4,Z1),(33,C3,Z1)]) # Z1 was toggled to different
    g.extend(reversed(e))
    return g

def expected(y,x):
    i,j=2,3
    a3,b3=residual(y,i);a4,b4=residual(y,j);ax,bx=residual(y,x)
    z=tuple(y[k]^y[0]^mul(mul(A[k]^A[0],DI),y[0]^y[1]) for k in range(2,70))
    # Compare against literal recursive MA composed matrix, not the
    # data-flow used by the gate emitter.
    L0,L1,ranks=row_basis(y)
    _,r3=ma(A[i:i+1],[a3],[b3],ranks)
    c3=int(r3[0]!=ranks[0])
    T,r4=ma(A[i:j+1],[a3,a4],[b3,b4],ranks)
    c4=int(r4[0]!=r3[0])
    u,v=[mul(ev(P,A[x]),d)^mul(ev(S,A[x]),e) for (P,S),d,e in [(T[0],ax,bx),(T[1],ax,bx)]]
    assert u or v
    return ([y[0],y[1]]+list(z)+[u if c4 else v, v if c4 else u]),(c3,c4)

def test(cases,x,ops,artifacts):
    ks=[km.Circuit.from_file(str(artifacts/t['name']),format='kmb') for t in ops]
    ds=[parse(artifacts/o['name'])[1] for o in ops[::2]]
    counts={}
    for j in range(8):
        rows=cases[j*64:(j+1)*64]
        expect=[expected(reference_y(y),x) for y in rows]
        raw=pack(rows,Q)
        pred=pack([x[0] for x in expect],Q)
        for i,(_, (c3,c4)) in enumerate(expect):
            counts[f'{c3}{c4}']=counts.get(f'{c3}{c4}',0)+1
            pred[C3]|=c3<<i;pred[C4]|=c4<<i
        for dec in ds:
            p=raw.copy();sim(dec,p,(1<<64)-1);assert p==pred
            sim(list(reversed(dec)),p,(1<<64)-1);assert p==raw
        for k in range(0,len(ops),2):
            fwd,rev=ks[k:k+2]
            nat=km.Simulator(batch_size=64,counting_operations=True,seed=0x6ae0+j)
            nat.use_same_registers_as(fwd)
            qs=[km.q(i) for i in range(Q)]
            nat.write_across_shots(qs,raw)
            nat.do(fwd);v=list(nat.read_across_shots(qs,out=int))
            if v!=pred:
                raise AssertionError((x,j,k,[i for i,(a,b) in enumerate(zip(v,pred)) if a!=b]))
            assert not nat.read_phase_flipped_across_shots().any()
            assert nat.operation_statistics().num_toffoli_like==64*ops[k]['paid_ccx']
            nat.do(rev);assert list(nat.read_across_shots(qs,out=int))==raw
            assert not nat.read_phase_flipped_across_shots().any()
            assert nat.operation_statistics().num_toffoli_like==128*ops[k]['paid_ccx']
    return counts

PROBES=((4,0x8a1,0x2e5),(5,0x705,0x25e),(6,0x3ad,0xf18),(64,0x19f,0x7e3))

def diag_dot(g,aa,bb,scale,mask_word,ctrl):
    for i,a in enumerate(aa):
        for j,b in enumerate(bb):
            if (mul(scale,mul(I12[i],I12[j]))&mask_word).bit_count()&1:
                g.append((48,ctrl,a,b))

def diag_lin(g,q,scale,mask_word,ctrl):
    for i,a in enumerate(q):
        if (mul(scale,I12[i])&mask_word).bit_count()&1:g.append((32,ctrl,a))

def dot_w(k,other,scale,m,g):
    diag_dot(g,word(k),other,scale,m,C3)
    flip(g,C3)
    with_v(k,g,lambda:diag_dot(g,V,other,scale,m,C3))
    flip(g,C3)

def stream_phase(base,rematerialize):
    i,j=2,3
    p=base+equal()
    third_choice(i,p)
    det_fast(i,j,p,R0)
    fourth_choice(j,p)
    g=list(p)
    g.extend([(17,Z1),(33,C3,Z1),(33,C4,Z1)]) # Z1 = same
    for k,(x,mp,mn) in enumerate(PROBES):
        if rematerialize and k:
            det_fast(i,j,g,R0);det_fast(i,j,g,R0)
        # Nonpivot row: phase-only product contraction. No 12-bit copy.
        dot_w(x,R0,A[x]^A[i],mn,g)
        det_fast(i,x,g,R1)
        dot_w(j,R1,A[j]^A[i],mn,g)
        # Pivot row: linear in D3x if the chosen slot changed.
        flip(g,Z1)
        diag_lin(g,R1,A[x]^A[j],mp,Z1)
        flip(g,Z1)
        scale=mul(A[x]^A[j],A[x]^A[i])
        for q in (True,False):
            if not q:flip(g,C3)
            g.append((49,Z1,C3,Z2))
            if q:diag_lin(g,word(x),scale,mp,Z2)
            else:with_v(x,g,lambda:diag_lin(g,V,scale,mp,Z2))
            g.append((49,Z1,C3,Z2))
            if not q:flip(g,C3)
        det_fast(i,x,g,R1)
    g.extend([(33,C4,Z1),(33,C3,Z1),(17,Z1)])
    g.extend(reversed(p))
    return g

def test_stream(base,rows,p):
    ts=[]
    for mode in ('keep_across_four','redo_between_four'):
        ops=stream_phase(base,mode.startswith('redo'))
        t=save_tape(p,'four_point_phase_witness_'+mode,ops,Q)
        t['paid_ccz']=sum(o[0]==48 for o in ops)
        t['paid_executed']=t['paid_ccx']+t['paid_ccz']
        ks=km.Circuit.from_file(str(p/t['name']),format='kmb')
        ones=0
        for j in range(8):
            inp=rows[j*64:(j+1)*64];raw=pack(inp,Q)
            e=[]
            for S in inp:
                y=reference_y(S)
                v=0
                for x,mp,mn in PROBES:
                    r,_=expected(y,x)
                    v^=((r[70]&mp).bit_count()+(r[71]&mn).bit_count())&1
                ones+=v;e.append(bool(v))
            sim=km.Simulator(batch_size=64,counting_operations=True,seed=0x78ab+j)
            sim.use_same_registers_as(ks)
            q=[km.q(i) for i in range(Q)]
            sim.write_across_shots(q,raw);sim.do(ks)
            assert list(sim.read_across_shots(q,out=int))==raw
            assert list(sim.read_phase_flipped_across_shots())==e
            assert sim.operation_statistics().num_toffoli_like==64*t['paid_executed']
        t['negative_phase_shots']=ones
        ts.append(t)
    return {'tapes':ts,'test_phase_masks':list(PROBES),'native_shots_per_tape':512,
            'phase_or_restoration_errors':0,'scope':'fixed-phase witness only, not DQI mask',
            'roundtrip_paid_saved':ts[1]['paid_executed']-ts[0]['paid_executed']}

def forced_cases(rows):
    v=vanish(A)
    vp=[x if i%2==0 else 0 for i,x in enumerate(v[1:])]
    scale=[inv(mul(ev(vp,a),a)) for a in A]
    for k in range(1,17):
        y=[(19*j+83*k)&4095 for j in range(70)]
        y[0],y[1]=1,2
        t=A[2]^A[0]
        s=mul(3,DI)
        P=1^mul(s,t^D)
        assert P
        y[2]=mul(2,inv(P)) # v3=0, so the regular chart chooses A.
        if residual(y,3)[1]==0:y[3]^=1
        assert residual(y,3)[1]!=0
        assert expected(y,4)[1]==(1,0)
        raw=moments(A,[mul(z,f) for z,f in zip(y,scale)])
        assert reference_y(raw)==y
        rows[-k]=raw

def main():
    p=Path('artifacts');p.mkdir(exist_ok=True)
    base=raw_net()+center()
    rows,_=sets()
    forced_cases(rows)
    receipt={}
    # First untreated point and another point in the other 6-point coset.
    for x in (4,64):
        c=build(base,x)
        r=build(base,x,True)
        f=build(base,x,optimized=True)
        tapes=[save_tape(p,f'x{x}_{name}',g,Q) for name,g in (
            ('keepD',c),('keepD_inverse',list(reversed(c))),
            ('redoD',r),('redoD_inverse',list(reversed(r))),
            ('factored_keepD',f),('factored_keepD_inverse',list(reversed(f))))]
        div=test(rows,x,tapes,p)
        assert len(div)==4
        receipt[str(x)]={'tapes':tapes,'charts':div,'legal_shots':252,'synthetic_shots':260,
                         'native_shots_per_tape':512,'value_or_ancilla_or_restoration_errors':0,
                         'official_shots':0,
                         'forward_saved':tapes[2]['paid_ccx']-tapes[0]['paid_ccx'],
                         'roundtrip_saved':2*(tapes[2]['paid_ccx']-tapes[0]['paid_ccx']),
                         'factoring_roundtrip_saved':2*(tapes[0]['paid_ccx']-tapes[4]['paid_ccx']),
                         'total_roundtrip_saved':2*(tapes[2]['paid_ccx']-tapes[4]['paid_ccx'])}
    receipt['four_point_phase_witness']=test_stream(base,rows,p)
    receipt['module_sha256']=hashlib.sha256(Path(km.__file__).read_bytes()).hexdigest()
    (p/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))
if __name__=='__main__':main()
