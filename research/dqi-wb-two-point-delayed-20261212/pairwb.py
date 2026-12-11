"""DQI two-point WB block with delayed balanced-row evaluation (research)."""
import hashlib, json, random
from pathlib import Path
import kickmix as km
from wb70 import (A,I12,bits,mul,inv,vanish,ev,diag_cols,cross,control_xor,
                  raw_net,word,moments,pack,reference_y,kmb_write,parse,sim,
                  save_tape, ma, polmul, fold_add)

N=840
U=tuple(range(840,852))
V=tuple(range(852,864))
ANC=tuple(range(864,874))
EQ=874
PZERO=875
OUT=876
SELECT=(2,3,64,69)
D0=A[0]^A[1]
D0I=inv(D0)

def trans(src,dst,scale,g):
    cross(g,src,dst,diag_cols(scale))

def zero(g,x,target):
    g.extend((17,b) for b in x)
    control_xor(g,x,(target,),1,ANC)
    g.extend((17,b) for b in x)

def parity(g,coeff,dst):
    g.extend((17,dst[i]) for i in bits(coeff))

def center():
    a=[]
    for j in range(2,70):
        r=mul(A[j]^A[0],D0I) # z_j = y_j + p0 + r*(p0+p1)
        trans(word(0),word(j),1^r,a)
        trans(word(1),word(j),r,a)
    return a

def equal_flag():
    g=[]
    trans(word(0),U,1,g)
    trans(word(1),U,1,g)
    a=list(g)
    zero(a,U,EQ)
    a.extend(reversed(g))
    zero(a,word(0),PZERO)
    return a

def probe(j):
    # One requested residual of the second row, never a dense rewrite.
    x=A[j]
    t=x^A[0]
    D=mul(t,t^D0)
    r=mul(t^D0,D0I)
    g=[]
    trans(word(0),U,1^r,g)
    trans(word(1),U,r,g)
    # On equal anchors, the distinct-anchor B-row coefficient p falls
    # to D (p!=0) or 0 (p==0). Keep that change coherent.
    for i,p in enumerate(word(0)):
        g.append((49,p,EQ,U[i]))
    g.append((17,PZERO))
    control_xor(g,(EQ,PZERO),U,D,ANC)
    g.append((17,PZERO))
    # Add s^2 D, by GF(2)-linear maps from both input words.
    a=tuple(mul(mul(mul(D0I,w),mul(D0I,w)),D) for w in I12)
    cross(g,word(0),V,a)
    cross(g,word(1),V,a)
    for i,z in enumerate(word(j)):
        for k,u in enumerate(U):
            control_xor(g,(z,u),V,mul(I12[i],I12[k]),ANC)
    for i,p in enumerate(word(0)):
        control_xor(g,(p,EQ),V,mul(I12[i],D),ANC)
    control_xor(g,(EQ,PZERO),V,D,ANC)
    return g

def probe_net(js):
    g=equal_flag()
    for k,j in enumerate(js):
        h=probe(j)
        zero(g,word(j),OUT+2*k)
        g.extend(h)
        zero(g,V,OUT+2*k+1)
        g.extend(reversed(h))
    g.extend(reversed(equal_flag()))
    return g

def small_zero(g,x,t):
    chunks=[x[i:i+4] for i in range(0,12,4)]
    g.extend((17,q) for q in x)
    work=[]
    for h,part in enumerate(chunks):
        control_xor(work,part,(864+h,),1,(867,868))
    g.extend(work)
    control_xor(g,(864,865,866),(t,),1,(869,))
    g.extend(reversed(work))
    g.extend((17,q) for q in x)

def fourth_choice(i,j):
    # Requires pivot_net(i,j)'s first three pivot state.
    # After choosing B at i, A is always the lower rank and carries det.
    # After choosing A at i, A carries scaled old A and is lower iff equal.
    g0=[]
    trans(word(0),U,1,g0);trans(word(1),U,1,g0)
    e=list(g0);small_zero(e,U,EQ);e.extend(reversed(g0))
    a0,d0,q4=870,871,872
    det=tuple(range(877,889))
    flags=[]
    small_zero(flags,word(j),a0)
    small_zero(flags,det,d0)
    g=e+flags
    g.extend([(17,PIV),(17,d0),(49,PIV,d0,q4),(17,d0),(17,PIV),(17,a0)])
    control_xor(g,(PIV,a0,EQ),(q4,),1,ANC)
    g.append((17,EQ))
    control_xor(g,(PIV,a0,EQ,d0),(q4,),1,ANC)
    g.append((17,EQ))
    g.append((17,a0))
    g.extend(reversed(flags));g.extend(reversed(e))
    return g

def residual(y,j):
    p=y[0]
    s=mul(p^y[1],D0I)
    t=A[j]^A[0]
    z=y[j]^p^mul(s,t)
    D=mul(t,t^D0)
    B=(mul(p,y[1]) if s else (0 if p else D))
    P=(p^mul(s,t^D0) if s else (D if p else 0))
    return z,B^mul(P,y[j])

PIV=876
AZ=877
BZ=878

def pivot_net(i,j):
    # local return keeps the unchanged 840-bit representation plus
    # selected original row and one evaluated nonpivot row.
    g=equal_flag()
    h=probe(i)
    g.extend(h)
    zero(g,word(i),AZ)
    zero(g,V,BZ)
    # Selection normally equals Bzero (B lower rank). Equal anchors
    # flip to !Azero (A lower rank), including nonzero equality.
    g.append((33,BZ,PIV))
    g.append((33,EQ,PIV))
    g.append((49,EQ,AZ,PIV))
    g.append((49,EQ,BZ,PIV))
    zero(g,V,BZ)
    zero(g,word(i),AZ)
    # DOUT uses the two freed zero-test wires as its first two bits.
    # At this point the two flags are clean and never addressed again.
    g.extend(reversed(h))
    out=(AZ,BZ)+tuple(range(879,889))
    def dot(q,z):
        for i,a in enumerate(q):
            for j,b in enumerate(z):
                control_xor(g,(a,b),out,mul(I12[i],I12[j]),ANC)
    h=probe(j)
    g.extend(h)
    dot(word(i),V)
    g.extend(reversed(h))
    h=probe(i)
    g.extend(h)
    dot(word(j),V)
    g.extend(reversed(h))
    g.extend(reversed(equal_flag()))
    return g

def expected(y,js):
    p=y[0]
    s=mul(y[0]^y[1],D0I)
    c=mul(p,p^mul(s,D0))
    a=[y[0],y[1]]
    vals=[]
    for j in range(2,70):
        t=A[j]^A[0]
        D=mul(t,t^D0)
        z=y[j]^p^mul(s,t)
        a.append(z)
        # Independently evaluate polynomial rows in (B,P) coordinates.
        # A=(p+s*t,1); regular B=(c,p+s*(t+d)).
        # Equal nonzero anchors: B=(0,D). Equal zero anchors: B=(D,0).
        B=(c if s else (0 if p else D))
        P=(p^mul(s,t^D0) if s else (D if p else 0))
        b=B^mul(P,y[j])
        assert b==((mul(mul(s,s),D)^mul(P,z)) if s else (mul(D,y[j]) if p else D))
        if j in js:
            assert z or b # determinant nonzero at unprocessed points
            vals.append((int(z==0),int(b==0)))
    return a,vals

def sets():
    rng=random.Random(0x37B12C00)
    legal=[];truth=[]
    for w in range(36):
        for _ in range(7):
            pos=rng.sample(range(1,4096),w)
            e=[rng.randrange(1,4096) for _ in pos]
            legal.append(moments(pos,e));truth.append(vanish(pos))
    v=vanish(A)
    vp=[x if i%2==0 else 0 for i,x in enumerate(v[1:])]
    scales=[inv(mul(ev(vp,a),a)) for a in A]
    raw=[]
    for n in range(260):
        y=[rng.randrange(4096) for _ in A]
        if n<128:y[1]=y[0] # equal anchor, including zero and nonzero
        if 128<=n<192:y[0]=0
        if 192<=n<256:y[1]=0
        if n%4==0:y[0]=y[1]=0
        # force a zero first-row or second-row residual in selected chart,
        # including the P=0 cases where the requested B zero cannot exist.
        p=y[0];s=mul(p^y[1],D0I)
        for j in SELECT:
            t=A[j]^A[0];D=mul(t,t^D0)
            B=(mul(p,p^mul(s,D0)) if s else (0 if p else D))
            P=(p^mul(s,t^D0) if s else (D if p else 0))
            if n%3==0:y[j]=p^mul(s,t)
            if n%3==1 and P:y[j]=mul(B,inv(P))
        ss=moments(A,[mul(x,s) for x,s in zip(y,scales)])
        assert reference_y(ss)==y
        raw.append(ss)
    assert len(legal)==252 and len(raw)==260
    return legal+raw,truth

def row_basis(y):
    p=y[0]
    s=mul(p^y[1],D0I)
    D=vanish(A[:2])
    E=[p^mul(s,A[0]),s] if s else ([p] if p else [])
    row1=([1],E)
    if s:
        c=mul(p,y[1])
        row2=([p^mul(s,A[1]),s],[c] if c else [])
        factor=mul(s,s)
        ranks=(3,2)
    elif p:
        row2=(D,[])
        factor=p
        ranks=(1,4)
    else:
        row2=([],D)
        factor=1
        ranks=(0,5)
    d=fold_add(polmul(row1[0],row2[1]),polmul(row2[0],row1[1]))
    assert d==[mul(x,factor) for x in D]
    assert all(ev(B,a)==mul(ev(P,a),z) for P,B in (row1,row2) for a,z in zip(A[:2],y[:2]))
    def rank(R):return max([2*(len(R[0])-1),2*(len(R[1])-1)+1])
    assert ranks==tuple(map(rank,(row1,row2))) and (ranks[0]^ranks[1])&1
    return row1,row2,ranks

def continue_cpu(y):
    L0,L1,ranks=row_basis(y)
    a=[];b=[]
    for x,z in zip(A[2:],y[2:]):
        a.append(mul(ev(L0[0],x),z)^ev(L0[1],x))
        b.append(mul(ev(L1[0],x),z)^ev(L1[1],x))
    U,rs=ma(A[2:],a,b,ranks)
    r=U[0] if rs[0]<rs[1] else U[1]
    P,B=(fold_add(polmul(r[0],L0[j]),polmul(r[1],L1[j])) for j in range(2))
    assert P and len(B)<len(P) and all(ev(B,x)==mul(ev(P,x),z) for x,z in zip(A,y))
    v=inv(P[-1])
    return [mul(x,v) for x in P]

def main():
    p=Path('artifacts');p.mkdir(exist_ok=True)
    base=raw_net()+center()
    js=SELECT
    ops=base+probe_net(js)
    W=OUT+2*len(js)
    previous=base+pivot_net(2,3)
    extra=previous+fourth_choice(2,3)
    tapes=[save_tape(p,'wb70_two_point_deferred',base,N),
           save_tape(p,'wb70_two_point_and_four_queries',ops,W),
           save_tape(p,'wb70_two_point_and_four_queries_inverse',list(reversed(ops)),W),
           save_tape(p,'wb70_fourth_choice',extra,889),
           save_tape(p,'wb70_fourth_choice_inverse',list(reversed(extra)),889)]
    assert tapes[0]['paid_ccx']==0
    c0,c,cr,cp,cpr=[km.Circuit.from_file(str(p/t['name']),format='kmb') for t in tapes]
    _,decoded=parse(p/tapes[1]['name'])
    cases,truth=sets()
    div3={'choose_A':0,'nonpivot_zero_at_fourth':0,'fourth_choose_A':0}
    diversity={'equal_anchors':0,'nonzero_equal_anchors':0,'A_zero':0,'B_zero':0}
    for batch in range(8):
        rows=cases[64*batch:64*(batch+1)]
        ys=[reference_y(s) for s in rows]
        inp=pack(rows,W)
        yy=[];masks=[0]*(2*len(js))
        for lane,y in enumerate(ys):
            out,queries=expected(y,js);yy.append(out)
            row_basis(y)
            if 64*batch+lane<len(truth):assert continue_cpu(y)==truth[64*batch+lane]
            diversity['equal_anchors']+=int(y[0]==y[1])
            diversity['nonzero_equal_anchors']+=int(y[0]==y[1]!=0)
            for k,(za,zb) in enumerate(queries):
                diversity['A_zero']+=za;diversity['B_zero']+=zb
                masks[k*2]|=za<<lane;masks[k*2+1]|=zb<<lane
        pred=pack(yy,W)
        pred[OUT:OUT+2*len(js)]=masks
        by=inp.copy()
        sim(decoded,by,(1<<64)-1)
        assert by==pred
        sim(list(reversed(decoded)),by,(1<<64)-1)
        assert by==inp
        for circuit,n,want,back in [(c0,N,pred[:N],None),(c,W,pred,cr)]:
            nat=km.Simulator(batch_size=64,counting_operations=True,seed=0x37C0+batch)
            nat.use_same_registers_as(circuit)
            qs=[km.q(i) for i in range(n)]
            nat.write_across_shots(qs,inp[:n])
            nat.do(circuit)
            assert list(nat.read_across_shots(qs,out=int))==want
            assert not nat.read_phase_flipped_across_shots().any()
            paid=tapes[1 if back else 0]['paid_ccx']
            assert nat.operation_statistics().num_toffoli_like==64*paid
            if back:
                nat.do(back)
                assert list(nat.read_across_shots(qs,out=int))==inp
                assert not nat.read_phase_flipped_across_shots().any()
                assert nat.operation_statistics().num_toffoli_like==128*paid
        pred3=pack(yy,889)
        for lane,y in enumerate(ys):
            a3,b3=residual(y,2)
            a4,b4=residual(y,3)
            side=int(a3!=0) if y[0]==y[1] else int(b3==0)
            det=mul(a3,b4)^mul(b3,a4)
            # Cross-check the actual third matrix against independent
            # MA leaf; scaling convention only changes a nonzero factor.
            L0,L1,ranks=row_basis(y)
            _,rs=ma(A[2:3],[a3],[b3],ranks)
            assert rs==(ranks[0]+2*side,ranks[1]+2*(1-side))
            div3['choose_A']+=side
            div3['nonpivot_zero_at_fourth']+=int(det==0)
            pred3[PIV]|=side<<lane
            T,rr=ma(A[2:4],[a3,a4],[b3,b4],ranks)
            u4,v4=((mul(A[2]^A[3],a4),det) if side else (det,mul(A[2]^A[3],b4)))
            fourth=int(bool(u4) and (not v4 or rs[0]<rs[1]))
            assert rr==(rs[0]+2*fourth,rs[1]+2*(1-fourth))
            pred3[872]|=fourth<<lane
            div3['fourth_choose_A']+=fourth
            for b in bits(det):pred3[PIV+1+b]|=1<<lane
        nat=km.Simulator(batch_size=64,counting_operations=True,seed=0x37d0+batch)
        nat.use_same_registers_as(cp)
        qs=[km.q(i) for i in range(889)]
        raw=pack(rows,889)
        nat.write_across_shots(qs,raw)
        nat.do(cp)
        assert list(nat.read_across_shots(qs,out=int))==pred3
        assert not nat.read_phase_flipped_across_shots().any()
        nat.do(cpr)
        assert list(nat.read_across_shots(qs,out=int))==raw
        assert not nat.read_phase_flipped_across_shots().any()
        assert nat.operation_statistics().num_toffoli_like==128*tapes[3]['paid_ccx']
    rec={'tapes':tapes,'module_sha256':hashlib.sha256(Path(km.__file__).read_bytes()).hexdigest(),
         'method':'pinned raw WB linear front plus two-anchor graph basis; four lazy coherent zero queries',
         'native_shots':len(cases),'legal_all_weight':252,'synthetic_branch_controls':260,'cpu_completion_68_pts':252,
         'disjoint_queries':list(js),'third_pivot_tape_paid':sum(o[0]==49 for o in previous),'fourth_choice_incremental_paid':sum(o[0]==49 for o in extra[len(previous):]),'third_pivot_cases':div3,'case_counts':diversity,
         'forward_projection_or_ancilla_errors':0,'reverse_errors':0,'phase_errors':0,'official_shots':0}
    (p/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps(rec,indent=2))
if __name__=='__main__':main()
