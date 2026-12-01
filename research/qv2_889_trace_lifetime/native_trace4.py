"""QV2 #506 low-slack cache retirement overlay using exact trace gadget."""
import phase4 as P
CHART=[17,8,54,32,58,28]
def linear(b,qs,rows):
    for op,ids in P.lin_ops(list(range(len(qs))),rows):
        getattr(b,op.lower())(*(qs[i] for i in ids))
def emit_phase(b,km,n,mask):
    n=list(n);mask=list(mask);assert len(n)==len(mask)==6
    flags=b.alloc_bits(7);complement=b.alloc_bits(6);internal=b.alloc_bits(4)
    b.bit_store(flags,False);b.bit_store(complement,True);b.bit_store(internal,False)
    for i,m in enumerate(mask):
        b.push_condition(m);b.cx(True,complement[i]);b.bit_store(flags[6],True);b.pop_condition()
    for care,val,out in P.CUBES:
        lit=[mask[j] if val>>j&1 else complement[j] for j in range(6) if care>>j&1]
        for m in lit:b.push_condition(m)
        for j in range(6):
            if out>>j&1:b.bit_store(flags[j],True)
        for _ in lit:b.pop_condition()
    b.free(complement)
    for j,A in enumerate(P.SCALE):
        b.push_condition(flags[j]);linear(b,n,A);b.pop_condition()
    linear(b,n,P.TO)
    work=b.alloc_qubits(4);q=n+list(work)
    b.push_condition(flags[6])
    for op,ws,m in P.FIXED:
        a=[q[i] for i in ws]
        if op=='HMR':b.hmr(km.array(a),km.array([internal[m]]));continue
        if m is not None:b.push_condition(internal[m])
        getattr(b,op.lower())(*a)
        if m is not None:b.pop_condition()
    b.pop_condition()
    b.free(work);b.free(internal)
    linear(b,n,P.CHANGE)
    for j in reversed(range(6)):
        b.push_condition(flags[j]);linear(b,n,P.invert(P.SCALE[j]));b.pop_condition()
    b.free(flags)
def retire_first_norm(b,km,n,keep):
    from frontier_native import NORM,complete,inverse
    k=len(keep);ts,lin=NORM
    ms=[]
    for q in keep:
        m=b.alloc_bits(1);b.hmr(km.array([q]),m);ms.append(m)
    for j in range(k):
        b.push_condition(ms[j][0])
        for i,q in enumerate(n):
            if lin[j]>>i&1:b.z(q)
        b.pop_condition()
    for a,c,v in ts:
        targets=[j for j in range(k) if v>>j&1]
        if not targets:continue
        rows=complete(a,c,len(n));linear(b,n,rows)
        for j in targets:
            b.push_condition(ms[j][0]);b.cz(n[0],n[1]);b.pop_condition()
        linear(b,n,inverse(rows))
    for m in ms:b.free(m)
    if keep:b.free(km.array(keep))
def close_cache(b,km,n,iv,ticket):
    from frontier_native import close_cache as old
    k,keep,to,fr=ticket
    if k>=3:return old(b,km,n,iv,ticket)
    assert len(keep)==k and 0<=k<=2
    n=list(n);linear(b,list(iv),to)
    mask=b.alloc_bits(6);b.hmr(iv,mask);b.free(iv)
    retire_first_norm(b,km,n,keep)
    linear(b,n,P.invert(CHART))
    emit_phase(b,km,n,mask);b.free(mask)
    linear(b,n,fr)
