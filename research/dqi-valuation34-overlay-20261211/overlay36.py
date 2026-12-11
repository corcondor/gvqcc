"""PR #303 length-36 overlay for the fixed valuation-34 chart.
Run from the donor archive's hgcd301 directory with KickMix 1.0.0.
Precondition: prefix S1..S34 all zero, U0=S35!=0. No guard or phase oracle.
Physical output uses U0 at word 34 and the 35 nonconstant coefficients
of C=(U/U0)^(-1) at words 35..69. C0=1 is implicit. No second bank.
"""
from series_inverse import *

N=36
FIXTURE=[1,2119,424,1957,2498,148,2948,353,989,3288,1081,1355,3279,1277,2668,1110,3168,3055,2817,3028,1088,380,1152,3028,615,2899,1961,421,651,3046,3674,1184,214,3709,3749,2944]
ROOTS=[315,2369,3497,2148,618,1792,1406,2169,2363,659,91,1558,3696,3883,1262,2168,2924,3400,1347,626,240,58,1356,3796,2308,952,2108,3563,3211,579,1993,3616,3206,3551,3809]

def build(reverse=False,block=8,group=4):
    cb=km.CircuitBuilder();cb.set_max_qubits(889)
    W=[list(cb.create_quantum_register(12,f'S{i+1}')) for i in range(70)]
    P=W[34:]; s=P[0]
    # Borrow from the 34 guaranteed-zero words, not extra physical registers.
    bank=[q for word in W[:4] for q in word]
    r,w=bank[:12],bank[12:30]
    mb=list(cb.alloc_bits(30))
    def scale_tail(divide):
        lower(cb,inv_kernel(False),s+r+w,mb)
        for p in P[1:]:
            lower(cb,scale_kernel(divide),s+r+p+w[:12],mb)
        lower(cb,inv_kernel(True),s+r+w,mb)
    if not reverse:
        scale_tail(True)
    for k in (2,4,16):
        # power_block has an implicit constant 1, with no access to P[0].
        power_block(cb,P,k,bank,block,group)
    if reverse:
        scale_tail(False)
    cb.free(arr(mb))
    return cb.finish_circuit()

def ref_overlay(U):
    c=ref([1]+[F.div(a,U[0]) for a in U[1:]])
    return [U[0]]+c[1:]

def check_exact_chart(U):
    P=[1]+ref_overlay(U)[1:]
    prod=[0]*36
    for k in range(36):
        for i in range(k+1):
            prod[k]^=F.mul(P[i],U[k-i])
    assert prod==[U[0]]+[0]*35
    for x in ROOTS:
        t=0
        for p in reversed(P):
            t=F.mul(t,F.inv(x))^p
        assert not t

def test_overlay(f,rev,ins,outs):
    allq=km.array([km.q(i) for i in range(840)])
    input_words,output_words=bitarray(ins),bitarray(outs)
    errors=np.zeros(8,dtype=int)
    paid=[0,0]; shots=0
    for seed in (9,97):
        for i in range(0,len(ins),64):
            n=min(64,len(ins)-i)
            sim=km.Simulator(batch_size=n,seed=seed+i,debug_print=False,counting_operations=True)
            sim.use_same_registers_as(f)
            sim.write_across_shots(allq,input_words[:,i:i+n])
            for k,(c,expected) in enumerate(((f,output_words),(rev,input_words))):
                prior=int(sim.operation_statistics().num_toffoli_like)
                sim.do(c)
                paid[k]+=int(sim.operation_statistics().num_toffoli_like)-prior
                observed=sim.read_across_shots(allq)
                errors[4*k]+=np.any(observed[408:]!=expected[408:,i:i+n],axis=0).sum()
                errors[4*k+1]+=np.any(observed[:408],axis=0).sum()
                errors[4*k+2]+=np.asarray(sim.read_phase_flipped_across_shots()).sum()
                cbits=km.array([km.b(j) for j in range(c.num_bits)])
                errors[4*k+3]+=np.any(sim.read_across_shots(cbits),axis=0).sum()
            shots+=n
    assert not any(errors),errors
    return dict(shots=shots,errors=errors.tolist(),mean_paid_each=[v/shots for v in paid])

if __name__=='__main__':
    rng=random.Random(20261211)
    targeted=[[F.mul(x,a) for x in FIXTURE] for a in (1,2,3,19,4095)]
    for a in targeted:check_exact_chart(a)
    data=targeted+[[rng.randrange(1,4096)]+[rng.randrange(4096) for _ in range(35)] for _ in range(187)]
    ins=[[0]*34+a for a in data];outs=[[0]*34+ref_overlay(a) for a in data]
    block=int(sys.argv[1]) if len(sys.argv)>1 else 8
    group=int(sys.argv[2]) if len(sys.argv)>2 else 4
    f,r=build(False,block,group),build(True,block,group)
    assert f.num_qubits==r.num_qubits==840
    pf,pr=Path('overlay36_f.kmb'),Path('overlay36_r.kmb')
    fm,rm=metrics(f,pf),metrics(r,pr)
    f=km.Circuit.from_file(str(pf),format='kmb')
    r=km.Circuit.from_file(str(pr),format='kmb')
    rec=dict(block=block,group=group,guarded_syndrome_cases=len(targeted),random_suffixes=187,
        forward=fm,reverse=rm,**test_overlay(f,r,ins,outs))
    print(json.dumps(rec,indent=2))
