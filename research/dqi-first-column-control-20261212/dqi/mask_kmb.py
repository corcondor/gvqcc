"""Build and run standalone differential DQI mask operators, not a decoder.
Use mask_phase.kmb once before decoding, mask_words.kmb before and after
a separate weighted scan. This test does the entire intervening scan on CPU.
"""
from official_panel import *
import gc

F=np.arange(4096,dtype=np.int32)
EXA,LGA=np.asarray(EX,dtype=np.int32),np.asarray(LG,dtype=np.int32)
def mul(a,b):
    return np.where((a==0)|(b==0),0,EXA[LGA[a]+LGA[b]])
def powers_eval(f,x):
    r=0
    for a in reversed(f): r=mul(r,x)^a
    return r
T=(mul(F[:,None],1<<np.arange(12))[:,:,None]>>np.arange(12))&1
T=T.astype(np.uint8)
def lagrange_at():
    H=prod(range(1,71))
    P=[]
    for a in range(1,71):
        v=divide(H,a)
        c=inverse(m(a,value(v,a)))
        P.append([m(c,k) for k in v])
    return np.asarray(P,dtype=np.int32)

def build(path,phase,L):
    b=km.CircuitBuilder()
    Q=[q for i in range(70) for q in b.create_quantum_register(12,name='S'+str(i))]
    M=[k for i in range(4095) for k in b.create_classical_register(12,name='E'+str(i))]
    A=[M[12*LG[x]+j] for x in range(1,71) for j in range(12)]
    if phase:
        # T[c,j,k] is bit k of c * 2^j.
        i,h,j,k=np.nonzero(T[L])
        b.cz([A[t] for t in 12*i+k],[Q[t] for t in 12*h+j])
    else:
        W=list(b.alloc_bits(49140))
        xs=np.arange(71,4096)
        iu=EXA[4095-LGA[powers_eval(U,xs)]]
        coeff=np.stack([mul(powers_eval(f,xs),iu) for f in L]+[mul(EXA[4095-LGA[xs]],iu)],axis=1)
        for r in range(0,len(xs),32):
            h,i,j,k=np.nonzero(T[coeff[r:r+32]])
            idx=LGA[xs[r+h]]*12
            s=np.where(i==70,idx+840+k,12*i+k)
            controls=A+M
            b.cx([controls[t] for t in s],[W[t] for t in idx+j])
    c=b.finish_circuit()
    c.to_file(path,format='kmb')
    del c,b
    gc.collect()
    c=km.Circuit.from_file(path,format='kmb')
    vd.validate_registers(c,vd.ProblemSpecDQI.benchmark_instance())
    return c,dict(Q=c.num_qubits,bits=c.num_bits,ops=len(c),paid=int(c.operation_statistics().num_toffoli_like),
                  sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest())

def bench():
    L=lagrange_at()
    p,ps=build('mask_phase.kmb',True,L)
    w,ws=build('mask_words.kmb',False,L)
    q=km.array([km.q(i) for i in range(840)])
    mask=km.array([km.b(i) for i in range(49140)])
    work=km.array([km.b(49140+i) for i in range(49140)])
    rng=np.random.default_rng(20261212)
    spec=vd.ProblemSpecDQI.benchmark_instance()
    tables=vd.FieldTables(km.GF2Field(12))
    assert tables.antilog.tolist()==EX[:4095]
    tr,dual=dual_map()
    tr=np.array(tr)
    dual=np.array(dual)
    dual_to_mask=np.argsort(dual)
    xs=EXA[:4095]
    inv=np.where(xs>70,EXA[4095-LGA[mul(powers_eval(U,xs),xs)]],0)
    stats=Counter()
    for block in range(4):
        S,M,Y=vd.sample_shots(spec,tables,rng,256)
        qi=vd.to_bits(S,12)
        mi=vd.to_bits(M,12)
        sim=km.Simulator(batch_size=256,seed=37,counting_operations=True)
        sim.use_same_registers_as(w)
        sim.write_across_shots(q,qi)
        sim.write_across_shots(mask,mi)
        sim.do(p)
        sim.do(w)
        ph=sim.read_phase_flipped_across_shots()
        weighted=sim.read_across_shots(work).T.reshape(256,4095,12)@(1<<np.arange(12))
        # Independent check in trace coordinates over every mask word.
        G=np.bitwise_xor.reduce(mul(dual[M[:,LGA[1:71]]][:,:,None],L),axis=1)
        known_ph=np.bitwise_xor.reduce(tr[mul(G,S)],axis=1)
        stats['phase_operator_mismatch']+=int(np.sum(known_ph!=ph))
        for lo in range(0,256,32):
            gl=G[lo:lo+32]
            val=powers_eval(gl.T[:,:,None],xs[None,:])
            expected=dual_to_mask[mul(dual[M[lo:lo+32]]^mul(val,xs[None,:]),inv[None,:])]
            stats['wrong_weighted_words']+=int(np.sum(expected!=weighted[lo:lo+32]))
            stats['checked_words']+=int(expected.size)
        sim.do(w)
        stats['input_errors']+=int((sim.read_across_shots(q)!=qi).any(axis=0).sum())
        stats['public_errors']+=int((sim.read_across_shots(mask)!=mi).any(axis=0).sum())
        stats['workspace_errors']+=int(sim.read_across_shots(work).any(axis=0).sum())
        stats['total_measured_paid']+=int(sim.operation_statistics().num_toffoli_like)
        # Validate the phase these two operators would yield with an exact CPU decoder.
        for si,row,bit,y in zip(S,weighted,ph,Y):
            D,N,_=decode(si.tolist(),32)
            roots=xs[powers_eval(D,xs)==0].tolist()
            zs=[m(value(N,x),inverse(value(divide(D,x),x))) for x in roots]
            total=int(bit)^phase([int(row[LG[x]]) for x in roots],zs)
            stats['hybrid_phase_errors']+=int(total!=y)
            stats['shots']+=1
    print(json.dumps(dict(scope='Native mask operators only. CPU decoder and weighted scan. No full circuit or score.',
                          seed=20261212,phase_operator=ps,weighted_mask_operator=ws,results=stats),indent=2))
if __name__=='__main__': bench()
