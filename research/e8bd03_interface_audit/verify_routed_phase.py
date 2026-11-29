# Adapted from pinned parallel branch 3af04472b5f3ad3791cc39f09e17670198cbbc8c.
# Original source and hashes: evidence/parallel-v110/changed_sources.zip.
"""Compare native KickMix output to exact field arithmetic and the #387 tape."""
import hashlib
import json
from importlib.metadata import version
import numpy as np
import kickmix as km
from routed_phase import compile_grouped
from routed_phase_coin_compatible import components
from toeplitz_pipeline import compile_map, phase_target

def reference_product(a,b):
    p=0
    for i in range(12):
        if (b>>i)&1:p^=a<<i
    for i in range(22,11,-1):
        if (p>>i)&1:p^=0x1053<<(i-12)
    return p

def main():
    assert version("kickmix")=="1.0.0"
    n,N=17,512
    rng=np.random.default_rng(20261129)
    # Match the input generation in #387. The separate reference performs
    # carryless multiply followed by full-width polynomial reduction.
    A,B,Y,M=[rng.integers(0,4096,(n,N),dtype=np.uint16) for _ in range(4)]
    A[0,:128]=0;A[:,:8]=0;B[:,8:16]=0
    conv=np.zeros_like(A)
    for k in range(n):
        for i in range(k+1):
            for lane in range(N):
                conv[k,lane]^=reference_product(int(A[i,lane]),int(B[k-i,lane]))
    def pack(x):
        return ((x[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(-1,N).astype(bool)
    q0=rng.integers(0,2,(900,N),dtype=np.uint8).astype(bool)
    q0[:12*n]=pack(A);q0[12*n:24*n]=pack(B);q0[24*n:36*n]=pack(Y)
    # Give both modes the baseline's workspace convention. Independently test that
    # Grouped leaves even dirty quantum work wires unchanged.
    q0[840:]=False
    masks=pack(M)
    expected=np.logical_xor.reduce(pack(conv)&masks,axis=0)
    q=km.array([km.q(i) for i in range(900)])
    m=km.array([km.b(i) for i in range(12*n)])
    private=km.array([km.b(i) for i in range(12*n,12*n+14)])
    observer=phase_target(n)
    circuits=[compile_map(n,"phase_only"),compile_grouped(n),compile_grouped(n,routed=True)]
    rows=[]
    for circ,info in circuits:
        for seed in (1701,9701,20261129):
            sim=km.Simulator(batch_size=N,seed=seed,counting_operations=True)
            sim.use_same_registers_as(circ)
            sim.write_across_shots(q,q0);sim.write_across_shots(m,masks);sim.do(circ)
            assert np.array_equal(sim.read_across_shots(q),q0)
            assert np.array_equal(sim.read_across_shots(m),masks)
            assert not sim.read_across_shots(private).any()
            assert np.array_equal(sim.read_phase_flipped_across_shots(),expected)
            sim.do(observer)
            assert np.array_equal(sim.read_phase_flipped_across_shots(),np.logical_xor.reduce(pack(Y^conv)&masks,axis=0))
            stats=sim.operation_statistics()
            assert stats.num_toffoli_like==0
            rows.append(dict(**info,seed=seed,shots=N,all_outputs_and_phase_match=True,executed_paid=0))
    c=circuits[-1][0]
    q0[840:]=rng.integers(0,2,(60,N),dtype=np.uint8).astype(bool)
    sim=km.Simulator(batch_size=N,seed=1137,counting_operations=True)
    sim.use_same_registers_as(c);sim.write_across_shots(q,q0);sim.write_across_shots(m,masks);sim.do(c)
    assert np.array_equal(sim.read_across_shots(q),q0) and np.array_equal(sim.read_phase_flipped_across_shots(),expected)
    envelope=[]
    baseline,compact=components(n)
    q0[840:899]=False;q0[899]=True
    priv=km.array([km.b(i) for i in range(12*n,12*n+14)])
    probe=km.array([km.b(12*n+14)])
    yphase=np.logical_xor.reduce(pack(Y^conv)&masks,axis=0)
    for seed in (1701,9701,20261129):
        p0=None
        for name,(c,info) in (("value_round_trip",baseline),("phase_with_coin_consumption",compact)):
            sim=km.Simulator(batch_size=N,seed=seed,counting_operations=True)
            sim.use_same_registers_as(c);sim.write_across_shots(q,q0);sim.write_across_shots(m,masks);sim.do(c)
            qwant=q0.copy();qwant[899]=False
            assert np.array_equal(sim.read_across_shots(q),qwant)
            assert np.array_equal(sim.read_across_shots(m),masks)
            assert not sim.read_across_shots(priv).any()
            observed=sim.read_across_shots(probe)[0]
            assert np.array_equal(sim.read_phase_flipped_across_shots(),yphase^observed)
            if p0 is None:p0=observed
            else:assert np.array_equal(p0,observed)
            paid=int(sim.operation_statistics().num_toffoli_like)
            assert paid==info['static_paid']*N
            envelope.append(dict(mode=name,seed=seed,shots=N,executed_paid=paid,
                                 observable_next_hmr_agrees=True,**info))
    print(json.dumps(dict(scope="exact component replay, no complete decoder improvement",
                          sdk=version("kickmix"),phase_digest=hashlib.sha256(np.packbits(expected).tobytes()).hexdigest(),
                          rows=rows,dirty_workspace_pair=512,coin_compatible=envelope),indent=2))

if __name__=="__main__":main()
