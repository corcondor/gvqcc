"""Exact Toeplitz value/adjoint replay, including singular coefficient matrices."""
import json
import time
from pathlib import Path
from importlib.metadata import version
import numpy as np
import kickmix as km
import toeplitz_pipeline as T
from verify_sparse_guard import reference_product

ROOT=Path(__file__).resolve().parent

def main():
    assert version('kickmix')=='1.0.0'
    n=17;N=512;rng=np.random.default_rng(20261129)
    A=rng.integers(0,4096,(n,N),dtype=np.uint16)
    B=rng.integers(0,4096,(n,N),dtype=np.uint16)
    Y=rng.integers(0,4096,(n,N),dtype=np.uint16)
    M=rng.integers(0,4096,(n,N),dtype=np.uint16)
    A[0,:128]=0;A[:,:8]=0;B[:,8:16]=0
    conv=np.zeros_like(A)
    for lane in range(N):
        for i in range(n):
            for j in range(n-i):conv[i+j,lane]^=reference_product(int(A[i,lane]),int(B[j,lane]))
    def pack(words):return ((words[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(-1,N).astype(bool)
    initial=rng.integers(0,2,(900,N),dtype=np.uint8).astype(bool)
    initial[:12*n]=pack(A);initial[12*n:24*n]=pack(B);initial[24*n:36*n]=pack(Y)
    initial[840:]=False
    target=initial.copy();target[24*n:36*n]=pack(Y^conv)
    mask=pack(M);ph=pack(Y^conv)&mask;expected_phase=np.bitwise_xor.reduce(ph,axis=0)
    q=km.array([km.q(i) for i in range(900)])
    masks=km.array([km.b(i) for i in range(12*n)])
    private=km.array([km.b(i) for i in range(12*n,12*n+14)])
    observer=T.phase_target(n);rows=[]
    for mode in ('schoolbook','interpolated','phase_only','routed'):
        c,info=T.compile_map(n,mode)
        assert int(c.operation_statistics().num_toffoli_like)==info['static_paid']
        for seed in (1701,9701,20261129):
            started=time.monotonic();sim=km.Simulator(batch_size=N,seed=seed,counting_operations=True)
            sim.use_same_registers_as(c);sim.write_across_shots(q,initial);sim.write_across_shots(masks,mask)
            sim.do(c)
            value_expected=initial if mode in ('phase_only','routed') else target
            assert np.array_equal(sim.read_across_shots(q),value_expected)
            assert not sim.read_across_shots(private).any()
            if mode in ('phase_only','routed'):
                # The direct adjoint supplies m*T(a)b. The untouched target's
                # m*Y phase must still be included for the same full contract.
                sim.do(observer)
            else:
                assert not sim.read_phase_flipped_across_shots().any()
                sim.do(observer);sim.do(c)
            assert np.array_equal(sim.read_across_shots(q),initial)
            assert np.array_equal(sim.read_across_shots(masks),mask)
            assert not sim.read_across_shots(private).any()
            assert np.array_equal(sim.read_phase_flipped_across_shots(),expected_phase)
            row=dict(**info,seed=seed,shots=N,singular_matrix_cases=128,
                value_phase_workspace_mask_private_errors=0,
                executed_paid=int(sim.operation_statistics().num_toffoli_like),
                seconds=time.monotonic()-started)
            rows.append(row);print(json.dumps(row),flush=True)
    expected_costs={'schoolbook':6426,'interpolated':1386,'phase_only':0,'routed':0}
    assert all(r['static_paid']==expected_costs[r['mode']] for r in rows)
    result=dict(scope='17-word exact Toeplitz components only; no full decoder splice or score',
        kickmix_version=version('kickmix'),multiplication_tensor_coefficient_checks=144,
        toeplitz_tensor_coefficient_checks=n**3,unique_inputs=N,rows=rows,
        limitation='Coefficient and RHS registers must remain live; phase-only form cannot replace a value consumer.')
    (ROOT/'toeplitz_pipeline_receipt.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
