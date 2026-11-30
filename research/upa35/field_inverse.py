"""Totalized coherent GF4096 inversion in place, using 48 clean work qubits.

An Itoh--Tsujii addition chain is reversibly pebbled. Zero maps to zero.
This scalar operation is NOT inversion of a polynomial modulo P.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import json,sys,hashlib
from pathlib import Path
import numpy as np
import kickmix as km

def fanout(controls,target,vector):
    bits=[target+i for i in range(12) if vector>>i&1]
    if not bits:return []
    t=bits[0];cx=[('CX',t,b) for b in bits[1:]]
    op=('CX',controls[0],t) if len(controls)==1 else ('CCX',*controls,t)
    return cx+[op]+list(reversed(cx))

def quadratic(gf,source,target,k):
    # x^(1+2^k) in algebraic normal form. Boolean diagonal terms are linear.
    result=[];frob=[gf.pow(1<<j,1<<k) for j in range(12)]
    for i in range(12):
        result+=fanout([source+i],target,gf.mul(1<<i,frob[i]))
        for j in range(i+1,12):
            coefficient=gf.mul(1<<i,frob[j])^gf.mul(1<<j,frob[i])
            result+=fanout([source+i,source+j],target,coefficient)
    return result

def bilinear(gf,left,right,target,kl,kr,terms):
    result=[]
    def pull(mask,k):
        return [j for j in range(12) if (mask&gf.pow(1<<j,1<<k)).bit_count()&1]
    for mask,vector in terms:
        a,b=pull(mask,kl),pull(mask,kr)
        prepare=[('CX',left+j,left+a[0]) for j in a[1:]]
        prepare +=[('CX',right+j,right+b[0]) for j in b[1:]]
        result+=prepare+fanout([left+a[0],right+b[0]],target,vector)+list(reversed(prepare))
    return result

def compute_inverse(gf,x,t1,z,t3,t4,terms):
    """Clean-input out-of-place inverse; leaves only z=inv(x)."""
    q=lambda a,b,k:quadratic(gf,a,b,k)
    mul=lambda a,b,c,k,l:bilinear(gf,a,b,c,k,l,terms)
    # z is temporarily x^15, then cleared before receiving the inverse.
    # t1=x^3, t3=x^255, t4=x^1023. At most four 12-bit work words are live.
    compute=q(x,t1,1)+q(t1,z,2)+q(z,t3,4)+mul(t3,t1,t4,0,8)
    compute+=list(reversed(q(t1,z,2)))
    compute+=mul(t4,x,z,2,1)
    compute+=list(reversed(mul(t3,t1,t4,0,8)))
    compute+=q(t1,t4,2)+list(reversed(q(t4,t3,4)))
    compute+=list(reversed(q(t1,t4,2)))+list(reversed(q(x,t1,1)))
    return compute

def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    gf=km.GF2Field(12);terms=json.loads(Path(__file__).with_name('rank42.json').read_text())['terms']
    x,t1,z,t3,t4=0,840,852,864,876
    compute=compute_inverse(gf,x,t1,z,t3,t4,terms)
    swaps=[('SWAP',x+i,z+i) for i in range(12)]
    gates=compute+swaps+list(reversed(compute))
    builder=km.CircuitBuilder();builder.create_quantum_register(840,'DATA');builder.create_quantum_register(48,'WORK')
    for kind,*ids in gates:
        refs=[km.q(i) for i in ids]
        if kind=='CX':builder.cx(*refs)
        elif kind=='CCX':builder.ccx(*refs)
        else:builder.swap(*refs)
    c=builder.finish_circuit();assert c.num_qubits==888
    path=out/'field_inverse888.kmb';c.to_file(path,format='kmb')
    n=4096;rng=np.random.default_rng(2026113030)
    input_bits=rng.integers(0,2,size=(840,n),dtype=np.uint8).astype(bool)
    input_bits[:12]=(np.arange(n)[None,:]>>np.arange(12)[:,None])&1
    expected=input_bits.copy();inverses=np.array([gf.invert(i) if i else 0 for i in range(n)])
    expected[:12]=(inverses[None,:]>>np.arange(12)[:,None])&1
    sim=km.Simulator(batch_size=n,seed=2026113031,counting_operations=True,debug_print=False)
    sim.use_same_registers_as(c)
    sim.write_across_shots(km.array([km.q(i) for i in range(840)]),input_bits)
    sim.do(c);refs=km.array([km.q(i) for i in range(888)])
    actual=sim.read_across_shots(refs)
    assert np.array_equal(actual[:840],expected) and not actual[840:].any()
    assert not sim.read_phase_flipped_across_shots().any()
    paid=[int(sim.operation_statistics(i).num_toffoli_like) for i in range(n)]
    static=int(c.operation_statistics().num_toffoli_like)
    assert min(paid)==max(paid)==static
    sim.do(c);actual=sim.read_across_shots(refs)
    assert np.array_equal(actual[:840],input_bits) and not actual[840:].any()
    assert not sim.read_phase_flipped_across_shots().any()
    receipt=dict(scope='scalar GF4096 inverse, zero maps to zero; NOT polynomial inverse or full Padé',
        quantum_width=888,data_qubits=840,clean_workspace_qubits=48,hmr=0,
        static_paid=static,executed_paid=static,operations=len(c),
        exhaustive_field_inputs=4096,spectator_qubits=828,value_errors=0,work_errors=0,
        phase_errors=0,involution_errors=0,raw_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    (out/'field_inverse.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))

if __name__=='__main__':main()
