"""Coherent quotient-retaining monic division on a single 840-qubit bank.

This is a fixed-degree Euclidean building block, NOT the 70-word Padé transform.
No quantum coefficient is measured; divisor/quotient are retained reversibly.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import hashlib,json,sys,time
from pathlib import Path
import numpy as np
import kickmix as km

def gates_for_mul(gf,method):
    gates=[]
    if method=='rank42':
        tensor=json.loads(Path(__file__).with_name('rank42.json').read_text())
        assert tensor['modulus']==gf.modulus
        terms=tensor['terms'];assert len(terms)==42
        for i in range(12):
            for j in range(12):
                value=0
                for mask,z in terms:
                    if mask>>i&1 and mask>>j&1:value^=z
                assert value==gf.mul(1<<i,1<<j)
        for mask,z in terms:
            left=[i for i in range(12) if mask>>i&1]
            right=[12+i for i in range(12) if mask>>i&1]
            targets=[24+i for i in range(12) if z>>i&1]
            a,b,t=left[0],right[0],targets[0]
            prepare=[('CX',i,a) for i in left[1:]]+[('CX',i,b) for i in right[1:]]
            fanout=[('CX',t,i) for i in targets[1:]]
            gates+=prepare+fanout+[('CCX',a,b,t)]+list(reversed(fanout))+list(reversed(prepare))
        return gates
    assert method=='schoolbook144'
    for i in range(12):
        for j in range(12):
            bits=[k for k in range(12) if gf.mul(1<<i,1<<j)>>k&1]
            t=bits[0]
            # Conjugate by fanout on dirty output: works for arbitrary z.
            gates += [('CX',24+t,24+k) for k in bits[1:]]
            gates += [('CCX',i,12+j,24+t)]
            gates += [('CX',24+t,24+k) for k in reversed(bits[1:])]
    return gates

def simulate_scalar(gates,state):
    for g in gates:
        if g[0]=='CX':state[g[2]]^=state[g[1]]
        else:state[g[3]]^=state[g[1]]&state[g[2]]

def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    method=sys.argv[2] if len(sys.argv)>2 else 'rank42'
    gf=km.GF2Field(12);template=gates_for_mul(gf,method)
    product_paid=sum(g[0]=='CCX' for g in template)
    total_paid=306*product_paid
    # Exhaustive bilinear basis check, with all dirty-output basis vectors.
    checked=0
    for i in range(12):
        for j in range(12):
            for z in [0,*[1<<k for k in range(12)],4095]:
                s=[(v>>k)&1 for v in [1<<i,1<<j,z] for k in range(12)]
                simulate_scalar(template,s)
                vals=[sum(s[12*n+k]<<k for k in range(12)) for n in range(3)]
                assert vals==[1<<i,1<<j,z^gf.mul(1<<i,1<<j)]
                checked+=1
    # D has degree <=34; implicit divisor is X^17 + B_16 X^16 + ... + B_0.
    # B_17..B_34 are untouched spectator data, not asserted to be zero.
    builder=km.CircuitBuilder()
    d=list(builder.create_quantum_register(420,'D'))
    b=list(builder.create_quantum_register(420,'B'))
    sequence=[]
    for shift in reversed(range(18)):
        for j in range(17):
            refs=d[12*(17+shift):12*(18+shift)]+b[12*j:12*(j+1)]+d[12*(j+shift):12*(j+shift+1)]
            for gate in template:
                args=[refs[i] for i in gate[1:]]
                if gate[0]=='CX':builder.cx(*args)
                else:builder.ccx(*args)
                sequence.append((gate[0],args))
    forward=builder.finish_circuit()
    assert int(forward.operation_statistics().num_toffoli_like)==total_paid
    invbuilder=km.CircuitBuilder()
    invbuilder.create_quantum_register(420,'D');invbuilder.create_quantum_register(420,'B')
    for kind,args in reversed(sequence):
        if kind=='CX':invbuilder.cx(*args)
        else:invbuilder.ccx(*args)
    inverse=invbuilder.finish_circuit()
    # Preserve spectator high bits in the actual metadata as well.
    for label,circuit in [('packed_division',forward),('packed_division_inverse',inverse)]:
        circuit.to_file(out/(label+'.kmb'),format='kmb')
    n=2048;rng=np.random.default_rng(2026113020)
    values=rng.integers(0,4096,size=(70,n),dtype=np.int64)
    values[:,0]=0;values[:,1]=4095
    expected=values.copy()
    for shift in reversed(range(18)):
        q=expected[17+shift].copy()
        for j in range(17):
            expected[shift+j]^=np.array([gf.mul(int(a),int(v)) for a,v in zip(q,values[35+j])])
    def bits(v):return ((v[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(840,n).astype(bool)
    original_bits=bits(values);expected_bits=bits(expected)
    refs=km.array([km.q(i) for i in range(840)])
    sim=km.Simulator(batch_size=n,seed=2026113021,counting_operations=True,debug_print=False)
    sim.use_same_registers_as(forward);sim.write_across_shots(refs,original_bits)
    started=time.monotonic();sim.do(forward)
    assert np.array_equal(sim.read_across_shots(refs),expected_bits)
    assert not sim.read_phase_flipped_across_shots().any()
    paid=[int(sim.operation_statistics(i).num_toffoli_like) for i in range(n)]
    assert min(paid)==max(paid)==total_paid
    sim.do(inverse)
    assert np.array_equal(sim.read_across_shots(refs),original_bits)
    assert not sim.read_phase_flipped_across_shots().any()
    receipt=dict(scope='fixed monic degree-17 packed division; NOT complete Padé conversion',
        quantum_width=forward.num_qubits,ancillas=0,hmr=0,shots=n,
        operations=len(forward),static_paid=total_paid,executed_paid_each_direction=total_paid,
        multiplication_method=method,multiplication_paid=product_paid,
        value_errors=0,phase_errors=0,restoration_errors=0,bilinear_basis_checks=checked,
        retained_quotient_words=18,retained_remainder_words=17,retained_divisor_words=17,
        preserved_spectator_words=18,degree_is_quantum_controlled=False,
        seconds=time.monotonic()-started,
        hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.glob('packed*.kmb')})
    assert forward.num_qubits==840
    (out/'packed_division.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)

if __name__=='__main__':main()
