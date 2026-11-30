"""Run the unchanged serialized phase kernel through Native KickMix.

Inputs are quotient coordinates prepared classically. This is NOT an official
syndrome-to-phase DQI verification. Check every quantum and classical output.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import hashlib, importlib.metadata, json, struct, sys, time
from pathlib import Path
import numpy as np
import kickmix as km

def digest(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main():
    circuit_path,case_path,output=map(Path,sys.argv[1:])
    start=time.monotonic()
    assert digest(circuit_path)=='26c4f50566f9c6561b313017c49ddce6b7ea759696a890022f1df545daf7e3cc'
    c=km.Circuit.from_file(circuit_path,format='kmb')
    assert (c.num_qubits,c.num_bits,len(c))==(863,49141,23533965)
    static_paid=int(c.operation_statistics().num_toffoli_like)
    assert static_paid==45045
    field=km.GF2Field(12)
    assert field.modulus==0x1053 and field.primitive_element==2
    qrefs=km.array([km.q(i) for i in range(863)])
    bref=km.array([km.b(i) for i in range(49141)])
    results=[]
    with case_path.open('rb') as f:
        groups,nq,nb=struct.unpack('<III',f.read(12)); assert nq==840 and nb==49141
        for group in range(groups):
            n,seed=struct.unpack('<IQ',f.read(12)); assert 0<n<=512
            def take(words):
                a=np.frombuffer(f.read(words*64),dtype=np.uint8).reshape(words,64)
                return np.unpackbits(a,axis=1,bitorder='little')[:,:n].astype(bool)
            q,b,want,phi=take(nq),take(nb),take(nq),take(1)[0]
            sim=km.Simulator(batch_size=n,seed=seed,counting_operations=True,debug_print=False)
            sim.use_same_registers_as(c)
            sim.write_across_shots(km.array([km.q(i) for i in range(nq)]),q)
            sim.write_across_shots(bref,b)
            sim.do(c)
            actual=sim.read_across_shots(qrefs)
            errors=dict(value_errors=int((actual[:840]!=want).any(axis=0).sum()),
                work_errors=int(actual[840:].any(axis=0).sum()),
                phase_errors=int((sim.read_phase_flipped_across_shots()!=phi).sum()),
                classical_errors=int((sim.read_across_shots(bref)!=b).any(axis=0).sum()))
            paid=[int(sim.operation_statistics(i).num_toffoli_like) for i in range(n)]
            item=dict(group=group,shots=n,seed=seed,paid_sum=sum(paid),paid_min=min(paid),paid_max=max(paid),**errors)
            results.append(item);print(json.dumps(item),flush=True)
            assert not any(errors.values()),item
            assert min(paid)==max(paid)==45045
        assert not f.read(1)
    receipt=dict(scope='Native KickMix phase component only; classical PA preparation; not official full DQI',
        shots=sum(r['shots'] for r in results),quantum_width=c.num_qubits,operations=len(c),
        static_paid=static_paid,mean_executed_paid=45045,circuit_sha256=digest(circuit_path),
        fixtures_sha256=digest(case_path),kickmix_version=importlib.metadata.version('kickmix'),
        kickmix_binary_sha256=digest(km.__file__),field_modulus=hex(field.modulus),primitive_element=2,
        public_mask_mapping='M[12*j+b] = official E_j bit b; x_j=2^j in GF(4096)',
        groups=results,seconds=time.monotonic()-start)
    output.write_text(json.dumps(receipt,indent=2)+'\n')

if __name__=='__main__': main()
