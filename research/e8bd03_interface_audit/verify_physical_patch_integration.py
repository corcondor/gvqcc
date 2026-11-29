"""Apply the reset-preserving PR388 compiler to all ten received PR372 patches.

Tests arbitrary 900Q input states and arbitrary classical bits. This verifies
compiler equivalence on real replacement tapes; it does not prove the original
patch against its removed interval, nor splice or evaluate a complete decoder.
Run verify_reproduction_sources.py and verify_compactor_integration.py first.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import numpy as np
import kickmix as km
from sparse_guard import serialize
from verify_compactor_integration import registered,metadata

ROOT=Path(__file__).resolve().parent
SOURCE=ROOT.parent/'pr381_reproduction/pr372/observed'
WORK=ROOT/'donor_work/pr388-integration'

def main():
    exe=WORK/('compact-fixed.exe' if os.name=='nt' else 'compact-fixed')
    assert exe.is_file()
    q=km.array([km.q(i) for i in range(900)])
    rng=np.random.default_rng(20261129);shots=128;rows=[]
    for patch in sorted(SOURCE.glob('patch_*.txt')):
        with patch.open() as f:
            start,end,count,bits=map(int,next(f).split())
            gates=[]
            for line in f:
                op,a,b,t,bit,cond=map(int,line.split())
                gates.append((op,(a,b,t)[:(op&48)>>4],bit,cond))
        assert len(gates)==count
        gates.extend([(17,(899,),0,0),(17,(899,),0,0),
                      (66,(),bits-1,0),(66,(),bits-1,0)])
        raw=registered(serialize(gates,900,bits),range(900),range(bits))
        before=WORK/'physical-before.kmb';after=WORK/'physical-after.kmb'
        before.write_bytes(raw)
        with after.open('wb') as f:
            r=subprocess.run([str(exe),str(before),'--emit'],stdout=f,stderr=subprocess.PIPE,check=True)
        (ROOT/'logs'/f'physical-{patch.stem}.log').write_bytes(r.stderr)
        new=after.read_bytes();old_regs,old_ops=metadata(raw);new_regs,new_ops=metadata(new)
        assert old_regs==new_regs
        for op in (1,18,80,129,146,208):assert old_ops.count(op)==new_ops.count(op)
        circuits=[km.Circuit.from_file(p,format='kmb') for p in (before,after)]
        initial_q=rng.integers(0,2,(900,shots),dtype=np.uint8).astype(bool)
        initial_b=rng.integers(0,2,(bits,shots),dtype=np.uint8).astype(bool)
        bb=km.array([km.b(i) for i in range(bits)])
        for seed in (1701,9701,20261129):
            expected=None;costs=[]
            for c in circuits:
                s=km.Simulator(batch_size=shots,seed=seed,counting_operations=True)
                s.use_same_registers_as(c);s.write_across_shots(q,initial_q);s.write_across_shots(bb,initial_b);s.do(c)
                values=(s.read_across_shots(q),s.read_across_shots(bb),s.read_phase_flipped_across_shots())
                if expected is None:expected=values
                else:assert all(np.array_equal(a,b) for a,b in zip(expected,values)),(patch.name,seed)
                costs.append(int(s.operation_statistics().num_toffoli_like))
            assert costs[1]<=costs[0]
            row=dict(patch=patch.name,base_interval=[start,end],seed=seed,shots=shots,
                     qubits=900,declared_quantum_inputs=900,clean_workspace_assumed=0,
                     classical_bits=bits,before_instructions=len(old_ops),after_instructions=len(new_ops),
                     before_paid=int(circuits[0].operation_statistics().num_toffoli_like),
                     after_paid=int(circuits[1].operation_statistics().num_toffoli_like),
                     executed_paid_before=costs[0],executed_paid_after=costs[1],
                     value_phase_all_classical_bits_errors=0,
                     before_sha256=hashlib.sha256(raw).hexdigest(),after_sha256=hashlib.sha256(new).hexdigest())
            rows.append(row);print(json.dumps(row),flush=True)
        del initial_b,expected,values
    assert len(rows)==30
    receipt=dict(scope='Ten real PR372 replacement intervals compiled and paired locally; no full decoder splice',
                 source_commit='2bc58f851a5e74517058f8784d2fd0f0b504ab3e',
                 compiler='Pinned PR388 plus explicit RESET preservation',unique_inputs_per_patch=shots,
                 rows=rows,limitation='Original removed intervals and adopted full KMB remain unavailable locally.')
    (ROOT/'physical_patch_integration_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main()
