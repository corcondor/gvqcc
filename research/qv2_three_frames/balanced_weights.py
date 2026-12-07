"""Paired full-oracle test with exactly 64 samples at each error weight 0..35."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import kickmix as km
from importlib.metadata import version

BATCH = 256
WEIGHTS = np.tile(np.arange(36), 64)
DATA_SEED = 202612071659
COIN_SEED = 202612071813
assert version('kickmix') == '1.0.0'

def field():
    powers = np.zeros(4095,dtype=np.int32)
    x = 1
    for i in range(len(powers)):
        powers[i] = x
        x <<= 1
        if x & 4096:
            x ^= 0x1053
    assert x == 1 and len(set(powers)) == 4095
    logs = np.zeros(4096,dtype=np.int32)
    logs[powers] = np.arange(len(powers))
    return powers, logs

def run(path):
    circuit = km.Circuit.from_file(str(path),format='kmb')
    regs = circuit.register_data
    syndrome = km.array([q for i in range(70) for q in regs[f'S{i}']])
    mask = km.array([b for i in range(4095) for b in regs[f'E{i}']])
    qubits = km.array([km.q(i) for i in range(circuit.num_qubits)])
    rng = np.random.default_rng(DATA_SEED)
    pw,lg = field()
    records = []
    for batch,weights in enumerate(WEIGHTS.reshape(-1,BATCH)):
        bits = rng.integers(0,2,(49140,BATCH),dtype=np.uint8)
        s = np.zeros((70,BATCH),dtype=np.uint16)
        phase = np.zeros(BATCH,dtype=bool)
        for j,w in enumerate(weights):
            p = rng.choice(4095,w,replace=False)
            v = rng.integers(1,4096,w)
            exponents = (np.arange(1,71)[:,None]*p+lg[v])%4095
            s[:,j] = np.bitwise_xor.reduce(pw[exponents],axis=1,initial=0)
            pairs = bits[12*p[:,None]+np.arange(12),j] & ((v[:,None]>>np.arange(12))&1)
            phase[j] = np.bitwise_xor.reduce(pairs.reshape(-1),initial=0)
        s = ((s[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(840,BATCH).astype(bool)
        sim = km.Simulator(batch_size=BATCH,counting_operations=True,seed=COIN_SEED+batch)
        sim.use_same_registers_as(circuit)
        sim.write_across_shots(syndrome,s)
        sim.write_across_shots(mask,bits.astype(bool))
        sim.do(circuit)
        q = sim.read_across_shots(qubits)
        bad_value = (q[:840]!=s).any(axis=0)
        bad_work = q[840:].any(axis=0)
        bad_phase = sim.read_phase_flipped_across_shots()!=phase
        bad_mask = (sim.read_across_shots(mask)!=bits).any(axis=0)
        records.append((bad_value,bad_work,bad_phase,bad_mask))
    return np.concatenate(records,axis=1)

if __name__=='__main__':
    old,child = map(Path,sys.argv[1:3])
    a,b = run(old),run(child)
    names=['value','workspace','phase','mask']
    def counts(v):
        return {**{k:int(row.sum()) for k,row in zip(names,v)},'union':int(v.any(axis=0).sum()),'phase_on_restored':int((v[2]&~(v[0]|v[1])).sum())}
    def row(sel):
        x,y=a[:,sel],b[:,sel]
        return dict(n=int(sel.sum()),parent=counts(x),child=counts(y),
                    new_union_failures=int((~x.any(axis=0)&y.any(axis=0)).sum()),
                    new_restoration_failures=int((~(x[0]|x[1])&(y[0]|y[1])).sum()),
                    repaired_restoration_failures=int(((x[0]|x[1])&~(y[0]|y[1])).sum()))
    report=dict(seed=DATA_SEED,measurement_seed=COIN_SEED,
        parent_sha256=hashlib.file_digest(old.open('rb'),'sha256').hexdigest(),
        child_sha256=hashlib.file_digest(child.open('rb'),'sha256').hexdigest(),
        total=row(WEIGHTS>=0), by_weight={str(i):row(WEIGHTS==i) for i in range(36)})
    print(json.dumps(report,indent=2))
