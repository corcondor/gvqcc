"""Independent finite-field and actual serialized KickMix seam checks."""
import hashlib
import json
from importlib.metadata import version
from pathlib import Path
import time
import kickmix as km
import numpy as np
import sparse_guard as G

ROOT=Path(__file__).resolve().parent

def reference_product(a,b):
    # Carryless polynomial multiplication followed by long division, independent
    # of the emitter's shift/reduce implementation.
    v=0
    for i in range(12):
        if b>>i&1:v^=a<<i
    for i in range(22,11,-1):
        if v>>i&1:v^=0x1053<<(i-12)
    return v

def chart(words,inverse=False):
    out=list(words)
    for j in (range(2,70) if inverse else range(69,1,-1)):
        out[j]^=reference_product(1301,out[j-1])^reference_product(2602,out[j-2])
    return out

def bits(words):
    words=np.asarray(words,dtype=np.uint16)
    return ((words[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(840,-1).astype(bool)

def main():
    assert version('kickmix')=='1.0.0'
    rng=np.random.default_rng(20261129)
    for constant in (1301,2602):
        for x in range(4096):assert G.multiply(constant,x)==reference_product(constant,x)
    edges=G.recurrence_edges(list(range(840)))
    for i in range(840):
        words=[0]*70;words[i//12]=1<<(i%12)
        transformed=chart(words)
        actual=1<<i
        for a,b in edges:
            if actual>>a&1:actual^=1<<b
        assert actual==sum(w<<(12*j) for j,w in enumerate(transformed))
        assert chart(transformed,True)==words
    for _ in range(2048):
        words=rng.integers(0,4096,70).tolist()
        assert chart(chart(words),True)==words
    rows=[]
    n=1024
    words=rng.integers(0,4096,(70,n),dtype=np.uint16)
    words[:,:128]=0
    # Structured pure recurrence cases include all 24 basis vectors. These must
    # be rejected exactly, for every seed, independently of projection width.
    words[:,128:512]=0
    words[:2,128:512]=rng.integers(0,4096,(2,384),dtype=np.uint16)
    words[:2,128:152]=0
    for i in range(24):words[i//12,128+i]=1<<(i%12)
    for j in range(2,70):
        for lane in range(128,512):words[j,lane]=reference_product(1301,int(words[j-1,lane]))^reference_product(2602,int(words[j-2,lane]))
    x=bits(words)
    debt=rng.integers(0,2,n,dtype=np.uint8).astype(bool);debt[:64]=True
    # Deliberately permute all physical indices: the seam must not rely on q0
    # being a syndrome bit or the scratch qubits occupying the highest indices.
    perm=rng.permutation(900).tolist();s=perm[:840];anc=perm[840:]
    expected_words=np.array([chart(words[:,i].tolist()) for i in range(n)],dtype=np.uint16).T
    transformed=bits(expected_words)
    for width in (24,32,40):
        c,raw,info=G.circuit(width,syndrome=s,workspace=anc)
        for seed in (1701,9701,20261129):
            started=time.monotonic();sim=km.Simulator(batch_size=n,seed=seed,counting_operations=True)
            for i,q in enumerate(s):sim.write_across_shots(km.q(q),x[i])
            sim.write_across_shots(km.b(0),debt)
            sim.do(c)
            value=int(np.count_nonzero(np.any(np.array([sim.read_across_shots(km.q(q)) for q in s])!=x,axis=0)))
            dirty=int(np.count_nonzero(np.any(np.array([sim.read_across_shots(km.q(q)) for q in anc]),axis=0)))
            coins=int(np.count_nonzero(np.any(np.array([sim.read_across_shots(km.b(b)) for b in range(1,841)]),axis=0)))
            preserved_debt=int(np.count_nonzero(sim.read_across_shots(km.b(0))!=debt))
            phase=sim.read_phase_flipped_across_shots()
            zero_errors=int(np.count_nonzero(phase[:128]!=debt[:128]))
            ghost_errors=int(np.count_nonzero(phase[128:512]))
            # Random-tail false positives are observed separately, not relabeled
            # as an implementation error or proof of a statistical bound.
            collisions=int(np.count_nonzero(phase[512:]))
            assert not any([value,dirty,coins,preserved_debt,zero_errors,ghost_errors])
            row=dict(**info,hmr_seed=seed,shots=n,zero_cases=128,pure_ghost_cases=384,
                random_tail_cases=512,errors=dict(value=value,workspace=dirty,private_coins=coins,
                debt=preserved_debt,zero_phase=zero_errors,pure_ghost_phase=ghost_errors),
                observed_random_tail_false_positives=collisions,
                executed_paid=int(sim.operation_statistics().num_toffoli_like),
                raw_sha256=hashlib.sha256(raw).hexdigest(),seconds=time.monotonic()-started)
            rows.append(row);print(json.dumps(row),flush=True)
    result=dict(scope='900Q serialized suffix components only; no full decoder splice or official score',
        kickmix_distribution_version=version('kickmix'),field_constant_checks=8192,
        basis_forward_inverse_checks=840,random_inverse_checks=2048,rows=rows)
    (ROOT/'sparse_guard_receipt.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
