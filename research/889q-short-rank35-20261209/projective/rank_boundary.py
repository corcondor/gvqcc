"""Matched native DQI boundary tests over unknown supports in GF(4096)."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

import kickmix as km
import numpy as np

P = 4095
EXP = np.empty(P, dtype=np.int64)
EXP[0] = 1
for k in range(1, P):
    x = int(EXP[k - 1]) << 1
    EXP[k] = x ^ (0x1053 if x & 4096 else 0)
LOG = np.zeros(P + 1, dtype=np.int64)
LOG[EXP] = np.arange(P)
assert len(np.unique(EXP)) == P
def moments(pos, values):
    exponents = LOG[values] + np.arange(1, 71)[:, None] * pos
    return np.bitwise_xor.reduce(EXP[exponents % P], axis=1)
def barycentric(pos, scale):
    roots = EXP[pos]
    diff = roots[:, None] ^ roots[None, :]
    np.fill_diagonal(diff, 1)
    return EXP[(LOG[scale] - pos - LOG[diff].sum(axis=1)) % P]
def bits(words):
    out = np.empty((12*words.shape[1], len(words)), dtype=bool)
    for j in range(12):
        out[j::12] = ((words >> j) & 1).T
    return out
def fixture(seed):
    rng = np.random.default_rng(seed)
    ss, mm, pp, labels = [], [], [], []
    def add(label, pos, val, mask):
        ss.append(moments(pos, val))
        mm.append(mask)
        pp.append(sum(int(v).bit_count() for v in val & mask[pos]) % 2)
        labels.append(label)
    for _ in range(64):
        pos = rng.choice(np.arange(70, P), 69, replace=False)
        val = barycentric(pos, rng.integers(1, P+1))
        mask = rng.integers(0,P+1,size=P)
        add('same68-weight34', pos[:34], val[:34], mask)
        add('same68-weight35', pos[34:], val[34:], mask)
        assert np.array_equal(ss[-2][:68], ss[-1][:68]) and ss[-2][68] != ss[-1][68]

        pos = rng.choice(np.arange(70, P), 35, replace=False)
        scale = int(rng.integers(1,P+1))
        add('first34-zero-weight35', pos, barycentric(pos,scale), mask)
        assert np.all(ss[-1][:34] == 0) and ss[-1][34] == scale

        # A generic point on det H34 = 0 imposes one field constraint on
        # the barycentric reciprocal coordinates, with the final one determined.
        roots = EXP[pos]
        diff = roots[:,None] ^ roots[None,:]
        np.fill_diagonal(diff, 1)
        derivative_log = LOG[diff].sum(axis=1) % P
        while True:
            weights = rng.integers(1,P+1,size=34)
            missing = int(np.bitwise_xor.reduce(weights))
            if missing:
                break
        inverse_terms = np.r_[weights,missing]
        val = EXP[(-pos-2*derivative_log-LOG[inverse_terms]) % P]
        # The unique null column of V_(34x35) has entries 1/P'(x).
        assert np.bitwise_xor.reduce(EXP[(-pos-2*derivative_log-LOG[val])%P]) == 0
        add('generic-H34-singular-weight35', pos, val, mask)
    return bits(np.array(ss)),bits(np.array(mm)),np.array(pp,dtype=bool),np.array(labels)
def load(tape):
    if tape.suffix != '.zst':
        return km.Circuit.from_file(tape, format='kmb')
    with tempfile.TemporaryDirectory() as folder:
        fifo=Path(folder)/'input.kmb'
        os.mkfifo(fifo)
        with subprocess.Popen(['zstd','-dfq',tape,'-o',fifo]) as proc:
            circ=km.Circuit.from_file(fifo,format='kmb')
            if proc.wait():
                raise RuntimeError('decompression failed')
    return circ
def run(tape, destination, seed, coins):
    s,m,truth,groups=fixture(seed)
    circ=load(tape)
    sq=km.array([km.q(i) for i in range(840)])
    mq=km.array([km.b(i) for i in range(49140)])
    work=km.array([km.q(i) for i in range(840,circ.num_qubits)])
    digest=hashlib.sha256()
    for v in [s,m,truth]:
        digest.update(np.packbits(v).tobytes())
    results={'input_sha256':digest.hexdigest(),'input_seed':seed,
             'native_sha256':hashlib.sha256(Path(km.__file__).read_bytes()).hexdigest(),
             'tape':str(tape),'qubits':circ.num_qubits,'ops':len(circ),'seeds':{}}
    for coin in coins:
        sim=km.Simulator(batch_size=len(truth),seed=coin,counting_operations=True)
        sim.use_same_registers_as(circ);sim.write_across_shots(sq,s)
        for lo in range(0,len(m),1024):
            sim.write_across_shots(mq[lo:lo+1024],m[lo:lo+1024])
        sim.do(circ)
        changed=np.zeros(len(truth),dtype=bool)
        for lo in range(0,len(m),1024):
            changed |= (sim.read_across_shots(mq[lo:lo+1024])!=m[lo:lo+1024]).any(axis=0)
        fields={'syndrome':(sim.read_across_shots(sq)!=s).any(axis=0),
                'workspace':sim.read_across_shots(work).any(axis=0),
                'mask':changed,'phase':sim.read_phase_flipped_across_shots()!=truth}
        paid=np.array([sim.operation_statistics(i).num_toffoli_like for i in range(len(truth))])
        results['seeds'][str(coin)]={str(k):{'shots':int((groups==k).sum()),
            **{name:np.flatnonzero(v & (groups==k)).tolist() for name,v in fields.items()},
            'mean_paid':float(paid[groups==k].mean())} for k in dict.fromkeys(groups)}
        destination.write_text(json.dumps(results,indent=2)+'\n')
        print(tape.name,coin,{k:{n:len(v) for n,v in row.items() if isinstance(v,list)} for k,row in results['seeds'][str(coin)].items()},flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tape',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--data-seed',type=int,default=20261209041)
    parser.add_argument('--coins',type=int,nargs='+',default=[20261209042,20261209043])
    args=parser.parse_args()
    run(args.tape,args.out,args.data_seed,args.coins)
