"""Native-check the emitter adapter on the published exact invariant selector.

This is a 0Q classical component test of the adapter and field convention.
It is not a measurement of Hybrid12/#392 or a candidate-selection benchmark.
"""
import hashlib
import io
import json
from pathlib import Path
import tempfile
import kickmix as km
import numpy as np
import zstandard as zstd
from emit_selector_program import emit
from verify_sparse_guard import reference_product

ROOT=Path(__file__).resolve().parent

def transpose_mul(c,x):
    return sum(((reference_product(c,1<<i)&x).bit_count()&1)<<i for i in range(12))

def packed(words):
    return ((words[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(-1,words.shape[-1]).astype(bool)

def main():
    source=ROOT.parent/'pr381_reproduction/orbit_joint.cpp'
    coeff=ROOT.parent/'pr381_reproduction/coeff.txt'
    (ROOT/'donor_work').mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT/'donor_work') as td:
        out=Path(td)/'exact-invariant-program.zst'
        info=emit(source,source.with_name('native.hpp'),coeff,out,
                  hashlib.sha256(source.read_bytes()).hexdigest(),0)
        with zstd.ZstdDecompressor().stream_reader(out.open('rb')) as f:raw=f.read()
        c=km.Circuit.from_file(io.BytesIO(raw),format='kmb')
        assert c.num_qubits==0 and c.operation_statistics().num_toffoli_like==0
        cs=list(map(int,coeff.read_text().split()));assert len(cs)==4025 and cs[-1]==0 and 2131 not in cs
        n=32;rng=np.random.default_rng(20261130)
        g=rng.integers(1,4096,n,dtype=np.uint16);g[0]=0
        words=np.array([[transpose_mul(a,int(x)) for x in g] for a in cs],dtype=np.uint16)
        old_ell=np.array([[transpose_mul(2131,int(x)) for x in g]],dtype=np.uint16)
        initial=rng.integers(0,2,(info['bits'],n),dtype=np.uint8).astype(bool)
        initial[796001:]=False
        initial[154959:154959+12*4025]=packed(words)
        initial[693595:693607]=packed(old_ell)
        initial[693619:693631]=False;initial[692730]=True
        want=initial.copy();want[693595:693607]=False;want[693619:693631]=packed(g[None,:])
        want[693607:693619]=packed(np.full((1,n),4025,dtype=np.uint16))
        bb=km.array([km.b(i) for i in range(info['bits'])])
        sim=km.Simulator(batch_size=n,seed=119,counting_operations=True)
        sim.use_same_registers_as(c);sim.write_across_shots(bb,initial);sim.do(c)
        actual=sim.read_across_shots(bb)
        assert np.array_equal(actual,want),np.argwhere(actual!=want)[:20]
        assert not sim.read_phase_flipped_across_shots().any()
        result=dict(scope='Exact invariant selector emitter adapter only; no full Hybrid12 measurement',
                    program=info,shots=n,all_classical_bits_checked=info['bits'],
                    value_phase_workspace_errors=0,physical_field_convention='transpose multiplication',
                    full_circuit_verified=False)
        (ROOT/'selector_program_receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        print(json.dumps(result,indent=2))

if __name__=='__main__':main()
