"""Joint instruction/CCX optimization for a retained-input quantum phase observer.

Contract: observe <W, A*B> over GF(4096), retain A/B/W, clean product and
workspace, unobserved private coins. This is a component, not a full splice.
The output includes an observable trailing HMR to check RNG-stream fidelity.
"""
import hashlib
import io
import json
from pathlib import Path
import kickmix as km
import numpy as np
from sparse_guard import serialize
from toeplitz_pipeline import TERMS,bits,compile_map
from verify_sparse_guard import reference_product

ROOT=Path(__file__).resolve().parent

def components():
    old,_=compile_map(1,'schoolbook',raw_tape=True)
    old=list(old)
    new=[]
    a=list(range(12));b=list(range(12,24));p=list(range(24,36));w=list(range(36,48))
    left,right,prod=876,877,878;parity=25;inner_coin=24;probe=26
    def emit(out,op,*qs,bit=0,cond=0):out.append((op,qs,bit,cond))
    def form(out,source,mask,target):
        for j in bits(mask):emit(out,33,source[j],target)
    for j in range(12):emit(old,32,p[j],w[j])
    for j in range(12):emit(old,80,p[j],bit=j)
    for l,r,v in TERMS:
        form(old,a,l,left);form(old,b,r,right);emit(old,64,bit=parity)
        for j in bits(v):emit(old,194,bit=parity,cond=j)
        emit(old,160,left,right,cond=parity);emit(old,64,bit=parity)
        form(old,b,r,right);form(old,a,l,left)
        form(new,a,l,left);form(new,b,r,right);form(new,w,v,prod)
        emit(new,48,left,right,prod)
        form(new,w,v,prod);form(new,b,r,right);form(new,a,l,left)
    for j in range(12):emit(old,64,bit=j)
    # Match all unobserved measurement sites, not just the final phase.
    for _ in TERMS:
        emit(new,80,prod,bit=inner_coin);emit(new,64,bit=inner_coin)
    for j in range(12):emit(new,80,p[j],bit=j)
    for j in range(12):emit(new,64,bit=j)
    for out in (old,new):emit(out,80,899,bit=probe)
    def encode(g):
        raw=serialize(g,900,probe+1)
        return km.Circuit.from_file(io.BytesIO(raw),format='kmb'),dict(
            instructions=len(g),ccx=sum((op&127)==49 for op,*_ in g),
            ccz=sum((op&127)==48 for op,*_ in g),static_paid=sum((op&48)==48 for op,*_ in g),
            hmr=sum((op&127)==80 for op,*_ in g),sha256=hashlib.sha256(raw).hexdigest())
    return encode(old),encode(new)

def main():
    (old,old_info),(new,new_info)=components()
    assert old_info['ccx']==42 and new_info['ccx']==0
    assert old_info['static_paid']==new_info['static_paid']==42
    assert new_info['instructions']<old_info['instructions']
    assert old_info['hmr']==new_info['hmr']==55
    rng=np.random.default_rng(20261129);n=512
    words=[rng.integers(0,4096,n,dtype=np.uint16) for _ in range(3)]
    words[0][:64]=0;words[1][64:128]=0
    def packed(x):return ((x[None,:]>>np.arange(12)[:,None])&1).astype(bool)
    initial=rng.integers(0,2,(900,n),dtype=np.uint8).astype(bool)
    initial[:12]=packed(words[0]);initial[12:24]=packed(words[1]);initial[36:48]=packed(words[2])
    initial[24:36]=False;initial[840:899]=False
    product=np.array([reference_product(int(a),int(b)) for a,b in zip(words[0],words[1])],dtype=np.uint16)
    expected=np.bitwise_xor.reduce(packed(product)&packed(words[2]),axis=0)
    qs=km.array([km.q(i) for i in range(900)]);bs=km.array([km.b(i) for i in range(27)])
    rows=[]
    for seed in (1701,9701,20261129):
        snapshots=[]
        for c,info in ((old,old_info),(new,new_info)):
            s=km.Simulator(batch_size=n,seed=seed,counting_operations=True)
            s.use_same_registers_as(c);s.write_across_shots(qs,initial);s.do(c)
            q=s.read_across_shots(qs);b=s.read_across_shots(bs);phase=s.read_phase_flipped_across_shots()
            want=initial.copy();want[899]=False
            assert np.array_equal(q,want)
            assert not b[:26].any()
            assert np.array_equal(phase,expected^(initial[899]&b[26]))
            assert int(s.operation_statistics().num_toffoli_like)==42*n
            snapshots.append((q,b,phase))
        assert all(np.array_equal(a,b) for a,b in zip(*snapshots))
        rows.append(dict(seed=seed,shots=n,qubits=900,state_phase_all_bits_errors=0,next_hmr_matches=True))
    result=dict(scope='Quantum-mask phase-product component; not a complete Hybrid12 tape',
        before=old_info,after=new_info,rows=rows,
        assumptions=['A/B/W retained and disjoint','product/workspace clean',
                     'internal HMR coins have no live external consumers','same active scope and condition'],
        paid_reduction=0,full_decoder_verified=False)
    (ROOT/'phase_product_joint_receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
