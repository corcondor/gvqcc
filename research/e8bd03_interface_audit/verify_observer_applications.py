"""900Q paired verification of a real PR377 donor and extended tensor observers."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import random
import struct
import time

import kickmix as km
import numpy as np
from cubic_chart_factor import components,load_donor,factored_edges
from sparse_guard import serialize
from tensor_observers import quantum_extension,toeplitz_extension,ext_reference
from toeplitz_pipeline import bits

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'artifacts/observer_applications'


def circuit6(g,B):
    raw=serialize([(t,(a,b,c)[:(t>>4&3)],m,k) for t,a,b,c,m,k in g],900,B)
    return km.Circuit.from_file(io.BytesIO(raw),format='kmb'),raw


def run(c,q0,b0,seed):
    sim=km.Simulator(batch_size=q0.shape[1],seed=seed,counting_operations=True)
    sim.use_same_registers_as(c)
    sim.write_across_shots(km.array([km.q(i) for i in range(900)]),q0)
    sim.write_across_shots(km.array([km.b(i) for i in range(b0.shape[0])]),b0)
    sim.do(c)
    return sim.read_across_shots(km.array([km.q(i) for i in range(900)])),\
        sim.read_across_shots(km.array([km.b(i) for i in range(b0.shape[0])])),\
        sim.read_phase_flipped_across_shots(),int(sim.operation_statistics().num_toffoli_like)


def pack(values,width):
    a=np.asarray(values,dtype=np.uint32)
    return ((a[:,None,:]>>np.arange(width)[None,:,None])&1).reshape(-1,a.shape[-1]).astype(bool)


def cubic(shots):
    donor,source=load_donor();old,new,_=components()
    # Exhaust all 840 basis columns, including restoration of the first 36 bits.
    def linear(g):
        q=[1<<i for i in range(840)]+[0]*60
        for t,a,b,*_ in g:
            assert t==33;q[b]^=q[a]
        return q
    old_block=next((old[i:i+12596] for i in range(len(old)) if old[i][0]==33),None)
    assert linear(old_block)==linear(factored_edges())
    last=max(i for i,g in enumerate(old) if g[0]==33)
    assert linear(old[last-12595:last+1])==linear(list(reversed(factored_edges())))
    rows=donor.fixtures();rng=random.Random(20261130)
    while len(rows)<shots:
        i=len(rows)
        if i%3==0:x=donor.sequence([rng.randrange(4096) for _ in range(3)])
        elif i%3==1:x=rng.getrandbits(840)
        else:x=1<<rng.randrange(840)
        rows.append((x,i%4!=0))
    rows=rows[:shots]
    q0=np.zeros((900,shots),bool)
    for lane,(x,f) in enumerate(rows):
        for bit in bits(x):q0[bit,lane]=True
    b0=np.zeros((donor.B+1,shots),bool);b0[0]=[f for x,f in rows]
    results=[];snapshots={}
    for name,g in [('pr377',old),('factored',new)]:
        # All donor HMR targets, scope operations and conditions stay in order.
        g=g+[(17,899,0,0,0,0),(80,899,0,0,donor.B,0)]
        c,raw=circuit6(g,donor.B+1);(OUT/f'cubic-{name}.kmb').write_bytes(raw)
        info=dict(name=name,instructions=len(g)-2,ccx=34,static_paid=34,
                  cx=sum(t==33 for t,*_ in g),hmr=sum(t==80 for t,*_ in g)-1,
                  sha256=hashlib.sha256(raw).hexdigest(),rows=[])
        for seed in (19,97,20261129):
            snap=run(c,q0,b0,seed);q,b,phase,paid=snap
            want=q0.copy();want[899]=False
            assert np.array_equal(q,want) and np.array_equal(b[0],b0[0]) and not b[1:donor.B].any()
            # Flagged zero/ghost inputs exercise true predicate; sampled general
            # tails are checked against the exact donor, with its same coins.
            for lane,(x,f) in enumerate(rows):
                if not x or x==donor.sequence([(x>>(12*i))&4095 for i in range(3)]):
                    assert phase[lane]==(bool(f and x==0)^bool(b[donor.B,lane]))
            assert paid==34*int(b0[0].sum())
            if name=='pr377':snapshots[seed]=snap
            else:assert all(np.array_equal(x,y) for x,y in zip(snap[:3],snapshots[seed][:3]))
            info['rows'].append(dict(seed=seed,shots=shots,errors=0,paid_total=paid,next_coin_matches=True))
        results.append(info)
    return dict(scope='PR377 published cubic guard only; not full Hybrid12',source=source,
                basis_columns=840,results=results,source_fixture_count=176,
                fixtures_sha256=hashlib.sha256(b''.join(x.to_bytes(105,'little')+bytes([f]) for x,f in rows)).hexdigest())


def quantum(shots):
    rng=np.random.default_rng(20261130)
    words=[rng.integers(0,1<<24,shots,dtype=np.uint32) for _ in range(3)]
    words[0][:32]=0;words[1][32:64]=0
    initial=rng.integers(0,2,(900,shots),dtype=np.uint8).astype(bool)
    initial[:72]=pack(words,24);initial[840:852]=False;initial[876:879]=False
    b0=np.zeros((2,shots),bool);b0[0]=np.arange(shots)%3!=0
    products=np.array([ext_reference(int(a),int(b)) for a,b in zip(*words[:2])],dtype=np.uint32)
    want=np.bitwise_xor.reduce(pack([products],24)&pack([words[2]],24),axis=0)&b0[0]
    outputs=[];snapshots={}
    for name,kwargs in [('three_base',dict(three_base=True)),('rank99',{}),('rank99_no_work',dict(ancilla_free=True))]:
        c,info,raw=quantum_extension(**kwargs);(OUT/f'quantum-{name}.kmb').write_bytes(raw)
        row=dict(name=name,**info,rows=[])
        q0=initial.copy()
        if name=='rank99_no_work':q0[876:879]=rng.integers(0,2,(3,shots),dtype=np.uint8)
        for seed in (1701,9701,20261129):
            q,b,phase,paid=run(c,q0,b0,seed);expected=q0.copy();expected[899]=False
            assert np.array_equal(q,expected) and np.array_equal(b[0],b0[0])
            assert np.array_equal(phase,want^(q0[899]&b[1]))
            assert paid==info['static_paid']*int(b0[0].sum())
            if name=='three_base':snapshots[seed]=(b.copy(),phase.copy())
            else:assert np.array_equal(b,snapshots[seed][0]) and np.array_equal(phase,snapshots[seed][1])
            row['rows'].append(dict(seed=seed,shots=shots,errors=0,paid_total=paid,next_coin_matches=True))
        outputs.append(row)
    return dict(scope='Exact quantum-mask GF4096^2 product phase observer',tensor_basis_checks=576,
                results=outputs,rank99_clean_work_qubits=3,rank99_no_work_clean_qubits=0,
                fixtures_sha256=hashlib.sha256(np.asarray(words,dtype='<u4').tobytes()).hexdigest())


def toeplitz(shots,n=17):
    rng=np.random.default_rng(20261130)
    A,B,M=[rng.integers(0,1<<24,(n,shots),dtype=np.uint32) for _ in range(3)]
    A[:,:8]=0;B[:,8:16]=0
    conv=np.zeros_like(A)
    for k in range(n):
        for i in range(k+1):
            for lane in range(shots):conv[k,lane]^=ext_reference(int(A[i,lane]),int(B[k-i,lane]))
    q0=rng.integers(0,2,(900,shots),dtype=np.uint8).astype(bool)
    q0[:24*n]=pack(A,24);q0[24*n:48*n]=pack(B,24);q0[840:864]=False;q0[876:879]=False
    masks=pack(M,24);results=[];snapshots={}
    expected=np.bitwise_xor.reduce(pack(conv,24)&masks,axis=0)
    for name,streamed in [('streamed_product',True),('contracted_phase',False)]:
        (c,info,raw),layout=toeplitz_extension(n,streamed=streamed)
        (OUT/f'toeplitz24-{name}.kmb').write_bytes(raw)
        b0=np.zeros((info['bits'],shots),bool);b0[:24*n]=masks
        b0[layout['flag']]=np.arange(shots)%3!=0
        row=dict(name=name,**info,rows=[])
        for seed in (1701,9701,20261129):
            snap=run(c,q0,b0,seed);q,b,phase,paid=snap
            want=q0.copy();want[899]=False
            assert np.array_equal(q,want) and np.array_equal(b[:24*n],masks)
            assert np.array_equal(b[layout['flag']],b0[layout['flag']]) and not b[layout['private']].any()
            assert np.array_equal(phase,(expected&b0[layout['flag']])^(q0[899]&b[layout['probe']]))
            assert paid==info['static_paid']*int(b0[layout['flag']].sum())
            if streamed:snapshots[seed]=snap
            else:assert all(np.array_equal(a,b) for a,b in zip(snap[:3],snapshots[seed][:3]))
            row['rows'].append(dict(seed=seed,shots=shots,errors=0,paid_total=paid,next_coin_matches=True))
        results.append(row)
    return dict(scope='17-word GF4096^2 Toeplitz product with only classical-mask phase consumers',
                n=n,live_quantum_input_bits=816,product_pairs=153,results=results,
                same_active_scopes=True,private_hmr_draw_count=18819,
                fixtures_sha256=hashlib.sha256(np.stack((A,B,M)).astype('<u4').tobytes()).hexdigest())


def main():
    p=argparse.ArgumentParser();p.add_argument('--shots',type=int,default=512)
    p.add_argument('--out',type=Path,default=ROOT/'observer_applications_receipt.json');a=p.parse_args()
    OUT.mkdir(parents=True,exist_ok=True);start=time.time();results={}
    for name,test in [('cubic',cubic),('quantum',quantum),('toeplitz',toeplitz)]:
        print('checking',name,flush=True);results[name]=test(a.shots)
        print(name,'passed',[(r['name'],r['instructions']) for r in results[name]['results']],flush=True)
    receipt=dict(scope='New exact local applications; no full decoder splice',shots=a.shots,
        results=results,full_decoder_verified=False,official_score_updated=False,seconds=time.time()-start)
    a.out.write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8');print('wrote',a.out,flush=True)


if __name__=='__main__':main()
