"""Native plus independent gate replay of retained-output GF4096^2 maps."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import time
import kickmix as km
import numpy as np
from tensor_observers import ext_reference
from tensor_value_maps import compile_value,dimensions

ROOT=Path(__file__).resolve().parent;OUT=ROOT/'artifacts/tensor_value_maps'


def pack(x):
    return ((x[:,None,:]>>np.arange(24)[None,:,None])&1).reshape(-1,x.shape[1]).astype(bool)


def fixtures(kind,n,shots):
    m,b,o=dimensions(kind,n);rng=np.random.default_rng(20261201+n)
    A,B,Y=[rng.integers(0,1<<24,(s,shots),dtype=np.uint32) for s in (m,b,o)]
    A[:,:8]=0;B[:,8:16]=0;Y[:,16:32]=0
    # Restrict separate panels to each extension coordinate as well.
    A[:,32:48]&=4095;B[:,48:64]&=0xfff000
    F=np.arange(shots)%3!=0;C=np.zeros_like(Y)
    for k in range(o):
        for j in range(k+1 if kind=='lower' else n):
            i=k-j if kind=='lower' else ((k-j)%n if kind=='cyclic' else k+j)
            for lane in range(shots):C[k,lane]^=ext_reference(int(A[i,lane]),int(B[j,lane]))
    target=Y.copy();target[:,F]^=C[:,F]
    q=rng.integers(0,2,(900,shots),dtype=np.uint8).astype(bool)
    q[:24*m]=pack(A);q[24*m:24*(m+b)]=pack(B);q[24*(m+b):24*(m+b+o)]=pack(Y)
    q[876:879]=False
    want=q.copy();want[24*(m+b):24*(m+b+o)]=pack(target)
    cl=np.zeros((3,shots),bool);cl[0]=F
    digest=hashlib.sha256(np.vstack((A,B,Y)).astype('<u4').tobytes()+np.packbits(F).tobytes()).hexdigest()
    return q,cl,want,digest


def run(c,q0,b0,seed):
    s=km.Simulator(batch_size=q0.shape[1],seed=seed,counting_operations=True)
    s.use_same_registers_as(c);qs=km.array([km.q(i) for i in range(900)])
    bs=km.array([km.b(i) for i in range(len(b0))])
    s.write_across_shots(qs,q0);s.write_across_shots(bs,b0);s.do(c)
    return s.read_across_shots(qs),s.read_across_shots(bs),s.read_phase_flipped_across_shots(),int(s.operation_statistics().num_toffoli_like)


def replay(c,q0,b0,want,layout,seed=391):
    # Derive a separate Python gate interpreter from the serialized KMB columns.
    # Reading gates through the package could hide emitter/header discrepancies,
    # so parse the bytes directly and interpret scalar operation codes.
    import struct
    raw=c;offset=104;cols={}
    while offset<len(raw):
        tag,size=struct.unpack_from('<QQ',raw,offset);offset+=16;cols[tag]=raw[offset:offset+size];offset+=size
    def ints(tag):return iter(struct.unpack('<'+'I'*(len(cols[tag])//4),cols[tag]))
    streams={i:ints(i) for i in range(2,10)}
    shots=q0.shape[1];mask=(1<<shots)-1
    def word(row):return sum(int(x)<<i for i,x in enumerate(row))
    q=[word(row) for row in q0];b=[word(row) for row in b0];ph=0;st=[mask];rng=random.Random(seed)
    for op in cols[1]:
        ar=op>>4&3;args=[]
        for tag in {0:(),1:(7,),2:(5,6),3:(2,3,4)}[ar]:args.append(next(streams[tag]))
        target=next(streams[8]) if op&64 else 0;cond=next(streams[9]) if op&128 else 0
        if op==129:st.append(st[-1]&b[cond]);continue
        if op==1:st.pop();continue
        active=st[-1]&(b[cond] if op&128 else mask);code=op&127
        if code==33:q[args[1]]^=q[args[0]]&active
        elif code==17:q[args[0]]^=active
        elif code==49:q[args[2]]^=q[args[0]]&q[args[1]]&active
        elif code==32:ph^=q[args[0]]&q[args[1]]&active
        elif code==64:b[target]&=~active
        elif code==80:
            coin=rng.getrandbits(shots);ph^=q[args[0]]&coin&active;q[args[0]]&=~active
            b[target]=(b[target]&~active)|(coin&active)
        else:raise ValueError(code)
    expected=[word(row) for row in want];expected[899]=0
    assert q==expected and len(st)==1 and b[0]==word(b0[0]) and b[1]==0
    consumer=word(want[layout['y'][0][0]])&word(want[layout['a'][0][0]])
    assert ph==consumer^(word(q0[899])&b[2])


def check(kind,n,shots):
    q0,b0,want,digest=fixtures(kind,n,shots);snaps={};rows=[]
    active=int(b0[0].sum())
    for mode in ('base126','rank99','interpolated'):
        c,info,raw,layout=compile_value(kind,n,mode)
        path=OUT/f'{kind}{n}-{mode}.probe.kmb';path.write_bytes(raw)
        replay(raw,q0[:,:min(128,shots)],b0[:,:min(128,shots)],want[:,:min(128,shots)],layout)
        data=dict(**info,rows=[],independent_replay_shots=min(128,shots))
        for seed in (1701,9701,20261129):
            q,b,phase,paid=run(c,q0,b0,seed)
            expected=want.copy();expected[899]=False
            assert np.array_equal(q,expected) and np.array_equal(b[0],b0[0]) and not b[1].any()
            phase_want=(want[layout['y'][0][0]]&want[layout['a'][0][0]])^(q0[899]&b[2])
            assert np.array_equal(phase,phase_want) and paid==info['static_paid']*active
            if mode=='base126':snaps[seed]=(q,b,phase)
            else:assert all(np.array_equal(a,b) for a,b in zip((q,b,phase),snaps[seed]))
            data['rows'].append(dict(seed=seed,shots=shots,errors=0,paid_total=paid,
                                     paid_mean=paid/shots,next_coin_matches=True,following_value_consumer_matches=True))
        if mode=='interpolated':
            clean,ci,cr,cl=compile_value(kind,n,mode,instrument=False)
            (OUT/f'{kind}{n}.clean.kmb').write_bytes(cr)
            q,b,phase,paid=run(clean,q0,b0[:2],1701)
            assert np.array_equal(q,want) and np.array_equal(b,b0[:2]) and not phase.any()
            data['production']=ci
        print(kind,n,mode,info['instructions'],info['static_paid'],flush=True);rows.append(data)
    assert rows[-1]['instructions']<min(r['instructions'] for r in rows[:-1]) or n==1
    # A physical permutation plus non-contiguous classical allocation exercises
    # the integration API while retaining every unrelated dirty classical bit.
    rng=np.random.default_rng(731+n);mapping=rng.permutation(900).tolist();ids=(7,11,20)
    mapped,mi,mr,ml=compile_value(kind,n,'interpolated',qubit_map=mapping,bit_ids=ids)
    count=min(128,shots);mq=np.empty((900,count),bool);mw=np.empty_like(mq)
    mq[mapping]=q0[:,:count];mw[mapping]=want[:,:count]
    mb=rng.integers(0,2,(21,count),dtype=np.uint8).astype(bool)
    mb[7]=b0[0,:count];mb[11]=False
    q,b,phase,paid=run(mapped,mq,mb,391)
    mw[mapping[899]]=False
    assert np.array_equal(q,mw)
    bw=mb.copy();bw[20]=b[20]
    assert np.array_equal(b,bw)
    observer=want[layout['y'][0][0],:count]&want[layout['a'][0][0],:count]
    assert np.array_equal(phase,observer^(q0[899,:count]&b[20]))
    assert paid==mi['static_paid']*int(mb[7].sum())
    return dict(kind=kind,n=n,fixture_sha256=digest,active_shots=active,variants=rows,
        physical_layout=dict(seed=731+n,shots=count,quantum_wires=900,classical_ids=list(ids),
                             errors=0,unrelated_dirty_classical_preserved=True,sha256=mi['sha256']))


def main():
    p=argparse.ArgumentParser();p.add_argument('--shots',type=int,default=512)
    p.add_argument('--out',type=Path,default=ROOT/'tensor_value_maps_receipt.json');a=p.parse_args()
    OUT.mkdir(parents=True,exist_ok=True);start=time.time()
    cases=[check(k,n,a.shots) for k,n in [('lower',12),('cyclic',12),('hankel',9)]]
    # Boundary case: the same API retains a dirty output for a single product.
    boundary=check('lower',1,min(a.shots,128))
    receipt=dict(scope='Retained-value local maps, not complete decoder replacements',
        shots=a.shots,cases=cases,boundary=boundary,
        full_decoder_verified=False,official_score_updated=False,seconds=time.time()-start)
    a.out.write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8');print('wrote',a.out,flush=True)


if __name__=='__main__':main()
