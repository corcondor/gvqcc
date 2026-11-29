"""A native two-query test separates input and returned syndrome phases.

Two optional queries close a nonzero parallelogram in the syndrome row space.
No gate, paid count or scoring tape is modified.
"""
import argparse
import hashlib
import json
import mmap
from pathlib import Path
import tempfile
import numpy as np
import kickmix as km
from importlib.metadata import version
from bridge import H, fir
from full_check import chunks,header,v

MARKERS=(3_131_123,776_565_900,776_566_000,799_029_284,808_534_362,867_974_972)

def row_masks(tab):
    # table[k, b, j]: E word at position j for testing bit b in moment k.
    pos=np.arange(4095)
    ans=np.zeros((5,12,4095),np.int64)
    for k in range(5):
        for p in range(12):
            a=tab.antilog[((k+1)*pos+tab.log[1<<p])%4095]
            ans[k] |= (((a[None,:]>>np.arange(12)[:,None])&1)<<p)
    return ans

def execute(path, inputs, jobs, markers):
    block=8_000_000
    results={s:[] for s,_,_,_ in jobs}
    with path.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        q,b,named,regs,ps=header(mm);last=ps[1][1]
        sq=[x-(1<<31) for i in range(70) for x in named['S'+str(i)]]
        eb=[x for i in range(4095) for x in named['E'+str(i)]]
        sr=km.array([km.q(i) for i in sq]);er=km.array([km.b(i) for i in eb])
        qr=km.array([km.q(i) for i in range(q)])
        ar=km.array([km.q(i) for i in sorted(set(range(q))-set(sq))])
        br=km.array([km.b(692730)])
        bounds=sorted(set(range(block,last,block))|set(markers)|{last})
        sim={}
        for i,(at,piece) in enumerate(zip(bounds,chunks(mm,q,b,named,regs,ps,Path(td)/'slice.kmb',block=block,cuts=markers),strict=True)):
            c=km.Circuit.from_file(str(piece))
            if not i:
                for label,seed,e,p in jobs:
                    s=km.Simulator(batch_size=inputs.shape[1],seed=seed,debug_print=False)
                    s.use_same_registers_as(c);s.write_across_shots(sr,inputs);s.write_across_shots(er,e);sim[label]=s
            for _,s in sim.items():s.do(c)
            if at in markers or at==last:
                for label,s in sim.items():
                    results[label].append(dict(cut=at,phase=s.read_phase_flipped_across_shots().copy(),
                        qubits=s.read_across_shots(qr).copy(),guard=s.read_across_shots(br).copy()))
            if i%27==0:
                print('cut',at,'active jobs',len(jobs),file=__import__('sys').stderr,flush=True)
            del c
        for label,seed,e,p in jobs:
            s=sim[label]
            assert np.array_equal(s.read_across_shots(er),e)
            results[label][-1]['syndrome']=s.read_across_shots(sr).copy()
            results[label][-1]['dirty']=s.read_across_shots(ar).any(axis=0)
    return results

def digest(x):
    return hashlib.sha256(np.packbits(x,axis=1).tobytes()).hexdigest()

def run(path,n,seed,coins,translated=False):
    assert version('kickmix')=='1.0.0'
    spec=v.ProblemSpecDQI.benchmark_instance(); tab=v.FieldTables(km.GF2Field(12))
    s,e,p=v.sample_shots(spec,tab,np.random.default_rng(seed),n,np.eye(36)[17])
    sq=v.to_bits(s,12); em=v.to_bits(e,12)
    original=execute(path,sq,[('normal',seed+1,em,p)],())[ 'normal'][-1]
    assert (original['syndrome']!=sq).any(axis=0).all()
    delta=original['syndrome']^sq
    assert delta[:48].any(axis=0).all()
    changed=delta[:48].argmax(axis=0)
    assert np.all(delta[changed,np.arange(n)])
    dw=(delta.reshape(70,12,n)*(1<<np.arange(12))[None,:,None]).sum(axis=1).T
    assert all(not any(fir(H,list(map(int,r)))) for r in dw)
    masks=row_masks(tab)
    v0=np.repeat(masks[4,0][None,:],n,axis=0)
    u=masks[changed//12,changed%12]; w=masks[4,1][None,:]
    quads=[v0,v0^u,v0^w,v0^u^w]
    if translated:quads=[e^m for m in quads]
    assert all(m.any(axis=1).all() for m in quads)
    phase_v=sq[48]
    phase_u=sq[changed,np.arange(n)]
    phase_w=sq[49]
    variants=('v','vu','vw','vuw')
    expect=[phase_v,phase_v^phase_u,phase_v^phase_w,phase_v^phase_u^phase_w]
    if translated:expect=[p^q for q in expect]
    jobs=[]
    for coin in coins:
        jobs += [(f'{coin}_{label}',coin,v.to_bits(mm,12),ph) for label,mm,ph in zip(variants,quads,expect,strict=True)]
    results=execute(path,sq,jobs,MARKERS)
    rows=[]; finales=[]
    for coin in coins:
        blocks=[results[f'{coin}_{x}'] for x in variants]
        for a,b,c,d in zip(*blocks,strict=True):
            di=[a,b,c,d]
            p0,p1,p2,p3=[x['phase'] for x in di]
            qb=a['qubits']
            rows.append(dict(coin=coin,cut=a['cut'],
                guard=[int(x['guard'].sum()) for x in di],
                differing_qubits=[int((qb!=x['qubits']).any(axis=0).sum()) for x in di[1:]],
                pair_predicts_input=int(((p0^p1)==phase_u).sum()),
                pair_predicts_output=int(((p0^p1)==~phase_u).sum()),
                other_pair_predicts_input=int(((p2^p3)==phase_u).sum()),
                affine_parallelogram_errors=int((p0^p1^p2^p3).sum()),
                absolute_phase_errors=[int((x['phase']^y).sum()) for x,y in zip(di,expect,strict=True)]))
        finales.append(dict(coin=coin,
            syndrome_hashes=[digest(x[-1]['syndrome']) for x in blocks],
            matches_corrupted_normal=[int((x[-1]['syndrome']==original['syndrome']).all(axis=0).sum()) for x in blocks],
            dirty=[int(x[-1]['dirty'].sum()) for x in blocks],
            exact_restoration=[int((x[-1]['syndrome']==sq).all(axis=0).sum()) for x in blocks]))
    with path.open('rb') as f: sh=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='native unmodified circuit; sampled row-space phase diagnostic only',sha256=sh, translated=translated,
        input_seed=seed,shots=n,normal_syndrome_sha256=digest(original['syndrome']),
        picked_word_counts=np.bincount(changed//12,minlength=4).tolist(),rows=rows,finals=finales)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('kmb',type=Path)
    parser.add_argument('--shots',type=int,default=64)
    parser.add_argument('--seed',type=int,default=202611290418)
    parser.add_argument('--translated',action='store_true')
    args=parser.parse_args()
    print(json.dumps(run(args.kmb,args.shots,args.seed,(args.seed+1,args.seed+2),args.translated),indent=2))
