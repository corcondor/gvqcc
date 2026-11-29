"""Native, held-out affine readout ranks for original syndrome at circuit cuts."""
import argparse,hashlib,json,mmap,tempfile
from pathlib import Path
import numpy as np
import kickmix as km
from full_check import header,chunks,v
from importlib.metadata import version

BASE=(3_131_123,50_000_000,200_000_000,400_000_000,600_000_000,720_000_000,
    776_563_051,776_565_900,776_566_000,777_000_000,780_000_000,785_000_000,
    790_000_000,795_000_000,799_029_284,801_000_000,804_000_000,808_534_362,
    *range(811_000_000,867_900_000,1_500_000),
    867_200_000,867_600_000,867_676_481,867_974_972,867_975_812)

def samples(n,seed,weights,train_weight=17):
    rng=np.random.default_rng(seed)
    sp=v.ProblemSpecDQI.benchmark_instance();gf=v.FieldTables(km.GF2Field(12))
    xs=[]
    for _ in range(64):
        pos=rng.choice(4095,size=train_weight,replace=False)
        a,b,c=rng.integers(1,4096,size=(3,train_weight),dtype=np.int64)
        c=np.where((a^b^c)==0,c%4095+1,c); d=a^b^c
        assert a.all() and b.all() and c.all() and d.all()
        pospow=np.arange(1,71)[:,None]*pos[None,:]
        for vals in (a,b,c,d):
            xs.append(np.bitwise_xor.reduce(gf.antilog[(gf.log[vals][None,:]+pospow)%4095],axis=1))
    assert n>256 and n%64==0
    s,_,_=v.sample_shots(sp,gf,np.random.default_rng(seed+2),n-256,np.eye(36)[train_weight])
    xs.extend(s)
    for m,w in weights:
        s,_,_=v.sample_shots(sp,gf,np.random.default_rng(np.random.SeedSequence([seed,w,m])),m,np.eye(36)[w])
        xs.extend(s)
    one=np.random.default_rng(seed+17).integers(0,4096,size=(1,4095),dtype=np.int64)
    mask=np.repeat(v.to_bits(one,12),len(xs),axis=1)
    return v.to_bits(np.array(xs),12),mask

def ints(a):
    return [int.from_bytes(bytes(row),'little') for row in np.packbits(a,bitorder='little',axis=1)]

def eliminate(ws,ss,n,holds,select=(),want_map=False):
    nmask=(1<<n)-1
    pv={}
    if not select: select=range(len(ws))
    for q in select:
        v0=ws[q]; v=v0&nmask; c=(1<<q)
        while v:
            i=v.bit_length()-1
            if i not in pv:
                pv[i]=(v,v0,c);break
            a,b,d=pv[i];v^=a;v0^=b;c^=d
    rem=[]; reps=[]; rtest=0
    for x in ss:
        z=x&nmask; t=x; c=0
        while z:
            i=z.bit_length()-1
            if i not in pv:
                # Mark uncovered leading column; continue eliminating other, lower columns
                break
            a,b,d=pv[i];z^=a;t^=b;c^=d
        rem.append(z)
        rtest|=t
        if want_map: reps.append(c)
    extra={}
    for z in rem:
        while z:
            i=z.bit_length()-1
            w=pv.get(i)
            if w is not None:z^=w[0];continue
            if i not in extra:
                extra[i]=z;break
            z^=extra[i]
    out=dict(rank_W=len(pv),deficit=len(extra))
    if not extra:
        out['holdout']={}
        start=n
        for key,m in holds:
            out['holdout'][key]=m-((rtest>>start)&((1<<m)-1)).bit_count()
            start+=m
        if want_map:out['readout']=[hex(c) for c in reps]
    return out

def run(p,seed,n,mode,cutlist=[],train_weight=17):
    assert version('kickmix')=='1.0.0'
    if mode=='mixed':
        # Nontraining weight distributions test reuse, not rank itself.
        holds=(('w17',192),('w15',64),('w18',64),('w35',64))
        nq=[(192,17),(64,15),(64,18),(64,35)]
    else:
        holds=((f'w{train_weight}',256),);nq=[(256,train_weight)]
    x,e=samples(n,seed,nq,train_weight)
    ccols=lambda a: ints(a^a[:,:1])
    S=ccols(x)
    counts=[]; chosen={}; stored={}
    block=8_000_000
    with p.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        q,b,names,regs,ps=header(mm)
        sq=[k-(1<<31) for i in range(70) for k in names['S'+str(i)]]
        eq=[k for i in range(4095) for k in names['E'+str(i)]]
        qr=km.array([km.q(i) for i in range(q)])
        er=km.array([km.b(i) for i in eq]);sr=km.array([km.q(i) for i in sq])
        gr=km.array([km.b(692730)])
        names_cut=set(cutlist or BASE)|{ps[1][1]}
        sn=km.Simulator(batch_size=x.shape[1],seed=seed+1,debug_print=False)
        bounds=sorted(set(range(block,ps[1][1],block))|names_cut)
        out_sample=None
        for i,(at,piece) in enumerate(zip(bounds,chunks(mm,q,b,names,regs,ps,Path(td)/'part.kmb',block,cuts=names_cut),strict=True)):
            c=km.Circuit.from_file(str(piece))
            if i==0:
                sn.use_same_registers_as(c);sn.write_across_shots(sr,x);sn.write_across_shots(er,e)
            sn.do(c);del c
            if at not in names_cut:continue
            if at==3131123:assert sn.read_across_shots(gr).all()
            qv=sn.read_across_shots(qr)
            W=ccols(qv)
            if cutlist or at in {50_000_000,720_000_000,776_565_900,776_566_000,780_000_000,790_000_000,799_029_284,808_534_362,820_000_000,850_000_000,862_000_000,865_000_000,867_200_000,867_600_000,867_676_481,867_974_972,867_975_812}:
                stored[at]=W
            r=eliminate(W,S,n,holds,want_map=True)
            mm0=r.pop('readout',None)
            if mm0 is not None:
                # Store only the last zero-deficit map, including its affine intercept.
                chosen=dict(cut=at,rows=mm0,
                    affine_intercept=np.packbits(np.array([bool((int(z,16)&sum(int(k)<<j for j,k in enumerate(qv[:,0]))).bit_count()&1)^bool(y) for z,y in zip(mm0,x[:,0],strict=True)]),bitorder='little').tobytes().hex())
            prior=np.count_nonzero((qv[sq]!=x).any(axis=0))
            if at==ps[1][1]:
                only=eliminate(W,S,n,holds,select=sq)
                assert np.array_equal(sn.read_across_shots(er),e)
                out_sample=only; B=[W[j] for j in sq]
            counts.append(dict(cut=at,raw_value_errors=int(prior),**r))
            print(at,r,file=__import__('sys').stderr,flush=True)
    assert counts and out_sample is not None
    seed_width={15:96,17:48}[train_weight]
    D=[b^t for b,t in zip(B[:seed_width],S[:seed_width],strict=True)]
    seed_rank=eliminate([],D,n,holds)['deficit']
    paired=[]
    for at,W in stored.items():
        r=eliminate(B+W,S,n,holds); seed_fit=eliminate(W,D,n,holds,want_map=False)
        capture=eliminate(B+W,D,n,holds,want_map=True)
        rr=capture.pop('readout',None)
        if rr is not None:
            bb=(1<<len(B))-1
            cv=[int(x,16) for x in rr]
            capture['early_xor_terms']=sum((x>>len(B)).bit_count() for x in cv)
            capture['final_xor_terms']=sum((x&bb).bit_count() for x in cv)
            capture['max_early_weight']=max((x>>len(B)).bit_count() for x in cv)
            chosen.setdefault('captures',{})[str(at)]=dict(early=[hex(x>>len(B)) for x in cv],late=[hex(x&bb) for x in cv])
        paired.append(dict(earlier_cut=at,added_rank=r['rank_W']-out_sample['rank_W'],
            necessary_information_recovered=out_sample['deficit']-r['deficit'],
             seed_reconstruction_deficit=seed_fit['deficit'],
             seed_holdout=seed_fit.get('holdout'),capture=capture,**r))
        if seed_fit['deficit']==0:
            chosen.setdefault('seed_maps',{})[str(at)]=seed_fit['readout']
    with p.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='unchanged native #385; affine rank, not a new circuit',sha256=sha,
                train=n,train_weight=train_weight,seed=seed,seed_rank=seed_rank,holdouts=dict(holds),cuts=counts,output_only=out_sample,paired_with_final=paired),chosen

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('kmb',type=Path);a.add_argument('--mode',choices=['mixed','same','w17'],default='mixed')
    a.add_argument('--train',type=int,default=2048);a.add_argument('--seed',type=int,default=202611290528)
    a.add_argument('--weight',choices=[15,17],type=int,default=17);a.add_argument('--cuts',type=int,nargs='*',default=[]);a.add_argument('--map',type=Path)
    r=a.parse_args();x,y=run(r.kmb,r.seed,r.train,r.mode,r.cuts,r.weight)
    if r.map:r.map.write_text(json.dumps(y,indent=2))
    print(json.dumps(x,indent=2))
