"""Native paired HMR outcome derivatives on the exact transported Gray128 tape."""
import argparse,hashlib,json,mmap,struct,tempfile
from pathlib import Path
import numpy as np
import kickmix as km
from importlib.metadata import version
from full_check import header,chunks,v

START=393210989
END=393211013
GUARD=692730
PREFIX_SEED=202611290818
RESUME_SEED=202611290819

def trace(mm,ps):
    ops=np.frombuffer(mm,np.uint8,ps[1][1],ps[1][0])
    q=[];b=[]
    assert (ops[START:END]==80).all()
    before=0;classical=0
    for i in range(0,START,2_000_000):
        x=ops[i:min(i+2_000_000,START)]
        before+=int(np.count_nonzero(((x>>4)&3)==1))
        classical+=int(np.count_nonzero(x&64))
    # KMB field bits 6/7 aliases handled by full_check (the pinned tape has none).
    q=struct.unpack_from('<24I',mm,ps[7][0]+4*before)
    b=struct.unpack_from('<24I',mm,ps[8][0]+4*classical)
    del x,ops
    assert len(set(q))==len(set(b))==24
    return q,b

def inputs(n):
    spec=v.ProblemSpecDQI.benchmark_instance()
    ft=v.FieldTables(km.GF2Field(12))
    weights=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    groups=[(str(w),np.eye(36)[w]) for w in (0,15,17,18,35)]+[('ordinary',weights)]
    a=[]; b=[]; phi=[]
    for i,(_,p) in enumerate(groups):
        s,e,ph=v.sample_shots(spec,ft,np.random.default_rng(np.random.SeedSequence([PREFIX_SEED,i])),n,p)
        a.append(v.to_bits(s,12));b.append(v.to_bits(e,12));phi.append(ph)
    return [x for x,_ in groups],np.concatenate(a,axis=1),np.concatenate(b,axis=1),np.concatenate(phi)

def stat(sim):
    return {k:int(x) for k,x in sim.operation_statistics().items()
            if k.startswith(('HMR','R','CCX','CCZ','CSWAP'))}

def run(p,n):
    assert version('kickmix')=='1.0.0'
    groups,a,e,expect=inputs(n);count=len(expect)
    rr=[]
    block=8_000_000
    with p.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        q,b,names,regs,ps=header(mm);last=ps[1][1]
        sq=[k-(1<<31) for i in range(70) for k in names['S'+str(i)]]
        eq=[k for i in range(4095) for k in names['E'+str(i)]]
        sr=km.array([km.q(i) for i in sq]);er=km.array([km.b(i) for i in eq])
        qr=km.array([km.q(i) for i in range(q)]);br=km.array([km.b(i) for i in range(b)])
        ar=km.array([km.q(i) for i in sorted(set(range(q))-set(sq))])
        targets,bits=trace(mm,ps)
        old=km.array([km.q(i) for i in targets]);bc=km.array([km.b(i) for i in bits])
        start_scope=km.Circuit(f'PUSH_CONDITION if b{GUARD}')
        z0=km.Circuit(f'Z q{targets[0]}')
        flip0=km.Circuit(f'BIT_INVERT b{bits[0]}')
        markers=(3131123,START,START+1,END)
        bounds=sorted(set(range(block,last,block))|set(markers)|{last})
        orig=[km.Simulator(batch_size=count,seed=PREFIX_SEED,debug_print=False,counting_operations=True) for _ in range(2)]
        masks=[()]+[(i,) for i in range(24)]+[(0,1),(0,23),(11,12),(22,23)]
        mask_index={m:i for i,m in enumerate(masks)}
        rest=[]
        cutguard=None;pre=None
        with_checkpoint=False
        for i,(at,piece) in enumerate(zip(bounds,chunks(mm,q,b,names,regs,ps,Path(td)/'part.kmb',block,cuts=markers),strict=True)):
            c=km.Circuit.from_file(str(piece))
            if not i:
                for sim in orig:
                    sim.use_same_registers_as(c)
                    sim.write_across_shots(sr,a);sim.write_across_shots(er,e)
            if at==START+1:orig[1].do(z0)
            for sim in orig:sim.do(c)
            if at==START+1:orig[1].do(flip0)
            if at==3131123:
                cutguard=orig[0].read_across_shots(km.b(GUARD))
                assert cutguard.all()
            if at==START:pre=orig[0].read_across_shots(old)
            if at==END:
                # Measurement flip identity at an uninterrupted, physically mutated prefix.
                qb=orig[0].read_across_shots(qr);bb=orig[0].read_across_shots(br)
                pb=orig[0].read_phase_flipped_across_shots()
                assert np.array_equal(qb,orig[1].read_across_shots(qr))
                assert np.array_equal(cutguard,bb[GUARD])
                bb1=orig[1].read_across_shots(br)
                bb1[bits[0]]^=cutguard
                assert np.array_equal(bb,bb1)
                assert np.array_equal(pb^orig[1].read_phase_flipped_across_shots(),pre[0]&cutguard)
                observed_coins=bb[list(bits)]
                # Resume exact q, classical bits and global phase but choose an independent
                # common suffix seed. These are *not* uninterrupted RNG statistics.
                for m in masks:
                    sim=km.Simulator(batch_size=count,seed=RESUME_SEED,debug_print=False,counting_operations=True)
                    sim.use_same_registers_as(c)
                    sim.write_across_shots(qr,qb);sim.write_across_shots(br,bb)
                    start=pb.copy()
                    for j in m:
                        sim.write_across_shots(km.b(bits[j]),bb[bits[j]]^cutguard)
                        start^=pre[j]&cutguard
                    for shot in np.flatnonzero(start):sim.write_shot_phase(int(shot),1)
                    sim.do(start_scope)
                    rest.append(sim)
                del bb,bb1
                with_checkpoint=True
            elif at>END:
                for sim in rest:sim.do(c)
            if i%9==0:print('cut',at,'resumes',len(rest),file=__import__('sys').stderr,flush=True)
            del c
    assert with_checkpoint
    def measure(sim):
        return dict(q=sim.read_across_shots(qr),out=sim.read_across_shots(sr),
                    ar=sim.read_across_shots(ar).any(axis=0),mask=sim.read_across_shots(er),
                    ph=sim.read_phase_flipped_across_shots(),stats=stat(sim))
    up=list(map(measure,orig));obs=list(map(measure,rest))
    def summarize(a0,a1,m,base,sfx):
        delta=a0['ph']^a1['ph']
        need=np.zeros_like(delta)
        for j in m:need^=pre[j]
        valchange=(a0['q']!=a1['q']).any(axis=0)
        maskchange=(a0['mask']!=a1['mask']).any(axis=0)
        return dict(mask=list(m),stats_changed=a0['stats']!=a1['stats'],
                    phase_delta=[int(x.sum()) for x in delta.reshape(-1,n)],
                    phase_delta_matches_raw_HMR=[int(x.sum()) for x in (delta==need).reshape(-1,n)],
                    measured_targets_nonzero=[int(x.sum()) for x in need.reshape(-1,n)],
                    value_delta=[int(x.sum()) for x in valchange.reshape(-1,n)],
                    public_mask_delta=[int(x.sum()) for x in maskchange.reshape(-1,n)])
    for m,r in zip(masks[1:],obs[1:],strict=True):
        row=summarize(obs[0],r,m,PREFIX_SEED,RESUME_SEED)
        if len(m)>1:
            line=np.zeros(count,dtype=bool)
            for j in m:line^=obs[mask_index[(j,)]]['ph']^obs[0]['ph']
            row['nonaffine_phase_pair']=[int(x.sum()) for x in (line^r['ph']^obs[0]['ph']).reshape(-1,n)]
        rr.append(row)
    def base(sim):return dict(value_errors=[int(z.sum()) for z in ((sim['out']!=a).any(axis=0)|sim['ar']).reshape(-1,n)],
                              raw_phase_errors=[int(z.sum()) for z in (sim['ph']^expect).reshape(-1,n)])
    with p.open('rb') as f: sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='uninterrupted native bit-0 intervention and checkpoint-native suffix for 24 singles/4 pairs',
        sha256=sha,shots_per_group=n,groups=groups,targets=list(zip(targets,bits)),
        checkpoint_exact_single_mutation=True,
        full_baseline=base(up[0]),resume_baseline=base(obs[0]),
        full_one_coin=summarize(up[0],up[1],(0,),PREFIX_SEED,None),resumed=rr)

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('kmb',type=Path);a.add_argument('--lanes',type=int,default=32)
    z=a.parse_args();print(json.dumps(run(z.kmb,z.lanes),indent=2))
