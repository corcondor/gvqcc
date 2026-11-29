"""Inject fixed X basis differences before the 24-HMR block; screen isolated CX."""
from pathlib import Path
import json,mmap,tempfile,sys
from coin_probe import inputs, trace
from full_check import header,chunks,km,np

def run(p,n=16,cx_check=()):
    start=393210989; beforeguard=3131123; guard=692730; seed=202611291024
    groups,a,e,want=inputs(n); count=len(want); block=8_000_000
    with p.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        q,b,names,regs,ps=header(mm)
        assert q==900
        s=[i-(1<<31) for w in range(70) for i in names['S'+str(w)]]
        E=[i for w in range(4095) for i in names['E'+str(w)]]
        Q=km.array([km.q(i) for i in range(q)]); B=km.array([km.b(i) for i in range(b)])
        S=km.array([km.q(i) for i in s]); Er=km.array([km.b(i) for i in E])
        src,_=trace(mm,ps)
        extra=[i for i in range(q) if i not in s and i not in src]
        # 24 measured targets (controls of the mathematical check), first/last
        # 12 syndrome lines, and the first eight unmeasured work lines.
        dest=list(dict.fromkeys(list(src)+s[:12]+s[-12:]+extra[:8]))
        if cx_check:dest=list(dict.fromkeys(t for _,t in cx_check))
        marks={start,beforeguard,ps[1][1]}
        bounds=sorted(set(range(block,ps[1][1],block))|marks)
        base=km.Simulator(batch_size=count,seed=seed,debug_print=False)
        sims=[]
        for j,(at,part) in enumerate(zip(bounds,chunks(mm,q,b,names,regs,ps,Path(td)/'part.kmb',block,cuts=marks),strict=True)):
            c=km.Circuit.from_file(str(part))
            if j==0:base.use_same_registers_as(c);base.write_across_shots(S,a);base.write_across_shots(Er,e)
            if not sims:base.do(c)
            else:
                for u in sims:u.do(c)
            if at==beforeguard:assert base.read_across_shots(km.b(guard)).all()
            if at==start:
                vv=base.read_across_shots(Q);ww=base.read_across_shots(B,out=int)
                assert base.read_across_shots(km.b(guard)).all()
                pp=base.read_phase_flipped_across_shots()
                for t in [(-1,-1)]+[(-1,d) for d in dest]+list(cx_check):
                    u=km.Simulator(batch_size=count,seed=seed+1,debug_print=False,counting_operations=True)
                    u.use_same_registers_as(c);u.write_across_shots(Q,vv);u.write_across_shots(B,ww)
                    for y in np.flatnonzero(pp):u.write_shot_phase(int(y),1)
                    u.do(km.Circuit(f'PUSH_CONDITION if b{guard}'))
                    w,d=t
                    if w>=0:u.do(km.Circuit(f'CX q{w} q{d}'))
                    elif d>=0:u.do(km.Circuit(f'X q{d}'))
                    sims.append(u)
            del c
    u=sims[0]; qs=u.read_across_shots(Q); ph=u.read_phase_flipped_across_shots(); masks=u.read_across_shots(Er)
    pay=int(u.operation_statistics().num_toffoli_like)
    expected=np.zeros_like(qs);expected[s]=a
    err=qs^expected; p0=ph^want
    row=[]; best=[]; distinct=[]
    for d,r in zip(dest,sims[1:1+len(dest)],strict=True):
        dx=r.read_across_shots(Q)^qs
        dp=r.read_phase_flipped_across_shots()^ph
        db=(r.read_across_shots(Er)!=masks).any(axis=0)
        distinct.append((d,int(dx.any(axis=0).sum()),int(dp.sum()),int(db.sum()),int(r.operation_statistics().num_toffoli_like)-pay))
        for w in src:
            if w==d:continue
            en=vv[w]; diff=dx&en
            now=err^diff;p1=p0^(dp&en)
            m=groups.index('17'); sl=slice(m*n,(m+1)*n)
            improvement=int(err[:,sl].sum())-int(now[:,sl].sum())
            whole=int(err[:,sl].any(axis=0).sum())-int(now[:,sl].any(axis=0).sum())
            untouched=np.array([k in ('18','35','ordinary') for k in groups]).repeat(n)
            regression=int(((now.any(axis=0)|p1)&~(err.any(axis=0)|p0)&untouched).sum())
            best.append((improvement,whole,-regression,w,d,int((db&en).sum())))
    direct=[]
    for (w,d),c in zip(cx_check,sims[1+len(dest):],strict=True):
        t=sims[1+dest.index(d)];en=vv[w]
        qp=qs^((t.read_across_shots(Q)^qs)&en); pp=ph^((t.read_phase_flipped_across_shots()^ph)&en)
        qq=c.read_across_shots(Q);pc=c.read_phase_flipped_across_shots();mc=c.read_across_shots(Er)
        direct.append(dict(source=w,target=d,predicted_quantum_mismatches=int((qq!=qp).any(axis=0).sum()),predicted_phase_mismatches=int((pc!=pp).sum()),actual_value_bad=[int(z.sum()) for z in (qq!=expected).any(axis=0).reshape(-1,n)],actual_phase_bad=[int(z.sum()) for z in (pc!=want).reshape(-1,n)],public_mask_changes=int((mc!=masks).any(axis=0).sum()),paid_delta=int(c.operation_statistics().num_toffoli_like)-pay))
    group=lambda d:[int(x.sum()) for x in d.reshape(-1,n)]
    return dict(scope='actual prefix, common restarted suffix RNG; isolated fixed-X interventions, no splice',groups=groups,shots_per_group=n,source=list(src),dest=dest,
        base_value_bad=group(err.any(axis=0)),base_phase_bad=group(p0),base_paid=pay,
        target_interventions=[dict(target=d,value_lanes=v,phase_lanes=p,mask_lanes=b,paid_delta_total=c) for d,v,p,b,c in distinct],
        ranked_isolated_CX=[dict(bit_reduction_w17=b,fully_fixed_lanes_w17=f,clean_group_regressions=-r,source=w,target=d,mask_regressions=m) for b,f,r,w,d,m in sorted(best,reverse=True)[:20]],
        direct_CX_checks=direct,tested_CX=len(best),any_full_repair_w17=any(x[1]>0 for x in best))
if __name__=='__main__':
    pairs=[tuple(map(int,v.split(':'))) for v in sys.argv[2:]]
    print(json.dumps(run(Path(sys.argv[1]),cx_check=pairs),indent=2))
