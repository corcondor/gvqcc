"""Exact joint quotient solver for measured-free full-width chemistry tails.
Fixed left factors and output directions; allow ALL right factors to change jointly.
Unlike single-product dictionary, products need not individually stay in old span.
For each gate i, find kernel relation whose projection to its group is original p_i.
A successful relation deletes i, with compensating affine output shifts, using <=128Q.
"""
from tail_dictionary import *


def joint_kernel(row, seed=0, limit=0):
    k,i,end,n,d,*_=row
    E,x,y,ps,F,lin,pm,cols=model2(row)
    ctrl=row[-1]; rng=random.Random(seed)
    fixed=[(b,a) if seed and rng.randrange(2) else (a,b) for a,b in ctrl]
    stride=FULL.bit_length(); group=[]; offset=0; columns=[]
    for j,((a,b),c) in enumerate(zip(fixed,cols)):
        B=Basis(); ws=[]
        for r in [b]+E.v:
            if B.add(E.red(a&r)): ws.append(r)
        assert ws[0]==b and B.v[0]==E.red(ps[j])
        factor=sum(1<<(stride*l) for l in range(d) if c>>l&1)
        for v in B.v:columns.append(v*factor)
        group.append((offset,len(ws),ws));offset+=len(ws)
    # Global column elimination with exact nullspace witnesses.
    piv={}; deps=[]; proj=[Basis() for _ in group]; pw=[[] for _ in group]
    t0=time.time(); steps=0; hit=None
    for ix,v in enumerate(columns):
        z=v;co=1<<ix
        while z:
            h=z.bit_length()-1
            if h not in piv:piv[h]=(z,co);break
            v0,c0=piv[h];z^=v0;co^=c0;steps+=1
        else:
            deps.append(co)
            for j,(off,m,ws) in enumerate(group):
                label=(co>>off)&((1<<m)-1)
                if label and proj[j].add(label):
                    pw[j].append(co)
                    rem,comb=projection(proj[j],1)
                    if not rem:
                        relation=xorvs(pw[j],comb);hit=(j,relation);break
            if hit:break
        if ix%1000==999:print('progress',k,seed,ix+1,len(columns),'kernel',len(deps),'sec',round(time.time()-t0,2),flush=True)
        if limit and ix+1>=limit:break
    rec=dict(bank=k,start=i,end=end,seed=seed,paid=n,output_rank=d,common_rank=len(E),column_count=len(columns),processed=ix+1,rank=len(piv),nullity=len(deps),group_projection_ranks=[len(p)for p in proj],elimination_steps=steps,seconds=round(time.time()-t0,3),gain=0)
    if hit:
        j,relation=hit;new=[];aff=[0]*d
        for l,((a,b),c,(off,m,ws)) in enumerate(zip(fixed,cols,group)):
            delta=xorvs(ws,(relation>>off)&((1<<m)-1));q=a&(b^delta)
            if l==j:
                assert E.red(q)==0
                for h in range(d):
                    if c>>h&1:aff[h]^=q
            else:new.append((a,b^delta,c))
        # Difference between original and modified nonlinear terms is affine.
        # Recover the exact affine remainder directly, don't double count removed term.
        lin2=[]
        for h in range(d):
            z=y[h]
            for a,b,c in new:
                if c>>h&1:z^=a&b
            assert not E.red(z^lin[h]);lin2.append(z)
        state=row[7][:];ops=[]
        def em(o):ops.append(o);upd(state,o)
        for o in best_frame(state,E.v[1:]+lin2):em(o)
        for a,b,c in new:
            p=a&b
            # affine or constant factor needs no paid gate: update outputs as frame.
            if not E.red(p):
                des=state[:]
                for h in range(d):
                    if c>>h&1:des[len(E)-1+h]^=p
                for o in best_frame(state,des):em(o)
                continue
            frame=Basis([FULL,a,b]);assert len(frame)==3
            for v in E.v:frame.add(v)
            assert len(frame)==len(E)
            fo=best_frame(state,frame.v[1:]+state[len(E)-1:])
            for o in fo:em(o)
            j0=(c&-c).bit_length()-1;target=len(E)-1+j0
            for h in range(d):
                if h!=j0 and c>>h&1:em(Op(33,(target,len(E)-1+h)))
            em(Op(49,(0,1,target)))
            for h in range(d):
                if h!=j0 and c>>h&1:em(Op(33,(target,len(E)-1+h)))
            for o in reversed(fo):em(o)
        assert state==E.v[1:]+y
        for o in best_frame(state,row[8]):em(o)
        assert state==row[8]
        paid=sum(o.raw==49 for o in ops);assert paid<n
        rec.update(gain=n-paid,removed_gate=j,affected_groups=sum(bool((relation>>off)&((1<<m)-1)) for off,m,_ in group),new_paid=paid,new_window_ops=len(ops))
        return rec,ops
    return rec,None

if __name__=='__main__':
    banks=list(map(int,sys.argv[1].split(','))) if len(sys.argv)>1 else list(range(15))
    seeds=list(map(int,sys.argv[2].split(','))) if len(sys.argv)>2 else [0]
    out=Path('joint_fixed_left_receipt.json'); recs=json.loads(out.read_text()) if out.exists() else []
    for k in banks:
        row=tail(k)
        if row is None:continue
        for seed in seeds:
            rec,ops=joint_kernel(row,seed);recs.append(rec);out.write_text(json.dumps(recs,indent=2));print('RESULT',rec,flush=True)
            if ops is not None:
                _,i,end,*_=row;c=NativeKMB.read(P/f'angle_k_{k}.kmb');c.ops=c.ops[:i]+ops+c.ops[end:];dest=Path('joint_candidate');dest.mkdir(exist_ok=True)
                for f in P.iterdir():shutil.copy2(f,dest/f.name)
                (dest/f'angle_k_{k}.kmb').write_bytes(c.to_bytes());print('EMITTED',k,len(c.ops),hashlib.sha256(c.to_bytes()).hexdigest(),flush=True);sys.exit(0)
