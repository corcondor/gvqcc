"""Uninterrupted full native interventions on two candidate late phase coins."""
from pathlib import Path
import json,mmap,tempfile,hashlib
from coin_probe import inputs,stat
from full_check import header,chunks,km,np
EVENTS={437008746:(112,49140)}
COND=51552

def fits(a,x,n):
    d=int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
    full=(1<<len(x))-1
    w=[int.from_bytes(p,'little') for p in np.packbits(a,axis=1,bitorder='little')]
    terms={}
    for i,y in enumerate(w):terms.setdefault(y,[]).append(i)
    out=[]
    for k in (False,True):
        z=d^(full if k else 0)
        for i in terms.get(z,[])[:8]:out.append(dict(kind='single',neg=k,wires=[i]))
        if out:continue
        wx=list(terms.items())
        for y,q in wx:
            p=terms.get(z^y)
            if p is not None and q[0]<p[0]:
                out.append(dict(kind='xor2',neg=k,wires=[q[0],p[0]]))
                if len(out)>=12:break
        if out:continue
        for j,(y,q) in enumerate(wx):
            for z1,r in wx[j+1:]:
                if y&z1==z:
                    out.append(dict(kind='and2',neg=k,wires=[q[0],r[0]]))
                    if len(out)>=12:break
            if len(out)>=12:break
    return out

def run(p,n,seed):
    g,a,e,want=inputs(n);count=len(want);block=8_000_000
    klist=list(EVENTS)
    with p.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        q,b,names,regs,ps=header(mm);last=ps[1][1]
        sq=[x-(1<<31) for i in range(70) for x in names['S'+str(i)]]
        eb=[x for i in range(4095) for x in names['E'+str(i)]]
        sr=km.array([km.q(j) for j in sq]);er=km.array([km.b(j) for j in eb])
        qr=km.array([km.q(i) for i in range(q)])
        marks=set(EVENTS)|{i+1 for i in EVENTS}
        bounds=sorted(set(range(block,last,block))|marks|{last})
        sims=[km.Simulator(batch_size=count,seed=seed,debug_print=False,counting_operations=True) for _ in range(1+len(EVENTS))]
        pre={};post={};cp={};conditions={}
        for j,(at,part) in enumerate(zip(bounds,chunks(mm,q,b,names,regs,ps,Path(td)/'part.kmb',block,cuts=marks),strict=True)):
            c=km.Circuit.from_file(str(part))
            if j==0:
                for u in sims:u.use_same_registers_as(c);u.write_across_shots(sr,a);u.write_across_shots(er,e)
            if at-1 in EVENTS:
                k=at-1;ind=klist.index(k)+1;qb,bb=EVENTS[k]
                sims[ind].do(km.Circuit(f'Z q{qb} if b{COND}'))
            for u in sims:u.do(c)
            if at in EVENTS:
                pre[at]=sims[0].read_across_shots(km.q(EVENTS[at][0])) & sims[0].read_across_shots(km.b(COND)); conditions[at]=sims[0].read_across_shots(km.b(COND))
            if at-1 in EVENTS:
                k=at-1
                sims[ind].do(km.Circuit(f'BIT_INVERT b{bb} if b{COND}'))
                post[k]=sims[0].read_across_shots(qr)
                cp[k]=bool(np.array_equal(sims[0].read_phase_flipped_across_shots()^sims[ind].read_phase_flipped_across_shots(),pre[k]))
                assert cp[k]
                assert np.array_equal(sims[ind].read_across_shots(qr),post[k])
                assert np.array_equal(sims[ind].read_across_shots(km.b(bb))^sims[0].read_across_shots(km.b(bb)), conditions[k])
            del c
    base=sims[0].read_phase_flipped_across_shots()
    Q=sims[0].read_across_shots(qr)
    assert np.array_equal(sims[0].read_across_shots(er),e)
    summarize=lambda x:[int(i.sum()) for i in x.reshape(-1,n)]
    out=[]
    for k,u in zip(EVENTS,sims[1:],strict=True):
        delta=base^u.read_phase_flipped_across_shots()
        row=dict(gate=k,checkpoint_exact=cp[k],derivatives=summarize(delta), conditional_hits=summarize(conditions[k]),
            measured_target_ones=summarize(pre[k]),raw_target_matches=summarize(delta==pre[k]),
            terminal_q_delta=summarize((u.read_across_shots(qr)!=Q).any(axis=0)),
            public_mask_delta=summarize((u.read_across_shots(er)!=e).any(axis=0)),
            stats_unchanged=stat(sims[0])==stat(u),
            local_boolean_candidates=fits(post[k],delta,n))
        out.append(row)
    with p.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='uninterrupted native per-coin contrast only',sha256=sha,
        groups=g,shots_per_group=n,seed=seed,phase_base_errors=summarize(base^want),events=out)
if __name__=='__main__':
    import sys
    print(json.dumps(run(Path(sys.argv[1]),64,202611290853),indent=2))
