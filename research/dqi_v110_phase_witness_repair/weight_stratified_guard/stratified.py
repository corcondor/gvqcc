"""Native conditional score diagnostics. No seed selection or official score claim."""
import argparse
import hashlib
import json
import math
import mmap
import tempfile
from importlib.metadata import version
from pathlib import Path
import numpy as np
import kickmix as km
from full_check import header,chunks,v

def guard_cut(mm,ps,B):
    pos,n=ps[1]
    lo=max(0,n-100000)
    ops=np.frombuffer(mm,np.uint8,n-lo,pos+lo)
    # The exact Sparse24 guard is the unique run of 839 fresh HMRs
    # preceded by PUSH_CONDITION. Prove both classical operand columns.
    a=ops==80
    bounds=np.flatnonzero(np.r_[False,a]!=np.r_[a,False])
    candidates=[lo+s-1 for s,e in zip(bounds[::2],bounds[1::2])
                if s>0 and e-s==839 and ops[s-1]==129]
    assert len(candidates)==1,candidates
    i=candidates[0]
    j=k=0
    for p in range(0,i,8_000_000):
        sub=np.frombuffer(mm,np.uint8,min(i-p,8_000_000),pos+p)
        j+=np.count_nonzero(sub&128);k+=np.count_nonzero(sub&64)
    cond=int(np.frombuffer(mm,'<u4',1,ps[9][0]+4*j)[0])
    rng=np.frombuffer(mm,'<u4',839,ps[8][0]+4*k)
    assert cond==B-843 and np.array_equal(rng,np.arange(B-839,B,dtype=np.uint32))
    return int(i),cond

def hash_hit(syndrome,coins,tables):
    # Run the independent GF chart on the expected restored legal input only.
    n=syndrome.shape[1]
    wt=(1<<np.arange(12))[:,None]
    words=(syndrome.reshape(70,12,n)*wt).sum(axis=1)
    def mul(x,a):
        y=tables.antilog[(tables.log[x]+tables.log[a])%tables.order]
        return np.where(x,y,0)
    rb=words[2:]^mul(words[1:-1],1301)^mul(words[:-2],2602)
    bs=((rb[:,None,:]>>np.arange(12)[None,:,None])&1).reshape(816,n).astype(bool)
    x=syndrome[:24].copy()
    for i in range(24):x[i]^=np.bitwise_xor.reduce(bs&coins[i+np.arange(815,-1,-1)],axis=0)
    return ~x.any(axis=0)

def replay(path,seed,n,weights,guard):
    assert version("kickmix")=="1.0.0"
    spec=v.ProblemSpecDQI.benchmark_instance()
    probs=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    tabs=v.FieldTables(km.GF2Field(spec.degree))
    with path.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        Q,B,named,regs,ps=header(mm)
        seam,bit=guard_cut(mm,ps,B) if guard else (None,None)
        S=[x-(1<<31) for i in range(spec.n) for x in named["S"+str(i)]]
        E=[x for i in range(spec.m) for x in named["E"+str(i)]]
        sr=km.array([km.q(i) for i in S]);er=km.array([km.b(i) for i in E])
        ar=km.array([km.q(i) for i in sorted(set(range(Q))-set(S))])
        tap_seam=seam+840 if guard else None
        if guard:
            br=km.array([km.b(bit)])
            coinr=km.array([km.b(i) for i in range(B-839,B)])
        sims=[];done=0
        def snap(sim,S0,E0,ph):
            so=sim.read_across_shots(sr);ao=sim.read_across_shots(ar);eo=sim.read_across_shots(er)
            value=(so!=S0).any(axis=0)|ao.any(axis=0);mask=(eo!=E0).any(axis=0)
            phase=sim.read_phase_flipped_across_shots()^ph
            return value,mask,phase
        pre={};pfs={};hit={}
        for src in chunks(mm,Q,B,named,regs,ps,Path(td)/"sc.kmb",cuts=() if not guard else (seam,tap_seam)):
            c=km.Circuit.from_file(str(src))
            if not done:
                for w in weights:
                    # Weight mass is a point mass; the official source still draws all
                    # positions/amplitudes/masks unmodified conditional on that weight.
                    ss=np.random.SeedSequence([seed,w]).generate_state(8,dtype=np.uint64)
                    law=np.eye(36)[w]
                    sv,ev,ph=v.sample_shots(spec,tabs,np.random.default_rng(int.from_bytes(ss[:4],"little")),n,law)
                    S0,E0=v.to_bits(sv,spec.degree),v.to_bits(ev,spec.degree)
                    sim=km.Simulator(batch_size=n,seed=int.from_bytes(ss[4:],"little"),debug_print=False,counting_operations=True)
                    sim.use_same_registers_as(c);sim.write_across_shots(sr,S0);sim.write_across_shots(er,E0)
                    sims.append((w,sim,S0,E0,ph))
            for w,sim,S0,E0,ph in sims:sim.do(c)
            done+=len(c)
            if done==seam:
                for w,sim,S0,E0,ph in sims:
                    value,mask,phase=snap(sim,S0,E0,ph)
                    act=sim.read_across_shots(br)[0]
                    pre[w]=(value,mask,phase,act)
                    stats=sim.operation_statistics()
                    pfs[w]=int(stats.num_toffoli_like)
            if done==tap_seam:
                for w,sim,S0,E0,ph in sims:
                    hit[w]=hash_hit(S0,sim.read_across_shots(coinr),tabs)
            del c
        assert done==ps[1][1]
        rows=[]
        for w,sim,S0,E0,ph in sims:
            ve,me,pe=snap(sim,S0,E0,ph)
            def cnt(x):return int(np.count_nonzero(x))
            stats=sim.operation_statistics()
            obj=dict(w=w,n=n,p=float(probs[w]),value=cnt(ve),mask=cnt(me),raw_phase=cnt(pe),
                     phase_only=cnt(pe&~ve&~me),union=cnt(ve|me|pe),paid=int(stats.num_toffoli_like),
                     paid_by_op={k:int(x) for k,x in stats.items() if k.startswith(("CCX","CCZ","CSWAP"))})
            if guard:
                vv,mmask,pp,ac=pre[w]
                assert np.array_equal(ve,vv) and np.array_equal(me,mmask)
                toggled=pe^pp
                assert not (toggled&~ac).any()
                assert not ((toggled^(ac&hit[w]))&~ve&~me).any(),w
                # This branch must always toggle an active correctly restored zero syndrome.
                if w==0:assert not ((toggled^ac)&~ve&~me).any()
                obj.update(activation=cnt(ac),correct_active=cnt(ac&~vv&~mmask&~pp),
                           phase_wrong_active=cnt(ac&~vv&~mmask&pp),toggled=cnt(toggled),
                           hash_prediction_correct_restorations=int((~ve&~me).sum()),
                           paid_guard=int(stats.num_toffoli_like)-pfs[w])
                assert obj["paid_guard"]==22*obj["activation"]
            rows.append(obj)
    return dict(version=version("kickmix"),sha256=hashlib.file_digest(path.open("rb"),"sha256").hexdigest(),
                seed=seed,Q=Q,ops=done,guard=guard,cut=seam,tap_cut=tap_seam,guard_bit=bit,rows=rows,
                weights_mass=sum(r["p"] for r in rows))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("path",type=Path);p.add_argument("--guard",action="store_true")
    p.add_argument("--weights",default="0,22,26,27,28,29,30,31,32,33,34,35")
    p.add_argument("--seed",type=int,default=202611290218);p.add_argument("--n",type=int,default=256)
    a=p.parse_args();print(json.dumps(replay(a.path,a.seed,a.n,[int(i) for i in a.weights.split(",")],a.guard),indent=2))
