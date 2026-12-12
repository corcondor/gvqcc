"""Seek free temporal phase expressions for the new encoded carry, including its successor."""
from itertools import combinations
import json
from pathlib import Path
import sys
import kickmix
import numpy as np
import sym
from phase_search import add, solve, coordinates
from seed_free import build, BEGIN, END

EMPTY=frozenset()

def start_state(rows,xs):
    s=object.__new__(sym.State)
    s.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j&1,bitorder="little"),"little"))
         for j in range(22)]+[{} for _ in range(14)]
    s.bits,s.stack,s.sign,s.rot,s.hmr,s.clock={},[sym.ONE],{},[],[],0
    s.apply(rows[:BEGIN])
    return s

def needed(rows,plan,xs):
    rew=build(rows,plan)
    # HMR records 0 is the old dirty input. Plan erasures then use fresh bits.
    labels=[i for i,r in enumerate(rew) if r.startswith("HMR ")]
    c0=labels[1]+1
    m0=rew[labels[1]].split()[-1]
    m1=rew[labels[-2]].split()[-1]
    c1=labels[-2]+1
    # Drop only the three trailing pending corrections and keep all data CNOTs.
    stop=next(i+1 for i in range(c1,len(rew)) if rew[i]==f"BIT_INVERT {m1}"
              and i>c1 and any(x==f"BIT_INVERT {m1}" for x in rew[c1:i]))
    core=rew[:c1]+rew[stop:]
    cs,_,_=coordinates(rows,xs)
    return core,[c0,c1],(cs[0],cs[1],cs[0]^cs[1])

def walk(initial,ops,base_stop,orig_start):
    past=0
    depth=0
    for i,row in enumerate(ops):
        op=row.split()[0]
        depth+=(op=="PUSH_CONDITION")-(op=="POP_CONDITION")
        if not depth and op in {"X","CX","CCX","SWAP","CSWAP","HMR","POP_CONDITION"}:
            initial.apply(ops[past:i+1])
            past=i+1
            yield (i+1 if i+1<base_stop else orig_start+i+1-base_stop), initial

def scan(rows,plan,xs,end):
    saved=sym.N,sym.ALL,sym.ONE
    sym.N=len(xs);sym.ALL=(1<<sym.N)-1;sym.ONE={EMPTY:sym.ALL}
    try:
        core,erasures,targets=needed(rows,plan,xs)
        cut=len(core)
        s=start_state(rows,xs)
        B={}; Bt={}; observed=set(); obs_t=set()
        solutions=[None]*3; one_cubic=[]
        late_solutions=[None]*3
        states=[];last=None
        for position,u in walk(s,core+rows[END:end],cut,END):
            if position<erasures[0]:
                continue
            frame=tuple(v.get(EMPTY,0) if v.keys()<={EMPTY} else 0 for v in u.q)
            if frame==last:continue
            last=frame
            af={0:sym.ALL}
            af.update({i+1:v for i,v in enumerate(frame) if v})
            terms=[*af.values(),*(a&b for a,b in combinations(af.values(),2))]
            for f in terms:
                if f and f not in observed:
                    observed.add(f)
                    add(B,f)
                if position>=erasures[1] and f and f not in obs_t:
                    obs_t.add(f)
                    add(Bt,f)
            if position>=END:
                states.append((position,tuple(af.values())))
            for j,t in enumerate(targets):
                if not solutions[j] and solve(B,t) is not None:
                    solutions[j]=position
                if not late_solutions[j] and solve(Bt,t) is not None:
                    late_solutions[j]=position
        # Use arbitrary affine dependence in the third factor for all pairs of
        # live physical controls, at the paid gates feeding the next adder.
        selected={17270,17345,17353,17354,17362,17373,17374,17382,17383,17389,17418,17419,17429}
        def reduce(space,x):
            out=0
            while x:
                p=x.bit_length()
                if p in space:x^=space[p][0]
                else:
                    y=1<<(p-1);x^=y;out|=y
            return out
        for position,af in states:
            if position not in selected or '--cubic' not in sys.argv:
                continue
            for j,t in enumerate(targets):
                if solutions[j]:
                    continue
                rr=reduce(B,t)
                for a,b in combinations(af[1:],2):
                    if not (uv:=a&b):
                        continue
                    P={}
                    for c in af:
                        value=reduce(B,uv&c)
                        if value:add(P,value)
                    if solve(P,rr) is not None:
                        one_cubic.append((position,j))
                        break
        cubic_dimension=[]
        if '--degree' in sys.argv:
            targets_at={17345,17354,17374,17383,17429}
            for at,values in states:
                if at not in targets_at:
                    continue
                C=Bt.copy()
                for a,b,c in combinations(values[1:],3):
                    v=a&b&c
                    if v:
                        add(C,v)
                cubic_dimension.append((at,len(C),[solve(C,d) is not None for d in targets]))
                print("degree3",cubic_dimension[-1],flush=True)
        return {"degree3_relaxation":cubic_dimension,"total_free_rank":len(B),"late_free_rank":len(Bt),"early_free_available":solutions,
                "late_free_available":late_solutions,
                "single_cubic_hits_relaxed_temporal":one_cubic,"cuts_for_cubic":sorted(selected),
                "targets":["first_carry","second_carry","first_xor_second"]}
    finally:
        sym.N,sym.ALL,sym.ONE=saved

if __name__=="__main__":
    src,plan,out=map(Path,sys.argv[1:4])
    end=int(sys.argv[4]) if len(sys.argv)>4 else 17429
    rows=str(kickmix.Circuit.from_file(str(src))).splitlines()[23:]
    rng=np.random.default_rng(17110)
    xs=np.r_[np.arange(1,513,dtype=np.uint32),
             np.sort(rng.choice(np.arange(513,sym.N+1,dtype=np.uint32),11776 if '--degree' in sys.argv else 5632,replace=False))]
    r=scan(rows,json.loads(plan.read_text())["schedule"],xs,end)
    out.write_text(json.dumps(r,indent=2)+"\n")
    print(r,flush=True)
