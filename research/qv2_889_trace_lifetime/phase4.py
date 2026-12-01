#!/usr/bin/env python3
"""GF64 masked inverse phase, four-AND 2+4 decomposition. All nonzero masks use a linear chart. Derived from PR514's classical mask transport, not a full DQI decoder."""
from phase import (mul, INV, trace, alpha, ALPHA, CUBES, SCALE, add, parity, colsrows, invert, apply, solve, control_chart, lin_ops)
from itertools import combinations
COLS=[2,20,1,6,8,34]
RIGHT=[(23130,26214,16962),(45746,65280,45568),(54374,49980,49188)]
CHANGE=colsrows(COLS);TO=invert(CHANGE)
MAPS=[list(1<<i for i in range(6)) if not a else colsrows([apply(TO,mul(INV[a],1<<i)) for i in range(6)]) for a in ALPHA]
F=(1<<64)-1
def plan():
    fs=[sum(((x>>i)&1)<<x for x in range(64)) for i in range(6)]
    steps=[((0,[0]),(0,[1]),6)];fs.append(fs[0]&fs[1])
    vs=[65535]+[sum(((x>>i)&1)<<x for x in range(16)) for i in range(4)]; inds=[2,3,4,5]
    for a,b,c in RIGHT:
        assert a&b==c
        ca,cb=solve(vs,a),solve(vs,b);assert ca is not None and cb is not None
        def ctl(k):return (k&1,[j for i,j in enumerate(inds,1) if k>>i&1])
        t=len(fs);steps.append((ctl(ca),ctl(cb),t));vs.append(c);inds.append(t)
        fs.append(sum(((c>>(x>>2))&1)<<x for x in range(64)))
    keys=[(),*[(i,) for i in range(10)],*combinations(range(10),2)]
    vals=[F,*fs,*[fs[i]&fs[j] for i,j in combinations(range(10),2)]]
    goal=sum(trace(INV[apply(CHANGE,x)])<<x for x in range(64))
    v=solve(vals,goal);assert v is not None
    return steps,[list(k) for i,k in enumerate(keys) if v>>i&1],goal
STEPS,PHASE,GOAL=plan()
def fixed_rows():
    rows=[]
    for a,b,t in STEPS:
        ops,ct=control_chart(a,b,t)
        rows.extend((o,q,None) for o,q in ops);rows.append(('CCX',tuple(ct+[t]),None));rows.extend((o,q,None) for o,q in reversed(ops))
    for qs in PHASE:rows.append((['NEG','Z','CZ'][len(qs)],tuple(qs),None))
    for i,(a,b,t) in enumerate(reversed(STEPS)):
        ops,ct=control_chart(a,b,t)
        rows.append(('HMR',(t,),i));rows.extend((o,q,None) for o,q in ops);rows.append(('CZ',tuple(ct),i));rows.extend((o,q,None) for o,q in reversed(ops))
    return rows
FIXED=fixed_rows()
def prove_finite():
    for x in range(64):
        q=[(x>>i)&1 for i in range(6)]+[0]*4;p=[0]*5
        for op,qs,m in FIXED:
            if op=='X':q[qs[0]]^=1
            elif op=='CX':q[qs[1]]^=q[qs[0]]
            elif op=='CCX':q[qs[2]]^=q[qs[0]]&q[qs[1]]
            elif op=='SWAP':i,j=qs;q[i],q[j]=q[j],q[i]
            elif op=='HMR':p[m+1]^=q[qs[0]];q[qs[0]]=0
            else:
                v=1
                for i in qs:v&=q[i]
                p[0 if m is None else m+1]^=v
        assert q==[(x>>i)&1 for i in range(6)]+[0]*4 and p==[GOAL>>x&1]+[0]*4
    for m in range(64):
        for n in range(64):
            x=apply(MAPS[m],n)
            assert (0 if m==0 else GOAL>>x&1)==parity(m&INV[n])
            assert apply(invert(MAPS[m]),x)==n
    assert sum(o=='CCX' for o,_,_ in FIXED)==4
    return dict(mask_source_cases=4096,internal_history_coefficients=4096*4,paid_nonzero=4,paid_zero=0,mean_paid_uniform=4*63/64,static_paid=4,work=4,errors=0,fixed_ops=len(FIXED),phase_terms=len(PHASE))
if __name__=='__main__':
    import json;print(json.dumps(prove_finite(),indent=2));print('STEPS',STEPS,'PHASE',PHASE,'GOAL',GOAL)
