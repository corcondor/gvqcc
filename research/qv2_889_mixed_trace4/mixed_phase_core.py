# SPDX-License-Identifier: Apache-2.0
# Mixed-coordinate phase certificate; QV2 source lineage retained.
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'qv2_889_trace_lifetime'))
from phase import *
STEPS4=[(109,38),(215,251),(121,487),(937,570)]
def compile_mixed():
    fs=[sum(((x>>i)&1)<<x for x in range(64)) for i in range(6)]
    plan=[]
    for ma,mb in STEPS4:
        def ctl(m):return (m&1,[i for i in range(len(fs)) if (m>>(i+1))&1])
        a,b=ctl(ma),ctl(mb)
        v=(F if a[0] else 0)^add(fs[i] for i in a[1]);u=(F if b[0] else 0)^add(fs[i] for i in b[1]);t=len(fs)
        plan.append((a,b,t));fs.append(v&u)
    keys=[(),*[(i,) for i in range(len(fs))],*combinations(range(len(fs)),2)]
    cols=[F,*fs,*[fs[i]&fs[j] for i,j in combinations(range(len(fs)),2)]]
    goal=sum(trace(INV[x])<<x for x in range(64));co=solve(cols,goal);assert co==2306249858544019
    phase=[k for i,k in enumerate(keys) if co>>i&1]
    rows=[]
    for a,b,t in plan:
        ops,ct=control_chart(a,b,t);rows.extend((o,q,None) for o,q in ops);rows.append(('CCX',tuple(ct+[t]),None));rows.extend((o,q,None) for o,q in reversed(ops))
    rows.extend((['NEG','Z','CZ'][len(q)],q,None) for q in phase)
    for i,(a,b,t) in enumerate(reversed(plan)):
        ops,ct=control_chart(a,b,t);rows.append(('HMR',(t,),i));rows.extend((o,q,None) for o,q in ops);rows.append(('CZ',tuple(ct),i));rows.extend((o,q,None) for o,q in reversed(ops))
    for x in range(64):
        q=[(x>>i)&1 for i in range(6)]+[0]*4;p=[0]*5
        for op,ws,m in rows:
            if op=='X':q[ws[0]]^=1
            elif op=='CX':q[ws[1]]^=q[ws[0]]
            elif op=='CCX':q[ws[2]]^=q[ws[0]]&q[ws[1]]
            elif op=='SWAP':a,b=ws;q[a],q[b]=q[b],q[a]
            elif op=='HMR':p[m+1]^=q[ws[0]];q[ws[0]]=0
            else:
                z=1
                for i in ws:z&=q[i]
                p[0 if m is None else m+1]^=z
        assert q==[(x>>i)&1 for i in range(6)]+[0]*4 and p==[trace(INV[x])]+[0]*4
    for m in range(64):
        for n in range(64):
            assert (0 if not m else trace(INV[mul(INV[ALPHA[m]],n)]))==parity(m&INV[n])
    return rows
FIXED=compile_mixed()
TO=CHANGE=[1<<i for i in range(6)]
if __name__=='__main__':print('mixed trace: four paid; 4096 mask/source cases; all HMR coefficients cancel')
