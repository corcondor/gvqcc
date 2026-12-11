"""Three charts with two cost projections; identity fallback at fixed threshold.
Research only: no per-shot paid dominance guarantee because identity cost is not evaluated.
Threshold 4018 is the median of the supplied ordinary64 identity projection counts.
Choose min(shift, reciprocal) only when projected count < 4018.
Retain physical parent, its registers, and original Apache notices.
"""
from emit_selector import K,Ops,mul,emit_file,sha,SHA
from emit_reciprocal import row_ops
import json
from pathlib import Path

def compare(o,a,b,flag,eq,diff):
    o.set(flag);o.set(eq,1);o.set(diff)
    for j in range(11,-1,-1):
        o.push(eq);o.push(a+j);o.x(b+j);o.op(193,m=flag,c=b+j);o.x(b+j);o.pop();o.pop()
        o.cx(a+j,diff);o.cx(b+j,diff);o.op(192,m=eq,c=diff);o.set(diff)
    o.set(eq)

def less_const(o,a,t,flag,eq):
    o.set(flag);o.set(eq,1)
    for j in range(11,-1,-1):
        if (t>>j)&1:
            o.x(a+j);o.push(eq);o.op(193,m=flag,c=a+j);o.pop()
            o.op(192,m=eq,c=a+j);o.x(a+j)
        else:
            o.op(192,m=eq,c=a+j)
    o.set(eq)

def main():
    parent=Path('actual_parent.kmb');assert sha(parent)==SHA
    k,p=K(parent),K('projection.kmb');B=k.h[2]
    B1=B;B2=2*B+12;c0=B1+B;c1=B2+B;sel=3*B+24;eq=sel+1;diff=sel+2
    u0=sel+3;u1=sel+4;sf=sel+5;rf=sel+6;NEW=sel+7
    E=[k.reg['E'+str(j)] for j in range(4095)]
    S=[[v&0x7fffffff for v in k.reg['S'+str(j)]] for j in range(70)]
    alpha=[1]
    for _ in range(4094):alpha.append(mul(alpha[-1],2))
    assert len(set(alpha))==4095
    prep=Ops()
    for j in range(4095):
        for a,b in zip(E[(j-1)%4095],E[j]):prep.cx(a,b+B1)
    shiftq=[];shiftb=[]
    for i in range(70):
        rows=[sum(((mul(alpha[i+1],1<<j)>>t)&1)<<j for j in range(12)) for t in range(12)]
        for sw,a,b in row_ops(rows):shiftq.append((34 if sw else 33,S[i][a],S[i][b]))
    for j in range(1,4095):
        for a,b in zip(E[0],E[j]):shiftb.append((1,a,b))
    recq=[(34,a,b) for i in range(35) for a,b in zip(S[i],S[69-i])]
    recb=[]
    for j in range(4095):
        rows=[mul(alpha[(-71*j)%4095],1<<i) for i in range(12)]
        assert mul(alpha[(-71*j)%4095],alpha[(71*j)%4095])==1
        for sw,a,b in row_ops(rows):recb.append((sw,E[j][a],E[j][b]))
    for j in range(1,2048):
        for a,b in zip(E[j],E[4095-j]):recb.append((1,a,b))
    o=Ops();compare(o,c0,c1,sel,eq,diff)
    less_const(o,c0,4018,u0,eq);less_const(o,c1,4018,u1,eq)
    o.set(sf);o.set(rf);o.push(sel);o.op(193,m=rf,c=u1);o.pop()
    o.x(sel);o.push(sel);o.op(193,m=sf,c=u0);o.pop();o.x(sel)
    def branch(o,flag,q,b,rev=False):
        o.push(flag)
        if not rev:
            for op,a,z in q:o.op(op,a,z)
            for sw,a,z in b:
                if sw:o.swap(a,z)
                else:o.cx(a,z)
        else:
            for sw,a,z in reversed(b):
                if sw:o.swap(a,z)
                else:o.cx(a,z)
            for op,a,z in reversed(q):o.op(op,a,z)
        o.pop()
    branch(o,sf,shiftq,shiftb);branch(o,rf,recq,recb)
    for j in range(B,sel):o.set(j)
    for j in [eq,diff,u0,u1]:o.set(j)
    restore=Ops();branch(restore,rf,recq,recb,True);branch(restore,sf,shiftq,shiftb,True)
    for j in [sel,sf,rf]:restore.set(j)
    out=Path('three_chart');out.mkdir(exist_ok=True)
    emit_file(out/'selector_projection0.kmb',k,c0+12,[prep,(p,B1)])
    emit_file(out/'selector_transform.kmb',k,NEW,[o]);emit_file(out/'selector_restore.kmb',k,NEW,[restore])
    for n,target in [('selector_projection1.kmb','../reciprocal/selector_projection1.kmb'),('actual_parent.kmb','../actual_parent.kmb'),('virtual_all.deeper_panel.npz','../virtual_all.deeper_panel.npz'),('replay_native.py','../replay_native.py')]:
        f=out/n
        if not f.exists():f.symlink_to(target)
    parts=[K(out/n) for n in ['selector_projection0.kmb','selector_projection1.kmb','selector_transform.kmb','actual_parent.kmb','selector_restore.kmb']]
    full=out/'selector_full.kmb';h=emit_file(full,k,NEW,[(f,0) for f in parts])
    assert h[1]==900 and h[4]<499_000_000 and h[5]==k.h[5]
    rec=dict(parent_sha256=SHA,child_sha256=sha(full),qubits=h[1],classical_bits=h[2],ops=h[4],static_paid=h[5],selector=sel,count0=c0,count1=c1,shift_flag=sf,reciprocal_flag=rf,threshold=4018,projection_sha256=sha('projection.kmb'),coordinate='three_chart_two_projections',per_input_dominance=False)
    (out/'build_receipt.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
if __name__=='__main__':main()
