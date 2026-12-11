"""Reciprocal locator chart instead of shift chart.
For j'=-j and e'_{-j}=alpha^(71j)e_j, S'_i=S_(71-i).
M'_{-j}=mult(alpha^(-71j))^T M_j, so phase pairing is unchanged.
Two private projections, one physical parent, 900Q, zero added paid.
"""
from emit_selector import K,Ops,mul,emit_file,sha,SHA
from pathlib import Path
import json
import numpy as np

def row_ops(rows):
    a=list(rows);o=[]
    for j in range(12):
        i=next(k for k in range(j,12) if a[k]>>j&1)
        if i!=j:
            a[i],a[j]=a[j],a[i];o.append((1,i,j))
        for i in range(12):
            if i!=j and a[i]>>j&1:
                a[i]^=a[j];o.append((0,j,i))
    assert a==[1<<j for j in range(12)]
    a=[1<<j for j in range(12)]
    for sw,i,j in reversed(o):
        if sw:a[i],a[j]=a[j],a[i]
        else:a[j]^=a[i]
    assert a==list(rows)
    return o[::-1]

def main():
    parent=Path('actual_parent.kmb');assert sha(parent)==SHA
    k,p=K(parent),K('projection.kmb');B=k.h[2];assert p.h[2]==B+12
    B1=B;B2=2*B+12;c0=B1+B;c1=B2+B;sel=3*B+24;eq=sel+1;diff=sel+2;NEW=sel+3
    E=[k.reg['E'+str(j)] for j in range(4095)];S=[[v&0x7fffffff for v in k.reg['S'+str(j)]] for j in range(70)]
    alpha=[1]
    for _ in range(4094):alpha.append(mul(alpha[-1],2))
    assert len(set(alpha))==4095
    prep=Ops();ops=[]
    for j in range(4095):
        a=alpha[(-71*j)%4095];b=alpha[(71*j)%4095];assert mul(a,b)==1
        rows=[mul(a,1<<i) for i in range(12)]
        for t,r in enumerate(rows):
            for i in range(12):
                if r>>i&1:prep.cx(E[j][i],E[(-j)%4095][t]+B2)
        for sw,i,t in row_ops(rows):ops.append((sw,E[j][i],E[j][t]))
    for j in range(1,2048):
        for a,b in zip(E[j],E[4095-j]):ops.append((1,a,b))
    select=Ops();select.set(sel);select.set(eq,1);select.set(diff)
    for j in range(11,-1,-1):
        select.push(eq);select.push(c0+j);select.x(c1+j);select.op(193,m=sel,c=c1+j);select.x(c1+j);select.pop();select.pop()
        select.cx(c0+j,diff);select.cx(c1+j,diff);select.op(192,m=eq,c=diff);select.set(diff)
    select.set(eq);select.push(sel)
    qops=[(a,b) for i in range(35) for a,b in zip(S[i],S[69-i])]
    for a,b in qops:select.op(34,a,b)
    for sw,a,b in ops:
        if sw:select.swap(a,b)
        else:select.cx(a,b)
    select.pop()
    for j in range(B,sel):select.set(j)
    restore=Ops();restore.push(sel)
    for sw,a,b in reversed(ops):
        if sw:restore.swap(a,b)
        else:restore.cx(a,b)
    for a,b in reversed(qops):restore.op(34,a,b)
    restore.pop();restore.set(sel)
    out=Path('reciprocal');out.mkdir(exist_ok=True)
    emit_file(out/'selector_projection1.kmb',k,c1+12,[prep,(p,B2)])
    emit_file(out/'selector_transform.kmb',k,NEW,[select]);emit_file(out/'selector_restore.kmb',k,sel+1,[restore])
    p0=K('selector_projection0.kmb');p1=K(out/'selector_projection1.kmb');tr=K(out/'selector_transform.kmb');rs=K(out/'selector_restore.kmb')
    full=out/'selector_full.kmb'
    h=emit_file(full,k,NEW,[(p0,0),(p1,0),(tr,0),(k,0),(rs,0)])
    assert h[1]==900 and h[4]<499_000_000 and h[5]==k.h[5]
    rec=dict(parent_sha256=SHA,child_sha256=sha(full),qubits=h[1],classical_bits=h[2],ops=h[4],static_paid=h[5],selector=sel,count0=c0,count1=c1,mask_transform_basis_checks=4095*12,projection_sha256=sha('projection.kmb'),coordinate='reciprocal')
    (out/'build_receipt.json').write_text(json.dumps(rec,indent=2))
    for n in ['actual_parent.kmb','selector_projection0.kmb','virtual_all.deeper_panel.npz','replay_native.py']:
        f=out/n
        if not f.exists():f.symlink_to('../'+n)
    print(rec,flush=True)
if __name__=='__main__':main()
