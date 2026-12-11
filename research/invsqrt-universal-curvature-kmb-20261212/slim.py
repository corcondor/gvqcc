"""Reuse the certified redundant sign rail only during coherent phase."""
import json,hashlib,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import kickmix as km
import joint
from run_curve import curve,inject_offset,test,ar
from fit_curve import D,S

def lut_small(c,adr,z,w,toword,coin,dirty):
    split=len(adr)-len(w)
    # borrowed dirty controlled-X (the dirty qubit is restored)
    def C3(a,b,q,t):
        c.ccx(a,b,dirty);c.ccx(dirty,q,t)
        c.ccx(a,b,dirty);c.ccx(dirty,q,t)
    assert split in (3,4)
    for idx in range(1<<split):
        ns=[k for j,k in enumerate(adr[:split]) if not ((idx>>(split-1-j))&1)]
        for k in ns:c.x(k)
        a,b,e=adr[:3];t=w[0];root=w[-1]
        c.ccx(a,b,t)
        if split==3:c.ccx(t,e,root)
        else:C3(e,adr[3],t,root)
        joint.unand(c,a,b,t,coin)
        def down(d,p,k):
            q=adr[d]
            if d==len(adr)-1:
                m,n=toword[2*k:2*k+2]
                joint.fan(c,p,[z0 for j,z0 in enumerate(z) if m>>j&1])
                ts=[z0 for j,z0 in enumerate(z) if ((m^n)>>j)&1]
                if ts:
                    x=ts[0];joint.fan(c,x,ts[1:]);c.ccx(p,q,x);joint.fan(c,x,ts[1:])
                return
            u=w[d-split]
            c.x(q);c.ccx(p,q,u);down(d+1,u,2*k);joint.unand(c,p,q,u,coin);c.x(q)
            c.ccx(p,q,u);down(d+1,u,2*k+1);joint.unand(c,p,q,u,coin)
        down(split,root,idx)
        c.ccx(a,b,t)
        if split==3:joint.unand(c,t,e,root,coin)
        else:C3(e,adr[3],t,root)
        joint.unand(c,a,b,t,coin)
        for k in ns:c.x(k)

def groups3(c,x,d,work,cut,coin,o,retain_sign):
    a,b=[(F(k['A0']),F(k['A1'])) for k in o['charts']]
    sel=x[16];c.x(x[15])
    if not retain_sign:
        c.cx(x[15],d[-1]);dd=d[:-1]+[x[15]]
    else:dd=d
    off=b[0]*F(2)**-10
    lin={}
    def z(q,v):lin[q]=lin.get(q,F())+v
    edges={}
    for i,qi in enumerate(x[:16]):
        s=-1 if i==15 else 1
        z(qi,b[1]*F(2)**(1+i-31)*s)
        v=(a[1]-b[1])*F(2)**(i-31)*s
        z(qi,v);z(sel,v)
        c.cx(qi,sel);c.z_pow(sel,-v);c.cx(qi,sel)
        for j,qj in enumerate(dd):
            v=F(2)**(i+j-51)*(-1 if (i==15)^(j==12) else 1)
            if qi==qj:
                assert i+j>=cut
                z(qi,2*v)
            elif i+j<cut:
                z(qi,v);z(qj,v);off-=v/4
            else:edges.setdefault(v,[]).append((qi,qj))
    ts=work if retain_sign else work+[d[-1]]
    assert len(ts)==3
    for v,ps in edges.items():
        n=(len(ps)//3)*3
        for i in range(0,n,3):
            for (q,k),t in zip(ps[i:i+3],ts):c.ccx(q,k,t)
            a1,b1,c1=ts
            # parity phase, undo parity; balanced majority in one
            # original product wire, phase then undo. Never a fourth bit.
            c.cx(a1,c1);c.cx(b1,c1);c.z_pow(c1,2*v);c.cx(b1,c1);c.cx(a1,c1)
            c.cx(a1,b1);c.cx(a1,c1);c.ccx(b1,c1,a1);c.z_pow(a1,4*v)
            c.ccx(b1,c1,a1);c.cx(a1,c1);c.cx(a1,b1)
            for (q,k),t in zip(ps[i:i+3],ts):joint.unand(c,q,k,t,coin)
        for q,k in ps[n:]:z(q,v);z(k,v);c.cx(q,k);c.z_pow(k,-v);c.cx(q,k)
    z(sel,(a[0]-b[0])*F(2)**-9)
    for q,v in lin.items():
        if v:c.z_pow(q,v)
    if not retain_sign:c.cx(x[15],d[-1])
    c.x(x[15])
    return off

def build(o,wide):
    c=km.CircuitBuilder();c.set_max_qubits(wide)
    x=list(c.alloc_qubits(22));z=list(c.alloc_qubits(wide-22));coin=c.alloc_bits(1)[0]
    c.cx(x[16],x[17]);c.x(x[17]);c.x(x[21])
    d=x[17:17+35-wide]+z;w=x[17+35-wide:]
    assert len(d)==13 and len(w)==wide-30
    s1,s2=[a['slopes'] for a in o['charts']]
    bias=lambda s:-sum(z*(1<<(15-n)) for z,n in s)
    b=bias(s2);corr=bias(s1)-b
    def load():
        c.x(x[15])
        for i in range(9,15):c.cx(x[15],x[i])
        c.x(x[15])
        lut_small(c,list(reversed(x[9:15])),d,w,[(t+b)&8191 for t in o['table']],coin,x[0])
        c.x(x[15])
        for i in range(9,15):c.cx(x[15],x[i])
        c.x(x[15])
    load();c.free(ar(w))
    if corr:inject_offset(c,x,d,corr,1)
    joint.arithmetic(c,x,d,0,s2,s1,1)
    assert set(c.alloc_qubits(len(w)))==set(w)
    off=groups3(c,x,d,w,o['cut'],coin,o,wide==33)
    c.free(ar(w));joint.arithmetic(c,x,d,0,s2,s1,-1)
    if corr:inject_offset(c,x,d,corr,-1)
    assert set(c.alloc_qubits(len(w)))==set(w)
    load();c.x(x[21]);c.x(x[17]);c.cx(x[16],x[17])
    return c.finish_circuit(),off

def main():
    cases=json.loads(Path('curve_fit.json').read_text());p=Path('artifacts')
    rec=[];trials={}
    for w in (33,32):
        rr=[]
        for i,o in enumerate(cases):
            if any(k>15 for row in o["charts"] for s,k in row["slopes"]):continue
            if w==32:
                # Sign must agree everywhere, not merely on that test sample.
                for p0 in o['charts']:
                    z=np.take(o['table'],(S-1)//2)+sum(s*(D>>k) for s,k in p0['slopes'])
                    if any((z<0)!=(D<0)):break
                else:z=None
                if z is not None:continue
            c,off=build(o,w);assert c.num_qubits==w
            q=test(c,o,off,1,True)
            rr.append((q['width_times_C'],i))
            print(w,i,q['paid'],q['fine_rotations'],float(q['width_times_C']),flush=True)
        trials[str(w)]=rr
        _,i=min(rr);o=cases[i]
        c,off=build(o,w)
        f=p/f'curvature_{w}q.kmb';c.to_file(f,'kmb');c=km.Circuit.from_file(f,format='kmb')
        q=test(c,o,off)
        q.update(case=i,ops=len(c),name=f.name,bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest())
        rec.append(q);print('FINAL',w,q,flush=True)
    (p/'slim_receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    (p/'slim_trials.json').write_text(json.dumps(trials,indent=2)+'\n')
if __name__=='__main__':main()
