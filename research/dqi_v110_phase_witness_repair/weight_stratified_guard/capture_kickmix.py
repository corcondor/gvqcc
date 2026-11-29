"""Synthesize and verify an in-place native linear snapshot coordinate change."""
import argparse,json
from pathlib import Path
import numpy as np
import kickmix as km

def locations(forms,width):
    pv={};cols=[]
    for i in range(width):
        x=sum(((r>>i)&1)<<j for j,r in enumerate(forms))
        while x:
            a=x.bit_length()-1
            if a not in pv:pv[a]=x;cols.append(i);break
            x^=pv[a]
    if len(cols)!=len(forms):raise ValueError("early capture does not have independent rows")
    return cols

def make(forms,width):
    piv=locations(forms,width)
    mat=[sum(((row>>i)&1)<<j for j,i in enumerate(piv)) for row in forms]
    gates=[]
    def cx(a,b):gates.append(f"CX q{piv[a]} q{piv[b]}")
    for j in range(len(mat)):
        x=next(i for i in range(j,len(mat)) if mat[i]>>j&1)
        if x!=j:mat[x],mat[j]=mat[j],mat[x]; cx(j,x);cx(x,j);cx(j,x)
        for i,row in enumerate(mat):
            if i==j or not(row>>j&1):continue
            mat[i]^=mat[j];cx(j,i)
    assert mat==[1<<j for j in range(len(mat))]
    seq=gates[::-1]
    pole=sum(1<<j for j in piv)
    for row,dst in zip(forms,piv,strict=True):
        active=row&~pole
        while active:
            b=(active&-active).bit_length()-1;active^=1<<b
            seq.append(f"CX q{b} q{dst}")
    return piv,seq

def verify(forms,width):
    piv,seq=make(forms,width)
    qr=km.array([km.q(i) for i in range(width)])
    header=f"APPEND_TO_REGISTER q{width-1} r0\nREGISTER r0\n"
    fwd=km.Circuit(header+"\n".join(seq))
    back=km.Circuit(header+"\n".join(seq[::-1]))
    batch=np.eye(width,dtype=bool)
    exp=batch.copy()
    for i,r in zip(piv,forms,strict=True):
        exp[i]=np.array([(r>>j)&1 for j in range(width)],dtype=bool)
    sim=km.Simulator(batch_size=width,seed=28,debug_print=False,counting_operations=True)
    sim.use_same_registers_as(fwd);sim.write_across_shots(qr,batch);sim.do(fwd)
    assert np.array_equal(sim.read_across_shots(qr),exp)
    assert not sim.read_phase_flipped_across_shots().any()
    assert sim.operation_statistics().num_toffoli_like==0
    sim.do(back);assert np.array_equal(sim.read_across_shots(qr),batch)
    return dict(qubits=width,output_bits=len(piv),cx=len(seq),paid=0,basis=width,
        targets=piv,phase_mismatches=0,inverse_mismatches=0)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('map',type=Path)
    a.add_argument('--cut',type=int,nargs='*')
    r=a.parse_args();m=json.loads(r.map.read_text())['captures']
    cuts=list(map(str,r.cut or [int(i) for i in m]))
    out=[]
    for i in cuts:
        f=[int(z,16) for z in m[i]['early']]
        out.append(dict(cut=int(i),**verify(f,900)))
    print(json.dumps(out,indent=2))
