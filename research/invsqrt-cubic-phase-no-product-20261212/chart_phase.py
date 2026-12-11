"""22Q fixed-chart InvSqrt, directly lowering corrected cubic to parity phase."""
from fractions import Fraction as F
from pathlib import Path
import hashlib, json, math
import numpy as np
import kickmix as km
from product_phase import params

def sw(a):
    b=a.copy()
    l=1
    while l<len(a):
        q=b.reshape(-1,2*l)
        p=q[:,:l].copy();r=q[:,l:].copy()
        q[:,:l]=p+r;q[:,l:]=p-r
        l*=2
    return b

def prod(a,b):
    w={}
    for i,x in a.items():
        for j,y in b.items():w[i^j]=w.get(i^j,F())+x*y
    return w

def spectrum(e,j):
    _,A=params(e&1,j)
    f=e-5
    pol={0:-F(2)**(-e-1)}
    for i in range(f):pol[1<<i]=-F(2)**(i-e-1)
    terms={};v={0:F(1)}
    for t,a in enumerate(A):
        for mask,w in v.items():terms[mask]=terms.get(mask,F())+F(a)*w*F(2)**(-(e//2))
        v=prod(v,pol)
    return terms

def joint_spectrum(e,j,count):
    if count==1:return spectrum(e,j)
    t=[spectrum(e,j+c) for c in range(count)]
    s={}
    for mask in set().union(*(v.keys() for v in t)):
        for sc in range(count):
            value=sum((v.get(mask,F())*(-1 if (i&sc).bit_count()&1 else 1) for i,v in enumerate(t)),F())/count
            if value:s[mask|(sc<<(e-5))]=value
    return s

def chart(e,j,p,count=1):
    n=count<<(e-5)
    assert j%count==0
    s=joint_spectrum(e,j,count)
    freq=sorted((t for t in s if t and s[t]),key=lambda t:-abs(s[t]))
    start=(1<<e)+(j<<(e-5))
    length=min(n,3133452-start+1); assert length==n
    x=np.arange(start,start+length,dtype=np.int64)
    g=1/np.sqrt(x)
    tol=g*2**-24
    y=np.full(n,float(s[0]))
    ratio=None
    ramp=[]
    ii=np.arange(n,dtype=np.int32)
    par=np.array([-1 if i.bit_count()&1 else 1 for i in range(n)],dtype=np.int8)
    for a in freq:
        y+=float(s[a])*par[ii&a]
        ratio=np.max(abs(y-g)/tol)
        ramp.append(ratio)
        if ratio<.73:break
    f=freq[:len(ramp)]
    cb=km.CircuitBuilder();q=list(cb.create_quantum_register(22,'x'))
    # Omit the constant global phase on the fixed chart only.
    # c*sign(p) = c-2c*p. API takes half-turns; factor -4c.
    for t in f:
        bs=[q[i] for i in range(e-5+(count.bit_length()-1)) if t>>i&1]
        for k in bs[1:]:cb.cx(k,bs[0])
        cb.z_pow(bs[0],-4*s[t])
        for k in reversed(bs[1:]):cb.cx(k,bs[0])
    c=cb.finish_circuit()
    name=f'fixed_chart_e{e}_j{j}'+(f'_n{count}' if count>1 else '')+'.kmb'
    path=p/name;c.to_file(path,'kmb');c=km.Circuit.from_file(path,format='kmb')
    correction=sum((s[t] for t in f),s[0])
    # Read native phases once per input across the entire chart, verify
    # emitted tape not merely the source polynomial.
    worst=0.; margin=1.; nrot=None; nccx=None; max_fit_error=0.
    for off in range(0,length,512):
        xs=x[off:off+512]; raw=[sum(((int(z)>>i)&1)<<h for h,z in enumerate(xs)) for i in range(22)]
        sim=km.Simulator(batch_size=len(xs),counting_operations=True,seed=1721+off)
        sim.use_same_registers_as(c);sim.write_across_shots('x',raw);sim.do(c)
        assert list(sim.read_across_shots('x',out=int))==raw
        d=sim.operation_statistics()
        if nrot is None:nrot=d.num_z_pow(min_clifford_hierarchy_level=4)/len(xs);nccx=d.num_toffoli_like/len(xs)
        assert d.num_toffoli_like==0
        for i,v in enumerate(xs):
            z=float((sim.read_shot_phase(i)/2+correction)%1)
            er=abs((z-g[off+i]+.5)%1-.5)
            assert er<=tol[off+i]
            max_fit_error=max(max_fit_error,abs(z-y[off+i]))
            worst=max(worst,er/tol[off+i]);margin=min(margin,tol[off+i]-er)
    eps=math.pi*margin/max(1,nrot)
    C=nccx+nrot*(.56*math.log2(1/eps)+5.3)/4
    assert max_fit_error<2e-15
    return dict(e=e,segment=j,segments=count,wires=c.num_qubits,ops=len(c),inputs=length,start=start,end=start+length-1,
                nonzero_parities=len(freq),kept_parities=len(f),raw_toffoli=nccx,fine_rotations=nrot,
                worst_error_over_tol=worst,margin=margin,direct_synthesis_eps=eps,
                width_times_scope_cost=c.num_qubits*C,constant_turns=str(correction),
                errors=0,scope='fixed exponent and contiguous segment group; one common global phase offset provided; other x outside contract',
                name=name,sha256=hashlib.sha256(path.read_bytes()).hexdigest())

if __name__=='__main__':
    p=Path('artifacts');p.mkdir(exist_ok=True)
    rows=[chart(e,j,p,c) for e,j,c in [(21,0,1),(20,6,1),(21,14,1),(21,0,4),(21,0,8)]]
    (p/'charts.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(json.dumps(rows,indent=2))
