"""Corrected cubic InvSqrt: no product register, local signed phase kernel."""
import math, hashlib, json, random
from fractions import Fraction as F
from pathlib import Path
import kickmix as km

N=3133452
P=22
D=16
W=12
CUT=9
MARGIN=5.3057561826715081e-12
# x's low 16 bits are the exact mantissa residual at e=21;
# the same kernel also accepts a mantissa supplied on these wires.
def quant(f,x): return math.ldexp(math.floor(math.ldexp(x,f)+.5),-f)
def params(par,j):
    c=1+(2*j+1)/64
    g=1/math.sqrt((1<<par)*c)
    r=1/(64*c); h=35/128
    a=[g*(1-h*r**4/8),-g/(2*c),g*(3/8+h*r*r)/(c*c),-5*g/(16*c**3)]
    a=[quant(k,v) for k,v in zip((31,25,19,14),a)]
    vb=a[2]+abs(a[3])/64+2**-20
    f=19 if vb/64*2**19<2046.5 else 18
    return f,a

def fields(x):
    e=x.bit_length()-1
    y=x<<(21-e)
    b=y&65535
    j=(y>>16)&31
    f,a=params(e&1,j)
    d7=((b&~511)+256-32768)*2**-21
    d15=((b&~1)+1-32768)*2**-21
    v2=quant(19,a[2]+d7*a[3])
    dv=math.floor(math.ldexp(d15*v2,f)+.5)
    assert -2048<=dv<=2047
    return e//2,f,b,dv,j,e&1

def edges(k,f,cut):
    # Parameters are half-turns, hence +1 in binary exponent.
    return [(i,j, F((-1 if (i==D-1)^(j==W-1) else 1))*F(2)**(1+i+j-21-f-k))
            for i in range(D) for j in range(W) if i+j>=cut]

def prep(k,f,cut,mode,chart=None):
    all_edges=edges(k,f,cut)
    c=km.CircuitBuilder()
    x=list(c.create_quantum_register(P,'x'))
    z=list(c.create_quantum_register(W,'delta'))
    d=x[:D]
    c.x(d[-1])  # offset binary → signed d16
    lin={}
    if chart is not None:
        par,j=chart
        ft,a=params(par,j)
        assert ft==f
        for i,q in enumerate(d):
            lin[i]=F(a[1])*F(2)**(1+i-21-k)*(-1 if i==15 else 1)
        # A0 and the omitted-term bias are common to this fixed chart.
        # They are not included in this local circuit; ABI fixes phase up to that constant.
    if mode in ('parity','parity_linear_low'):
        if mode=='parity_linear_low':
            for i,j,a in edges(k,f,0):
                if i+j<cut:
                    lin[i]=lin.get(i,F())+a/2;lin[D+j]=lin.get(D+j,F())+a/2
        # ab=(a+b-(a xor b))/2; linear leg sums are fused into the A1 leg.
        for i,j,a in all_edges:
            c.cx(d[i],z[j]);c.z_pow(z[j],-a/2);c.cx(d[i],z[j])
            lin[i]=lin.get(i,F())+a/2
            lin[D+j]=lin.get(D+j,F())+a/2
        for i,a in lin.items():
            if a:c.z_pow((d+z)[i],a)
    elif mode in ('and_inverse','and_hmr'):
        q=c.alloc_qubits(1)[0]
        b=c.alloc_bits(1)[0] if mode.endswith('hmr') else None
        for i,j,a in all_edges:
            c.ccx(d[i],z[j],q)
            c.z_pow(q,a)
            if b is None:
                c.ccx(d[i],z[j],q)
            else:
                c.hmr(q,b);c.push_condition(b);c.cz(d[i],z[j]);c.pop_condition()
        for i,a in lin.items():
            if a:c.z_pow((d+z)[i],a)
    elif mode=='group3':
        w=list(c.alloc_qubits(4))
        b=c.alloc_bits(1)[0]
        groups={}
        for i,j,a in all_edges:groups.setdefault(a,[]).append((d[i],z[j]))
        for a,terms in groups.items():
            for ix in range(0,len(terms),3):
                g=terms[ix:ix+3]
                for (p,q),r in zip(g,w):c.ccx(p,q,r)
                if len(g)==3:
                    p,q,r,t=w
                    c.cx(p,q);c.cx(p,r);c.cx(p,t);c.ccx(q,r,t);c.cx(q,r);c.cx(p,r)
                    c.z_pow(r,a);c.z_pow(t,2*a)
                    c.cx(p,r);c.cx(q,r);c.ccx(q,r,t);c.cx(p,t);c.cx(p,r);c.cx(p,q)
                else:
                    for k in range(len(g)):c.z_pow(w[k],a)
                for (p,q),r in zip(g,w):
                    c.hmr(r,b);c.push_condition(b);c.cz(p,q);c.pop_condition()
        for i,a in lin.items():
            if a:c.z_pow((d+z)[i],a)
    else:raise ValueError(mode)
    c.x(d[-1])
    return c.finish_circuit(),all_edges

def inputpack(rows,q):
    p=[0]*q
    for i,(x,d) in enumerate(rows):
        for j in range(P):p[j]|=((x>>j)&1)<<i
        for j in range(W):p[P+j]|=((d>>j)&1)<<i
    return p

def exact(rows,es,k,chart,f,cut,mode):
    phases=[]
    B=1<<53
    for x,w in rows:
        d=(x^32768)&65535
        dyad=sum(a for i,j,a in es if (d>>i)&(w>>j)&1)
        if mode=='parity_linear_low':
            dyad+=sum(a*((d>>i&1)+(w>>j&1))/2 for i,j,a in edges(k,f,0) if i+j<cut)
        if chart is not None:
            _,a=params(*chart)
            dyad+=F(a[1])*((x&65535)-32768)*F(2)**(1-21-k)
        phases.append(dyad%2)
    return phases

def run_case(output,k,f,mode,chart,cut,rows):
    circ,es=prep(k,f,cut,mode,chart)
    label=f'k{k}_f{f}_j{chart[1] if chart else "any"}_cut{cut}_{mode}'
    p=output/(label+'.kmb')
    circ.to_file(p,'kmb')
    c=km.Circuit.from_file(p,format='kmb')
    qs=[km.q(i) for i in range(c.num_qubits)]
    static_ops=len(c)
    stats=None
    exp=exact(rows,es,k,chart,f,cut,mode)
    # Independent "kept high diagonals" integer-products check.
    if cut<=11 and mode!='parity_linear_low':
        for (x,z),v in zip(rows,exp):
            d=(x&65535)-32768
            bias=0
            for i in range(cut):
                if (d>>i)&1:bias+=(z&((1<<(cut-i))-1))<<i
            r=F(d*z-bias)*F(2)**(1-21-f-k)
            if chart:
                _,a=params(*chart)
                r+=F(a[1])*d*F(2)**(1-21-k)
            assert r%2==v
    nseeds=4 if mode.endswith('hmr') or mode=='group3' else 1
    for s in range(nseeds):
        for off in range(0,len(rows),64):
            xs=rows[off:off+64]
            inp=inputpack(xs,c.num_qubits)
            sim=km.Simulator(batch_size=len(xs),counting_operations=True,seed=0x51A+s*1949+off)
            sim.use_same_registers_as(c)
            sim.write_across_shots(qs,inp);sim.do(c)
            assert list(sim.read_across_shots(qs,out=int))==inp
            assert all((sim.read_shot_phase(i)-exp[off+i])%2==0 for i in range(len(xs))),label
            q=sim.operation_statistics()
            costs=[q.num_toffoli_like/len(xs),q.num_t_like/len(xs),
                   q.num_z_pow(min_clifford_hierarchy_level=4)/len(xs)]
            if stats is None:stats=costs
            assert stats==costs
    toff,T,rot=stats
    margin=2.3002491664184603e-12 if mode=='parity_linear_low' else MARGIN
    eps=min(1, math.pi*margin/max(1,rot))
    C=toff+T/4+rot*(.56*math.log2(1/eps)+5.3)/4
    return dict(k=k,f=f,chart=chart,method=mode,discard_below=cut,qubits=c.num_qubits,
                ops=static_ops,active_pairs=len(es),native_inputs=len(rows),seeds=nseeds,
                errors=0,measured_toffoli=toff,explicit_t=T,fine_rotations=rot,
                conditional_synthesis_eps=eps,phase_cost_with_synthesis_conditional=C,
                width_times_local_C=c.num_qubits*C,name=p.name,
                sha256=hashlib.sha256(p.read_bytes()).hexdigest())

def main():
    p=Path('artifacts');p.mkdir(exist_ok=True)
    rng=random.Random(0x34aa2026)
    out=[]
    for f,j in [(18,0),(19,6)]:
        k=10; chart=(1,j) if f==18 else (0,j)
        # Real upper-domain chart-0/odd examples, and separately normalized
        # even-exponent chart-6 examples packed into the same local ABI.
        e=(k*2)+chart[0]
        start=(1<<e)+(j<<(e-5))
        xss=[start+u for u in [0,1,(1<<(e-6))-1,1<<(e-6),(1<<(e-5))-1]]
        xss+=[start+rng.randrange(1<<(e-5)) for _ in range(251)]
        real=[(b,z) for x in xss for kk,ff,b,z,jj,pp in [fields(x)] if (kk,ff,jj,pp)==(k,f,j,chart[0])]
        assert len(real)==256
        fixed=[0,1,32767,32768,32769,65535]
        raw=real+[(b,w) for b in fixed for w in (-2048,-2047,-1,0,1,2047)]
        raw+= [(rng.randrange(1<<22),rng.randrange(-2048,2048)) for _ in range(220)]
        assert len(raw)==512
        for mode in ('parity','and_inverse','and_hmr','group3'):
            out.append(run_case(p,k,f,mode,chart,9,raw))
        out.append(run_case(p,k,f,'parity',chart,0,raw))
        out.append(run_case(p,k,f,'parity_linear_low',chart,11,raw))
    (p/'receipt.json').write_text(json.dumps(out,indent=2)+'\n')
    for q in out:print(q)
if __name__=='__main__':main()
