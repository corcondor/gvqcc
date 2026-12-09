#!/usr/bin/env python3
"""889Q physical linear chart and raw-public-mask phase contribution.
NOT a full DQI decoder: the nonlinear T/D residual is not implemented here.
No host-provided transformed mask is used by the circuit.
"""
from array import array
from pathlib import Path
from functools import lru_cache
import hashlib, struct, json, random, sys
import numpy as np
N=4095; W=35; Q=889; NC=49152; SCR=49140
E=[1]*(2*N); L=[-1]*4096
for i in range(N):
    a=E[i]; L[a]=i; E[i+N]=a
    if i+1<N: E[i+1]=(a<<1)^(0x1053 if a&2048 else 0)
assert len(set(E[:N]))==N
def m(a,b): return E[L[a]+L[b]] if a and b else 0
def inv(a): assert a; return E[N-L[a]]
def pw(a,k): return 1 if not k else E[(L[a]*k)%N] if a else 0
def sx(it):
    z=0
    for a in it:z^=a
    return z
def tr(a):
    z=0
    for _ in range(12):z^=a;a=m(a,a)
    assert z<2;return z
def dot(a,b):return sx(m(x,y) for x,y in zip(a,b))
def ev(p,x):
    z=0
    for a in p[::-1]:z=m(z,x)^a
    return z
def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]^=m(x,y)
    return c
def der(a):return [a[i+1] if not i&1 else 0 for i in range(len(a)-1)]
CHART=list(range(W)); A0=[1]
for x in CHART:A0=conv(A0,[x,1])
A=[0]*71
for i,a in enumerate(A0):A[2*i]=m(a,a)
def jets(s):
    B=[sx(m(A[j+k+1],s[k]) for k in range(70-j)) for j in range(70)]
    d=der(B)
    return [v for x in CHART for v in (ev(B,x),ev(d,x))]
def bits(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b
def linear_map(a):
    # M[input bit] = output word.
    return [m(a,1<<i) for i in range(12)]
def gf_eliminate(M):
    M=[list(r) for r in M]; n=len(M);ops=[]
    for i in range(n):
        j=next(j for j in range(i,n) if M[j][i])
        if i!=j:M[i],M[j]=M[j],M[i];ops.append(('s',i,j,0))
        z=inv(M[i][i])
        if z!=1:M[i]=[m(z,a) for a in M[i]];ops.append(('m',i,0,z))
        for j in range(n):
            if j==i or not M[j][i]:continue
            c=M[j][i];M[j]=[x^m(c,y) for x,y in zip(M[j],M[i])]
            ops.append(('a',i,j,c))
    assert M==[[int(i==j) for j in range(n)] for i in range(n)]
    return ops
def binary_eliminate(rows):
    r=rows[:];n=len(r);ops=[]
    for i in range(n):
        j=next(j for j in range(i,n) if r[j]>>i&1)
        if i!=j:r[i],r[j]=r[j],r[i];ops.append((34,i,j))
        for j in range(n):
            if j!=i and r[j]>>i&1:r[j]^=r[i];ops.append((33,i,j))
    assert r==[1<<i for i in range(n)];return ops
@lru_cache(None)
def scale_ops(c):
    cols=linear_map(c)
    rows=[sx(1<<i for i,v in enumerate(cols) if v>>j&1) for j in range(12)]
    return binary_eliminate(rows)[::-1]
class Tape:
    def __init__(self):self.op=bytearray();self.pl=[array('I') for _ in range(10)]
    def g(self,op,*w):
        self.op.append(op);a=(op&48)>>4
        for p,i in zip({0:[],1:[7],2:[5,6],3:[2,3,4]}[a],w[:a]):self.pl[p].append(i)
        if op&64:self.pl[8].append(w[a])
        if op&128:self.pl[9].append(w[-1])
    def write(self,path):
        with open(path,'wb') as f:
            f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'))
            f.write(struct.pack('<4I9Q',2,Q,NC,4165,len(self.op),len(self.pl[2]),len(self.pl[5]),len(self.pl[7]),len(self.pl[8]),len(self.pl[9]),0,0,0))
            for i in range(4165):
                q=i<70;j=i if q else i-70;name=('S' if q else 'E')+str(j)
                r=struct.pack('<2I',len(name),12)+name.encode()+struct.pack('<12I',*[(0x80000000 if q else 0)+12*j+k for k in range(12)])
                f.write(struct.pack('<2Q',0,len(r)));f.write(r)
            f.write(struct.pack('<2Q',1,len(self.op)));f.write(self.op)
            for i in range(2,10):
                f.write(struct.pack('<2Q',i,4*len(self.pl[i])));self.pl[i].tofile(f)
            f.write(struct.pack('<2Q',10,0));f.write(struct.pack('<3Q',11,8,0))
        h=hashlib.sha256()
        with open(path,'rb') as f:
            while b:=f.read(1<<20):h.update(b)
        return dict(Q=Q,classical_bits=NC,ops=len(self.op),paid=len(self.pl[2]),sha256=h.hexdigest())
def chart_gates():
    cols=[jets([int(i==j) for i in range(70)]) for j in range(70)]
    M=[list(r) for r in zip(*cols)]
    g=[]
    for kind,i,j,c in reversed(gf_eliminate(M)):
        if kind=='s':g.extend((34,12*i+k,12*j+k) for k in range(12))
        elif kind=='m':g.extend((op,12*i+a,12*i+b) for op,a,b in scale_ops(inv(c)))
        else:
            for k,z in enumerate(linear_map(c)):
                g.extend((33,12*i+k,12*j+l) for l in bits(z))
    return g
@lru_cache(None)
def mask_map(c):
    # Adjoint identity Tr(delta(M)*c*2^j)=dot_bits(M,c*2^j).
    return [(i,j) for j in range(12) for i in bits(m(c,1<<j))]
def build():
    g=chart_gates()
    chart=Tape()
    for x in g:chart.g(*x)
    chart.g(17,888);chart.g(17,888);chart.g(64,NC-1)
    ci=chart.write('hermite_chart.kmb')
    t=Tape()
    for x in g:t.g(*x)
    # C(x_i)=delta(M_i)/x_i. For nonzero a != x_i,
    # L_i'(a)=x_i/[a(a+x_i)]; at a=x_i, L_i'=1/x_i.
    # At a=0, L_i=1, L_i'=1/x_i.
    # Residue of B*C/A at a double node:
    # [ B(a)*C'(a)+B'(a)*C(a) ] / A0'(a)^2.
    for j,a in enumerate(CHART):
        h=inv(pw(ev(der(A0),a),2))
        for typ in (0,1):
            for i,x in enumerate(E[:N]):
                if typ==0:
                    c=m(h,pw(inv(x),2)) if a==0 or a==x else m(h,inv(m(a,a^x)))
                else:
                    c=m(h,inv(x)) if not a or a==x else 0
                if not c:continue
                for b,k in mask_map(c):t.g(194,SCR+k,12*i+b)
            for k in range(12):t.g(144,12*(2*j+typ)+k,SCR+k)
            for k in range(12):t.g(64,SCR+k)
    for x in g[::-1]:t.g(*x)
    t.g(17,888);t.g(17,888)
    return ci,t.write('hermite_linear_defect.kmb')
DUAL=[0]*4096
for a in range(4096):
    d=sx(tr(m(a,1<<j))<<j for j in range(12));DUAL[d]=a
def fft(v,r):
    n=len(v)
    if n==1:return v
    q=next(p for p in (3,5,7,13) if n%p==0);s=n//q
    a=[fft(v[k::q],pw(r,q)) for k in range(q)]
    return [sx(m(pw(r,j*k),a[k][j%s]) for k in range(q)) for j in range(n)]
def linear_reference(s,M):
    # Independent reference via full polynomial Fourier interpolation and
    # ordinary polynomial division by A. No use of jet derivative formula.
    C=fft([m(DUAL[v],inv(x)) for v,x in zip(M,E[:N])],E[N-1])
    for j in range(N-1,69,-1):
        a=C[j]
        if a:
            for k,b in enumerate(A):C[j-70+k]^=m(a,b)
    assert not any(C[70:])
    return tr(dot(C[:70],s))
def fixture(w,rng):
    pos=rng.sample(range(N),w);amp=[rng.randrange(1,4096) for _ in pos]
    M=[rng.randrange(4096) for _ in range(N)];s=[0]*70
    for i,v in zip(pos,amp):
        x=E[i];a=m(v,x)
        for j in range(70):s[j]^=a;a=m(a,x)
    return s,M,sx((M[i]&v).bit_count()&1 for i,v in zip(pos,amp))
def tobits(a):
    a=np.array(a,dtype=np.int64)
    return ((a[:,:,None]>>np.arange(12))&1).transpose(1,2,0).reshape(-1,len(a)).astype(bool)
def native():
    import kickmix as km
    ci,li=build()
    print('BUILT',json.dumps(dict(chart=ci,linear=li)),flush=True)
    rng=random.Random(0x12DEFE);fs=[fixture(w,rng) for w in range(36)]
    fs += [( [rng.randrange(4096) for _ in range(70)], [rng.randrange(4096) for _ in range(N)], None) for _ in range(4)]
    ss=tobits([f[0] for f in fs]);mm=tobits([f[1] for f in fs]);expect=np.array([linear_reference(f[0],f[1]) for f in fs],dtype=bool)
    q=km.array([km.q(i) for i in range(840)]);anc=km.array([km.q(i) for i in range(840,889)])
    b=km.array([km.b(i) for i in range(49140)]);work=km.array([km.b(i) for i in range(49140,49152)])
    chart=km.Circuit.from_file('hermite_chart.kmb',format='kmb')
    t=km.Simulator(batch_size=len(fs),debug_print=False,counting_operations=True,seed=1210)
    t.use_same_registers_as(chart);t.write_across_shots(q,ss);t.do(chart)
    chart_errors=int((t.read_across_shots(q)^tobits([jets(f[0]) for f in fs])).any(axis=0).sum())
    del t,chart
    c=km.Circuit.from_file('hermite_linear_defect.kmb',format='kmb')
    t=km.Simulator(batch_size=len(fs),debug_print=False,counting_operations=True,seed=1211)
    t.use_same_registers_as(c);t.write_across_shots(q,ss);t.write_across_shots(b,mm);t.do(c)
    err=int((t.read_across_shots(q)^ss).any(axis=0).sum())
    ph=int((t.read_phase_flipped_across_shots()^expect).sum())
    an=int(t.read_across_shots(anc).any(axis=0).sum())
    ma=int((t.read_across_shots(b)^mm).any(axis=0).sum())
    cl=int(t.read_across_shots(work).any(axis=0).sum())
    old=sum(int(bool(expect[i])!=bool(fs[i][2])) for i in range(36))
    z=dict(scope='actual raw-mask linear part only; not full DQI phase',cases=len(fs),all_weights_cases=36,
           chart_errors=chart_errors,linear_phase_errors=ph,syndrome_errors=err,ancilla_errors=an,mask_errors=ma,private_bits_errors=cl,
           mismatch_against_full_DQI_phase_on_36=old,chart=ci,linear=li,native_paid=int(t.operation_statistics().num_toffoli_like),
           native_stats=dict(t.operation_statistics()))
    print('RECEIPT',json.dumps(z),flush=True);Path('native_linear_receipt.json').write_text(json.dumps(z,indent=2))
    assert not (chart_errors or ph or err or an or ma or cl)
if __name__=='__main__':native()
