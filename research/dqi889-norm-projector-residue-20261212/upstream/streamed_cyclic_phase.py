#!/usr/bin/env python3
"""NOT ADOPTED: width-bounded direct cyclic phase from a supplied annihilator.
Raw-syndrome-to-annihilator conversion is NOT implemented by this file.
The 35-word syndrome-state block is advanced reversibly; no long radix bank.
"""
from array import array
from functools import lru_cache
import hashlib, json, math, struct, sys
import numpy as np
N=4095; W=35; MOD=0x1053
EXP=[1]*8190; LOG=[-1]*4096
for i in range(N):
    x=EXP[i]; LOG[x]=i; EXP[i+N]=x
    if i+1<N: EXP[i+1]=(x<<1)^ (MOD if x&2048 else 0)
assert len(set(EXP[:N]))==N
def mul(a,b): return EXP[LOG[a]+LOG[b]] if a and b else 0
def inv(a): return EXP[N-LOG[a]] if a else 0
def power(a,k): return 1 if not k else EXP[(LOG[a]*k)%N] if a else 0
def tr(a):
    z=0
    for _ in range(12): z^=a; a=mul(a,a)
    assert z<2
    return z
def dot(a,b):
    r=0
    for x,y in zip(a,b): r^=mul(x,y)
    return r
def linpoly(a,t):
    s=0
    for x in a[::-1]: s=mul(s,t)^x
    return s
def polyprod(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]^=mul(x,y)
    return c
@lru_cache(None)
def lagrange(n):
    P=[1]
    for t in range(n): P=polyprod(P,[t,1])
    rows=[]
    for t in range(n):
        q=[0]*n; q[-1]=1
        for j in range(n-2,-1,-1): q[j]=P[j+1]^mul(t,q[j+1])
        den=linpoly(q,t); rows.append([mul(x,inv(den)) for x in q])
    return rows

# Upstream published symmetric 42-product multiplication tensor (Apache-2.0).
RANK42=[(81,81,3794),(1697,1697,3283),(1776,1776,1958),(321,321,2933),(272,272,1447),(2016,2016,2420),(3423,3423,3672),(3439,3439,1197),(48,48,1875),(3855,3855,1022),(592,592,3494),(608,608,2315),(723,723,3125),(3165,3165,460),(3726,3726,3284),(2617,2617,3352),(2282,2282,301),(1636,1636,225),(1877,1877,2355),(4027,4027,3519),(2286,2286,3548),(3879,3879,99),(2162,2162,2384),(156,156,1263),(701,701,1900),(119,119,845),(714,714,1430),(393,393,1755),(820,820,439),(510,510,762),(1947,1947,1272),(233,233,2313),(1906,1906,2314),(3943,3943,3),(2300,2300,1275),(3982,3982,3570),(999,999,1457),(515,515,2791),(484,484,3785),(729,729,1070),(318,318,415),(218,218,2936)]
for i in range(12):
    for j in range(12):
        p=0
        for a,b,c in RANK42:
            if (a>>i)&(b>>j)&1: p^=c
        assert p==mul(1<<i,1<<j)

def bits(q,mask): return [q+i for i in range(12) if mask>>i&1]
@lru_cache(None)
def mul_columns(c): return tuple(mul(c,1<<i) for i in range(12))
def pull(mask,c): return sum(((mask&x).bit_count()&1)<<i for i,x in enumerate(mul_columns(c)))

class Tape:
    def __init__(self): self.ops=bytearray(); self.a=[array('I') for _ in range(10)]
    def gate(self,op,*args):
        self.ops.append(op); ar=(op&48)>>4
        for plane,x in zip({0:[],1:[7],2:[5,6],3:[2,3,4]}[ar],args[:ar]): self.a[plane].append(x)
        if op&128: self.a[9].append(args[-1])
    def cx(self,a,b):
        assert a!=b; self.gate(33,a,b)
    def cc(self,a,b,c):
        assert len({a,b,c})==3; self.gate(49,a,b,c)
    def swap(self,a,b):
        if a!=b:self.gate(34,a,b)
    def linear(self,src,dst,c=1):
        if not c:return
        for i,m in enumerate(mul_columns(c)):
            for j in range(12):
                if m>>j&1:self.cx(src+i,dst+j)
    def mult(self,a,b,out):
        for l,r,p in RANK42:
            self.term(bits(a,l),bits(b,r),bits(out,p))
    def term(self,L,R,T):
        if not L or not R or not T:return
        assert not(set(L)&set(R) or set(L)&set(T) or set(R)&set(T))
        for i in L[1:]:self.cx(i,L[0])
        for i in R[1:]:self.cx(i,R[0])
        for i in T[1:]:self.cx(T[0],i)
        self.cc(L[0],R[0],T[0])
        for i in T[1:][::-1]:self.cx(T[0],i)
        for i in R[1:][::-1]:self.cx(i,R[0])
        for i in L[1:][::-1]:self.cx(i,L[0])
    def square_xor(self,a,b,e=2):
        for i in range(12):
            for j in bits(b,power(1<<i,e)):self.cx(a+i,j)
    def inverse_xor(self,a,out,t,u,v):
        # Norm to GF64, inversion as a 6-bit Boolean map, multiply by conjugate.
        # 3 temporary words. The input and all temporaries are restored.
        import itertools
        sub=[x for x in range(4096) if power(x,64)==x]
        sel=next(s for s in itertools.combinations(range(12),6)
                 if len({sum(((x>>i)&1)<<j for j,i in enumerate(s)) for x in sub})==64)
        coeff=[0]*64
        for x in sub:coeff[sum(((x>>i)&1)<<j for j,i in enumerate(sel))]=inv(x)
        for j in range(6):
            for x in range(64):
                if x>>j&1:coeff[x]^=coeff[x^(1<<j)]
        def norm():
            self.square_xor(a,u,64);self.mult(a,u,t);self.square_xor(a,u,64)
        def subinv():
            for mon,p in enumerate(coeff):
                if not p:continue
                L=[t+sel[j] for j in range(6) if mon>>j&1];T=bits(v,p)
                if not L:
                    for q in T:self.gate(17,q)
                elif len(L)==1:
                    for q in T:self.cx(L[0],q)
                elif len(L)==2:self.term([L[0]],[L[1]],T)
                else:
                    self.cc(L[0],L[1],u)
                    for i in range(2,len(L)-1):self.cc(u+i-2,L[i],u+i-1)
                    self.term([u+len(L)-3],[L[-1]],T)
                    for i in range(len(L)-2,1,-1):self.cc(u+i-2,L[i],u+i-1)
                    self.cc(L[0],L[1],u)
        norm();subinv();self.square_xor(a,u,64);self.mult(u,v,out)
        self.square_xor(a,u,64);subinv();norm()
    def stats(self):
        return dict(Q=889,ops=len(self.ops),paid=len(self.a[2]))
    def write(self,path):
        # Keep the declared width canonical even in the init-only tape.
        self.gate(17,888);self.gate(17,888)
        with open(path,'wb') as f:
            f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'))
            f.write(struct.pack('<4I9Q',2,889,49140,4165,len(self.ops),len(self.a[2]),len(self.a[5]),len(self.a[7]),0,len(self.a[9]),0,0,0))
            for i in range(4165):
                q=i<70;j=i if q else i-70;name=('S' if q else 'E')+str(j);p=struct.pack('<2I',len(name),12)+name.encode()+struct.pack('<12I',*[(0x80000000 if q else 0)+12*j+k for k in range(12)])
                f.write(struct.pack('<2Q',0,len(p)));f.write(p)
            f.write(struct.pack('<2Q',1,len(self.ops)));f.write(self.ops)
            for k in range(2,10):
                f.write(struct.pack('<2Q',k,4*len(self.a[k])));self.a[k].tofile(f)
            f.write(struct.pack('<2Q',10,0));f.write(struct.pack('<3Q',11,8,0))

# D(z)=1+d_1 z+...+d_35 z^35; q[0..419]=d_1..d_35,
# q[420..839]=35 consecutive weighted moments.
D=[None]+[12*i for i in range(W)]
S=[420+12*i for i in range(W)]
A=840;B=852;TMP=864;ID=876
def cross_gate(t,coef,left,right):
    """Cross update: right_i ^= sum_j coef[a+i-j] left_j.
    n=a+b-1 field products via transposed Lagrange; dirty output direct.
    coef[0] unused. coef entries are starts of 12-bit words.
    """
    a=len(left);b=len(right);n=a+b-1
    for z,row in enumerate(lagrange(n)):
        # lambda_z = sum_l L_z,l * d_(l+1)
        for k,c in enumerate(row):t.linear(coef[k+1],A,c)
        for j,q in enumerate(left):t.linear(q,B,power(z,a-1-j))
        # Use one actual field multiply, fan each product term into every output.
        for l,r,p in RANK42:
            dst=[]
            for i,q in enumerate(right):dst.extend(bits(q,mul(p,power(z,i))))
            t.term(bits(A,l),bits(B,r),dst)
        for j,q in reversed(list(enumerate(left))):t.linear(q,B,power(z,a-1-j))
        for k,c in reversed(list(enumerate(row))):t.linear(coef[k+1],A,c)
def split(n):return n//2
def lower(t,coef,words,reverse=False,diag=None):
    if len(words)==1:
        if diag is None:return
        if reverse:raise ValueError('not required')
        q=words[0]
        t.mult(diag,q,TMP)
        for i in range(12):t.swap(q+i,TMP+i)
        t.mult(ID,q,TMP)
        return
    a=split(len(words));L=words[:a];R=words[a:]
    if not reverse:
        lower(t,coef,R,diag=diag);cross_gate(t,coef,L,R);lower(t,coef,L,diag=diag)
    else:
        lower(t,coef,L,reverse=True);cross_gate(t,coef,L,R);lower(t,coef,R,reverse=True)

def build(t,with_phase=True,with_advance=True,hoisted=False):
    if with_phase:
        # Interface: first 35 public words are the 35 spectral mask coefficients
        # in bitwise dual coordinates. Raw M -> spectral mask is classical,
        # not emitted by this component.
        for i,q in enumerate(S):
            for j in range(12):t.gate(144,q+j,12*i+j)
    if with_advance:
        if not hoisted:t.inverse_xor(D[-1],ID,A,B,TMP)
        lower(t,[None]+D[1:][::-1][1:],S[::-1],diag=D[-1])
        lower(t,D,S,reverse=True)
        if not hoisted:t.inverse_xor(D[-1],ID,A,B,TMP)

# CPU arithmetic model of the same block recurrence (different implementation).
def advance(D,s):
    p=[0]*W
    for i in range(W):
        for j in range(i,W):p[i]^=mul(D[W+i-j],s[j])
    y=p[:]
    for i in range(W):
        for j in range(i):y[i]^=mul(D[i-j],y[j])
    return y
def fft(v,root):
    n=len(v)
    if n==1:return v[:]
    q=next(p for p in [3,5,7,13] if n%p==0);m=n//q
    sub=[fft(v[r::q],power(root,q)) for r in range(q)]
    return [dot([power(root,j*r) for r in range(q)],[a[j%m] for a in sub]) for j in range(n)]
DUAL=[0]*4096
for a in range(4096):
    DUAL[sum(tr(mul(a,1<<j))<<j for j in range(12))]=a
def bitdual(a):return sum(tr(mul(a,1<<j))<<j for j in range(12))
def mask_coeff(M):return fft([mul(DUAL[a],EXP[(N-i)%N]) for i,a in enumerate(M)],EXP[N-1])
def fixture(w,seed):
    rng=np.random.default_rng(seed);positions=rng.choice(N,w,replace=False);x=[EXP[int(i)] for i in positions];amp=list(map(int,rng.integers(1,4096,w)))
    D=[1]
    for y in x+[1]*(W-w):D=polyprod(D,[1,y])
    s=[dot([mul(a,y) for a,y in zip(amp,x)],[power(y,k) for y in x]) for k in range(W)]
    M=list(map(int,rng.integers(0,4096,N)));expected=sum((M[int(i)]&a).bit_count() for i,a in zip(positions,amp))&1
    return D,s,M,expected
def cpu_audit():
    for w in range(36):
        D,s,M,phi=fixture(w,4000+w);C=mask_coeff(M);z=s[:];v=0
        for k in range(0,N,W):v^=tr(dot(C[k:k+W],z));z=advance(D,z)
        assert z==s and v==phi,(w,v,phi)
    return {'tests':36,'phase_errors':0,'cycle_restore_errors':0}
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)>1 else 'cpu'
    if mode=='cpu':print(json.dumps(cpu_audit()))
    elif mode=='build':
        t=Tape();build(t);p=sys.argv[2];t.write(p);print(json.dumps(dict(t.stats(),sha256=hashlib.sha256(open(p,'rb').read()).hexdigest())))
    elif mode=='native':
        import kickmix as km
        from pathlib import Path
        def emit(name,t):
            t.write(name);c=km.Circuit.from_file(name,format='kmb')
            return c,dict(t.stats(),sha256=hashlib.sha256(open(name,'rb').read()).hexdigest(),native_stats=dict(c.operation_statistics()))
        init=Tape();init.inverse_xor(D[-1],ID,A,B,TMP)
        step=Tape();build(step,hoisted=True)
        start,si=emit('cyclic-init.kmb',init);body,sb=emit('cyclic-step.kmb',step)
        print('serialized',json.dumps({'init':si,'step':sb}),flush=True)
        # Native full phase replay by 117 invocations of the exact same block KMB.
        # The raw public mask is Fourier-transformed by the harness, NOT a full physical integration.
        fs=[fixture(w,6000+w) for w in range(36)];dd=np.array([f[0][1:]+f[1] for f in fs],dtype=np.int64)
        C=[[bitdual(x) for x in mask_coeff(f[2])] for f in fs];want=np.array([f[3] for f in fs],dtype=bool)
        def tobits(a):return ((np.array(a,dtype=np.int64)[:,:,None]>>np.arange(12))&1).transpose(1,2,0).reshape(-1,len(a)).astype(bool)
        q=km.array([km.q(i) for i in range(840)]);anc=km.array([km.q(i) for i in range(840,889)])
        mask=km.array([km.b(i) for i in range(420)])
        sim=km.Simulator(batch_size=len(fs),debug_print=False,counting_operations=True,seed=129773)
        sim.use_same_registers_as(start);sim.write_across_shots(q,tobits(dd));sim.do(start)
        states=[f[1][:] for f in fs]
        intermediate_errors=0
        for k in range(0,N,W):
            sim.write_across_shots(mask,tobits([a[k:k+W] for a in C]));sim.do(body)
            states=[advance(f[0],x) for f,x in zip(fs,states)]
            target=[f[0][1:]+x for f,x in zip(fs,states)]
            intermediate_errors+=int((sim.read_across_shots(q)^tobits(target)).any(axis=0).sum())
        sim.do(start)
        err=(sim.read_across_shots(q)^tobits(dd)).any(axis=0)
        junk=sim.read_across_shots(anc).any(axis=0)
        ph=sim.read_phase_flipped_across_shots()^want
        stat=sim.operation_statistics()
        result=dict(cases=len(fs),value_errors=int(err.sum()),ancilla_errors=int(junk.sum()),phase_errors=int(ph.sum()),intermediate_errors=intermediate_errors,phase_blocks=N//W,
                    init=si,step=sb,expected_total_paid_per_shot=2*si['paid']+(N//W)*sb['paid'],
                    native_paid=int(stat.num_toffoli_like),native_stats=dict(stat))
        print(json.dumps(result),flush=True);Path('streamed_cyclic_native_receipt.json').write_text(json.dumps(result,indent=2))
        assert not (err.any() or junk.any() or ph.any() or intermediate_errors)
