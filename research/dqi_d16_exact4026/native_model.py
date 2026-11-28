"""KickMix CI: normalized field-coordinate phase/HMR component, not 900Q proof."""
import struct
from array import array
from pathlib import Path
import numpy as np
import kickmix as km
from importlib.metadata import version
assert version("kickmix")=="1.0.0"
N,B=51,28
F=0x1d4bded
coef=[1,9964479,6038754,4828794,437903,6594540,11355770,10449293,8411590,5446777,1085345,15140344,2,14985875,12077508,9657588,875806,13189080,9318681,15359735,13897313,10893554,2170690,1750557]
def mul(x,y):
    z=0
    while y:
        if y&1:z^=x
        y>>=1
        x<<=1
        if x>>24:x^=F
    return z
# Build multiplication matrix in polynomial basis for each measured coefficient.
A=[[[ (mul(c,1<<i)>>j)&1 for j in range(24)] for i in range(24)] for c in coef]
ops=[]
def op(o,a=0,b=0,t=0,bit=0,cond=0):ops.append((o,a,b,t,bit,cond))
for i in range(24):
    for j in range(24):
        op(64,bit=24)
        for k in range(24):
            if A[k][i][j]:op(194,bit=24,cond=k)
        op(161,25+j,49,cond=24)
    op(48,0,1+i,49)
    for j in reversed(range(24)):
        op(64,bit=24)
        for k in range(24):
            if A[k][i][j]:op(194,bit=24,cond=k)
        op(161,25+j,49,cond=24)
op(64,bit=24)
# Independent HMR debt cancellation on a clean scratch wire.
op(49,1,25,50)
op(80,50,bit=25)
op(160,1,25,cond=25)
op(64,bit=25)
op(64,bit=27)
b=km.CircuitBuilder();b.set_max_qubits(N)
b.create_quantum_register(N,"W");b.create_classical_register(B,"M")
b.finish_circuit().to_file("empty.kmb",format="kmb")
with open("empty.kmb","rb") as f:
    h=f.read(104);regs=[];pk={}
    while z:=f.read(16):
        t,l=struct.unpack("<QQ",z);x=f.read(l)
        if t==0:regs.append(x)
        else:pk[t]=x
arr={j:array("I") for j in range(2,10)}
ob=bytearray()
for o,a,b,t,m,c in ops:
    ob.append(o);n=(o&48)>>4
    if n==3:arr[2].append(a);arr[3].append(b);arr[4].append(t)
    elif n==2:arr[5].append(a);arr[6].append(b)
    elif n==1:arr[7].append(a)
    if o&64 and (o&127) not in (6,7):arr[8].append(m)
    if o&128:arr[9].append(c)
counts=[len(ob)]+[len(arr[j]) for j in (2,5,7,8,9)]+[0]*3
with open("normalized.kmb","wb") as f:
    f.write(h[:16]+struct.pack("<4I9Q",2,N,B,len(regs),*counts))
    def packet(t,x):f.write(struct.pack("<QQ",t,len(x)));f.write(x)
    for r in regs:packet(0,r)
    packet(1,ob)
    for j in range(2,10):packet(j,arr[j].tobytes())
    for j in (10,11):packet(j,pk.get(j,b"\0"*8 if j==11 else b""))
c=km.Circuit.from_file("normalized.kmb");assert c.num_qubits==N
rng=np.random.default_rng(36720261129);q=km.array([km.q(i) for i in range(N)]);m=km.array([km.b(i) for i in range(24)])
for seed in range(8):
    n=64;X=rng.integers(0,2,(N,n),dtype=np.uint8).astype(bool);X[49:]=False
    M=rng.integers(0,2,(24,n),dtype=np.uint8).astype(bool)
    if seed==0:M[:,:25]=False;M[:,1:25]=np.eye(24,dtype=bool);X[0,:25]=True
    expected=np.zeros(n,dtype=bool)
    for j in range(n):
        u=sum(int(X[1+i,j])<<i for i in range(24));v=sum(int(X[25+i,j])<<i for i in range(24))
        a=0
        for i in range(24):
            if M[i,j]:a^=coef[i]
        expected[j]=bool(X[0,j] and ((mul(a,u)&v).bit_count()&1))
    sim=km.Simulator(batch_size=n,seed=seed,counting_operations=True,debug_print=False)
    sim.use_same_registers_as(c);sim.write_across_shots(q,X);sim.write_across_shots(m,M);sim.do(c)
    assert np.array_equal(sim.read_across_shots(q),X)
    assert np.array_equal(sim.read_across_shots(m),M)
    assert np.array_equal(sim.read_phase_flipped_across_shots(),expected)
print("PASS: 512 normalized field-phase and HMR-return KickMix cases")
