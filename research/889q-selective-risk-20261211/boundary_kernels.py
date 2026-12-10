#!/usr/bin/env python3
"""Research-only 889Q boundary kernels. NOT the full DQI circuit."""
import struct, hashlib
from pathlib import Path
T=[(81,81,3794),(1697,1697,3283),(1776,1776,1958),(321,321,2933),(272,272,1447),(2016,2016,2420),(3423,3423,3672),(3439,3439,1197),(48,48,1875),(3855,3855,1022),(592,592,3494),(608,608,2315),(723,723,3125),(3165,3165,460),(3726,3726,3284),(2617,2617,3352),(2282,2282,301),(1636,1636,225),(1877,1877,2355),(4027,4027,3519),(2286,2286,3548),(3879,3879,99),(2162,2162,2384),(156,156,1263),(701,701,1900),(119,119,845),(714,714,1430),(393,393,1755),(820,820,439),(510,510,762),(1947,1947,1272),(233,233,2313),(1906,1906,2314),(3943,3943,3),(2300,2300,1275),(3982,3982,3570),(999,999,1457),(515,515,2791),(484,484,3785),(729,729,1070),(318,318,415),(218,218,2936)]
def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        a<<=1
        if a&4096:a^=0x1053
        b>>=1
    return r
def xor(xs):
    r=0
    for x in xs:r^=x
    return r
def check():
    for i in range(12):
        for j in range(12):
            assert xor(o for a,b,o in T if a>>i&1 and b>>j&1)==mul(1<<i,1<<j)
def muladd(g,a,b,c,t0=840,t1=841):
    for l,r,o in T:
        p=[(33,a+i,t0) for i in range(12) if l>>i&1]+[(33,b+i,t1) for i in range(12) if r>>i&1]
        outs=[c+i for i in range(12) if o>>i&1];h=outs[0]
        fan=[(33,h,j) for j in outs[1:]]
        g.extend(p+fan+[(49,t0,t1,h)]+fan[::-1]+p[::-1])
def guard():
    g=[]
    for j in range(34):muladd(g,12*j,408+12*j,828)
    g.extend((33,408+34*12+i,828+i) for i in range(12))
    zero=[(17,828+i) for i in range(12)]
    zero.append((49,828,829,842))
    zero.extend((49,841+i,829+i,842+i) for i in range(1,10))
    zero.append((49,851,839,888))
    flag=zero+zero[12:-1][::-1]+zero[:12][::-1]+[(17,888)]
    return g+flag+g[::-1],g+zero+[(17,888),(16,888),(17,888)]+zero[::-1]+g[::-1]
def lift():
    g=[]
    for j in range(34):
        out=840 if j==0 else 12*(j-1)
        muladd(g,12*j,816,out,852,853)
        muladd(g,408+12*j,828,out,852,853)
    g.extend((33,816+i,396+i) for i in range(12))
    return g,g+[(16,q) for q in [840,0,13,95,396]]+g[::-1]
def write(path,g):
    q3=[x for x in g if len(x)==4];q2=[x for x in g if len(x)==3];q1=[x for x in g if len(x)==2]
    h=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')+struct.pack('<4I9Q',2,1+max(max(gate[1:]) for gate in g),0,0,len(g),len(q3),len(q2),len(q1),0,0,0,0,0)
    def packet(t,b):return struct.pack('<QQ',t,len(b))+b
    def plane(arr,i):return b''.join(struct.pack('<I',x[i]) for x in arr)
    b=h+packet(1,bytes(x[0] for x in g))
    for t,arr,i in [(2,q3,1),(3,q3,2),(4,q3,3),(5,q2,1),(6,q2,2),(7,q1,1)]:b+=packet(t,plane(arr,i))
    for t in range(8,11):b+=packet(t,b'')
    b+=packet(11,b'\0'*8)
    path.write_bytes(b)
    return hashlib.sha256(b).hexdigest(),len(q3),len(g)
def main():
    check()
    for name,g,expected in zip(('boundary_flag','boundary_phase','degree35_lift','degree35_lift_roundtrip'),guard()+lift(),('f83699b0d97cb7bec637ec6e32ea17d25bee54009f0da82f5dd74abcb17b60a4','22bad9c712cb98cc5b9994f105de10629e589a1557dfdee5c76ecbe7ed59d78b','ad565e5673d330b82c27080d6d81156c90039903c6e7066f5d1a491a3ba16611','61c7a2eac2dfa93f3204cc1a5abcd1782c9878e0f28007473f9ab59216853475')):
        r=write(Path(name+'.kmb'),g);assert r[0]==expected,(name,r);print(name,*r)
if __name__=='__main__':main()
