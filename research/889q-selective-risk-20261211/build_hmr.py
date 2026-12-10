#!/usr/bin/env python3
"""Recreate research-only HMR boundary KMBs using the inherited rank42 generator."""
from pathlib import Path
import hashlib, struct
from boundary_kernels import T, muladd, check
X,Z,CX,CCX,HMR,CZIF,ZIF,BZERO,BINVIF=17,16,33,49,80,160,144,64,194
def bits(mask):return [i for i in range(12) if mask>>i&1]
def parity_controls(j,l,r):
    return [(CX,12*j+i,840) for i in bits(l)]+[(CX,408+12*j+i,841) for i in bits(r)]
def generate(phase=False):
    g=[]
    for j in range(34):muladd(g,12*j,408+12*j,828)
    g += [(CX,816+i,828+i) for i in range(12)]
    x=[(X,828+i) for i in range(12)]
    a=[(CCX,828,829,842)]+[(CCX,841+i,829+i,842+i) for i in range(1,10)]+[(CCX,851,839,888)]
    g+=x+a+[(X,888)]
    if phase:
        g += [(Z,888),(X,888)]
        erase=a[::-1]
    else:erase=a[:-1][::-1]
    for _,u,v,t in erase:g += [(HMR,t,12),(CZIF,u,v,12),(BZERO,12)]
    g += x[::-1]+[(HMR,828+i,i) for i in range(12)]+[(ZIF,816+i,i) for i in range(12)]
    for l,r,o in T:
        g += [(BZERO,12)]+[(BINVIF,12,i) for i in bits(o)]
        for j in range(34):
            p=parity_controls(j,l,r)
            g += p+[(CZIF,840,841,12)]+p[::-1]
    g += [(BZERO,i) for i in range(13)]
    return g
def write(path,g):
    planes={i:[] for i in range(1,10)}
    for op,*args in g:
        planes[1].append(op);pos=0
        for col in {0:[],1:[7],2:[5,6],3:[2,3,4]}[(op&48)>>4]:
            planes[col].append(args[pos]);pos+=1
        if op&64:planes[8].append(args[pos]);pos+=1
        if op&128:planes[9].append(args[pos]);pos+=1
        assert pos==len(args)
    counts=[len(g),len(planes[2]),len(planes[5]),len(planes[7]),len(planes[8]),len(planes[9]),0,0,0]
    def packet(t,b):return struct.pack('<QQ',t,len(b))+b
    data=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')+struct.pack('<4I9Q',2,889,13,0,*counts)+packet(1,bytes(planes[1]))
    for i in range(2,10):data+=packet(i,b''.join(struct.pack('<I',a) for a in planes[i]))
    data+=packet(10,b'')+packet(11,bytes(8))
    path.write_bytes(data)
    return hashlib.sha256(data).hexdigest(),len(planes[2]),len(g)
if __name__=='__main__':
    check()
    for phase,name,expected in [(False,'hmr_guard','3f10a1b90e5e30fe2aa0bd13ad2f593030cb685d4e0ac513458f1197c7bb68a0'),(True,'hmr_predicate_phase','f3b9d3db875124b31485e2fba90a57deeb7cdfe3e5b6757025814b0b32d4cd1a')]:
        r=write(Path(name+'.kmb'),generate(phase))
        assert r[0]==expected and r[1]==1439,r
        print(name,*r)
