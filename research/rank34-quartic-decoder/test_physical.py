#!/usr/bin/env python3
"""Independent replay of actual raw transform and GF(4096^4) product KMB."""
from pathlib import Path
import numpy as np
import json
from verify_physical import replay,packwords,gf_const,packbits
ROOT=Path(__file__).resolve().parent
Q=np.loadtxt(ROOT/'moduli.txt',dtype=np.uint16)
def scalar(a,b):
    a,b=int(a),int(b);v=0
    while b:
        if b&1:v^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return v
def product_vec(a,b):
    a=np.asarray(a,dtype=np.uint16).copy();b=np.asarray(b,dtype=np.uint16).copy()
    v=np.zeros_like(a)
    for _ in range(12):
        v^=a*np.uint16(1)&np.where(b&1,4095,0).astype(np.uint16)
        a=(a<<1)^np.where(a&2048,0x1053,0).astype(np.uint16)
        b>>=1
    return v
def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]^=scalar(x,y)
    return c
def rem_rows(p,q):
    p=p.copy()
    for j in range(p.shape[1]-1,3,-1):
        v=p[:,j].copy()
        for k in range(4):p[:,j-4+k]^=gf_const(v,int(q[k]))
        p[:,j]=0
    return p[:,:4]
def transform(s):
    u=[1]
    for q in Q:u=conv(u,q)
    g=np.zeros((len(s),68),np.uint16)
    for j in range(68):
        for k in range(68-j):g[:,j]^=gf_const(s[:,k],u[j+k+1])
    f1=np.zeros(len(s),np.uint16);f2=f1.copy()
    for k,c in enumerate(u):
        f1^=gf_const(s[:,k],c);f2^=gf_const(s[:,k+1],c)
    return np.column_stack([*(rem_rows(g,q) for q in Q),f1,f2])
def main():
    f=np.fromfile(ROOT/'fixed.bin',dtype='<u2').reshape(-1,4167)
    s=f[:,:70]
    rng=np.random.default_rng(2026120923)
    # The transform must also work on arbitrary syndrome bit patterns.
    s=np.vstack([s,rng.integers(0,4096,(256,70),dtype=np.uint16)])
    before=packwords(s)+[0]*49
    out,phase,r=replay(ROOT/'raw_to_crt.kmb',before.copy(),{},len(s))
    assert out==packwords(transform(s))+[0]*49 and phase==0
    back,phase_back,invreceipt=replay(ROOT/'crt_to_raw.kmb',out.copy(),{},len(s))
    assert back==before and phase_back==0
    r.update(test="raw syndrome -> 17 quartic residues and two boundary moments",errors=0,fixed=2817,arbitrary=256,roundtrip=True,inverse_sha256=invreceipt["sha256"])
    print(json.dumps(r))
    # Exhaust all binary basis pairs of the 48x48 bilinear map; add arbitrary
    # inputs, arbitrary dirty output and arbitrary other data/work wires.
    n=48*48+1024
    words=rng.integers(0,4096,(n,70),dtype=np.uint16)
    words[:2304,:8]=0
    for i in range(48):
        for j in range(48):
            words[48*i+j,i//12]=1<<(i%12)
            words[48*i+j,4+j//12]=1<<(j%12)
    a,b=words[:,:4],words[:,4:8]
    p=np.zeros((n,7),np.uint16)
    for i in range(4):
        for j in range(4):p[:,i+j]^=product_vec(a[:,i],b[:,j])
    expected=words.copy()
    expected[:,8:12]^=rem_rows(p,Q[-1])
    dirty=[packbits(rng.integers(0,2,n,dtype=np.uint8)) for _ in range(49)]
    before=packwords(words)+dirty
    out,phase,r=replay(ROOT/'multiply48.kmb',before.copy(),{},n)
    assert out==packwords(expected)+dirty and phase==0
    again,phase2,_=replay(ROOT/'multiply48.kmb',out.copy(),{},n)
    assert again==before and phase2==0
    r.update(test="rank294 arbitrary dirty target product modulo quartic",errors=0,basis_pairs=2304,random=1024,roundtrip=True)
    print(json.dumps(r))
if __name__=="__main__":main()
