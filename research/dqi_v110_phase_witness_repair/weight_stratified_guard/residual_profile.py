"""Classically certify weights and support of archived native DQI stress syndromes."""
import argparse
from collections import Counter
import json
from pathlib import Path
import struct
import numpy as np
import kickmix as km
from full_check import v

def analyze(p,o):
    buf=p.read_bytes()
    nb,kind,n,seed=struct.unpack_from("<IIIQ",buf)
    assert nb==1 and 0<n<=512
    bits=lambda z:np.unpackbits(z,axis=1,bitorder="little")[:,:n].astype(bool)
    sdata=bits(np.frombuffer(buf,np.uint8,count=840*64,offset=20).reshape(840,64))
    out=o.read_bytes()
    nb,m,paid=struct.unpack_from("<IIQ",out)
    assert nb==1 and m==n and len(out)==16+64*841
    s1=bits(np.frombuffer(out,np.uint8,count=840*64,offset=16+64).reshape(840,64))
    bad=(s1!=sdata).any(axis=0)
    S=(sdata.reshape(70,12,n)*(1<<np.arange(12))[None,:,None]).sum(axis=1)
    tab=v.FieldTables(km.GF2Field(12));E=list(map(int,tab.antilog));L=list(map(int,tab.log))
    def mul(a,b):return E[(L[a]+L[b])%4095] if a and b else 0
    def div(a,b):
        assert b
        return E[(L[a]-L[b])%4095] if a else 0
    def bm(x):
        c=[1]+[0]*70;backup=c.copy()
        length=0;gap=1;d0=1
        for k in range(len(x)):
            d=x[k]
            for j in range(1,length+1):d^=mul(c[j],x[k-j])
            if not d:gap+=1;continue
            old=c.copy();fac=div(d,d0)
            for j in range(71-gap):
                if backup[j]:c[j+gap]^=mul(fac,backup[j])
            if 2*length<=k:
                length=k+1-length;backup=old;d0=d;gap=1
            else:gap+=1
        return c[:length+1]
    terms=np.arange(4095)
    Y=(s1.reshape(70,12,n)*(1<<np.arange(12))[None,:,None]).sum(axis=1)
    def strip(a):
        while a and a[-1]==0:a.pop()
        return a
    def gcd(a,b):
        a,b=strip(a),strip(b)
        while b:
            while a and len(a)>=len(b):
                k=len(a)-len(b);v=div(a[-1],b[-1])
                for i,z in enumerate(b):a[k+i]^=mul(z,v)
                strip(a)
            a,b=b,a
        return [div(x,a[-1]) for x in a] if a else []
    entries=[]
    for i in np.flatnonzero(bad):
        y=list(map(int,S[:,i]));r=list(map(int,S[:,i]^Y[:,i]))
        weight=len(bm(y))-1
        c=bm(r); Lr=len(c)-1
        f=list(reversed(c))
        df=[f[j] if j&1 else 0 for j in range(1,len(f))]
        h=gcd(f[:],df)
        entries.append(dict(weight=weight,residual_linear_complexity=Lr,repeated_factor_degree=len(h)-1,
                            annihilator_monic_ascending=f if Lr<=8 else None))
    out=[]
    for w in range(1,18):
        rs=[e for e in entries if e["weight"]==w]
        out.append(dict(weight=w,lanes=len(rs),linear_complexity=[r["residual_linear_complexity"] for r in rs],
                        repeated_factor_degrees=[r["repeated_factor_degree"] for r in rs],
                        low_degree_annihilators=[r["annihilator_monic_ascending"] for r in rs if r["annihilator_monic_ascending"]]))
    return dict(scope="Curated archived #385 output; minimal finite-prefix recurrences, not circuit fixes",rows=out)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("input",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();print(json.dumps(analyze(a.input,a.output),indent=2))
