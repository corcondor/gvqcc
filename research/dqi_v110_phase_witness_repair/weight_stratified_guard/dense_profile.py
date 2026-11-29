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
    rows=Counter(); supports=set();bad_supports=set()
    all_valid=0
    for i in range(n):
        y=list(map(int,S[:,i]))
        c=bm(y);w=len(c)-1
        if w>35:
            rows[(w,bool(bad[i]),False)]+=1;continue
        roots=np.ones(4095,dtype=np.int64)
        for j in range(1,w+1):
            if c[j]:roots^=tab.antilog[(L[c[j]]-j*terms)%4095]
        p0=np.flatnonzero(roots==0)
        # Distinct root support plus exact Vandermonde solve of the first w terms.
        if len(p0)!=w:
            rows[(w,bool(bad[i]),False)]+=1;continue
        A=tab.antilog[(np.arange(1,71)[:,None]*p0)%4095]
        M=np.column_stack((A[:w],np.asarray(y[:w],dtype=np.int64)))
        for j in range(w):
            k=next(k for k in range(j,w) if M[k,j])
            M[[k,j]]=M[[j,k]]
            M[j]=np.where(M[j],tab.antilog[(tab.log[M[j]]-L[int(M[j,j])])%4095],0)
            for k in range(w):
                if k==j or not M[k,j]:continue
                M[k]^=np.where(M[j],tab.antilog[(tab.log[M[j]]+L[int(M[k,j])])%4095],0)
        vals=M[:,-1]
        decoded=np.bitwise_xor.reduce(tab.antilog[(tab.log[A]+tab.log[vals])%4095],axis=1)
        legal=bool((vals!=0).all() and np.array_equal(decoded,y))
        rows[(w,bool(bad[i]),legal)]+=1
        if legal:
            all_valid+=1
            support=tuple(map(int,p0));supports.add(support)
            if bad[i]:bad_supports.add(support)
    return dict(scope="Archived curated stress distribution; not conditional random draws",
                n=n,value_failures=int(bad.sum()),legal_certified=all_valid,distinct_legal_supports=len(supports),
                distinct_failing_legal_supports=len(bad_supports),
                weight_breakdown=[dict(weight=w,value_failure=e,legal=c,count=k) for (w,e,c),k in sorted(rows.items())])
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("input",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();print(json.dumps(analyze(a.input,a.output),indent=2))
