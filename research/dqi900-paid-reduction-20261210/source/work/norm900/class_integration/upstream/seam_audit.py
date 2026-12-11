#!/usr/bin/env python3
"""Archived real D,N seam audit of root-free Frobenius phase contraction.
CPU only; not a new KMB/Native/official execution.
Field and gauge convention: original GVQCC builder Syed Asad Ali, Apache-2.0.
"""
import sys,json,zipfile,collections,hashlib
from pathlib import Path
import numpy as np
N=4095
E=np.empty(2*N,dtype=np.int32);L=np.zeros(4096,dtype=np.int32)
x=1
for i in range(N):
    E[i]=E[i+N]=x;L[x]=i
    x=(x<<1)^(0x1053 if x&2048 else 0)
assert x==1 and len(set(E[:N]))==N
def m(a,b):
    a,b=np.asarray(a,dtype=np.int32),np.asarray(b,dtype=np.int32)
    return np.where((a!=0)&(b!=0),E[L[a]+L[b]],0)
def pw(a,k):
    a=np.asarray(a,dtype=np.int32)
    if k==0:return np.ones_like(a)
    return np.where(a!=0,E[(L[a]*k)%N],0)
def tr(a):
    a=int(a);v=0
    for i in range(12):v^=a;a=int(m(a,a))
    assert v in (0,1);return v
def ev(p,x):
    x=np.asarray(x,dtype=np.int32);v=np.zeros_like(x)
    for a in p[::-1]:v=m(v,x)^a
    return v
def mulpoly(a,b):
    c=np.zeros(len(a)+len(b)-1,dtype=np.int32)
    for i,x in enumerate(a):c[i:i+len(b)]^=m(x,b)
    return c
def trim(a):
    a=list(map(int,a))
    while a and not a[-1]:a.pop()
    return a
def interp(n):
    xs=E[:n]
    G=np.array([1],dtype=np.int32)
    for x in xs:G=mulpoly(G,[x,1])
    mat=np.zeros((n,n),dtype=np.int32);mat[:,-1]=1
    for i in range(n-2,-1,-1):mat[:,i]=G[i+1]^m(xs,mat[:,i+1])
    assert np.all((G[0]^m(xs,mat[:,0]))==0)
    z=np.zeros(n,dtype=np.int32)
    for i in range(n-1,-1,-1):z=m(z,xs)^mat[:,i]
    assert np.all(z!=0)
    return xs,m(mat,pw(z,-1)[:,None])
def reciprocal(F,n):
    q=np.array([1],dtype=np.int32)
    while len(q)<n:
        size=min(2*len(q),n);a=np.zeros(2*len(q)-1,dtype=np.int32);a[::2]=m(q,q)
        t=mulpoly(F,a)[:size]
        assert np.array_equal(t[:len(q)],q)
        q=t
    return q
R=35;B=8;D=R*B;QLEN=(N+B-1)//B
XS,MAT=interp(D)
IDX=np.arange(D,dtype=np.int32)[:,None]+B*np.arange(QLEN,dtype=np.int32)[None,:]
IDX=np.where(IDX<N,IDX,N)
def direct(F,V,f):
    assert len(F)==R+1 and F[0]==1 and len(V)==R and len(f)==N
    q=reciprocal(F,QLEN);qb=pw(q,B)
    fp=np.append(f,0)
    dual=np.bitwise_xor.reduce(m(fp[IDX],qb[None,:]),axis=1)
    coeff=np.bitwise_xor.reduce(m(MAT,dual[None,:]),axis=1)
    y=ev(F,XS);n=ev(V,XS)
    return tr(np.bitwise_xor.reduce(m(m(n,pw(y,B-1)),coeff)))
def gauge():
    U=np.array([0,0,1],dtype=np.int32)
    for i in range(17):
        t=2*i;a=[2048^int(m(t,t))^t,1,1]
        for _ in range(1 if i==0 else 2):U=mulpoly(U,a)
    assert len(U)==69
    return U
def run(archive,out):
    with zipfile.ZipFile(archive) as z:
        data=z.read('research/gf/zero-seam-state.json');cap=json.loads(data)
    U=gauge();zeros=E[:N][ev(U,E[:N])==0];nz=len(zeros)
    # Uniform B coefficients at degree < number of zero positions;
    # uniform f coefficients yield uniform arbitrary raw masks
    # t(x)=x*(B(x)+U(x)*f(x)), by invertible evaluation on nonzero points.
    rng=np.random.default_rng(2026121004)
    groups=collections.defaultdict(collections.Counter)
    errors=[];bad=[]
    for i,row in enumerate(cap):
        D0=trim(row['D']);N0=trim(row['N']);regular=len(D0)==36
        for trial in range(2):
            Bp=rng.integers(0,4096,nz,dtype=np.int32)
            fp=rng.integers(0,4096,N,dtype=np.int32)
            shift=row['shift'];xx=E[(np.asarray(row['positions'],dtype=np.int32)+shift)%N]
            amp=np.asarray(row['amplitudes'],dtype=np.int32)
            target=tr(np.bitwise_xor.reduce(m(m(amp,xx),ev(Bp,xx)^m(ev(U,xx),ev(fp,xx))),initial=0))
            k=np.arange(1,nz+1,dtype=np.int32)
            sp=m(np.asarray(row['moments'][:nz],dtype=np.int32),E[(shift*k)%N])
            base=tr(np.bitwise_xor.reduce(m(sp,Bp),initial=0))
            cat=row['category'];g=groups[cat];g['trials']+=1
            if regular:
                inv=int(pw(D0[-1],-1))
                F=m(np.asarray(D0[::-1],dtype=np.int32),inv)
                V=m(np.asarray((N0+[0]*R)[:R][::-1],dtype=np.int32),inv)
                got=base^direct(F,V,fp)
                g['regular']+=1;g['regular_errors']+=int(got!=target)
                if got!=target:errors.append(dict(row=i,trial=trial,category=cat,weight=len(xx),expected=target,got=got))
            else:
                g['collapsed']+=1;g['projection_only_errors']+=int(base!=target)
                if base!=target:bad.append(dict(row=i,trial=trial,category=cat,weight=len(xx)))
    rec=dict(scope='CPU formula evaluated on archived real D,N seam captures from 86c20e03. No new KMB, Native or official execution.',archive_capture_sha256=hashlib.sha256(data).hexdigest(),capture_count=len(cap),mask_trials_per_capture=2,nonzero_gauge_zeros=nz,groups={k:dict(v) for k,v in groups.items()},regular_errors=errors,collapsed_projection_errors=bad)
    Path(out).write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
