#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Independent native KickMix lowering of a fixed-size triangular convolution.
Given locator C and 35 moments, not an entire raw-syndrome DQI.
Rank42 tensor from upstream GVQCC PR267 CentralTensor.lean / PR187.
Original upstream builder Syed Asad Ali and inherited contributors.
"""
import random, json, importlib.metadata
from functools import lru_cache
from pathlib import Path
import numpy as np
def slow(a,b):
    z=0
    while b:
        if b&1:z^=a
        a<<=1
        if a&4096:a^=0x1053
        b>>=1
    return z
E=[1]
for _ in range(4094):E.append(slow(E[-1],2))
assert len(set(E))==4095
L={x:i for i,x in enumerate(E)}
def m(a,b):return E[(L[a]+L[b])%4095] if a and b else 0
def inv(a):return E[-L[a]%4095]
def bits(x):return [i for i in range(12)if x>>i&1]
def mul(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]^=m(x,y)
    return z
TERMS=[(272,1447),(820,439),(318,415),(608,2315),(233,2313),(510,762),(714,1430),(592,3494),(2282,301),(48,1875),(729,1070),(393,1755),(701,1900),(218,2936),(2016,2420),(1877,2355),(1906,2314),(81,3794),(1776,1958),(1697,3283),(321,2933),(2162,2384),(723,3125),(119,845),(515,2791),(2617,3352),(156,1263),(2286,3548),(3165,460),(3726,3284),(3982,3570),(1636,225),(1947,1272),(3855,1022),(999,1457),(3423,3672),(4027,3519),(3879,99),(3943,3),(3439,1197),(484,3785),(2300,1275)]
def tensor_check():
    for i in range(12):
        for j in range(12):
            z=0
            for a,v in TERMS:
                if a>>i&a>>j&1:z^=v
            assert z==slow(1<<i,1<<j)
@lru_cache(None)
def plan(n):
    if n<=1:return 0,0
    return min((plan(a)[0]+plan(n-a)[0]+min(a*(n-a),n-1),a)for a in range(1,n))
def schedule(lo,hi,blocked):
    n=hi-lo
    if n<=1:return []
    if not blocked:return [('mx',j-i-1,35+i,35+j)for j in range(hi-1,lo,-1)for i in range(lo,j)]
    a=plan(n)[1];mid=lo+a
    return schedule(mid,hi,True)+[('conv',tuple(range(n-1)),tuple(range(35+lo,35+mid)),tuple(range(35+mid,35+hi)),a-1)]+schedule(lo,mid,True)
@lru_cache(None)
def powers(x,n):
    y=[1]
    for i in range(1,n):y.append(m(y[-1],x))
    return tuple(y)
@lru_cache(None)
def lagrange(n):
    out=[]
    for x in range(n):
        p=[1];den=1
        for y in range(n):
            if x!=y:p=mul(p,[y,1]);den=m(den,x^y)
        out.append(tuple(m(v,inv(den))for v in p))
    return out
def get(v,i):return v[i] if 0<=i<len(v)else 0
@lru_cache(None)
def factors(a,b,k,t):
    lens=[a+b-1,b+t-1,a+t-1];which=min(range(3),key=lambda i:lens[i]);n=lens[which];terms=[]
    for x,p in enumerate(lagrange(n)):
        if which==0:l,r,v=powers(x,a),powers(x,b),tuple(get(p,k+i)for i in range(t))
        elif which==1:l,r,v=tuple(get(p,k+t-1-i)for i in range(a)),powers(x,b),powers(x,t)[::-1]
        else:l,r,v=powers(x,a),tuple(get(p,k+t-1-j)for j in range(b)),powers(x,t)[::-1]
        if any(l)and any(r)and any(v):terms.append((l,r,v))
    for i in range(a):
        for j in range(b):
            z=[0]*t
            for l,r,v in terms:
                h=m(l[i],r[j])
                for p,u in enumerate(v):z[p]^=m(h,u)
            assert z==[int(i+j==k+p)for p in range(t)]
    return terms
def addlin(b,a,z,c):
    for i in range(12):
        for j in bits(m(c,1<<i)):b.cx(a[i],z[j])
def frame(b,a,c):
    rows=[sum(((m(c,1<<j)>>i)&1)<<j for j in range(12))for i in range(12)];ops=[]
    for j in range(12):
        k=next(i for i in range(j,12)if rows[i]>>j&1)
        if k!=j:
            rows[k],rows[j]=rows[j],rows[k]
            ops.extend([(j,k),(k,j),(j,k)])
        for k in range(12):
            if k!=j and rows[k]>>j&1:
                rows[k]^=rows[j];ops.append((j,k))
    assert rows==[1<<j for j in range(12)]
    for i,j in reversed(ops):b.cx(a[i],a[j])
def madd(b,a,d,z):
    for mask,v in TERMS:
        ids=bits(mask);outs=bits(v);i=ids[0];j=outs[0]
        for k in ids[1:]:b.cx(a[k],a[i]);b.cx(d[k],d[i])
        for k in outs[1:]:b.cx(z[j],z[k])
        b.ccx(a[i],d[i],z[j])
        for k in reversed(outs[1:]):b.cx(z[j],z[k])
        for k in reversed(ids[1:]):b.cx(d[k],d[i]);b.cx(a[k],a[i])
def evaladd(b,words,coefs,z):
    for a,c in zip(words,coefs):
        if c:addlin(b,a,z,c)
def accum(b,a,d,Z,coefs):
    i=next(i for i,c in enumerate(coefs)if c);c=coefs[i];z=Z[i]
    out=[(w,m(v,inv(c)))for j,(w,v)in enumerate(zip(Z,coefs))if j!=i and v]
    for w,t in out:addlin(b,z,w,t)
    frame(b,z,inv(c));madd(b,a,d,z);frame(b,z,c)
    for w,t in reversed(out):addlin(b,z,w,t)
def emit(b,words,ops,scratch):
    for op,*args in ops:
        if op=='mx':
            x,y,z=args;madd(b,words[x],words[y],words[z]);continue
        X,Y,Z,k=args
        direct=[(x,y,Z[i+j-k])for i,x in enumerate(X)for j,y in enumerate(Y)if 0<=i+j-k<len(Z)]
        terms=factors(len(X),len(Y),k,len(Z))
        if len(direct)<=len(terms):
            for x,y,z in direct:madd(b,words[x],words[y],words[z])
            continue
        a,d=scratch[:12],scratch[12:24];xx,yy,zz=[[words[i]for i in q]for q in (X,Y,Z)]
        for l,r,v in terms:
            evaladd(b,xx,l,a);evaladd(b,yy,r,d);accum(b,a,d,zz,v)
            evaladd(b,yy,r,d);evaladd(b,xx,l,a)
def fixture(rng,w,k):
    if w<0:return [rng.randrange(4096)for _ in range(70)]
    roots=rng.sample(range(1,4096),w);C=[1];S=[0]*35
    for x in roots:
        C=mul(C,[1,x]);e=1 if k%3==0 else rng.randrange(1,4096);t=m(x,e)
        for j in range(35):S[j]^=t;t=m(t,x)
    a=C[1:]+[0]*(35-w)+S
    assert not any(reference(a)[35+w:])
    return a
def reference(a):
    return a[:35]+[a[35+j]^xor(m(a[j-i-1],a[35+i])for i in range(j))for j in range(35)]
def xor(xs):
    r=0
    for x in xs:r^=x
    return r
def qbits(rows):
    a=np.asarray(rows,dtype=np.uint16)
    return (((a[:,:,None]>>np.arange(12,dtype=np.uint16)[None,None,:])&1).reshape(len(a),840).T).astype(bool)
def test():
    import kickmix as km
    assert importlib.metadata.version('kickmix')=='1.0.0'
    tensor_check()
    rng=random.Random(20261201519)
    rows=[fixture(rng,w,k)for w in range(36)for k in range(64)]+[fixture(rng,-1,k)for k in range(512)]
    refs=[reference(a)for a in rows];reports={}
    for blocked in (False,True):
        ops=schedule(0,35,blocked);label='blocked'if blocked else'schoolbook'
        expect=6174 if blocked else 24990;pair=[]
        for back in (False,True):
            b=km.CircuitBuilder();reg=b.create_quantum_register(840,'data');words=[list(reg[12*i:12*i+12])for i in range(70)]
            scratch=list(b.alloc_qubits(24))if blocked else []
            emit(b,words,list(reversed(ops))if back else ops,scratch)
            # Scratch is known clean at every macro boundary, verified below.
            if blocked:b.free(scratch)
            c=b.finish_circuit();name=label+('_reverse'if back else'_forward')
            c.to_file(name+'.kmb',format='kmb');c=km.Circuit.from_file(name+'.kmb',format='kmb')
            assert c.num_qubits==(864 if blocked else 840)
            assert c.operation_statistics().num_toffoli_like==expect
            paid=0;initial,desired=(refs,rows)if back else(rows,refs)
            for start in range(0,len(rows),256):
                x=qbits(initial[start:start+256]);y=qbits(desired[start:start+256]);n=x.shape[1]
                s=km.Simulator(batch_size=n,debug_print=False,counting_operations=True,seed=93781+start);s.use_same_registers_as(c)
                s.write_across_shots(reg,x);s.do(c)
                assert np.array_equal(s.read_across_shots(reg),y)
                assert not s.read_phase_flipped_across_shots().any()
                if blocked:assert not s.read_across_shots(km.array([km.q(i)for i in range(840,864)])).any()
                paid+=s.operation_statistics().num_toffoli_like
            assert paid==expect*len(rows),(paid,expect,len(rows))
            reports[name]=dict(width=c.num_qubits,paid=paid/len(rows),cases=len(rows),errors=0)
    Path('native_receipt.json').write_text(json.dumps(reports,indent=2));print(json.dumps(reports,indent=2))
if __name__=='__main__':test()
