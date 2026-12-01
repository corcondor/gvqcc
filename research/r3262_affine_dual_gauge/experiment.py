"""Two-axis affine dual gauge, logical experiment only. No KMB or paid claim."""
import argparse, json, hashlib, zipfile
from pathlib import Path
import numpy as np
N=4095; F=4096; POLY=0x1053
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&F:a^=POLY
    return z
def gf_tables():
    exp=np.empty(2*N,dtype=np.uint16); log=np.zeros(F,dtype=np.int32); a=1
    for i in range(N):exp[i]=a;log[a]=i;a=mul(a,2)
    assert a==1 and len(set(exp[:N]))==N
    exp[N:]=exp[:N]
    M=exp[log[:,None]+log[None,:]];M[0,:]=0;M[:,0]=0
    inv=np.zeros(F,dtype=np.uint16);inv[1:]=exp[N-log[1:]]
    tr=np.arange(F,dtype=np.uint16);v=tr.copy()
    for _ in range(11):v=M[v,v];tr^=v
    assert np.all(tr<2)
    return M,inv,tr,exp[:N]
def ev(poly,x,M):
    y=np.zeros_like(x)
    for c in poly[::-1]:y=M[y,x]^c
    return y
def add(a,b):
    y=np.zeros(max(len(a),len(b)),dtype=np.uint16);y[:len(a)]^=a;y[:len(b)]^=b;return y
def times_x_plus(poly,a,M):return add(np.r_[np.uint16(0),poly],M[a,poly])
def interp(xs,ys,M,I):
    p=np.zeros(1,dtype=np.uint16);h=np.ones(1,dtype=np.uint16)
    for a,b in zip(xs,ys):
        c=M[b^ev(p,np.array([a]),M)[0], I[ev(h,np.array([a]),M)[0]]]
        p=add(p,M[c,h]);h=times_x_plus(h,a,M)
    assert np.array_equal(ev(p,xs,M),ys)
    return p,h
def sha(f):
    h=hashlib.sha256()
    for b in iter(lambda:f.read(8<<20),b''):h.update(b)
    return h.hexdigest()
def guard(path):
    expected={'dqi.kmb':'24e9d894b98af548','invsqrt.kmb':'cd60b936c9354d85','dfthcsos/submission.npz':'d7d11b7d4fecb8b6'}
    with zipfile.ZipFile(path) as z:
        for name,prefix in expected.items():
            with z.open(name) as f:actual=sha(f)
            if not actual.startswith(prefix):raise ValueError(f'{name}: expected {prefix}, got {actual}; refusing substitution')
    return 'All three reported SHA prefixes match (full hashes still required).'
def run(shots=128,slopes=64,seed=3262):
    M,I,tr,x=gf_tables();rng=np.random.default_rng(seed);powers=np.empty((70,N),dtype=np.uint16);powers[0]=x
    for i in range(1,70):powers[i]=M[powers[i-1],x]
    counts=[];checks=0
    for i in range(shots):
        W=rng.integers(0,F,N,dtype=np.uint16);Wdiv=M[W,I[x]]
        P,H=interp(x[:68],Wdiv[:68],M,I);Hp=ev(H,x,M);Pp=ev(P,x,M)
        v=M[(Wdiv^Pp)[68:],I[Hp[68:]]];u=x[68:]
        def bbest(b):
            hist=np.bincount(v^M[b,u],minlength=F);a=int(hist.argmax());return int(hist[a]),a,int(b)
        b0=int(M[v[0]^v[1],I[u[0]^u[1]]]);a0=int(v[0]^M[b0,u[0]])
        base=68+int(np.count_nonzero(v==(a0^M[b0,u])))
        ratio=M[v[1:]^v[0],I[u[1:]^u[0]]];hist=np.bincount(ratio,minlength=F)
        b1=int(hist.argmax());a1=int(v[0]^M[b1,u[0]]);one=69+int(hist[b1]);best=(one-68,a1,b1)
        ij=rng.integers(0,len(u),(slopes//2,2));ii,jj=ij.T;ok=ii!=jj
        bs=M[v[ii[ok]]^v[jj[ok]],I[u[ii[ok]]^u[jj[ok]]]]
        bs=np.unique(np.r_[bs,rng.integers(0,F,slopes-len(bs)),b0,b1,0])
        best=max([best]+[bbest(b) for b in bs],key=lambda t:t[0]);two=68+best[0];a,b=best[1:]
        assert two>=one>=base
        G=np.r_[np.uint16(0),add(P,add(M[a,H],np.r_[np.uint16(0),M[b,H]]))]
        assert len(G)<=71
        g=ev(G,x,M);res=W^g;assert int(np.count_nonzero(res==0))==two
        for k in [0,1,2,7,17,29,34,35]:
            pos=rng.choice(N,k,replace=False);e=rng.integers(1,F,k,dtype=np.uint16)
            S=np.bitwise_xor.reduce(M[powers[:,pos],e],axis=1,initial=np.uint16(0))
            lhs=int(np.bitwise_xor.reduce(tr[M[e,W[pos]]],initial=np.uint16(0)))
            rhs=int(np.bitwise_xor.reduce(tr[M[e,res[pos]]],initial=np.uint16(0)))^int(np.bitwise_xor.reduce(tr[M[G[1:],S[:len(G)-1]]],initial=np.uint16(0)))
            assert lhs==rhs;checks+=1
        counts.append([base,one,two])
    a=np.array(counts);out={'scope':'uniform public trace-dual masks, finite-field contract; not actual circuit or paid','shots':shots,'slope_budget':slopes,'seed':seed,'phase_checks':checks,'phase_errors':0,'means':a.mean(0).tolist(),'min':a.min(0).tolist(),'max':a.max(0).tolist(),'two_vs_one_strict':int((a[:,2]>a[:,1]).sum()),'rows':counts}
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2));return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--shots',type=int,default=128);p.add_argument('--slopes',type=int,default=64);p.add_argument('--seed',type=int,default=3262);p.add_argument('--output',default='receipt.json');p.add_argument('--baseline');a=p.parse_args()
    if a.baseline:print(guard(a.baseline))
    Path(a.output).write_text(json.dumps(run(a.shots,a.slopes,a.seed),indent=2)+'\n')
