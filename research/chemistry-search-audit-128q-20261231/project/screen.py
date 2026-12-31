"""Bound two-body residuals under all A9G3 pointwise linear reindexings."""
import json,sys
from pathlib import Path
import numpy as np
import scipy.linalg as la

if not __debug__:
    raise RuntimeError("Enable assertions")
LIMIT=20.0001
src=np.load(sys.argv[1])
D,F=src['D'],src['F']
G=D.T@D
L=np.linalg.inv(G)
dual=D@L
defect=float(np.max(abs(D.T@dual-np.eye(1143))))
assert defect<2e-10
T=dual.T@F@dual
J=T@G
h=J@T
r=np.linalg.norm(F-D@T@D.T)
# Use independent QR coordinates in the final pass and for the closest cut.
Q,R=la.qr(D,mode='economic')
B=np.linalg.inv(R).T
H=Q.T@F@Q
H=(H+H.T)/2
r1=np.linalg.norm(F-Q@H@Q.T)
assert abs(r1-r)<1e-9
low={}
seen=0

from itertools import permutations
from functools import lru_cache
from scipy.linalg import solve
def fast(I,O):
    S=np.concatenate((I,O))
    ii=np.ix_(I,I)
    A=G[np.ix_(S,S)]
    B=L[ii]
    W=J[np.ix_(I,S)]
    t=solve(A,W.T,assume_a='pos',check_finite=False).T
    X=h[ii]-t@W.T
    Y=T[ii]-t[:,:len(I)]
    Z=solve(B,np.concatenate([X,Y],axis=1),assume_a='pos',check_finite=False)
    x=Z[:,:len(I)].trace()
    y=(Z[:,len(I):]*Z[:,len(I):].T).sum()
    global seen
    seen+=1
    assert x>0 and x+y>0
    value=np.sqrt(r*r+max(x,2*x*x/(x+y)))*1000
    key='partial' if len(O) else 'full'
    if LIMIT<value<low.get(key,(1e9,))[0]:
        low[key]=(value,I.copy(),O.copy())
    return value
@lru_cache(None)
def split(k,u,v,direction):
    zz=(np.arange(128)[None,:]^np.arange(128)[:,None])
    if direction==0:
        mask=zz[:,76-k:]
        offset=u*128-76
        other=v
    else:
        mask=zz[:,:75-k]
        offset=v*128-76
        other=u
    o=np.arange(max(0,other*128-76),min(1143,(other+1)*128-76))
    ids,idx=np.unique(np.sort(mask,axis=1),axis=0,return_inverse=True)
    values=np.array([fast(i+offset,o) for i in ids])
    return values[idx.reshape(-1)]
def table(a,b,c,d):
    return [0,a,b,a^b,c,a^c,b^c,a^b^c,d,d^a]

def op(I):
    u=la.qr(B[:,I],mode='economic')[0]
    j=la.qr(R[:,I],mode='economic')[0]
    q=j.T@u
    vals,w=np.linalg.eigh(np.eye(len(I))-q.T@q)
    assert 0<vals.min() and vals.max()<1
    u=u@w
    v=(u-j@(q@w))/np.sqrt(vals)
    mat=np.sqrt(vals[:,None]*vals[None,:])
    def step(F):
        x=u.T@F
        x-=(x@j)@j.T
        y=x@v
        z=(y-mat*y.T)/(1-mat*mat)
        correction=u@(x+(z-y)@v.T)
        F-=correction+correction.T
        return 2*np.sum(x*x)+2*np.sum(y*(z-y))
    return step

def physical_groups(j,k,a,b,c):
    x=np.arange(2048)
    def complete(v):
        return np.r_[v[:8],v[:8]^v[8]]
    upper=complete(np.array(table(1,j,k,8)))
    delta=complete(np.array(table(a,b,c,a)))
    p=(upper[x>>7]<<7)+((x&127)^delta[x>>7])
    assert np.array_equal(np.sort(p),x)
    assert np.array_equal(p[:76],x[:76])
    assert np.array_equal(np.sort(p[:1219]),x[:1219])
    return (p[76:1219]-76).reshape(9,127)


def all_linear():
    report=[]
    candidates=[]
    survivors=[]
    for j,k in permutations(range(2,8),2):
        upper=table(1,j,k,8)
        if len(set(upper))!=10:
            continue
        m=np.ones((10,128),bool)
        m[[0,9],1:]=False
        for g in range(1,8):
            for d in (0,1):
                m[g+d]&=split(g,upper[g],upper[g+1],d)<=LIMIT
            if not (m[g].any() and m[g+1].any()):
                break
        count=0
        if m.any(1).all():
            a,b,c=np.indices((128,)*3,dtype=np.int16).reshape(3,-1)
            v=table(a,b,c,a)
            good=np.ones(len(a),bool)
            for i in range(1,9):
                good &= m[i,v[i]]
            for x,y,z in zip(a[good],b[good],c[good]):
                candidates.append((j,k,int(x),int(y),int(z)))
            count=int(good.sum())
        report.append(dict(j=j,k=k,mask_counts=m.sum(1).tolist(),remaining=count))
    assert len(report)==24
    memo={}
    for idx in candidates:
        groups=physical_groups(*idx)
        for g in [5,1,3,4,6,2,0,8,7]:
            I=np.sort(groups[g])
            ident=I.tobytes()
            if ident not in memo:
                memo[ident]=fast(I,np.empty(0,dtype=int))
            if memo[ident]>LIMIT:
                break
        else:
            survivors.append(idx)
    return report,candidates,survivors


def audit():
    results={}
    for kind,(value,I,O) in low.items():
        S=np.r_[I,O]
        U=la.qr(B[:,I],mode='economic')[0]
        V=la.qr(R[:,S],mode='economic')[0]
        x=U.T@H
        A=U@(x-(x@V)@V.T)
        Y=(A+A.T)/2
        direct=1e3*np.sqrt(r1*r1+(H*Y).sum()**2/(Y*Y).sum())
        assert abs(value-direct)<1e-5
        results[kind]=dict(fast_mha=value,direct_mha=direct,inside=I.tolist(),extra=O.tolist())
    return results


def cycle(groups):
    assert np.array_equal(np.sort(groups.ravel()),np.arange(1143))
    moved=(groups//127!=np.arange(9)[:,None]).sum(1)
    seq=np.argsort(-moved,kind='stable')
    value=r1*r1
    work=H.copy()
    for k in seq:
        value+=op(groups[k])(work)
    # The accumulated correction is orthogonal to every allowed diagonal block.
    # Remove the small measured leakage with the biorthogonal columns.
    Y=H-work
    peak=0.
    for I in groups:
        Z=R[:,I]
        block=Z.T@Y@Z
        peak=max(peak,float(np.max(abs(block))))
        Y-=(B[:,I]@block)@B[:,I].T
    bound=np.sqrt(r1*r1+(Y*H).sum()**2/(Y*Y).sum())*1000
    assert peak<1.e-9 and bound+1.e-6>=np.sqrt(value)*1000
    return dict(moved=int(moved.sum()),projection_mha=np.sqrt(value)*1000,
                dual_mha=bound,largest_block_entry=peak)


def run():
    report,short,final=all_linear()
    print('partial',len(short),'full',len(final),flush=True)
    tests=audit()
    checked=[]
    for idx in final:
        checked.append(dict(key=idx,**cycle(physical_groups(*idx))))
        print(idx,checked[-1]['projection_mha'],flush=True)
    extra=[]
    root=Path(__file__).resolve().parents[1]
    for row in json.loads((root/'groups/results.json').read_text())['setwise']['new']:
        p=[0]
        for i in row['columns']:
            p += [x^i for x in p]
        g=(np.argsort(p)[76:1219]-76).reshape(9,127)
        assert (np.flatnonzero((np.array(p[76:1219])-76)//127!=np.arange(1143)//127)+76).tolist()==row['addresses']
        extra.append(dict(addresses=row['addresses'],**cycle(g)))
    rows=[x for x in checked if x['projection_mha']<=LIMIT]
    return dict(linear_count=len(report)*128**3,threshold_mha=LIMIT,
                residual_mha=r1*1000,max_biorthogonality_error=defect,
                local_evaluations=seen,by_upper=report,short_list=short,
                audit=tests,cycles=checked,not_excluded=rows,additional_setwise=extra)


out=run()
print('remaining',out['not_excluded'])
Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
