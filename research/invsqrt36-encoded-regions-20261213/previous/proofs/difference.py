"""Directional lower bounds for post-window recovery, computed from the KMB.
Original builder Syed Asad Ali. See ../NOTICE. Run in proofs/. Optional
g++ -O3 -shared -fPIC fast.cpp -o fast.so ; same integer FWHT as NumPy.
"""
from check import *
import ctypes,functools
if '--fast' in sys.argv:
    lib=ctypes.CDLL('./fast.so')
    lib.fwht.argtypes=[ctypes.c_void_p, ctypes.c_int]
    lib.fwht.restype=None
def transform(x):
    assert x.dtype==np.int64 and x.flags['C_CONTIGUOUS'] and x.size==2**18
    if '--fast' in sys.argv:
        lib.fwht(x.ctypes.data,len(x))
    else:
        m=1
        while m<len(x):
            v=x.reshape(-1,2*m)
            y=v[:,:m].copy()
            v[:,:m]+=v[:,m:]
            v[:,m:]=y-v[:,m:]
            m*=2
    return x
D=[0,2,3,4,5,6,8,10,11,12,19,20,22,25,26,29,32,33]
L=[35,16,34,21,18,1,27,9,7,23,13,17,28]
T=[24,31]
codes={'none':0,'a':10,'b':12,'a+b':6,'ab':8,'ab+a':2,'ab+b':4,'ab+a+b':14}
# Codes are 4-bit truth tables, indexed by a+2*b. Complements give identical partitions.
def proof():
    st=sym.State()
    product='--product' in sys.argv
    k=13231 if product else 11217
    st.apply(rows[:k])
    W=full(st)
    assert not any(W[i] for i in set(range(36))-set(L+D+T))
    def project(order):
        return sum(bits(W[j]).astype('i4')<<i for i,j in enumerate(order))
    x=project(D); t=project(L); y=project(T)
    if product:
        a,b=W[24],W[31]
        H=(sym.ALL^W[6])&W[5]&(sym.ALL^W[10])&W[26]
        st.apply(rows[k:13247])
        assert full(st)[23]==H&a
        y=bits(H&a).astype('i4')+2*bits(b).astype('i4')
    h=np.bincount(t,minlength=1<<len(L))
    assert len(np.unique((t.astype('i8')<<18)|x))==sym.N
    assert int(max(h))**2 * (1<<18)<(1<<63)
    @functools.lru_cache(40)
    def get(l):
        i=np.where(t==l)[0]
        a=x[i]; b=y[i]
        def color(k):
            f=np.zeros(1<<18,'i8')
            f[a[b==k]]=1
            return transform(f)
        return [color(k) for k in range(4)]
    pairs=list(itertools.combinations_with_replacement(range(4),2))
    # Bits of 'seen' indicate which unordered output pairs occur.
    maps={}
    for label,code in codes.items():
        m=np.zeros(1<<len(pairs),'u1')
        for s,(i,j) in enumerate(pairs):
            if (code>>i ^ code>>j)&1:continue
            m[(np.arange(len(m))>>s)&1==1]|=1<<(i^j)
        maps[label]=(m&(m-1))==0
    # A difference that changes output on some pair but not another
    # with the same code difference 0 cannot be in the common kernel.
    def checkdelta(d):
        valid=(h>0)&(h[np.arange(len(h))^d]>0)&(np.arange(len(h))<=(np.arange(len(h))^d))
        places=np.where(valid)[0]
        weight=np.minimum(h[places],h[places^d])
        order=places[np.lexsort((places,-weight))]
        seen=np.zeros(1<<18,'u2')
        labs=[]
        for l in order[:(6 if d==0 else 5)]:
            A,B=get(int(l)),get(int(l^d))
            labs.append([int(l),int(l^d)])
            for k,(i,j) in enumerate(pairs):
                z=A[i]*B[j]
                if i!=j:z+=A[j]*B[i]
                v=transform(z)
                assert v.min()>=0 and not np.any(v & ((1<<18)-1))
                seen|=(v>0).astype('u2')<<k
            # Diagonal and all three nonzero differences is sufficient for
            # linear codes. Evaluate the exact table also for nonlinear codes.
            kinds,n=np.unique(seen,return_counts=True)
            K={c:int(n[m[kinds]].sum()) for c,m in maps.items()}
            if max(K.values())==0:break
        assert labs
        out=dict(label_xor=d,label_pairs=labs,K=K)
        if K['none']<20:
            out['joint_remaining_D_indices']=np.where(maps['none'][seen])[0].tolist()
        return out
    generators=[1,2,4,8,16,32,64] if product else [1,4,8,16,32,64,514]
    assert len(list(basis(generators)))==len(generators)
    r=len(D)+len(generators)
    groups=[checkdelta(sum(a for j,a in enumerate(generators) if (i>>j)&1)) for i in range(1<<len(generators))]
    summary={}
    for name in codes:
        results=[]
        for dim in range(len(generators)+1):
            n=sum(v['K'][name] for v in groups[:1<<dim])
            rank=len(D)+dim
            assert n>=1
            results.append(dict(dim=rank,K=n,min_AND=(rank-(n.bit_length()-1)+1)//2))
        summary[name]=dict(best_lower_bound=max(row['min_AND'] for row in results),by_dimension=results)
    assert summary['none']['best_lower_bound']>=12
    if product:assert summary['b']['best_lower_bound']>=10
    return dict(sha256=digest,cut=k,inputs=sym.N,T=['p=q23_after_13246','b=q31'] if product else T,D=D,L=L,generators=generators,dimension=r,
            tested_directions=1<<r,summary=summary,details=groups,status='PASS')
if __name__=='__main__':print(json.dumps(proof(),indent=2))
