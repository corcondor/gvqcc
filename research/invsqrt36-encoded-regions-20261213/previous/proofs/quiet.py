"""Classify and price all single- and double-deletion affine encodings of seven untouched wires.
Original builder Syed Asad Ali. Run in proofs/. Compile fast.cpp and rare.cpp into .so first.
"""
from check import *
import ctypes,functools,collections
quiet=[13,17,28,24,25,29,31]
D=[0,2,3,4,5,6,8,10,11,12,19,20,22,26,32,33]
L=[35,16,34,21,18,1,27,9,7,23]
def enum(st):
    W=full(st)
    assert not any(W[i] for i in set(range(36))-set(D+L+quiet))
    return [sum((bits(W[i]).astype('i4')<<j) for j,i in enumerate(S)) for S in (D,quiet,L)]
def collisions(v,q,l):
    x=(l<<16)|v
    assert len(np.unique(q))==128
    order=np.argsort(x)
    u=x[order];w=q[order]
    i=np.flatnonzero(u[:-1]==u[1:])
    out=np.zeros(128,'i8')
    for j in range(1,129):
        i=i[i+j<len(u)];i=i[u[i]==u[i+j]]
        if not len(i):break
        out+=np.bincount(w[i]^w[i+j],minlength=128)
    assert out[0]==0
    return out
def check():
    st=sym.State()
    assert [j for j in range(36) if f'q{j}' not in set(' '.join(rows[9829:13231]).split())]==sorted(quiet)
    st.apply(rows[:9829])
    X=enum(st);ctr=collisions(*X)
    st.apply(rows[9829:11217]);v,q,l=enum(st)
    assert np.array_equal(q,X[1]) and np.array_equal(ctr,collisions(v,q,l))
    good=[i for i in range(1,128) if not ctr[i]]
    assert good==[i for i in range(1,128) if i&8 or (i&64 and not i&16)]
    planes=[(i,j,i^j) for i in good for j in good if i<j<i^j and ctr[i^j]==0]
    assert len(planes)==512 and len(good)==80
    # In particular the remaining five bits at fixed q24,q31 form a 32-clique.
    assert all(ctr[i] for i in range(1,128) if not i&(8|64))
    # Each admissible plane projects bijectively onto (q24,q31).
    assert all({i&(8|64)for i in p}=={8,64,72} for p in planes)
    lib=ctypes.CDLL('./fast.so')
    lib.fwht.argtypes=[ctypes.c_void_p,ctypes.c_int];lib.fwht.restype=None
    def transform(z):
        assert z.dtype==np.int64 and z.flags['C_CONTIGUOUS']
        lib.fwht(z.ctypes.data,len(z))
        return z
    # First prove bounds simultaneously for all kernel vectors preserving q28.
    x=v|((q&3)<<16)|((q>>3)<<18)
    t=l|(((q>>2)&1)<<10)
    h=np.bincount(t,minlength=2048)
    assert int(max(h))**2*(1<<22)<(1<<63)
    assert len(np.unique((t.astype('i8')<<22)|x))==sym.N
    @functools.lru_cache(10)
    def get(i):
        z=np.zeros(1<<22,'i8');z[x[t==i]]=1
        return transform(z)
    main=[i for i in good if not i&4]
    indices=[(i&3)|((i>>3)<<2)for i in main]
    assert len(main)==40
    chosen=[];common={}
    for d in range(0,64,4):
        labs=np.arange(len(h));weights=np.minimum(h,h[labs^d]);weights[labs>(labs^d)]=0
        A=np.zeros((64,65536),bool);used=[]
        for a in np.lexsort((labs,-weights))[:16]:
            assert weights[a]>0
            z=transform(get(int(a))*get(int(a^d)))
            assert z.min()>=0 and not np.any(z&((1<<22)-1))
            used.append([int(a),int(a^d)])
            A|=z.reshape(64,-1)>0
            K=65536-np.count_nonzero(A&A[0],axis=1)
            if max(K[indices])<=(3 if d==0 else 0):break
        chosen.append(dict(delta=d,pairs=used))
        if d==0:
            zero=A[0].copy()
            for u,i in zip(main,indices):
                common[u]=np.where(~(A[i]&A[0]))[0].tolist()
                assert common[u]==[0,4096,16384]
        else:assert max(K[indices])==0
    get.cache_clear()
    # A linear subspace inside {0,4096,16384} has dimension <=1.
    lo={i:10 for i in main}
    rare=ctypes.CDLL('./rare.so')
    rare.detect.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*3;rare.detect.restype=None
    z=np.zeros((128,65536),'u1');raw=v|(q<<16)
    assert raw.dtype==l.dtype==np.int32 and raw.flags['C_CONTIGUOUS'] and l.flags['C_CONTIGUOUS']
    rare.detect(len(raw),raw.ctypes.data,l.ctypes.data,z.ctypes.data)
    extra=[]
    for i in good:
        if i in main:continue
        rem=set(map(int,np.where((z[i]&zero)==0)[0]));assert 0 in rem
        # Any nonzero h in a subspace H of rem gives H subset rem intersect (rem+h).
        b=max([1]+[sum(v^w in rem for w in rem) for v in rem if v])
        lo[i]=(16-(b.bit_length()-1)+1)//2
        extra.append(dict(direction=i,uneliminated=len(rem),subspace_size_at_most=b,min_AND=lo[i]))
    # Fixing an additional bit amounts to giving more information to a decoder.
    # Each 2-plane has a nonzero member with q28 unchanged.
    assert all(any(i in main for i in p)for p in planes)
    assert min(lo.values())>=6 and min(max(lo[i] for i in p) for p in planes)>=10
    return dict(sha256=digest,inputs=sym.N,cuts=[9829,11217],idle_until_exclusive=13231,quiet=quiet,D=D,L=L,
        collision_pairs_by_quiet_xor=ctr.tolist(),admissible_directions=good,admissible_planes=planes,
        common_test=dict(dimension=20,D_plus=[34,21,18,1],labels_used=chosen,uneliminated=common),
        rare_test=dict(dimension=16,records=extra),single_min_AND_histogram=dict(sorted(collections.Counter(lo.values()).items())),
        one_line_lower=min(lo.values()),two_lines_lower=min(max(lo[i]for i in p) for p in planes),
        status='PASS')
if __name__=='__main__':print(json.dumps(check(),indent=2))
