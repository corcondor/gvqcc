"""Lower bound for an arbitrary XOR/AND implementation of the required outputs.
Run from proofs/, after checking SHA256SUMS. Original builder Syed Asad Ali.
The two cases do not assume a fixed intermediate carry or fixed AND order.
"""
from difference import *
def analyze(k):
    assert k in (11217,13231)
    st=sym.State()
    st.apply(rows[:k])
    W=full(st)
    assert not any(W[i] for i in set(range(36))-set(L+D+T))
    assert not any({'q24','q31'}&set(r.split()) for r in rows[9829:13231])
    def project(order):
        return sum(bits(W[j]).astype('i4')<<i for i,j in enumerate(order))
    x=project(D);t=project(L);y=project(T)
    suffix=k==13231
    r=3 if suffix else 2
    N=1<<r
    out=dict(cut=k,targets=['a=q24','b=q31'],D=D,L=L,inputs=sym.N)
    assert len(np.unique((t.astype('i8')<<18)|x))==sym.N
    if suffix:
        H=(sym.ALL^W[6])&W[5]&(sym.ALL^W[10])&W[26]
        p=H&W[24]
        s=rows[k:13247]
        assert all(row.split()[0] in ('X','CX','CCX') and ' if ' not in row for row in s)
        assert sum(row.startswith('CCX ') for row in s)==4
        st.apply(s)
        U=full(st)
        assert U[23]==p and U[24]==(W[24]^W[26]^sym.ALL) and U[31]==W[31]
        out.update(suffix_end_exclusive=13247,original_paid=4,H_weight=H.bit_count(),p_weight=p.bit_count(),
                   suffix_output=['q24=1+a+q26_in','q31=b','q23=p'])
        out['targets'].append('p=(1+q6)q5(1+q10)q26*a')
        y+=4*bits(p).astype('i4')
    h=np.bincount(t,minlength=1<<len(L))
    assert int(max(h))**2*(1<<18)<(1<<63)
    @functools.lru_cache(24)
    def get(l):
        i=np.where(t==l)[0]
        a=x[i];b=y[i]
        def walsh(j):
            f=np.zeros(1<<18,'i8')
            f[a]=1-2*(np.bitwise_count(b&j).astype('i8')&1)
            return transform(f)
        return [walsh(j) for j in range(N)]
    def checkdelta(d):
        labels=np.arange(len(h))
        valid=(h>0)&(h[labels^d]>0)&(labels<=(labels^d))
        places=np.where(valid)[0]
        weight=np.minimum(h[places],h[places^d])
        order=places[np.lexsort((places,-weight))]
        # Flags 1 and 2 mean difference 0 and 1 respectively is still possible.
        # With no pair at a displacement both flags remain set.
        M=np.full((N-1,1<<18),3,'u1')
        labs=[]
        for l in order[:(35 if d==0 else 45)]:
            A,B=get(int(l)),get(int(l^d))
            labs.append([int(l),int(l^d)])
            n=transform(A[0]*B[0])
            assert n.min()>=0 and not np.any(n&((1<<18)-1))
            for j in range(1,N):
                if not np.any(M[j-1]):continue
                z=transform(A[j]*B[j])
                assert np.all(abs(z)<=n) and not np.any(z&((1<<18)-1))
                M[j-1]&=(z==n).astype('u1')+2*(z==-n).astype('u1')
            if not np.any(M):break
        assert len(labs)>0
        return dict(label_xor=d,label_pairs=labs,K=np.count_nonzero(M,axis=1).tolist(),
                    survivors=[np.flatnonzero(m).tolist() for m in M])
    gens=[1,2,4,8,16,32,64] if suffix else [1,4,8,16,32,64,514]
    assert len(list(basis(gens)))==7
    deltas=[sum(a for j,a in enumerate(gens) if i>>j&1) for i in range(128)]
    assert len(set(deltas))==128
    info=[checkdelta(d) for d in deltas]
    K=[sum(v['K'][i] for v in info) for i in range(N-1)]
    dim=len(D)+len(gens)
    bounds=[(dim-(v.bit_length()-1)+1)//2 for v in K]
    assert K==([4,2,2,4,4,2,2] if suffix else [4,2,2])
    # The last r-1 product vectors have a nonzero common annihilator.
    # With it, a scalar target uses at most m-r+1 ANDs.
    joint=min(bounds)+r-1
    assert joint==(14 if suffix else 13)
    out.update(direction_dimension=dim,directions=1<<dim,generators=gens,
        masks=list(range(1,N)),K=K,scalar_min_AND=bounds,joint_min_AND=joint,
        min_added_paid=joint-out.get('original_paid',0),net_cost_increase_at_least=joint-out.get('original_paid',0)-9.25,
        details=info)
    get.cache_clear()
    return out
if __name__=='__main__':
    print(json.dumps(dict(sha256=digest,checks=[analyze(k) for k in (11217,13231)],status='PASS'),indent=2))
