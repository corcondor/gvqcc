"""Terminal 3-column endpoint with external data. Original InvSqrt builder Syed Asad Ali."""
import sys, json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from functools import reduce
from operator import and_
from itertools import combinations
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'triple_bound'))
from prove import A, SHA, sym, s, cases, bits, exit_values, words, insert, linear, span, degree, np

def inputs(q,w):
    _,p,r,D,E,k,b=exit_values(q,w)
    y=[q[j] for j in w[1:]]
    X=[p[4],r[3],y[9]^y[10]]+y[5:8]+[q[j] for j in A[4:7]]+[y[8],y[10]]
    P,R,t=X[:3]
    outside=[q[j] for j in range(36) if j not in w+A and q[j]]
    assert len(outside)==13
    outside+=[v^P for v in [k]+[q[j] for j in A[:4]]+p[:4]]
    outside+=[q[j]^R^t for j in w[1:6]]+[v^R for v in r[:3]]
    assert len(outside)==30
    return X,outside,p[7]^r[6],r[7]

def constraints(vals,d):
    # Nullspace of all evaluations in this fibre, up to external degree d.
    arr=np.packbits((vals[:,None]>>np.arange(30,dtype='u4')&1).astype('u1'),axis=0,bitorder='little')
    features=[int.from_bytes(arr[:,j].tobytes(),'little') for j in range(30)]
    F=[(1<<len(vals))-1]+features
    if d==2:F.extend(x&y for x,y in combinations(features,2))
    B={}
    for j,z in enumerate(F):
        rel=insert(B,z,1<<j)
        if rel is not None:yield rel

def moment_test(fibres,Y,d):
    # Select the 8-cube P=A4, w8=1, t+w7+y10=1.
    J=[i for i in fibres if not (i&65).bit_count()%2 and i&512 and (i&1060).bit_count()%2]
    coords=[0,1,2,3,4,5,7,8]
    assert len(J)==len({tuple(i>>j&1 for j in coords)for i in J})==256
    assert sum((Y>>i)&1 for i in J)%2
    eq={};count=0
    for i in J:
        L=[1]+[i>>j&1 for j in coords]
        Q=L+[u&v for u,v in combinations(L[1:],2)]
        for rel in constraints(fibres[i],d):
            count+=1
            v=rel&1
            for j,bit in enumerate(Q):
                if not bit:continue
                if j<9:v^=((rel>>1)&((1<<30)-1))<<(1+30*j)
                v^=(rel>>31)<<(271+435*j)
            insert(eq,v)
            if 1 in eq:return None
    # Solve for the moments and check each equation against this assignment.
    solution=1
    for j,(row,_) in sorted(eq.items()):
        if (row&solution).bit_count()%2:solution|=1<<(j-1)
    assert solution&1 and all(not (v&solution).bit_count()%2 for v,_ in eq.values())
    return dict(cube=len(J),min_count=min(len(fibres[j])for j in J),
                relations=count,rank=len(eq),external_degree_excluded=d)

def dual(support,d):
    # Restricted dual basis for degree <=d in the eleven local variables.
    X=[sum(((j>>i)&1)<<j for j in range(2048)) for i in range(11)]
    H={};rel=[]
    for k in range(11-d):
        for xs in combinations(X,k):
            z=reduce(and_,xs,(1<<2048)-1)
            t=insert(H,z&~support,z)
            if t is not None:rel.append(t)
    return rel

def full_test(fibres,Y):
    support=sum(1<<i for i in fibres)
    M=dual(support,7);L=dual(support,6)
    a=sum(((z&Y).bit_count()%2)<<j for j,z in enumerate(M))
    assert a
    c0={i:sum(((z>>i)&1)<<j for j,z in enumerate(M))for i in fibres}
    c1={i:sum(((z>>i)&1)<<j for j,z in enumerate(L))for i in fibres}
    C={};fixed={}
    for i,vals in fibres.items():
        H=list(constraints(vals,1))
        for rel in H:
            h=c0[i] if rel&1 else 0
            for k in range(30):
                if rel>>(k+1)&1:h^=c1[i]<<(len(M)+k*len(L))
            insert(C,h)
        for l in span(H)[1:]:
            assert l>>1
            fixed.setdefault(l>>1,[]).append((i,l&1))
    out=dict(words=len(fibres),dual_dimensions=[len(M),len(L)],rank=len(C))
    exceptions=[]
    if insert(C,a) is None:
        out['external_degree_excluded']=1
    else:
        # A single independent exterior signal is constant on exactly these fibres.
        for f,vs in sorted(fixed.items()):
            B={}
            for i,o in vs:
                insert(B,(c0[i] if o else 0)^(c1[i]<<len(M)))
            if insert(B,a) is not None:exceptions.append(f)
        out.update(all_nonzero_forms=(1<<30)-1,constant_on_some_fibre=len(fixed),
                   forms_passing_degree7=exceptions)
    return out,exceptions

def flag(X,z,S,y):
    val=np.unique(words(X+[z,S,y]))
    B=[sum(((int(v)>>j)&1)<<m for m,v in enumerate(val))for j in range(14)]
    F=[(1<<len(val))-1]+B[:12]
    f,g=B[12:]
    assert len(np.unique(val%4096))==len(val)
    T=degree(F,5)
    assert insert(T.copy(),f) is None
    low=degree(F,6)
    assert insert(low.copy(),f) is not None
    high=degree(F,7)
    assert insert(high.copy(),g) is not None
    r=len(low)
    for u in F:insert(low,f&u)
    a=len(low)
    assert insert(low,g) is None
    return dict(words=len(val),rank5=len(T),rank6=r,rank7=len(high),
                with_S7_times_input=a,with_r7=len(low))

def run_one(data):
    i,w,q=data
    X,Z,F,G=inputs(q,w)
    loc=words(X);ext=words(Z)
    sorter=np.argsort(loc,kind='stable')
    counts=np.bincount(loc,minlength=2048)
    c=np.r_[0,counts.cumsum()]
    fib={int(j):ext[sorter[c[j]:c[j+1]]] for j in np.flatnonzero(counts)}
    bit=words([G])
    Y=sum(1<<int(x) for x in np.unique(loc[bit>0]))
    assert not Y & sum(1<<int(x)for x in np.unique(loc[bit==0]))
    rec=dict(pair=i,local_words=len(fib))
    for d in [2,1]:
        result=moment_test(fib,Y,d)
        if result:
            return dict(**rec,cube_test=result,lower=7)
    result,exceptions=full_test(fib,Y)
    flags=[]
    for f in exceptions:
        assert not f&~(15<<14)
        wires=[u for j,u in enumerate(A[:4]) if f>>(14+j)&1]
        z=linear(Z,f)
        assert z==reduce(int.__xor__,[q[u]for u in wires])^(X[0] if len(wires)%2 else 0)
        flags.append(dict(mask=f,wires_mod_local=wires,**flag(X,z,F,G)))
    return dict(**rec,full_test=result,flags=flags,lower=7)

def main():
    state=sym.State()
    def arguments():
        for i,_,t,_,w in cases():
            state.apply(s[state.clock:t])
            yield (i,w,bits(state.q))
    with ProcessPoolExecutor(max_workers=4) as pool:
        rec=list(pool.map(run_one,arguments()))
    return dict(parent=SHA,inputs=sym.N,terminal_windows=rec)

if __name__=='__main__':print(json.dumps(main(),indent=1))
