"""Pivotal exit-only certificate on path36. Original builder Syed Asad Ali.
Use python rows.py /path/to/path36.kmb /path/to/rank
"""
from collections import Counter
from itertools import combinations
from functools import reduce
from operator import xor
from pathlib import Path
import hashlib
import subprocess
import sys
import numpy as np
import kickmix
from sym import State,N,ALL

T=[18519,18558,18596,18637,18666,18695,18724]
A=[19,4,3,0,32,22]
J=[12,20,26,35,16,34,21,18,1,27]

def vec(x):
    return [i for i in range(x.bit_length())if x>>i&1]

def packed(rows):
    return [int.from_bytes(np.packbits(a,bitorder="little").tobytes(),"little") for a in rows]

def truth_table(bits):
    acc=np.zeros(N,dtype=np.uint16)
    for j,v in enumerate(bits):
        a=np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype='u1')
        acc|=np.unpackbits(a,bitorder='little')[:N].astype(np.uint16)<<j
    keys,ix=np.unique(acc,return_index=True)
    assert len(keys)==1<<len(bits)
    return acc,ix

def select(X,ix):
    return [((np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype='u1')[ix//8]>>(ix%8))&1).astype(np.int16) for v in X]

def fwht(x):
    t=x.copy().astype(np.int64)
    for i in range(len(x).bit_length()-1):
        r=t.reshape(-1,2,1<<i)
        p=r[:,0].copy()
        r[:,0]+=r[:,1]
        r[:,1]=p-r[:,1]
    return t

def values(C,l,k):
    X=[C[T[l]][i]for i in [5,8,9]+A[l:l+k]+J[l:l+k+4]]
    Y=[C[T[l]][i]^C[T[l+k]][i]for i in [8,9,24]]
    rows,ix=truth_table(X)
    vals=select(Y,ix)
    assert packed([t[rows]for t in vals])==Y
    witness=[]
    for t in vals:
        w=fwht(1-2*t)
        v=min((abs(int(z))&-abs(int(z))).bit_length()-1 for z in w if z)
        j=next(j for j,z in enumerate(w)if z%(2**(v+1)))
        witness.append((len(X)-v,j,int(w[j])))
    print(T[l],T[l+k],len(ix),'Walsh certificates',*witness)
    assert [u[0]for u in witness]==([2,4,6] if k==2 else [3,5,7])
    return packed(select(X,ix)),packed(vals),ix

def project(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()=='48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4'
    raw=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
    s=State()
    C={}
    last=0
    sites=[18521,18560,18599]
    for z in sorted(T+sites):
        s.apply(raw[last:z],edited=last>=T[0] and last<T[3])
        last=z
        assert all(not m for q in s.q for m in q)
        C[z]=[q.get(frozenset(),0) for q in s.q]+[ALL]
        if z==T[3]:
            assert not s.sign and not s.rot and len(s.hmr)==9
            assert [i for i,x in enumerate(C[z])if x!=C[T[0]][i]]==[8,9,24]
            print('first three rows: q8 q9 q24, zero sign, nine HMR')
    for k in (2,3):
        for l in range(len(T)-k):
            X,Y,ix=values(C,l,k)
            if k==3 and l==0:
                P=[]
                for z in sites:
                    name,a,b,c=raw[z].split()
                    assert name=='CCX' and c=='q23' and C[z][23]==0
                    P.append(C[z][int(a[1:])]&C[z][int(b[1:])])
                data=X,Y,packed(select(P,ix)),ix
    return data

def mat(X):
    M={};K=[]
    for i,x in enumerate(X):
        f=1<<i
        while x:
            p=x.bit_length()
            if p not in M:
                M[p]=x,f
                break
            x^=M[p][0]
            f^=M[p][1]
        if not x:K.append(f)
    return M,K

def solve(M,x):
    u=0
    while x:
        row=M.get(x.bit_length())
        if row is None:return None
        x^=row[0]
        u^=row[1]
    return u

def rem(M,x):
    u=0
    while x:
        row=M.get(x.bit_length())
        if row is None:
            v=1<<(x.bit_length()-1)
            x^=v;u^=v
        else:x^=row[0]
    return u

def span(X):
    L=[0]
    for x in X:L+=[y^x for y in L]
    return L

def lin(X,m):
    return reduce(xor,(X[i]for i in vec(m)),0)

def quad(X):
    return [x&y for i,x in enumerate(X) for y in X[i:]]

def basis(X,y):
    M,K=mat(quad(X))
    v=solve(M,y)
    if v==None:return None
    G=[(i,j)for i,x in enumerate(X)for j in range(i,len(X))]
    def pol(w):
        P=[0]*len(X)
        for i in vec(w):
            a,b=G[i]
            if a!=b and a>0:P[a]|=1<<b;P[b]|=1<<a
        return P[1:]
    return pol(v),list(filter(any,map(pol,K)))

def packrank(P,K):
    assert len(P)<=30 and len(K)<=25
    return ' '.join(map(str,[len(P),len(K),*P,*sum(K,[])]))+'\n'

def rank(exe,s):
    out=subprocess.run([exe],input=s,capture_output=True,check=True,text=True).stdout
    return [list(map(int,line.split()))for line in out.splitlines()]

def reduce_rows(cols,ix):
    # Build a basis of evaluation columns on a small number of input words.
    # If a candidate linear relation (column after elimination) vanishes on
    # the sample but fails on the full table, append a failing x.
    initial=sorted(range(len(ix)),key=ix.__getitem__)[:32]
    mask=sum(1<<j for j in initial)
    used=list(initial)
    B={}
    for x in cols:
        for pivot,y in B.items():
            if x & pivot:x^=y
        if not x:continue
        v=x&mask
        if not v:
            bit=x&-x
            assert not mask&bit
            mask|=bit
            used.append(bit.bit_length()-1)
        else:bit=v&-v
        B[bit]=x
    assert len(B)==len(mat(cols)[0])
    print('counterexample refinement: initial',len(initial),'added',len(used)-len(initial),
          'first new x',list(map(int,ix[used[32:38]]+1)),'sampled rank',len(B))
    # Equality of ranks of the restricted and full column families implies
    # that their kernels coincide, including all subfamilies used below.
    assert len(mat([v&mask for v in cols])[0])==len(B)
    def sub(x):
        return sum(((x>>j)&1)<<i for i,j in enumerate(used))
    return sub

def enumerate_middle(U,middle,K):
    L=span(K)
    M=mat(U)[0]
    target=rem(M,middle)
    pairs={}
    for i in range(1,64):
        for j in range(i+1,64):
            if i^j<j:continue
            w=L[i]&L[j]
            r=rem(M,w)
            assert r not in pairs
            pairs[r]=w
    assert len(pairs)==651
    indices={k:i for i,k in enumerate(pairs)}
    vecs=list(indices)
    for i,a in enumerate(vecs):
        for j in range(i+1,len(vecs)):
            b=vecs[j];c=target^a^b
            if indices.get(c,-1)>j:
                yield [pairs[a],pairs[b],pairs[c]]

def test(exe,X,Y,P,ix):
    W=(1<<8192)-1
    U=[W]+X+P
    assert len(mat(U)[0])==17 and solve(mat(U)[0],Y[0])!=None
    polar,kernel=basis(U,Y[1])
    [row]=rank(exe,packrank(polar,kernel))
    r,num,mask=row
    print('middle rank min',r,'count',num,'among',1<<len(kernel))
    assert r==6 and num==1
    pol=[v^lin([z[i] for z in kernel],mask)for i,v in enumerate(polar)]
    K=[lin(U,x)for x,w in mat(pol)[0].values()]
    assert len(K)==6
    # One shared constraint family for all decompositions. Compress via sample
    # refinement, preserving every equality between quadratic columns and F*X.
    E=U+[a&b for a,b in combinations(K,2)]
    sub=reduce_rows(quad(E)+[u&Y[2]for u in E]+[Y[1]],ix)
    U=list(map(sub,U));K=list(map(sub,K));F=sub(Y[2])
    stats=Counter();systems=[]
    for tri in enumerate_middle(U,sub(Y[1]),K):
        Z=U+tri
        M=mat(quad(Z))[0]
        dker=mat([rem(M,v&F)for v in Z])[1]
        assert len(mat(Z)[0])==len(Z)
        # A serial two-AND solution would imply dF in D2, with d nonconstant.
        assert not any(m>1 for m in dker)
        stats[len(dker)]+=1
        if dker:systems.append(packrank(*basis(Z,F)))
    print('middle decompositions',sum(stats.values()),'quadratic high',stats[1],
          'serial with nonconstant selector 0')
    assert stats==Counter({0:840,1:280})
    results=rank(exe,''.join(systems))
    print('parallel high rank histogram',dict(Counter(u for u,_,_ in results)))
    assert len(results)==280 and all(u==6 for u,_,_ in results)

if __name__=='__main__':
    test(sys.argv[2],*project(sys.argv[1]))
