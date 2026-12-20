"""Enumerate rank-one slices of the regular-row bilinear model of the verified 3142 banks."""
import json,sys
from pathlib import Path
import numpy as np
from native_kmb import NativeKMB

N=1219
ALL=(1<<N)-1
REG_EXCLUDED={9:(3,6,13),10:(3,5,11),13:(6,11,13),14:(5,9,11)}
def pack(v):
    return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder='little'),'little')
def dot(a,b):
    return (a&b).bit_count()%2
def expand(B,a):
    t=0
    while a:
        i=(a&-a).bit_length()-1
        t^=B[i]
        a&=a-1
    return t
def rows(B,n):
    return [sum((w>>j&1)<<i for i,w in enumerate(B))for j in range(n)]
def reduce(B,x,y=0):
    while x:
        i=x.bit_length()-1
        if i not in B:break
        v,m=B[i]
        x^=v
        y^=m
    return x,y
def elim(V):
    B={}
    null=[]
    for i,v in enumerate(V):
        x,y=reduce(B,v,1<<i)
        if x:B[x.bit_length()-1]=x,y
        else:null.append(y)
    return B,null
def coordinates(B,a):
    x,y=reduce(B,a)
    if x:raise ValueError("not in span")
    return y
def tensor(l,s):
    return sum(l<<(12*i)for i in range(23)if s>>i&1)

def analyse(root,W,k):
    t=NativeKMB.read(root/f'angle_k_{k}.kmb')
    def bits(m):
        return [pack((W[:,5*m+i//7]>>(i%7))&1)for i in range(35)]
    a,b=bits(k-1),bits(k)
    q=[pack((np.arange(N)>>i)&1)for i in range(11)]+a+[0]*82
    G=[ALL]+q[:11]+[a[7*i+5]^a[7*i+6]for i in range(5)]
    gates=[]
    h=0
    for op in t.ops:
        w=op.wires
        if op.raw==49:
            i,j,y=w
            gates.append((q[i],q[j]))
            G.append(q[i]&q[j])
            q[y]^=G[-1]
        elif op.raw==33:q[w[1]]^=q[w[0]]
        elif op.raw==17:q[w[0]]^=ALL
        elif op.raw==80:
            q[w[0]]=0
            h+=1
        elif op.raw!=160:raise ValueError(op)
    assert q[11:46]==b and not any(q[46:])
    B,K=elim(G)
    assert not K
    coefficients=[coordinates(B,x^y)for j,(x,y)in enumerate(zip(a,b))if j%7!=6]
    S=rows(coefficients,len(G))[17+h:]
    _,K=elim(S)
    Y=[c for c,v in enumerate(S)if v]
    V=[]
    for s in S:
        if reduce(elim(V)[0],s)[0]:V.append(s)
    assert len(V)==23
    WV=elim(V)[0]
    T=[coordinates(WV,s)for s in S]
    strips=[i for i in range(1,16)if i not in REG_EXCLUDED[k]]
    def low(z):
        return sum(((z^z>>i)&1)<<j for j,i in enumerate(strips))
    M=[tensor(low(x),s)for (a,b),s in zip(gates[h:],T)for x in (a,b)]
    Z,K=elim(rows(M,276))
    def proj(l):
        return [sum(dot(z>>12*i,l)<<b for b,z in enumerate(K))for i in range(23)]
    P=[proj(1<<i)for i in range(12)]
    L=[0]*23
    found={}
    for n in range(1,4096):
        bit=(n&-n).bit_length()-1
        L=[x^y for x,y in zip(L,P[bit])]
        kernel=elim(L)[1]
        for u in range(1,1<<len(kernel)):
            s=expand(V,expand(kernel,u))
            found.setdefault(s,[]).append(n^(n>>1))
    new={hex(s):sorted(ls)for s,ls in found.items()if s not in S and len(ls)>=3}
    col=elim(M)[0]
    for s,ls in new.items():
        for v in ls:
            assert not reduce(col,tensor(v,coordinates(WV,int(s,16))))[0]
    return dict(bank=k,rows=strips,rank=len(Z),total_rank_one=sum(map(len,found.values())),
                output_directions=len(found),new_planes=new)
if __name__=='__main__':
    root=Path(sys.argv[1])
    W=np.load(root/'submission.npz')['angle_words']
    print(json.dumps([analyse(root,W,k)for k in REG_EXCLUDED],indent=2))
