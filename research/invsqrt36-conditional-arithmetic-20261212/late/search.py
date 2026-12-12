"""Find a collapsed two-product carry and the cubic sign correction.
Original InvSqrt builder Syed Asad Ali. See NOTICE and LICENSE.txt.
"""
import subprocess
import sys
from itertools import combinations
from functools import reduce
from operator import xor
import numpy as np
from cert import read
from sym import State, N, ALL

def insert(basis, value, witness):
    while value:
        k=value.bit_length()
        if k not in basis:
            basis[k]=value,witness
            return
        x,u=basis[k]
        value ^= x
        witness ^= u
    return witness

def solve(basis, value):
    witness=0
    while value:
        term=basis.get(value.bit_length())
        if not term:return None
        x,u=term
        value ^= x
        witness ^= u
    return witness

def project(basis,value):
    out=0
    while value:
        p=value.bit_length()
        if p in basis:value ^= basis[p][0]
        else:
            v=1<<(p-1)
            value ^= v
            out ^= v
    return out

def compress(X):
    """Remove duplicate local inputs, preserving every observed word."""
    a=np.zeros(N,dtype=np.uint32)
    assert len(X)<=32
    for i,x in enumerate(X):
        b=np.frombuffer(x.to_bytes((N+7)//8,'little'),dtype='u1')
        a |= np.unpackbits(b,bitorder='little')[:N].astype('u4')<<i
    care=np.unique(a)
    print("support",len(care))
    return [int.from_bytes(np.packbits((care>>i)&1,bitorder='little'),'little') for i in range(len(X))]

def expand(X,v):
    return reduce(xor,(x for i,x in enumerate(X) if v>>i&1),0)

def product(X,t):
    """Solve t = a(X)b(X) + c(X). Fix one factor, solve the other linearly."""
    b={}
    for i,x in enumerate(X):insert(b,x,1<<i)
    # Reduce products modulo linear forms, then encode independent residues as short masks.
    residues={}
    def encode(x):
        x=project(b,x)
        insert(residues,x,1<<len(residues))
        return solve(residues,x)
    pair=[[encode(x&y) for y in X] for x in X]
    d=encode(t)
    a=0
    cols=[0]*len(X)
    for code in range(1,1<<len(X)):
        j=(code&-code).bit_length()-1
        a ^= 1<<j
        cols=[x^y for x,y in zip(cols,pair[j])]
        M={}
        for i,x in enumerate(cols):insert(M,x,1<<i)
        k=solve(M,d)
        if k is not None:
            v=t^(expand(X,a)&expand(X,k))
            c=solve(b,v)
            assert c is not None and v==expand(X,c)
            return a,k,c
    raise ValueError('no direct product')

def correction(X,one,target,program):
    basis={}
    for x in X+[one]:insert(basis,x,0)
    for x,y in combinations(X,2):insert(basis,x&y,0)
    assert solve(basis,target) is None
    residues={}
    data=[]
    for x in [target]+[x&y&z for x,y,z in combinations(X,3)]:
        v=project(basis,x)
        insert(residues,v,1<<len(residues))
        data.append(solve(residues,v))
    n,d=len(X),len(residues)
    print('factor coordinates',n,'quadratic rank',len(basis),'residual rank',d)
    assert n<=20 and 0<d<=512
    encoded=f'{n} {d}\n'+'\n'.join(' '.join(str(x>>j&0xffffffffffffffff) for j in range(0,d,64)) for x in data)+'\n'
    ans=subprocess.run([program],input=encoded,text=True,capture_output=True,check=True).stdout
    print(ans,end='')
    masks=tuple(map(int,ans.split('found ')[1].split()))
    a,b,c=(expand(X,m) for m in masks)
    assert solve(basis,target^(a&b&c)) is not None
    return masks

def main(path,program):
    tape=read(path)
    st=State()
    snapshots={}
    last=0
    for end in [19502,19556,19779]:
        st.apply(tape[last:end])
        assert all(not m for q in st.q for m in q)
        snapshots[end]=[q.get(frozenset(),0) for q in st.q]+[ALL]
        last=end
    W,R,D=snapshots.values()
    # Use an affine change of coordinates, then map the result back to the KMB wires.
    X=[W[2]^W[5]]+[W[i] for i in (5,6,9,10,11,12,20,24,25,26,31,33,35,36)]+[W[2]^W[8]^W[20]]
    *cols,t=compress(X+[R[14]])
    f=product(cols,t)
    print('direct product masks',*f)
    p,q,r=(expand(X,u) for u in f)
    assert p==W[5]^W[9]^W[20] and q==p^W[8]^W[11]^W[12] and r==W[8]^W[11]
    assert R[14]==(p&q)^r
    h=D[5]^D[6]^D[11]
    X=[D[5],D[6],D[10],D[12],D[20]^D[24],h^D[23]^D[25],D[23]^D[26],
       h^D[8]^D[31],D[33]^ALL,D[35],D[5]^D[11],D[24],D[23],D[8],D[30]]
    *cols,t,one=compress(X+[R[7],ALL])
    assert correction(cols,one,t,program)==(120,1310,9910)
if __name__=='__main__':main(*sys.argv[1:])
