import sys,itertools,numpy as np
fn=sys.argv[1]; nd=int(sys.argv[2])  # first nd vars are data
L=open(fn).read().split('\n'); nv,no,R=map(int,L[0].split())
rows=[tuple(map(int,l.split())) for l in L[1:] if l.strip()]
V=np.array([[ (x>>i)&1 for i in range(nv)] for x,_ in rows],dtype=np.uint8)
O=np.array([[ (y>>i)&1 for i in range(no)] for _,y in rows],dtype=np.uint8)
def rank(M):
    M=M.copy()%2; r=0
    for c in range(M.shape[1]):
        p=[i for i in range(r,M.shape[0]) if M[i,c]]
        if not p: continue
        M[[r,p[0]]]=M[[p[0],r]]
        for i in range(M.shape[0]):
            if i!=r and M[i,c]: M[i]^=M[r]
        r+=1
    return r
D=V[:,:nd]; C=V[:,nd:]
# control space basis
cb=[]; 
for j in range(C.shape[1]):
    if rank(np.column_stack([np.ones(R,np.uint8)]+cb+[C[:,j]]))>rank(np.column_stack([np.ones(R,np.uint8)]+cb)) : cb.append(C[:,j])
print('control dims (beyond const):',len(cb))
u,v=cb[0],cb[1]
print('data patterns per (u,v):',[len({tuple(D[i]) for i in range(R) if u[i]==a and v[i]==b}) for a in (0,1) for b in (0,1)])
# identify each permutation: for each (u,v), output_i = some data_j ?
for a in (0,1):
  for b in (0,1):
    idx=[i for i in range(R) if u[i]==a and v[i]==b]
    m=[]
    for o in range(no):
        js=[j for j in range(nd) if all(O[i,o]==D[i,j] for i in idx)]
        m.append(js)
    print((a,b),m)
cp={}
for i in range(R): cp.setdefault(tuple(C[i]),[]).append(i)
print('control patterns',len(cp),'data rank',rank(np.column_stack([np.ones(R,np.uint8),D])))
import numpy.linalg
def solve(A,y):
    # GF2 solve A x = y
    A=np.column_stack([A,y]).astype(np.uint8)%2; n=A.shape[1]-1; r=0; piv=[]
    for c in range(n):
        p=[i for i in range(r,A.shape[0]) if A[i,c]]
        if not p: continue
        A[[r,p[0]]]=A[[p[0],r]]
        for i in range(A.shape[0]):
            if i!=r and A[i,c]: A[i]^=A[r]
        piv.append(c); r+=1
    if any(A[i,n] for i in range(r,A.shape[0])): return None
    x=np.zeros(n,np.uint8)
    for k,c in enumerate(piv): x[c]=A[k,n]
    return x
for k,idx in cp.items():
    A=np.column_stack([np.ones(len(idx),np.uint8),D[idx]])
    maps=[solve(A,O[idx,o]) for o in range(no)]
    print(k,[None if m is None else ''.join(map(str,m)) for m in maps])
