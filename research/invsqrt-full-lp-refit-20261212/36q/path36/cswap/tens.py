"""Selector x data tensor-rank search for a CSWAP group.
Vars: first nd = data wires, rest = control values. Outputs linear in data for each reachable control pattern."""
import sys,itertools,numpy as np
fn=sys.argv[1]; nd=int(sys.argv[2])
L=open(fn).read().split('\n'); nv,no,R=map(int,L[0].split())
rows=[tuple(map(int,l.split())) for l in L[1:] if l.strip()]
V=np.array([[(x>>i)&1 for i in range(nv)] for x,_ in rows],dtype=np.uint8)
O=np.array([[(y>>i)&1 for i in range(no)] for _,y in rows],dtype=np.uint8)
D=V[:,:nd]; C=V[:,nd:]
def gsolve(A,Y):
    A=A.astype(np.uint8)%2; Y=Y.astype(np.uint8)%2
    M=np.column_stack([A,Y]); n=A.shape[1]; r=0; piv=[]
    for c in range(n):
        p=[i for i in range(r,M.shape[0]) if M[i,c]]
        if not p: continue
        M[[r,p[0]]]=M[[p[0],r]]
        for i in range(M.shape[0]):
            if i!=r and M[i,c]: M[i]^=M[r]
        piv.append(c); r+=1
    if M[r:,n:].any(): return None
    X=np.zeros((n,Y.shape[1]),np.uint8)
    for k,c in enumerate(piv): X[c]=M[k,n:]
    return X
pats=sorted({tuple(r) for r in C}); P=len(pats)
print('control patterns',P)
# function space on patterns: pick basis of control functions: 1 + independent control affine + products
pidx=np.array([pats.index(tuple(r)) for r in C])
# affine forms of controls evaluated on patterns
Cp=np.array(pats,dtype=np.uint8)
forms={}
for m in range(1<<C.shape[1]):
    val=tuple(int(np.bitwise_xor.reduce(Cp[:,[j for j in range(C.shape[1]) if m>>j&1]],axis=1).sum()%2==1) if False else 0 for _ in range(0)) 
aff=set()
for m in range(1<<C.shape[1]):
    cols=[j for j in range(C.shape[1]) if m>>j&1]
    v=(Cp[:,cols].sum(1)%2) if cols else np.zeros(P,np.uint8)
    aff.add(tuple(v)); aff.add(tuple(v^1))
aff=[np.array(a,np.uint8) for a in sorted(aff)]
print('distinct affine control functions on patterns:',len(aff))
# all functions on P patterns reachable via one product of two affine forms
prods={tuple(a&b) for a in aff for b in aff}
allf={tuple(a^p) for a in aff for p in prods}
print('functions reachable with <=1 aux product:',len(allf),'of',2**P)
# per-pattern linear maps: out = M_s [1;d]
A=np.column_stack([np.ones(R,np.uint8),D])
maps=[]
for s in range(P):
    idx=np.where(pidx==s)[0]; X=gsolve(A[idx],O[idx]); assert X is not None; maps.append(X)  # (nd+1) x no
maps=np.array(maps)  # P x (nd+1) x no
# data basis: drop dependent data columns
# Tensor in function-space basis: out_o = sum_s ind_s(c) * maps[s][:,o].dot([1,d])
# Represent as element of F^P (function on patterns) (x) (nd+1) (x) no. Rank-1 terms: f (x) l with f a control function, l data form.
# Free terms: f affine-in-controls with l = const, and f=1 with any l. Cost: product f*l where f nonconstant & l nonconstant data form.
T=maps.transpose(1,2,0)  # (nd+1) x no x P : coefficient (data var, output) as function on patterns
np.save('/tmp/T.npy',T); np.save('/tmp/aff.npy',np.array(aff)); np.save('/tmp/allf.npy',np.array(sorted(allf),np.uint8))
print('T shape',T.shape)
