# 対ごとの下限：2つのシフト量 s,s' で制御値が異なるゲートの数 ≥ rank(P_s P_s'^-1 - I)
import sys, itertools, numpy as np
sys.path.insert(0,'/home/claude/e36s'); sys.path.insert(0,'/home/claude/e36q')
from tv import extract, CONST, N
SEL=[9,13,17,23,25,28,29]
gates,Qf=extract(19805,19935)
fin=np.load('fam_in.npy')
D=fin.shape[0]
keys=np.unique(fin[:,SEL] if fin.shape[1]>=30 else fin[SEL].T,axis=0)
print('patterns',len(keys))
def fval(f,k):
    s=0
    for i in np.nonzero(f)[0]:
        s^= 1 if i==CONST else int(k[SEL.index(i)])
    return s
F=np.array([[fval(f,k) for k in keys] for f,u,v in gates])  # gates x patterns
def rank2(M):
    M=M.copy()%2; r=0; rows,cols=M.shape
    for c in range(cols):
        p=[i for i in range(r,rows) if M[i,c]]
        if not p: continue
        M[[r,p[0]]]=M[[p[0],r]]
        for i in range(rows):
            if i!=r and M[i,c]: M[i]^=M[r]
        r+=1
    return r
def Pmat(idx,k,dim=N+1):
    P=np.eye(dim,dtype=np.uint8)
    for i in idx:
        f,u,v=gates[i]
        if fval(f,k):
            T=np.eye(dim,dtype=np.uint8); T[np.ix_(np.nonzero(u)[0],np.nonzero(v)[0])]^=1
            P=(T@P)%2
    return P
def inv2(M):
    n=M.shape[0]; A=np.concatenate([M%2,np.eye(n,dtype=np.uint8)],1)
    r=0
    for c in range(n):
        p=[i for i in range(r,n) if A[i,c]][0]; A[[r,p]]=A[[p,r]]
        for i in range(n):
            if i!=r and A[i,c]: A[i]^=A[r]
        r+=1
    return A[:,n:]
blocks={'B3':[2,3,4],'B4':[5,6,7],'B5':[8,9,10,11,12,13],'B5C7':[8,9,10,11,12,13,14],'B6':[15,16,17,18,19,20],'all':list(range(22))}
import json; out={}
for name,idx in blocks.items():
    Ps=[Pmat(idx,k) for k in keys]; K=len(keys)
    R=np.zeros((K,K),int)
    for a in range(K):
        ia=inv2(Ps[a])
        for b in range(K):
            R[a,b]=rank2((Ps[b]@ia+np.eye(N+1,dtype=np.uint8))%2)
    out[name]=R.tolist()
    print(name,'max pair rank',R.max(),'sum distinct',len(set(map(lambda P:P.tobytes(),Ps))))
json.dump({'F':F.tolist(),'R':out,'keys':keys.tolist()},open('pairlb.json','w'))
