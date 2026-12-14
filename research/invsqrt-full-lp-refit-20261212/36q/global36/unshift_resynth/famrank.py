# 選択値ごとの写像 L_s を求め、2つの選択値の差の階数（そこで切り替わる積の数の下限）を出す
import numpy as np, itertools, sys
In=np.load('fam_in.npy'); Out=np.load('fam_out.npy')
SEL=[9,13,17,23,25,28,29]
DATA=[0,3,5,6,7,10,12,14,15,16,18,20,21,22,26,32,33,34,35]
OTHER=[i for i in range(36) if i not in SEL+DATA]
sel=In[SEL].T
keys,inv=np.unique(sel,axis=0,return_inverse=True)
def gf2_solve(X,y):
    # X: m x n, y: m ; 解の一つを返す（なければ None）
    A=np.concatenate([X,y[:,None]],1).astype(np.uint8)%2
    m,n1=A.shape; n=n1-1; r=0; piv=[]
    for c in range(n):
        p=np.nonzero(A[r:,c])[0]
        if len(p)==0: continue
        p=p[0]+r; A[[r,p]]=A[[p,r]]
        nz=np.nonzero(A[:,c])[0]; nz=nz[nz!=r]; A[nz]^=A[r]
        piv.append(c); r+=1
        if r==m: break
    if A[r:,n].any(): return None
    x=np.zeros(n,dtype=np.uint8)
    for i,c in enumerate(piv): x[c]=A[i,n]
    return x
VARS=DATA+OTHER
L={}; Vb={}
for k in range(len(keys)):
    idx=np.nonzero(inv==k)[0]
    X=np.concatenate([In[VARS][:,idx].T, np.ones((len(idx),1),dtype=np.uint8)],1)
    M=[]
    for w in DATA:
        sol=gf2_solve(X,Out[w][idx])
        assert sol is not None,(k,w)
        M.append(sol)
    L[k]=np.array(M); Vb[k]=X
def rank(X):
    X=X.copy()%2; r=0
    for c in range(X.shape[1]):
        p=np.nonzero(X[r:,c])[0]
        if len(p)==0: continue
        p=p[0]+r; X[[r,p]]=X[[p,r]]
        nz=np.nonzero(X[:,c])[0]; nz=nz[nz!=r]; X[nz]^=X[r]; r+=1
        if r==X.shape[0]: break
    return r
# 差の階数：両方の選択値で取りうるデータ（実際の標本）の上で評価する
R=np.zeros((len(keys),len(keys)),dtype=int)
for a,b in itertools.combinations(range(len(keys)),2):
    # 標本 a と b の入力ベクトルを並べ、差の写像 (L_a-L_b) を各標本空間に掛けた像の階数
    Xa=Vb[a]; Xb=Vb[b]
    D=(L[a]^L[b])
    ra=rank((Xa@D.T)%2); rb=rank((Xb@D.T)%2)
    R[a,b]=R[b,a]=min(ra,rb)
print('keys',[''.join(map(str,k)) for k in keys])
print(R)
print('max pairwise',R.max())
np.save('fam_L.npy',np.array([L[k] for k in range(len(keys))]))
