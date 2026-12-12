# 壁の証明: AND列を入れたLPの双対 y について、全ての中間値の積（2個・3個）で y·c = 0 なら、どの述語を足しても余裕は壁を超えない
import numpy as np, sys
exec(open('prodscreen.py').read().split("t0=time.time()")[0].replace("js=tuple(int(x) for x in sys.argv[1].split(',')); TOP=int(sys.argv[2]) if len(sys.argv)>2 else 300","js=tuple(int(x) for x in sys.argv[1].split(',')); TOP=0"))
R=np.load('rows_and.npy') if js==(16,27) else None
a,b=int(sys.argv[2]),int(sys.argv[3])
col=(F[:,a]&F[:,b]).astype(np.float32)
if R is None:
    fm,R,r=solve(col)
r=lp(R,col); n=len(R); mu=r.ineqlin.marginals; y=mu[:n]-mu[n:]
S=np.flatnonzero(np.abs(y)>1e-9*np.abs(y).max())
print('wall (sample LP with AND)',r.x[-1],'dual support',len(S))
Fs=F[R[S]].astype(np.float64); ys=y[S]
lin=np.abs(Fs.T@ys).max(); M=np.abs(Fs.T@(Fs*ys[:,None])).max()
T=max(np.abs(np.einsum('ra,rb,rc,r->abc',Fs[:,i:i+1],Fs,Fs,ys)).max() for i in range(Fs.shape[1]))
print('max |y.c| linear %.3g  pair-AND %.3g  triple-AND %.3g  (scale |y|max %.3g)'%(lin,M,T,np.abs(ys).max()))
X=R[S]+1; print('support x:',X.tolist()[:40])
print('kept-rotation patterns distinct:',len({tuple(A[i,keep]) for i in R[S]}),'of',len(S))
