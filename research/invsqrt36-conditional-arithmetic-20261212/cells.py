"""Extract the care table from rank36, 0-based after declarations."""
from proto import *
def get():
 X,g,K,F,q,_=grab(N)
 n=N
 assert g[4]==X[0]^X[5]
 v=numbers(X[1:]+g[:4],n)
 k,ix,cnt=np.unique(v,return_index=True,return_counts=True)
 assert len(k)==1580 and len(np.unique(v+(to_np([F],n)[0].astype(np.int64)<<15)))==len(k)
 assert len(np.unique(v%2048))==len(np.unique(v%2048+(to_np([F],n)[0].astype(np.int64)<<11)))==150
 print("Inputs, (X,g) words, X words:",N,len(k),150)
 return pack(to_np(X,n)[:,ix]),pack(to_np(g,n)[:,ix]),col(to_np([F],n)[0,ix]),cnt
