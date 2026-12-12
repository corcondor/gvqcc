# 区間を「入口座標での制御付き基本変換の列＋最後の自由な線形写像」に書き直し、
# 悪化も受け入れる焼きなましで変換の数を減らす。
import sys, random, json, math, time
sys.path.insert(0,'/home/claude/e36q')
import numpy as np
import sim
OPS=sim.OPS
N=37  # 36 線 + 定数
CONST=36
def unit(i):
    v=np.zeros(N,dtype=np.uint8); v[i]=1; return v
def extract(A,B):
    # Q: 行 i = 現在の線 i を入口座標で表す（線形演算のみの積）
    Q=np.eye(N,dtype=np.uint8)
    gates=[]
    for n in range(A,B):
        op,idx,cond,bit=OPS[n]
        if op in('CZ','Z','CCZ','PUSH_CONDITION','POP_CONDITION','BIT_INVERT','NEG','Z_POW'): continue
        if cond is not None or op=='HMR': raise Exception((n,op))
        if op=='CX': Q[idx[1]]^=Q[idx[0]]
        elif op=='X': Q[idx[0]]^=unit(CONST)
        elif op=='SWAP': a,b=idx; Q[[a,b]]=Q[[b,a]]
        elif op in('CSWAP','CCX'):
            if op=='CSWAP':
                c,a,b=idx; ucur=unit(a)^unit(b); vcur=unit(a)^unit(b)
            else:
                c,a,b=idx; ucur=unit(b); vcur=unit(a)
            f=Q[c].copy()
            # 入口座標へ：u = Q^{-1} u_cur（列ベクトル）、v = v_cur Q
            Qi=inv(Q)
            u=(Qi@ucur)%2; v=(vcur@Q)%2
            gates.append((f.astype(np.uint8),u.astype(np.uint8),v.astype(np.uint8)))
        else: raise Exception((n,op))
    return gates,Q
def inv(M):
    n=M.shape[0]; A=np.concatenate([M%2,np.eye(n,dtype=np.uint8)],1)
    r=0
    for c in range(n):
        p=np.nonzero(A[r:,c])[0]
        if len(p)==0: raise Exception('singular')
        p=p[0]+r; A[[r,p]]=A[[p,r]]
        nz=np.nonzero(A[:,c])[0]; nz=nz[nz!=r]; A[nz]^=A[r]; r+=1
    return A[:,n:]
