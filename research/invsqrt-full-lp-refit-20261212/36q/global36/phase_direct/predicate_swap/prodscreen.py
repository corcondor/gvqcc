# 回転を2本抜き、中間値2本のAND（述語）への回転1本で置き換えられるか。LPの双対で全積を順位付けし、上位をLPで厳密に試す
import sys, numpy as np, time
from scipy.optimize import linprog
D=np.load('/home/claude/b1/ext_b1.npz'); A=D['A']; err0=D['err'].astype(float); tol=D['tol'].astype(float); ang=D['ang'].astype(float)
F=np.concatenate([D['F'],A],1)   # 候補の元: 中間値523本 + 回転の線形形式33本
NF=F.shape[1]
js=tuple(int(x) for x in sys.argv[1].split(',')); TOP=int(sys.argv[2]) if len(sys.argv)>2 else 300
keep=[c for c in range(33) if c not in js]
err=err0-sum(ang[j]*A[:,j].astype(float) for j in js)
Bk=A[:,keep].astype(np.float32)
S=1e7
def lp(rows,col=None):
    Ar=Bk[rows].astype(float)
    if col is not None: Ar=np.c_[Ar,col[rows]]
    k=Ar.shape[1]; e=err[rows]; t=tol[rows]
    Aub=np.r_[np.c_[Ar,np.ones(len(rows))],np.c_[-Ar,np.ones(len(rows))]]
    r=linprog(np.r_[np.zeros(k),-1.0],A_ub=Aub/S,b_ub=np.r_[t-e,t+e]/S,bounds=[(-2**52,2**52)]*k+[(None,None)],method='highs')
    return r
def full_margin(d,col=None):
    out=np.empty(len(err))
    for s in range(0,len(err),200000):
        v=err[s:s+200000]+Bk[s:s+200000].astype(float)@d[:len(keep)]
        if col is not None: v=v+col[s:s+200000]*d[len(keep)]
        out[s:s+200000]=tol[s:s+200000]-np.abs(v)
    return out
def solve(col=None,it=40):
    m0=tol-np.abs(err); rows=np.argpartition(m0,3000)[:3000]
    for i in range(it):
        r=lp(rows,col); k=len(keep)+(col is not None)
        d=r.x[:k]; m=r.x[k]
        fm=full_margin(d,col); bad=np.flatnonzero(fm<m-1)
        if len(bad)==0: return fm.min(),rows,r
        rows=np.unique(np.r_[rows,bad[np.argsort(fm[bad])[:3000]]])
    return ('nc',m,fm.min()),rows,r
t0=time.time()
base,rows,r=solve()
print('drop',js,'no new rotation: margin',base,'rows',len(rows),round(time.time()-t0),'s',flush=True)
# 双対: 上側制約 a·d + m <= t-e と 下側 -a·d + m <= t+e
mu=r.ineqlin.marginals; n=len(rows); y=(mu[:n]-mu[n:])  # 新しい列の被約費用 ∝ y·c
act=np.flatnonzero(np.abs(y)>1e-12); print('active dual rows',len(act),flush=True)
Fa=F[rows[act]].astype(np.float64); ya=y[act]
lin=np.abs(Fa.T@ya)
M=np.abs(Fa.T@(Fa*ya[:,None]))   # M[a,b] = |Σ y F_a F_b|
iu=np.triu_indices(NF,1); sc=M[iu]
order=np.argsort(-sc)[:TOP*5]
# 自明に線形なもの(片方が常に1/0、同じ列)は除く
cands=[]
seen=set()
for o in order:
    a,b=iu[0][o],iu[1][o]
    key=(F[rows[act],a]&F[rows[act],b]).tobytes()
    if key in seen: continue
    seen.add(key); cands.append((a,b,sc[o]))
    if len(cands)>=TOP: break
print('screened',len(cands),'top score',cands[0][2] if cands else None,'best linear score',lin.max(),flush=True)
# 標本LPで厳密に試す（現在の行集合）
res=[]
for a,b,s in cands:
    col=(F[:,a]&F[:,b]).astype(np.float32)
    rr=lp(rows,col); m=rr.x[-1] if rr.x is not None else None
    res.append((m,a,b))
res.sort(key=lambda x:-x[0])
print('sample-LP top:',[(round(m),a,b) for m,a,b in res[:10]],flush=True)
for m,a,b in res[:5]:
    col=(F[:,a]&F[:,b]).astype(np.float32)
    fm,_,_=solve(col)
    print('full LP with AND(%d,%d):'%(a,b),fm,flush=True)
