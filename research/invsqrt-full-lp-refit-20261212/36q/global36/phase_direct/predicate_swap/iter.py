# 行集合を育てながら「抜いた2本の代わりのAND 1本」を探す（列1本だけ足せる切除平面法）
import numpy as np, sys, time
exec(open('prodscreen.py').read().split("t0=time.time()")[0].replace("js=tuple(int(x) for x in sys.argv[1].split(',')); TOP=int(sys.argv[2]) if len(sys.argv)>2 else 300","js=tuple(int(x) for x in sys.argv[1].split(',')); TOP=int(sys.argv[2])"))
R=np.load(sys.argv[3]) if len(sys.argv)>3 else None
if R is None:
    m0=tol-np.abs(err); R=np.argpartition(m0,3000)[:3000]
iu=np.triu_indices(NF,1)
for rnd in range(6):
    r=lp(R); n=len(R); mu=r.ineqlin.marginals; y=mu[:n]-mu[n:]
    act=np.flatnonzero(np.abs(y)>1e-12)
    Fa=F[R[act]].astype(np.float64); ya=y[act]
    M=np.abs(Fa.T@(Fa*ya[:,None])); sc=M[iu]
    order=np.argsort(-sc); cands=[]; seen=set()
    for o in order:
        a,b=iu[0][o],iu[1][o]
        key=(F[R,a]&F[R,b]).tobytes()
        if key in seen: continue
        seen.add(key); cands.append((a,b))
        if len(cands)>=TOP: break
    t=time.time(); res=[]
    for a,b in cands:
        col=(F[:,a]&F[:,b]).astype(np.float32); rr=lp(R,col)
        res.append((rr.x[-1],a,b))
    res.sort(key=lambda x:-x[0])
    print('round',rnd,'rows',len(R),'no-col',round(r.x[-1]),'sample best',[(round(m),a,b) for m,a,b in res[:4]],round(time.time()-t),'s',flush=True)
    m,a,b=res[0]
    col=(F[:,a]&F[:,b]).astype(np.float32)
    rr=lp(R,col); k=len(keep)+1; d=rr.x[:k]
    fm=full_margin(d,col); bad=np.flatnonzero(fm<rr.x[-1]-1)
    print('   full check AND(%d,%d): min %.0f bad %d'%(a,b,fm.min(),len(bad)),flush=True)
    if len(bad)==0:
        print('FEASIBLE on full domain',a,b,fm.min()); break
    R=np.unique(np.r_[R,bad[np.argsort(fm[bad])[:3000]]])
np.save('rows_iter.npy',R)
