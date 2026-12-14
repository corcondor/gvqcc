# 時点をまたぐ 2 次式（区間 [t, t+W) の条件ブロック外の全時点の 2 次式の和）を法とした CCZ 位相の一次従属
import sys,pickle,itertools
WARG=int(sys.argv[1]) if len(sys.argv)>1 else 60
import ccz as C
from multiprocessing import Pool
L=C.L; CZ=C.CZ; snap=L.snap; ONES=L.ONES; depth=L.depth; rows=L.rows
W=WARG; CAP=3300
def job(t0):
    act=[k for k,(n,T,l) in enumerate(CZ) if n<t0]
    if not act: return t0,None,0
    piv={}
    def add(v,tag=0):
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p][0]; tag^=piv[p][1]
            else: piv[p]=(v,tag); return None
        return tag
    add(ONES); prev=None
    for t in range(t0,min(len(rows),t0+W)):
        if depth[t]>0: continue
        q=snap[t]; live=[i for i in range(36) if q[i] and q[i]!=ONES]
        ch=live if prev is None else [i for i in live if q[i]!=prev[i]]
        for i in ch:
            add(q[i])
            for j in live:
                if j!=i: add(q[i]&q[j])
        prev=q
        if len(piv)>CAP: break
    r=len(piv)
    deps=[]
    for k in act:
        d=add(CZ[k][1],1<<k)
        if d is not None: deps.append(d)
    return t0,deps,r
if __name__=='__main__':
    ts=list(range(min(n for n,_,_ in CZ)+1,len(rows),max(1,W//3)))
    D={}; mr=0
    with Pool(4) as p:
        for t,deps,r in p.imap_unordered(job,ts,chunksize=4):
            mr=max(mr,r)
            for d in deps or []:
                ks=tuple(k for k in range(len(CZ)) if d>>k&1); D.setdefault(ks,[]).append(t)
    for ks in sorted(D,key=len)[:40]: print('DEP',[CZ[k][0] for k in ks],'n',len(D[ks]),sorted(D[ks])[:3])
    print('W',W,'deps',len(D),'max rank',mr,flush=True)
    pickle.dump(D,open(f'cczwin_{W}.pkl','wb'))
