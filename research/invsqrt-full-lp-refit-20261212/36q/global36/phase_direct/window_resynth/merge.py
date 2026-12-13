# 補正の統合：2 ビットの h1+h2 が両方の HMR 後のある時点 t で 2 次式なら、CCZ を 1 個にまとめられる
import sys,pickle,itertools
sys.argv=[sys.argv[0],'3']
import late as L
from multiprocessing import Pool
fix=L.fix; hmr=L.hmr; HV=L.HV; snap=L.snap; ONES=L.ONES; depth=L.depth; inv=L.inv; rows=L.rows
def job(t):
    if depth[t]>0: return t,[]
    act=[b for b in fix if hmr[b]<t<inv.get(b,10**9)]
    if len(act)<2: return t,[]
    q=snap[t]; live=[i for i in range(36) if q[i] and q[i]!=ONES]
    piv={}
    def add(v):
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p]
            else: piv[p]=v; return
    def red(v):
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p]
            else: return v
        return 0
    add(ONES)
    for i in live: add(q[i])
    for i,j in itertools.combinations(live,2): add(q[i]&q[j])
    R={b:red(HV[b]) for b in act}
    out=[]
    for b1,b2 in itertools.combinations(act,2):
        if R[b1]==R[b2]: out.append((b1,b2))
    return t,out
if __name__=='__main__':
    ts=list(range(min(hmr.values())+1,len(rows),3))
    hits={}
    with Pool(4) as p:
        for t,out in p.imap_unordered(job,ts,chunksize=8):
            for pr in out: hits.setdefault(pr,[]).append(t)
    for pr in sorted(hits,key=lambda pr:-len(hits[pr])):
        tt=sorted(hits[pr]); print(pr,[round(fix[b],3) for b in pr],[hmr[b] for b in pr],'n',len(tt),tt[:3],tt[-1])
    pickle.dump(hits,open('merge_hits.pkl','wb'))
    print('pairs',len(hits),flush=True)
