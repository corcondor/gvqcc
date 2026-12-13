# 有効な CCZ の位相 T_k の、時点 t の 2 次式を法とした一次従属（あれば CCZ を 1 個以上消せる）
import sys,pickle,itertools
import ccz as C
from multiprocessing import Pool
L=C.L; CZ=C.CZ; snap=L.snap; ONES=L.ONES; depth=L.depth; rows=L.rows
def job(t):
    if depth[t]>0: return t,None
    act=[k for k,(n,T,l) in enumerate(CZ) if n<t]
    if len(act)<2: return t,None
    q=snap[t]; live=[i for i in range(36) if q[i] and q[i]!=ONES]
    piv={}
    def add(v,tag=0):
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p][0]; tag^=piv[p][1]
            else: piv[p]=(v,tag); return None
        return tag
    add(ONES)
    for i in live: add(q[i])
    for i,j in itertools.combinations(live,2): add(q[i]&q[j])
    deps=[]
    for k in act:
        d=add(CZ[k][1],1<<k)
        if d is not None: deps.append(d)
    return t,deps
if __name__=='__main__':
    ts=list(range(min(n for n,_,_ in CZ)+1,len(rows),2))
    D={}
    with Pool(4) as p:
        for t,deps in p.imap_unordered(job,ts,chunksize=8):
            for d in deps or []:
                ks=tuple(k for k in range(len(CZ)) if d>>k&1); D.setdefault(ks,[]).append(t)
    for ks in sorted(D,key=len): print('DEP',[CZ[k][0] for k in ks],'n',len(D[ks]),sorted(D[ks])[:3])
    print('deps',len(D))
