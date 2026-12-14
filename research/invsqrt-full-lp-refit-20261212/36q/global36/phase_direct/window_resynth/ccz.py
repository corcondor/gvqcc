# 79 個の CCZ について：位相 T_k（3 線積）が、後の時点 t（条件ブロック外）の 2 次式になるか（単独で消せる）、
# または 2 個の和 T_k+T_l が 2 次式になるか（1 個にまとめられる）
import sys,pickle,itertools
sys.argv=[sys.argv[0],'3']
import late as L
from multiprocessing import Pool
rows=L.rows; snap=L.snap; ONES=L.ONES; depth=L.depth
CZ=[]
for n,l in enumerate(rows):
    s=l.split()
    if s[0]=='CCZ':
        a,b,c=[int(x[1:]) for x in s[1:4]]; q=snap[n]; CZ.append((n,q[a]&q[b]&q[c],l))
print('CCZ',len(CZ),flush=True)
def job(t):
    if depth[t]>0: return t,[],[]
    act=[k for k,(n,T,l) in enumerate(CZ) if n<t]
    if not act: return t,[],[]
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
    R={k:red(CZ[k][1]) for k in act}
    single=[k for k in act if R[k]==0]
    seen={}; pairs=[]
    for k in act:
        if R[k] in seen: pairs.append((seen[R[k]],k))
        else: seen[R[k]]=k
    return t,single,pairs
if __name__=='__main__':
    ts=list(range(min(n for n,_,_ in CZ)+1,len(rows),2))
    S={}; P={}
    with Pool(4) as p:
        for t,single,pairs in p.imap_unordered(job,ts,chunksize=8):
            for k in single: S.setdefault(k,[]).append(t)
            for pr in pairs: P.setdefault(pr,[]).append(t)
    for k in sorted(S): print('SINGLE',CZ[k][0],CZ[k][2],'n',len(S[k]),sorted(S[k])[:4])
    for pr in sorted(P): print('PAIR',[CZ[k][0] for k in pr],[CZ[k][2] for k in pr],'n',len(P[pr]),sorted(P[pr])[:4])
    pickle.dump((S,P),open('ccz_hits.pkl','wb')); print('single',len(S),'pairs',len(P))
