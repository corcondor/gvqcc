# 方向を増やさない有料ゲート：ゲート j の出力（標的線の新しい値）が、
# 始点 a の線形スパン＋区間 [a, j) で線に現れた全ての値（消えた値を含む）のスパンに入るか
import sys,pickle,itertools; sys.path.insert(0,'/home/claude/b1/q24')
from sim2 import load,run,sample,H
from multiprocessing import Pool
rows=load('/home/claude/b1/data/parent.kmb')
xs=sample(4000); NS=len(xs); ONES=(1<<NS)-1
P=[n for n in range(H,len(rows)) if rows[n].split()[0] in('CCX','CSWAP')]
snap={}
def rec(n,q,bits): snap[n]=tuple(q)
run(rows,xs,record=rec,seed=1)
LOOK=int(sys.argv[1]) if len(sys.argv)>1 else 400
def add(B,v):
    while v:
        p=v.bit_length()-1
        if p in B: v^=B[p]
        else: B[p]=v; return 1
    return 0
def red(B,v):
    while v:
        p=v.bit_length()-1
        if p in B: v^=B[p]
        else: return v
    return 0
def job(j):
    l=rows[j].split(); idx=[int(t[1:]) for t in l[1:] if t.startswith('q')]
    after=snap[j+1]
    tw=idx[2] if l[0]=='CCX' else idx[1]
    new=after[tw]
    best=None
    # 始点を j から過去へ広げる
    for s in range(max(H,j-LOOK),j):
        pass
    # 逆向きに：区間 [s, j) の全値を累積して判定
    B={}; add(B,ONES)
    for s in range(j,max(H,j-LOOK)-1,-1):
        for v in snap[s]: add(B,v)
        if red(B,new)==0: return j,j-s
    return j,None
if __name__=='__main__':
    with Pool(4) as p: res=dict(p.map(job,P,chunksize=8))
    hits={j:d for j,d in res.items() if d is not None}
    print('gates',len(P),'redundant within',LOOK,':',len(hits))
    import collections
    print(sorted(collections.Counter((d//20)*20 for d in hits.values()).items())[:30])
    pickle.dump(res,open('redund.pkl','wb'))
    for j in sorted(hits)[:60]: print(j,hits[j],rows[j])
