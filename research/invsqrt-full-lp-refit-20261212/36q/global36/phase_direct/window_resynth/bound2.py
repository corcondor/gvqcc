# 窓の下界を強める：窓の中で HMR で消された値も「一度は作られた値」として新方向に数える
import sys,pickle,itertools,json; sys.path.insert(0,'/home/claude/b1/q24')
from sim2 import load,run,sample,H
from multiprocessing import Pool
D=pickle.load(open('snap.pkl','rb')); P=D['P']; M=len(P); rows=D['rows']
xs=sample(4000); NS=len(xs); ONES=(1<<NS)-1
HM=[n for n in range(H,len(rows)) if rows[n].split()[0]=='HMR']
er={}
def rec(n,q,bits):
    if rows[n].startswith('HMR'): er[n]=q[int(rows[n].split()[1][1:])]
run(rows,xs,record=rec,seed=1)
coin=sorted(n for n in range(H,len(rows)) if 'if' in rows[n].split() and rows[n].split()[0] in('CX','X','SWAP','CCX','CSWAP'))
import bisect
KMAX=int(sys.argv[1]) if len(sys.argv)>1 else 60
def mk():
    return {}
def add(B,v):
    while v:
        p=v.bit_length()-1
        if p in B: v^=B[p]
        else: B[p]=v; return 1
    return 0
def job(a):
    st=D['snaps'][P[a]]; nz=[v for v in st if v not in(0,ONES)]
    L={}; add(L,ONES)
    for v in nz: add(L,v)
    Q=dict(L)
    for x,y in itertools.combinations(nz,2): add(Q,x&y)
    EL=dict(L); EQ=dict(Q); rE=0; uE=0
    hi=bisect.bisect_left(HM,P[a]); out=[]
    for b in range(a,min(M,a+KMAX)):
        e=P[b+1] if b+1<M else len(rows)
        while hi<len(HM) and HM[hi]<e:
            rE+=add(EL,er[HM[hi]]); uE+=add(EQ,er[HM[hi]]); hi+=1
        if b-a+1<5: continue
        end=D['snaps'][P[b+1] if b+1<M else 'end']
        L2=dict(EL); Q2=dict(EQ)
        r=rE+sum(add(L2,v) for v in end); u=uE+sum(add(Q2,v) for v in end)
        nc=bisect.bisect_left(coin,e)-bisect.bisect_left(coin,P[a])
        lb=max(r,u+(u>0))-nc; k=b-a+1
        out.append((b,k,r,u,nc,lb))
    return a,out
if __name__=='__main__':
    res={}
    with Pool(4) as p:
        for a,out in p.imap_unordered(job,range(M),chunksize=4): res[a]=out
    pickle.dump(res,open(f'bound2_{KMAX}.pkl','wb'))
    tot=sum(len(v) for v in res.values()); tight=sum(1 for v in res.values() for x in v if x[5]>=x[1])
    print('windows',tot,'tight(lb>=k)',tight,'slack',tot-tight)
    sl={}
    for a,v in res.items():
        for b,k,r,u,nc,lb in v:
            if lb<k: sl.setdefault(k-lb,[]).append((a,b,k,r,u,nc))
    for g in sorted(sl): print('gap',g,len(sl[g]),sl[g][:5])
