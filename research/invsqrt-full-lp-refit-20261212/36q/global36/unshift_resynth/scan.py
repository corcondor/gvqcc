# 短い区間ごとに「積の数」と「新しく必要な方向の下限」を比べ、局所的に余りがある場所を探す
import sys, json; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
import itertools
LO,HI,L,STEP=map(int,sys.argv[1:5])
xs=sim.sample(4096); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=LO,hi=HI,keep=True)
W=json.load(open('/tmp/e36_w.json'))['w']
def lin(st):
    B={}; insert(B,ONES)
    for v in st:
        if v not in(0,ONES): insert(B,v)
    return B
def quad(st):
    B=lin(st); vals=[v for v in st if v not in(0,ONES)]
    for a,b in itertools.combinations(vals,2): insert(B,a&b)
    return B
def exc(B,st):
    B=dict(B); r=0
    for v in st:
        if v in(0,ONES): continue
        if reduce(B,v): insert(B,v); r+=1
    return r
out=[]
for i in range(LO,HI-L+1,STEP):
    j=i+L
    if i not in S or j not in S: continue
    paid=sum(W[n-23] for n in range(i,j) if OPS[n][0] in('CCX','CCZ','CSWAP'))
    if paid<1: continue
    r=exc(lin(S[i]),S[j]); u=exc(quad(S[i]),S[j]); lb=max(r,u+(u>0))
    out.append((i,j,round(paid,3),lb))
    if paid-lb>=1: print(i,j,round(paid,3),r,u,lb,flush=True)
json.dump(out,open('scan_%d_%d_%d.json'%(LO,HI,L),'w'))
print('done',len(out),'windows; slack sum (overlapping)',sum(max(0,p-l) for _,_,p,l in out))
