# 1列（3積）ごとの入口・出口で、新しく必要な方向の数を数える
import sys; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
import itertools
xs=sim.sample(8192); NS=len(xs); ONES=(1<<NS)-1
pts=[int(a) for a in sys.argv[1:]]
S,E=simulate(xs,None,lo=min(pts),hi=max(pts),keep=True)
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
for i,j in zip(pts,pts[1:]):
    a,b=S[i],S[j]
    r=exc(lin(a),b); u=exc(quad(a),b)
    nccx=sum(OPS[n][0]=='CCX' for n in range(i,j))
    print(i,j,'ccx',nccx,'d',r,'u',u,'lb',max(r,u+(u>0)), 'dim',len(lin(a)),len(lin(b)))
