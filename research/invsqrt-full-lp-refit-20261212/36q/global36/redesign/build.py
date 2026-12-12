import sys, os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','early36')); import json
from cubic import *
xs=sim.sample(1024); NS=len(xs); ONES=(1<<NS)-1
S,E=simulate(xs,None,lo=23,hi=9480,keep=True)
W=json.load(open(os.environ.get('WJSON','e36_w.json')))['w']
for w,end in ((24,9476),(31,9851),(22,9976),(7,8715)):
    z=max(t for t in S if t<=end and S[t][w]==0)
    paid=0; cnt=0; allpaid=0
    for n in range(z,end+1):
        op,idx,cond,bit=OPS[n]
        if op in('CCX','CSWAP','CCZ') :
            allpaid+=W[n-23]
            if idx[-1]==w or (op=='CSWAP' and w in idx[1:]): paid+=W[n-23]; cnt+=1
    print('q%d last zero at %d, built by %d paid gates on it (%.1f paid); all paid in [%d,%d]: %.1f'%(w,z,cnt,paid,z,end,allpaid))
