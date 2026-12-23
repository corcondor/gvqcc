from quick import *
import core as wider, opt, best, json, itertools
from factor import factor
D=json.load(open(sys.argv[1]));rows=D['rows'];BANK=D['bank']
first=D["first_gates"]
U=D['U81_199'][:]+[D['p1_199'],D['p2_199'],D['p3_199']]
cols=[D[k][g]for g in first for k in ('hu_199','hv_199')]+D['partial_controls']
B=bs(U);T=U+[v for v in cols if add(B,v)[0]]
steps=D['stage3'][:]
T.append(steps[D['aux_start']][0]&steps[D['aux_start']][1])
for a,b in steps:
 assert not red(bs(U),a)[0] and not red(bs(U),b)[0] and red(bs(U),a&b)[0] and not red(bs(T),a&b)[0]
 U.append(a&b)
k=int(sys.argv[2])
while len(U)<len(T):
 print('start',len(U),len(T),flush=True)
 seed=7360121+k*481292+len(U)*821
 res=None
 if len(U)<76:
    for r in range(1 if len(U)>72 else 6):
        V=U[:]
        if len(U)<74:
            a,b=63,64
            if r==0: a,b=64,65
            if r==1:a,b=68,65
            if r==2:a,b=65,64
            if r==3:a,b=65,68
            if r==4:a,b=68,64
            if r==5:a,b=64,68
            V=[U[a],U[b]]+[x for x in U if x not in (U[a],U[b])]
        res=wider.factor_grouped(V,T,U,seed+r*777,rows)
        if res:break
 if not res and len(U)<85:res=best.factor_grouped(U,T,U,seed,rows)
 if not res and len(U)<=73:raise ValueError('no factor')
 if not res:res=factor(U,T,U,seed,nr=len(rows),rows=rows)
 a,b=res
 U.append(a&b)
 print('win',len(U),flush=True)
 steps.append((a,b))
 open(sys.argv[1]+f'.{k}.{len(U)}','w').write(json.dumps(dict(D,stage3=steps)))
