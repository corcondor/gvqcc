"""Interior samples on all projected line segments between 17 sets of coefficients."""
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from search import aligned, loaded, evaluate2, ho, assign, V, order0, norm, D, unpack


def check(x):
    # Reassign at each point, irrespective of the endpoints' assignments.
    H=ho(x)
    e, _, p=assign(H)
    r1=norm(V.T*e[p]@V-H)
    r2=2*np.sqrt(evaluate2(x[:,:127])[0])
    lam=abs(e).sum()+.25*np.sum((abs(x[:,:127]).sum(1)+abs(x.sum(1)))**2)
    gap=3.914898005
    le=np.sqrt(gap*(2*lam-gap))
    return [float(r1),float(r2),float(405*12367*le),int(np.sum(p!=order0))]


if __name__=='__main__':
    keys=['m0_2','m1_2','rm0_2','rm1_2','bestrm0_2','bestrm1_2',
          'e1_2','g0_2','follow0_0','follow0_1','follow0_2','bp0']
    points=[loaded(k) for k in keys]
    keys+=['tight235','near236']
    points.extend((unpack(k+'.npz'),np.zeros(len(D))) for k in keys[-2:])
    keys+=['floor0','path3','path4']
    points.extend((np.load(k+'.npy'),np.zeros(len(D))) for k in keys[-3:])
    edges=[]
    for i,j in combinations(range(len(keys)),2):
        values=[]
        for k in range(1,8):
            x,v=aligned(points[i],points[j],k/8)
            values.append(check(x))
        edges.append({'i':i,'j':j,'data':values})
    summary=[]
    for cap in [234800000,234900000,235000000,235250000,235500000,235750000,236000000]:
        valid=[[e2,e1,cost,d['i'],d['j'],k,n] for d in edges for k,(e1,e2,cost,n) in enumerate(d['data'],1) if e1<=.02 and cost<cap]
        winner=min(valid) if valid else None
        summary.append(dict(cap=cap,feasible_except_e2=len(valid),best=winner))
        print(summary[-1],flush=True)
    report=dict(keys=keys,points=len(edges)*7,summary=summary,
                changed=sum(n>0 for e in edges for _,_,_,n in e['data']),
                e1_pass=sum(a<=.02 for e in edges for a,_,_,_ in e['data']),
                e2_pass=sum(b<=.02 for e in edges for _,b,_,_ in e['data']))
    Path('patterns.json').write_text(json.dumps(report,indent=2)+'\n')
    Path('samples.json').write_text(json.dumps(edges,separators=(',',':'))+'\n')
