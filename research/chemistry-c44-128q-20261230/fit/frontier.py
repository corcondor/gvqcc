"""Approach each diagnostic budget along the contraction-preserving manifold."""
from fit import *
import json
from pathlib import Path

def sample(left,right,cap):
    def step(t):
        x=project((1-t)*left+t*right)[0]
        info=evaluate(x)[4]
        cost=405*12367*info['le']
        return x,cost,info
    assert step(0)[1] < cap < step(1)[1]
    l,h=0.,1.
    for _ in range(36):
        m=(l+h)/2
        if step(m)[1] < cap-1:
            l=m
        else:
            h=m
    x,cost,info=step(l)
    print('diagnostic only',cost,info,flush=True)
    return x,dict(t=l,diagnostic_cost_only=cost,**info)

if __name__=='__main__':
    a,b=np.load('path3.npy'),np.load('path6.npy')
    a1,v1=sample(a,b,235000000)
    save44(a1,'near235')
    c=runpre(b,6.0e6,240,8.e-7,.03,8.)
    if evaluate(c)[0]*405*12367 < 236000000:
        c=runpre(c,1.4e7,240,6.e-7,.03,8.)
    a2,v2=sample(b,c,236000000)
    save44(a2,'near236')
    Path('frontier.json').write_text(json.dumps([v1,v2],indent=2)+'\n')
