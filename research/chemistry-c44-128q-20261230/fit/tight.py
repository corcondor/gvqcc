"""Keep the A9G3 one-body contraction, refine around the 235M cap."""
from frontier import sample
from fit import *
import json
a=np.load('path3.npy')
b=np.load('path4.npy')
points=[a,b]
for c,eps,r,n in [(4.35e5,5.e-7,.01,380),(4.25e5,1.e-7,.007,280)]:
    points.append(runpre(points[-1],c,n,eps,r,7.))
best=1.
record=[]
for i,x in enumerate(points):
    for j,y in enumerate(points):
        if evaluate(x)[0]*405*12367 < 235000000-1 < evaluate(y)[0]*405*12367:
            z,info=sample(x,y,235000000)
            record.append(dict(start=i,end=j,**info))
            if info['e2']<best:
                best=info['e2']
                save44(z,'tight235')
Path('tight.json').write_text(json.dumps(record,indent=2)+'\n')
