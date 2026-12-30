"""Match the signs of the floor solution to the other 16 vertices."""
from patterns import check
from search import D, aligned, np, loaded, unpack
from pathlib import Path
import json

record=json.loads(Path('patterns.json').read_text())
a=np.load('floor0.npy')
z=np.zeros(len(D))
sv=np.where(a[:,127]*np.load('path3.npy')[:,127] < 0,-1.,1.)
f=a*sv[:,None]
np.testing.assert_allclose(a@a.swapaxes(1,2),f@f.swapaxes(1,2),rtol=0.,atol=1e-12)
samples=[]
for i,key in enumerate(record['keys']):
    if key=='floor0':
        continue
    if key in ('tight235','near236'):
        b=unpack(key+'.npz'),z
    elif key in ('path3','path4'):
        b=np.load(key+'.npy'),z
    else:
        b=loaded(key)
    assert np.all(b[0][:,127]*f[:,127]>0)
    for k in range(1,8):
        x,d=aligned((f,z),b,k/8)
        samples.append([i,k,*check(x)])
out=dict(flips=int(np.sum(sv<0)),samples=samples)
Path('signs.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
