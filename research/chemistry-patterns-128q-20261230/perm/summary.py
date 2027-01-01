"""Structural consistency checks across enumeration, local refits and bounds."""
from pathlib import Path
import json,sys
import numpy as np
def read(name):
    return json.loads(Path(name).read_text())

z=np.load('scan.npz')
p,t,b=z['p'],z['table'],z['base']
cert=np.load('cert.npy')
i,j=p.T
assert (i//127<j//127).all()
assert len(np.unique(i*1143+j))==len(i)==36*127**2
up=np.sqrt(b*b+t[i,j])
lb=cert[i,j]
assert (lb<up*up).all() and (lb>0).all()
assert not np.any(up<b)
r=read('refit.json')
for k,row in enumerate(r):
    assert [row['i'],row['j']]==p[k].tolist()
    assert abs(row['start']-up[k])<1.e-8
    assert np.sqrt(lb[k])<row['finish']<=row['start']
best=min(r,key=lambda v:v['finish'])
c=read('cycles.json')
assert len(c)==len({tuple(v['groups'])for v in c})==168
for q in c:
    a,h,k=q['groups']
    assert a<min(h,k) and h!=k
    assert q['groups']==[z//127 for z in q['best_rows']]
    assert q['improves']==0
    assert 0<=q['excluded_for_parent']<=q['excluded']<=127**3
    assert 0<q['bound_min']<q['projected_min']
u=read('refitcycles.json')
for p0,v in zip(sorted(c,key=lambda x:x['projected_min']),u):
    assert p0['best_rows']==v['rows']
    assert abs(p0['projected_min']-v['start'])<1.e-8
    assert abs(v['direct']-v['finish'])<1.e-8
    assert p0['bound_min']<v['finish']<=v['start']
w=min(u,key=lambda v:v['finish'])
q=min(c,key=lambda v:v['projected_min'])
a=dict(e2_baseline=float(b),threshold=.02000001,
       swaps=dict(count=len(i),best_projected=up[0],rows=p[0].tolist(),lower_min=np.sqrt(lb.min()),lower_max=np.sqrt(lb.max()),excluded=int((lb>.02000001**2).sum()),excluded_for_parent=int((lb>.02057574**2).sum()),refitted=len(r),best_refit=best),
       triangles=dict(count=len(c)*127**3,best_projected=q['projected_min'],rows=q['best_rows'],lower_min=min(v['bound_min']for v in c),lower_max=max(v['bound_max']for v in c),excluded=sum(v['excluded']for v in c),excluded_for_parent=sum(v['excluded_for_parent']for v in c),refitted=len(u),best_refit=w))
a.update(total=a['swaps']['count']+a['triangles']['count'],excluded=a['swaps']['excluded']+a['triangles']['excluded'])
if len(sys.argv)>1:
    ref=read(sys.argv[1])
    assert a['total']==ref['total']
    for k in ('swaps','triangles'):
        x,y=a[k],ref[k]
        assert x['rows']==y['rows']
        assert x['count']==y['count'] and x['refitted']==y['refitted']
        np.testing.assert_allclose(x['best_projected'],y['best_projected'],rtol=0,atol=1e-10)
        np.testing.assert_allclose(x['best_refit']['finish'],y['best_refit']['finish'],rtol=0,atol=1e-7)
        if x['excluded']!=y['excluded']:
            print('Recheck numerical threshold',k,x['excluded'],y['excluded'])
print(json.dumps(a,indent=2))
Path('summary.json').write_text(json.dumps(a,indent=2)+'\n')
for prefix in ('refit','refitcycles'):
    row=read('polish_'+prefix+'.json')
    assert row['niter'] <=650 and abs(row['finish']-row['direct']) <1.e-8
    assert row['direct']>b
for v in read('direct.json'):
    assert v['eigen_max']<0 and v['shifted_dual']<=v['projected']
aff=read('affine.json')
assert aff['tested']==aff['distinct']==441
assert aff['nontrivial']==441
assert len(read('tour.json'))==8

