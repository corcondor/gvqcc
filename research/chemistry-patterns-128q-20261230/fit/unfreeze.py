"""Allow a single protected eigenvector or none at the 235M boundary."""
from search import *


def release():
    base=loaded('bp0')
    results=[]
    best=check(*base)['e2']
    pick=base
    for ids in ([60],[61],[]):
        # Each branch also competes directly, even if it never crosses the cap.
        Q=frame(ids) if ids else np.eye(len(D))
        x,d=base
        pts=[base]
        for j,(c,w,h,eps) in enumerate([(4.47e5,320.,0.5,6e-7),(4.18e5,160.,0.8,2e-7),(4.67e5,620.,0.7,1.5e-7)]):
            y,v=mo(x,Q.T@d,guarded(Q,w,2.e-5),c,210,eps,.003,7,h,mu=31.,goal=.019976)
            x,d=repair(y,Q@v,ids=ids,goal=.0199983,safety=2.e-6)
            pts.append((x,d))
            point=check(x,d)
            results.append(dict(fixed=ids,stage=j,**point))
            print('test',ids,j,point,flush=True)
            if point['e1']<.02 and point['gap']>3.914898 and point['estimate']<235000000 and point['e2']<best:
                best=point['e2']
                pick=x,d
                save44(x,'free235')
        for i,a in enumerate(pts):
            for j,b in enumerate(pts):
                if i==j:continue
                trial=boundary(a,b,235000000)
                if trial is None:continue
                x,d,point=trial
                results.append(dict(fixed=ids,start=i,end=j,**point))
                if point['e1']<.02 and point['gap']>3.914898 and point['estimate']<235000000 and point['e2']<best:
                    best=point['e2']
                    pick=x,d
                    save44(x,'free235')
        Path('unfreeze.json').write_text(json.dumps(results,indent=2)+'\n')
    save44(pick[0],'free235')
    item=inspect_paths(['free235.npz'])
    print(item,flush=True)
    Path('free235.json').write_text(json.dumps(item,indent=2)+'\n')

if __name__=='__main__':
    release()
