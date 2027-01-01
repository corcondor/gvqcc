"""Rebuild the chosen path with the S9 assignment and 45 columns per group."""
from iterate import *
import shutil

def run():
    assert __debug__ and len(cycles())==6 and not flat.any()
    free[:,:127]=abs(x0[:,:127])>3e-8
    x,gain,info,mu,c,ok=retract(x0*free)
    assert ok
    save(x,'first')
    x=load('first.npz')
    print('zeroed',gain,flush=True)
    for epoch in range(9):
        if epoch==0:
            eps,reg,it=1e-5,3.,50
        elif epoch<=4:
            eps,reg,it=8e-5,6.,20
        else:
            eps,reg,it=.0001,2.,45
        for y,i in control(x,eps=eps,reg=reg,iterations=it):
            if i!=it:continue
            if epoch==0:
                tau=[.05]
            elif epoch<=4:
                tau=[.0012/norm(y)*1.8]
            else:
                t=min(.95,.0045/norm(y))
                tau=[t,t*.7,t*.4]
            best=gain
            improved=False
            for t in tau:
                y1,g1,info1,mu1,c1,ok1=retract(transition(x,y*t),nt=(8 if epoch==0 else 6))
                if ok1 and g1>best:
                    selected=y1
                    best=g1
                    improved=True
            if not improved:raise ValueError('chosen schedule lost its advantage')
            gain=best
            x=selected
            print('epoch',epoch+1,'estimated improvement',gain,flush=True)
            if epoch in (0,4):
                save(x,'transition')
                x=load('transition.npz')
        if i!=it:raise ValueError('negative curvature before scheduled step')
    # Exclude any unexpected parent members from the rebuilt directory.
    out=Path('C45')
    out.mkdir()
    for k in range(15):
        name='angle_k_%d.kmb'%k
        shutil.copyfile(Path('parent')/name,out/name)
    save(x,out/'submission.npz')
    print('fixed-angle model',evaluate(x)[4])
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    run()
