from physics import *
parent=dict(np.load('parent/submission.npz',allow_pickle=False))
scale=12444*405
targ=np.r_[-6e-14,-3e-14,np.full(5,-1.5e-7)]
def evalall(x):
    f,t,c,J,info=evaluate(x)
    ss,sg=side(x)
    return f,t,np.r_[c[:2],ss[:5]],np.concatenate([J[:2],sg[:5]]),info
f0,_,_,_,_=evalall(x0)
def retract(x,nt=18,verbose=False,target=targ):
    for k in range(nt):
        f,t,c,J,info=evalall(x)
        M=proj(J)
        d=norm(M,axis=1)
        A=M/d[:,None]
        R=np.linalg.inv(A@A.T)
        z=(target-c)/d
        delta=A.T@(R@z)
        mu=R@(-A@proj(t)[0])/d
        if verbose:print('step',k,(f0-f)*scale,norm(delta),c)
        if norm(delta)<2e-14 or norm(delta)>.02:break
        x=exact(x+delta.reshape(x.shape))
    f,t,c,J,info=evalall(x)
    return x,(f0-f)*scale,info,mu,c,max(c)<0 and info['perm']==0 and info['gap']>3.914898
