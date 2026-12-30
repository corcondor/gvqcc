from physics import *
parent=dict(np.load('parent/submission.npz',allow_pickle=False))
import hashlib
digest=hashlib.sha256(Path('parent/submission.npz').read_bytes()).hexdigest()
family={'2808bd476854768acb275bebd7a241b08f28c839ffbef86b575316eece0a3a0c':'A9',
        '860c810add10d0863e758bf05c08dafce55d93798497acd3b9e9a1b4c30f6f53':'W15'}[digest]
scale=(12448 if family=='A9' else 12446)*405
near=abs(E0[61]-E0[60])<1e-6
eigset=[60,61] if near else [i for i in range(76)if abs(E0[i])<1e-7]
active=[]
if len(cycles()):
    G=side(x0)[1].reshape(len(cycles()),-1)
    inv=[]
    for j in sorted(range(len(G)), key=lambda i:cycles()[i][-1]):
        v=G[j].copy();v/=norm(v)
        for q in inv:v-=q*(v@q)
        if norm(v)>1e-9 and cycles()[j][-1]<.0001:active.append(j);inv.append(v/norm(v))
gap_target=-3e-11 if family=='A9' else evaluate(x0)[2][2]
cycle_limit=3e-7 if family=='A9' else 1e-7
targ=np.r_[-3e-14,-1.5e-14,gap_target,[-max(min(cycles()[k][-1],cycle_limit),1.e-8) for k in active],np.zeros(len(eigset))]
def evalall(x):
    f,t,c,J,info=evaluate(x)
    if active:
        ss,sg=side(x)
        c=np.r_[c,ss[active]]
        J=np.concatenate([J,sg[active]])
    if eigset:
        e,Q,_=assign(ho(x))
        c=np.r_[c,(e-E0)[eigset]]
        J=np.concatenate([J, np.stack([matgrad(np.outer(Q[:,i],Q[:,i]),x) for i in eigset])])
    return f,t,c,J,info
f0,_,_,_,_=evalall(x0)
def retract(x,nt=12,verbose=False,target=targ):
    for k in range(nt):
        f,t,c,J,info=evalall(x)
        M=proj(J)
        d=norm(M,axis=1)
        A=M/d[:,None]
        z=(target-c)/d
        q,r=np.linalg.qr(A.T)
        delta=q@np.linalg.solve(r.T,z)
        if verbose:print('step',k,(f0-f)*scale,norm(delta),c)
        if norm(delta)<1e-14 or norm(delta)>.02:break
        x=exact(x+delta.reshape(x.shape))
    f,t,c,J,info=evalall(x)
    return x,(f0-f)*scale,info,None,c,max(c[:3])<0 and info['perm']==0
