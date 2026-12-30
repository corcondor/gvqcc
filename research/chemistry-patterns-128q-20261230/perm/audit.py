"""Independent checks in the full symmetric-matrix coordinates."""
from refit import *
from cert import star, col
import json

def checkcase(z,A,Z,q,rows,origin,expect,expect_bound=None):
    Q=z['Q']
    R=z['R']
    F=z['F']
    order=ids.copy()
    order[rows]=np.roll(rows,-1)
    D=(Q@R).transpose(1,0,2).reshape(len(F),N)
    change=np.array(rows)//n
    assert len(set(change))==len(rows)
    Qp=Q.copy()
    for a in change:
        Qp[a]=np.linalg.qr(D[:,order[a*n:(a+1)*n]])[0]
    M=Q@A
    Y=(Qp@(tr(Qp)@M)).transpose(1,0,2).reshape(len(F),-1)
    direct=np.linalg.norm(F-Y@Y.T)
    assert abs(direct-expect)<1e-10
    # Select one valid dual t by a quadratic interpolation. Recompute without
    # transformed Frobenius or star-cross identities, in ambient dimension.
    def trial(t):
        T=origin+Z*t
        for i,h in zip(rows,np.roll(rows,1)):
            w=star(D[:,[i]],q[:,[i]],F-origin,Z*t,Q[int(h)//n])
            T+=q[:,[i]]@w.T+w@q[:,[i]].T
        val=2*np.sum(T*F)-np.sum(T*T)
        return T,val
    l,v,u=[trial(t)[1] for t in (0.,1.,.5)]
    r=2*(l+v-2*u)
    s=v-l-r
    t=np.clip(-s/(2*r),0.,1.)
    T,val=trial(t)
    assert val<direct**2
    if expect_bound is not None:assert abs(val-expect_bound)<1.e-10
    leak=max(np.linalg.eigvalsh(p.T@T@p)[-1]for p in Qp)
    # An incoming diagonal may vanish. Shift the witness before reporting it.
    T-=np.eye(len(T))*(max(0.,leak)+1.e-13)
    check=max(np.linalg.eigvalsh(p.T@T@p)[-1]for p in Qp)
    assert check<0
    bound=2*np.sum(T*F)-np.sum(T*T)
    return dict(rows=rows,projected=direct,dual_before_shift=np.sqrt(val),shifted_dual=np.sqrt(bound),eigen_max=check,t=t)

def verify():
    z=np.load("matrix.npz")
    A=np.load("refined44.npz")['A']
    F=z['F']
    data=np.load("cache.npz")
    W=data['W']
    q=W@data['U']
    X=W.T@np.load('dual.npz')['Z']@W
    V=W.T@z['Q']
    X=(X+X.T)*.5
    X-=np.eye(N)*(max(np.linalg.eigvalsh(p.T@X@p)[-1] for p in V)+1e-11)
    origin=F-W@data['B']@W.T
    Z=W@X@W.T
    scan=np.load("scan.npz")
    db=np.load("cert.npy")
    cases=[]
    for i,j in [scan['p'][0],np.unravel_index(np.argmax(db),db.shape)]:
        case=checkcase(z,A,Z,q,[int(i),int(j)],origin,np.sqrt(scan['base']**2 + scan['table'][i,j]),db[i,j])
        print(case,flush=True);cases.append(case)
    groups=json.loads(Path('cycles.json').read_text())
    for t in sorted(groups,key=lambda w:w['projected_min'])[:1]:
        case=checkcase(z,A,Z,q,t['best_rows'],origin,t['projected_min'])
        print(case,flush=True);cases.append(case)
    Path('direct.json').write_text(json.dumps(cases,indent=2)+'\n')

if __name__=='__main__':verify()
