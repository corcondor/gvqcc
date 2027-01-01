"""Evaluate every oriented three-group rotation, at fixed and relaxed coefficients."""
import ctypes as ct
import itertools
from cert import *
import time
lib=ct.CDLL('./cycles.so')
ptr=np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS")
lib.count.argtypes=[ptr,ct.c_double,ptr]
lib.count.restype=None

def geometry(Q,A,D,H,q,x,l,base):
    W={}
    hx=H@x
    hq=H@q
    for a,b in itertools.permutations(range(g),2):
        d=D[:,n*b:n*(b+1)]
        r=d-Q[a]@(Q[a].T@d)
        s=q[a].T@d
        inv=1./(col(r,r)+s*s)
        e=col(r,r)*inv
        h=-s*inv
        hr=H@r
        fhx=e*col(hq[a],x[a])[:,None]+h*(x[a].T@hr)
        fhf=e**2*col(hq[a],q[a])[:,None]+2*e*h*(q[a].T@hr)+h**2*col(hr,r)
        change=2*e*col(x[a],x[a])[:,None]-(e*l[a][:,None])**2+4*fhx-2*l[a][:,None]*fhf
        W[a,b]=(r,e,h,change)
    return W
def bound_cache():
    z=np.load("matrix.npz")
    F=z['F']
    z0=np.load("cache.npz")
    W=z0['W'];q=z0['U'];D=z0['R'];B=z0['B']
    P=W.T@z['Q']
    Z=W.T@np.load('dual.npz')['Z']@W
    Z=(Z+Z.T)*.5
    Z-=np.eye(N)*(max(np.linalg.eigvalsh(p.T@Z@p)[-1] for p in P)+1e-11)
    base=np.sum((F-W@B@W.T)**2)
    fz=np.sum(B*Z)
    zz=np.sum(Z*Z)
    Q=q.T.reshape(g,n,N).transpose(0,2,1).copy()
    result={}
    max_defect=0.
    for a in range(g):
        d=D[:,a*n:(a+1)*n]
        for b in range(g):
            if a==b:continue
            values=[]
            for t in [0.,1.]:
                v=star(d,Q[a],B,t*Z,P[b])
                defect=P[b].T@(t*Z@d+v*col(d,Q[a]))
                diag=t*col(d,Z@d)+2*col(d,v)*col(d,Q[a])
                max_defect=max(max_defect,abs(defect).max(),abs(diag).max())
                values.append(v)
            vs=[values[0],.5*(values[0]+values[1]),values[1]]
            result[a,b]=[]
            for t,v in zip((0.,.5,1.),vs):
                r=4*col(v,(B-t*Z)@Q[a])-2*(col(v,v)+col(v,Q[a])**2)
                result[a,b].append((v,r+(base+2*t*fz-t*t*zz)/3))
    print('max defect',max_defect,flush=True)
    assert max_defect<1.e-11
    return Q,result

def run():
    start=time.perf_counter()
    q0,cost=bound_cache()
    data=setup()
    Q,A,D,H,q,x,l,base=data
    W=geometry(*data)
    out=[]
    print('begin',time.perf_counter()-start,flush=True)
    for a,b,c in itertools.permutations(range(g),3):
        if min(a,b,c)!=a:continue
        w=np.zeros((3,20,n,n))
        for t,(i,j,k) in enumerate([(a,b,c),(b,c,a),(c,a,b)]):
            r,e,h,d=W[i,j]
            s=W[j,k][0]
            y=w[t]
            y[0],y[1],y[2],y[3]=e,h,d,l[i][:,None]
            y[4],y[5]=q[i].T@x[j],col(r,x[j])
            y[6],y[7]=x[i].T@q[j],x[i].T@s
            y[8],y[9]=q[i].T@q[j],q[i].T@s
            y[10],y[11]=col(r,q[j]),r.T@s
            y[12]=x[i].T@x[j]
            uu=q0[i].T@q0[j]
            for t0,((v,credit),(u,_)) in enumerate(zip(cost[i,k],cost[j,i])):
                y[13+t0]=credit[:,None]-4*(uu*(v.T@u)+(v.T@q0[j])*(q0[i].T@u))
        counts=np.zeros(10)
        lib.count(w,base**2,counts)
        assert counts[8]>0.
        rows=[n*d+int(e)for d,e in zip((a,b,c),counts[1:4])]
        out.append(dict(groups=[a,b,c],best_rows=rows,projected_min=np.sqrt(counts[0]),excluded=int(counts[4]),
                        improves=int(counts[5]),bound_min=np.sqrt(max(0.,counts[6])),bound_max=np.sqrt(counts[7]),
                        excluded_for_parent=int(counts[9])))
        if len(out)%8==0:
            print(len(out),time.perf_counter()-start,min(d['projected_min']for d in out),sum(d['excluded']for d in out),flush=True)
            Path('cycles.json').write_text(json.dumps(out,indent=2)+'\n')
    assert len(out)==168

if __name__=='__main__':run()
