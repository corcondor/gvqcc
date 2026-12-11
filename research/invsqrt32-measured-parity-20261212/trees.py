"""Compare parity groups, contiguous intervals and a raw-wire decision tree.
The exact labels for this test enforce the saved circuit's minimum margin.
"""
from grow import *
from upstream.emit import parent_lines
sys.path.insert(0,'upstream')
from capture import replay,unpack
def tree(p,n,w,policy):
    # children are label indices. Pure subtrees end immediately.
    if not len(p):return 0,0,0
    if not len(n):return 0,1,0
    choices=[]
    for j in range(36):
        a=(w[p]>>j)&1
        b=(w[n]>>j)&1
        f=int(a.sum()); g=int(b.sum())
        if f+g in (0,len(p)+len(n)):continue
        # Gini impurity mass, with class reweighting optional.
        wt={'equal':1,'balanced':len(n)/len(p),'mild':(len(n)/len(p))**.5}[policy]
        impurity=lambda u,v: u*v/(wt*u+v)
        score=impurity(f,g)+impurity(len(p)-f,len(n)-g)
        choices.append((score,j))
    if not choices:raise ValueError('indistinguishable')
    j=min(choices)[1]
    pa=(w[p]>>j)&1
    na=(w[n]>>j)&1
    u,v=[tree(p[pa==i],n[na==i],w,policy) for i in (0,1)]
    return 1+u[0]+v[0],u[1]+v[1],1+max(u[2],v[2])
if __name__=='__main__':
    # Reconstruct label sets directly from KMB, rerunning exact evaluation.
    from evaluate import phase,add,math,km,N
    s,q=phase(str(km.Circuit.from_file('invsqrt.kmb')).splitlines())
    roots=[math.isqrt((1<<130)//x) for x in range(1,N+1)]
    goal=np.fromiter((((z+1)//2)%(1<<64) for z in roots),np.uint64,count=N)
    tol=np.fromiter((z>>25 for z in roots),np.int64,count=N)
    del roots
    _,angle,mask,_=next(e for e in q if e[3]==18 and 11663<=e[0]<13440)
    w=words32()
    prev=int.from_bytes(np.packbits(A[:,27],bitorder='little'),'little')
    gap=lambda:tol-np.abs((s[0]+(s[1]>>63)-goal).view(np.int64))
    m=gap().min()
    add(s,-angle,mask);add(s,angle,prev)
    p=np.flatnonzero(gap()<m)
    add(s,-angle,prev);add(s,angle,((1<<N)-1)^prev)
    n=np.flatnonzero(gap()<m)
    assert (len(p),len(n))==(74,437403)
    out={}
    for policy in ('equal','mild','balanced'):
        nodes,positive,depth=tree(p,n,w,policy)
        out[policy]=dict(split_nodes=nodes,positive_leaves=positive,max_depth=depth)
    out['single_affine_conjunction_blocked_by']=int(sum(np.logical_and.reduce([(np.bitwise_count((w[n]^w[p[0]])&v)&1)==0 for v in space(w[p])])))
    # Three independent parity blocks. Record the best coverage in the trial budget.
    points=w[p] & np.uint64((1<<36)-1-(1<<20))
    banned=w[n] & np.uint64((1<<36)-1-(1<<20))
    import ctypes as ct
    so=ct.CDLL('./libgrow.so')
    res=np.zeros((1,len(p)),np.int32)
    count=so.grow(ct.c_void_p(points.ctypes.data),len(p),ct.c_void_p(banned.ctypes.data),len(n),3,7,300,ct.c_void_p(res.ctypes.data),1)
    out['greedy_3_groups']=dict(seed=7,trials=300,total=len(p),covered=-count if count<0 else len(p))
    Path('runs/trees.json').write_text(json.dumps(out,indent=2))
    print(out)
