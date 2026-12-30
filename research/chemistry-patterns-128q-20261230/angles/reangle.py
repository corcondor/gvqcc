"""Relax one-body angles for C44 A3, then move offsets to lower the gap."""
from score import *
from compact import rotations

def retag(w,edges):
    # Force bit 5 XOR bit 6 to zero throughout.
    w=w.astype(int)
    tags=np.zeros((len(w),76),dtype=int)
    v=np.zeros_like(w)
    for k in range(74,-1,-1):
        i,j=edges[k]
        x=((-1)**(tags[:,i]^tags[:,j])*w[:,k]+64*tags[:,i])%128
        sign=(x>>5 & 1)^(x>>6)
        v[:,k]=x^(sign<<6)
        tags[:,i]=sign
    assert np.max(abs(abs((decode(w,edges)*decode(v,edges)).sum(1))-1))<1.e-12
    return v

def fit_one(words,edges,H,rounds=16):
    e,O=np.linalg.eigh(H)
    words=words.copy()
    def info():
        X=decode(words,edges)
        p=assignment(-np.abs(X@O))[1]
        b=e[p]
        Y=(X.T*b)@X-H
        return X,b,Y,np.linalg.norm(Y)
    best=info()[-1],words.copy()
    for j in range(rounds):
        X,b,Y,val=info()
        f,t=rotations(X,words,edges)
        ds=np.array([1,-1,2,-2,4,-4])
        phi=ds[None,:,None,None]*np.pi/64
        cand=X[:,None,None,:]+(np.cos(phi)-1.)*f[:,None]+np.sin(phi)*t[:,None]
        count=0
        for i in range(76):
            x=X[i]
            y=cand[i].reshape(-1,76)
            d=2*b[i]*(np.sum((y@Y)*y,axis=1)-x@Y@x+b[i]*(1-(y@x)**2))
            k=np.argmin(d)
            if d[k]>=-1.e-14:continue
            a,c=divmod(k,75)
            words[i,c]=(words[i,c]+ds[a])%128
            Y+=b[i]*(np.outer(y[k],y[k])-np.outer(x,x))
            count+=1
        if not count:break
        err=info()[-1]
        if err<best[0]:best=err,words.copy()
    return best

def run(A,ctx,rounds):
    s,_,e,_,C,off,_,tgt=ctx
    data=dict(np.load(A))
    edge=data['tree_edges']
    np.testing.assert_array_equal(e,edge)
    words=data['angle_words']
    W=data['W']
    Z=data['H2_I']-W.sum(1)
    X=matrix(words[76:],e,W)[1].reshape(-1,2926)
    log=[]
    for j in range(rounds):
        H=C-symmetric(Z.ravel()@X)
        err,v=fit_one(words[:76],e,H)
        words[:76]=retag(v,e)
        print(j,'angles',err,flush=True)
        Z=lower(dict(W=W,word=words[76:],Z=Z),e,C,decode(words[:76],e),off)
        data['H2_I']=W.sum(1)+Z
        name=f'reangle{j}.npz'
        np.savez_compressed(name,**data)
        val=m.evaluate_dfthc_angle_words(words,W,data['H2_I']-W.sum(1),s.S,s.beta_1,s.ref,brot=7,tree_edges=e,energy_upper=s.energy_upper)
        cnt=int((words[:76]!=tgt[:76]).sum())
        n=int((words[76:]!=tgt[76:]).sum())
        log.append(dict(output=name,one=cnt,two=n,total=cnt+n,metrics=val,physical=verify.passes_accuracy(val),sha256=hashlib.sha256(Path(name).read_bytes()).hexdigest()))
        print(log[-1],flush=True)
        Path('reangle.json').write_text(json.dumps(log,indent=2)+'\n')
    return log

if __name__=='__main__':run(sys.argv[1],load(),int(sys.argv[2]))
