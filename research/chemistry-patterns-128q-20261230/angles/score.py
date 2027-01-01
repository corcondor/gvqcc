"""Refit the one-body table and Z after a low-change two-body search."""
from transfer import *
from compact import optimize as compact
from scipy.optimize import minimize

def load():
    a=np.load('parent.npz')
    p=Path('prior.npz')
    s=verify.load_inputs(p)
    b=np.load(p)
    e=b['tree_edges']
    np.testing.assert_array_equal(e,a['tree_edges'])
    o=b['angle_words']
    h=s.ref['oei']-.5*np.einsum('prrq->pq',s.ref['tei'])
    C=h-.5*s.ref['electrons']*s.S+s.beta_1*np.eye(76)
    off=s.energy_upper-s.ref['ecore']+s.ref['electrons']*s.beta_1
    T0=matrix(o[76:],e,s.w)[1].reshape(-1,2926)
    return s,b,e,o,C,off,T0,a['angle_words']

def fit(ctx,path,orig=None):
    s,b,e,o,C,off,T0,tgt=ctx
    z=np.load(path)
    words,w=z['word'],z['W']
    Y=matrix(words,e,w)[1].reshape(-1,2926)
    z0=s.W
    if orig is not None:
        ref=verify.load_inputs(orig)
        z0=ref.W
        T0=matrix(np.load(orig)['angle_words'][76:],e,ref.w)[1].reshape(-1,2926)
    Z=np.linalg.solve(Y@Y.T,Y@(T0.T@z0.ravel())).reshape(9,44)
    Z*=np.linalg.norm(z0)/np.linalg.norm(Z)
    return words,w,Z

def evaluate(ctx,path,words,w,Z,src=None):
    s,b,e,o,C,off,T0,tgt=ctx
    X=matrix(words,e,w)[1].reshape(-1,2926)
    H=C-symmetric(Z.ravel()@X)
    (cnt,err,top),curve=compact(o[:76] if src is None else src,tgt[:76],e,H)
    B=dict(b)
    trial=np.vstack((top,words))
    B.update(angle_words=trial,W=w,H2_I=w.sum(1)+Z,U=decode(words,e).reshape(9,127,76))
    np.savez_compressed(path,**B)
    params=verify.load_factorization(path)
    params.update(verify.load_fixed_shifts())
    w,h,S,beta=verify.native_inputs(params)
    met=m.evaluate_dfthc_angle_words(trial,w,h,S,beta,s.ref,brot=7,tree_edges=e,energy_upper=s.energy_upper)
    assert abs(met['error_1']-err)<1.e-10
    n=int(np.count_nonzero(tgt[76:]!=words))
    row=dict(output=str(path),one=cnt,two=n,total=cnt+n,metrics=met,physical=verify.passes_accuracy(met),sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest())
    print(row,flush=True)
    return row

if __name__=='__main__':
    ctx=load()
    out=[]
    for path in sys.argv[2:]:
        words,w,Z=fit(ctx,path)
        row=evaluate(ctx,Path('fit_'+path),words,w,Z)
        out.append(row)
        Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n')
