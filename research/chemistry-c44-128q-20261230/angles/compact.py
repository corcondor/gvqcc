"""Fit the 76 one-body rows at fixed two-body coefficients and table."""
from pathlib import Path
import json,sys
import numpy as np
from scipy.optimize import linear_sum_assignment
from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m
from sweep import digest, decode, rotations
from transfer import signed_near

def nearest(src,ref,edges):
    n=len(src)
    table=signed_near(np.repeat(src,n,axis=0),np.tile(ref,(n,1)),edges)
    # Free words downstream from exact zero amplitudes.
    active=np.zeros((n*n,76),bool)
    active[:,0]=True
    for k,(i,j) in enumerate(edges):
        table[~active[:,i],k]=np.tile(ref[:,k],n)[~active[:,i]]
        active[:,j]=active[:,i]&(table[:,k]%64!=0)
        active[:,i]&=table[:,k]%64!=32
    table=table.reshape(n,n,75)
    cost=np.count_nonzero(table!=ref[None,:,:],axis=-1)
    rows,cols=linear_sum_assignment(cost.T)
    return table[cols,rows]

def optimize(src,ref,edges,H):
    e,O=np.linalg.eigh(H)
    words=nearest(src,ref,edges)
    best=None
    frontier=[]
    def info():
        X=decode(words,edges)
        k=linear_sum_assignment(-np.abs(X@O))[1]
        b=e[k]
        E=(X.T*b)@X-H
        error=float(np.linalg.norm(E))
        count=int(np.count_nonzero(words!=ref))
        return X,b,E,error,count
    for weight in (0.,2.e-9,1.e-8,5.e-8,2.e-7,7.e-7,2.e-6,1.e-5):
        for rnd in range(20):
            X,b,E,error,count=info()
            if best is None or (error>=.019999 and best[1]>error) or (error<.019999 and
                    (best[1]>=.019999 or (count,error)<best[:2])):
                best=count,error,words.copy()
            if error<.019999 and (not frontier or count<frontier[-1][0]):
                frontier.append([count,error])
            if best[1]<.019999 and error>.0205:
                return best,frontier
            f,t=rotations(X,words,edges)
            # Exact change for one row under the current eigenvalue assignment.
            candidates=np.stack([ref,(words+1)%128,(words-1)%128],axis=1)
            a=(candidates-words[:,None,:])*np.pi/64.
            Y=X[:,None,None,:]+(np.cos(a)-1)[...,None]*f[:,None]+np.sin(a)[...,None]*t[:,None]
            moves=0
            for i in range(76):
                y=Y[i].reshape(-1,76)
                x=X[i]
                v=2*b[i]*(np.sum((y@E)*y,axis=1)-x@E@x+b[i]*(1-(y@x)**2))
                penalty=(candidates[i]!=ref[i]).astype(float)-(words[i]!=ref[i])
                v+=weight*penalty.ravel()
                g=np.argmin(v)
                if v[g]>=-1.e-15: continue
                j,k=divmod(g,75)
                words[i,k]=candidates[i,j,k]
                E+=b[i]*(np.outer(y[g],y[g])-np.outer(x,x))
                moves+=1
            if not moves: break
    return best,frontier

def compact(orig,filename,s):
    a=dict(np.load(filename))
    words=a['angle_words']
    edges=a['tree_edges']
    a_params=verify.load_factorization(filename)
    a_params.update(verify.load_fixed_shifts())
    w,z,shift,beta=verify.native_inputs(a_params)
    _,U=m.split_u_vectors(decode(words,edges),w)
    X=m.reconstruct_x(U,w)
    X=np.tril(X)+np.tril(X,-1).swapaxes(-1,-2)
    h1=s.ref['oei']-.5*np.einsum('prrq->pq',s.ref['tei'])
    H=m.build_h1_prime(h1,shift,beta,s.ref['electrons'],z,X)
    (count,error,chosen),curve=optimize(words[:76],orig[:76],edges,H)
    words[:76]=chosen
    metrics=m.evaluate_dfthc_angle_words(words,w,z,shift,beta,s.ref,brot=7,tree_edges=edges,energy_upper=s.energy_upper)
    assert abs(metrics['error_1']-error)<1.e-10
    output='compact_'+filename.name
    np.savez_compressed(output,**a)
    result=dict(input=filename.name,one_body=count,two_body=int(np.count_nonzero(words[76:]!=orig[76:])),
                total=int(np.count_nonzero(words!=orig)),metrics=metrics,
                accepted=verify.passes_accuracy(metrics),words_le_i64_sha256=digest(words.astype('<i8')))
    print(result,flush=True)
    return result

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    parent=Path(sys.argv[1])
    orig=np.load(parent)['angle_words']
    s=verify.load_inputs(parent)
    table=[]
    for file in sys.argv[2:]:
        table.append(compact(orig,Path(file),s))
        Path('compact.json').write_text(json.dumps(table,indent=2)+'\n')
    expected=json.loads(Path(__file__).with_name('compact_reference.json').read_text())
    by_name={r['input']:r for r in expected}
    for row in table:
        if row['input'] not in by_name: continue
        old=by_name[row['input']]
        for key in ['one_body','two_body','total','accepted','words_le_i64_sha256']:
            assert row[key]==old[key],key
        for key,value in old['metrics'].items():
            np.testing.assert_allclose(row['metrics'][key],value,atol=1.e-9,rtol=0.)
