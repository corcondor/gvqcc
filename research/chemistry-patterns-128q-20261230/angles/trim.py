"""Undo whole one-body words while enforcing the measured assignment."""
import numpy as np
import json,sys,hashlib
from pathlib import Path
from scipy.optimize import linear_sum_assignment as assign
from dfthcsos import verify
from dfthcsos.scoreinfra import dfthc_math as m
from sweep import decode,rotations,matrix,symmetric
from score import load

def trim(words,ref,edges,H,goal=.0199999,limit=16):
    words=words.copy()
    e,O=np.linalg.eigh(H)
    V=decode(words,edges)
    def measure(V):
        p=assign(-abs(V@O))[1]
        b=e[p]
        Y=(V.T*b)@V-H
        return b,Y,float((Y*Y).sum())
    b,E,sq=measure(V)
    assert sq<.02**2
    trace=[]
    for j in range(limit):
        n=int(np.sum(words!=ref))
        f,t=rotations(V,words,edges)
        # Frozen matching is used only for ordering. Check the true matching before each commit.
        candidates=np.stack([ref,(words+1)%128,(words-1)%128],axis=1)
        angle=(candidates-words[:,None,:])[...,None]*np.pi/64
        Y=V[:,None,None,:]+(np.cos(angle)-1)*f[:,None]+np.sin(angle)*t[:,None]
        delta=2*b[:,None,None]*(((Y@E)*Y).sum(-1)-np.sum((V@E)*V,axis=1)[:,None,None]+b[:,None,None]*(1-((Y*V[:,None,None,:]).sum(-1))**2))
        eligible=((candidates!=words[:,None])&(words[:,None]!=ref[:,None]))
        delta=np.where(eligible,delta,np.inf)
        order=np.argsort(delta[:,0].min(1))
        cnt=0
        for i in order:
            if not np.any(eligible[i]):continue
            vv=Y[i].reshape(-1,76)
            d=2*b[i]*(np.sum((vv@E)*vv,1)-V[i]@E@V[i]+b[i]*(1-(vv@V[i])**2))
            d[~eligible[i].ravel()]=np.inf
            removal=np.argmin(d[:75])
            positive=np.argmin(d)
            prior=V[i].copy()
            for k in [removal,positive]:
                if not np.isfinite(d[k]) or (k>=75 and d[k]>-1.e-15):continue
                V[i]=vv[k]
                b1,E1,sq1=measure(V)
                if sq1<goal**2 and (k<75 or sq1<sq-1.e-15):
                    b,E,sq=b1,E1,sq1
                    words[i,k%75]=candidates[i,k//75,k%75]
                    cnt+=1
                    break
                V[i]=prior
        trace.append([int(np.sum(words!=ref)),float(sq**.5),cnt])
        if cnt==0:break
    return words,trace

def test(ctx,source):
    s,_,edges,_,C,_,_,target=ctx
    data=dict(np.load(source))
    words=data['angle_words']
    W=data['W']
    Z=data['H2_I']-W.sum(1)
    X=matrix(words[76:],edges,W)[1].reshape(-1,2926)
    H=C-symmetric(Z.ravel()@X)
    top,trace=trim(words[:76],target[:76],edges,H)
    words[:76]=top
    name='trim_'+source
    np.savez_compressed(name,**data)
    p=verify.load_factorization(name)
    p.update(verify.load_fixed_shifts())
    w,z,S,beta=verify.native_inputs(p)
    met=m.evaluate_dfthc_angle_words(words,w,z,S,beta,s.ref,brot=7,tree_edges=edges,energy_upper=s.energy_upper)
    assert abs(met['error_1']-trace[-1][1])<1.e-10
    assert verify.passes_accuracy(met)
    n=int(np.count_nonzero(words[76:]!=target[76:]))
    cnt=int(np.sum(top!=target[:76]))
    row=dict(output=name,one=cnt,two=n,total=cnt+n,steps=trace,metrics=met,physical=verify.passes_accuracy(met),sha256=hashlib.sha256(Path(name).read_bytes()).hexdigest())
    print(name,cnt,n,cnt+n,met,flush=True)
    return row
if __name__=='__main__':
    ctx=load()
    results=[]
    for entry in sys.argv[2:]:
        results.append(test(ctx,entry))
        Path(sys.argv[1]).write_text(json.dumps(results,indent=2)+'\n')
