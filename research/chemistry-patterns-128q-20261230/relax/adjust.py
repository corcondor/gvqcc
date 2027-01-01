"""Refit one-body angles in a small neighborhood, re-solving the matching."""
from fit import *
import hashlib, json
from sweep import rotations, decode
from dfthcsos import verify
from dfthcsos.scoreinfra.dfthc_math import evaluate_dfthc_angle_words
from pathlib import Path


def update(words,edges,H):
    words=words.copy().astype(int)
    e,T=np.linalg.eigh(H)
    hist=[]
    for step in range(25):
        V=decode(words,edges)
        p=linear_sum_assignment(-abs(V@T))[1]
        a=e[p]
        R=(V.T*a)@V-H
        hist.append(dict(err=norm(R),match=p.tolist()))
        f,t=rotations(V,words,edges)
        dif=np.array([-1,1,-2,2,-4,4,-8,8])
        phi=dif[:,None,None]*np.pi/64
        candidates=V[:,None,None,:]+(np.cos(phi)-1)*f[:,None]+np.sin(phi)*t[:,None]
        if step==0 or norm(R)<best[0]:
            best=(norm(R),words.copy())
        count=0
        for i in range(76):
            x=V[i]
            B=candidates[i].reshape(-1,76)
            cost=2*a[i]*(np.sum((B@R)*B,axis=1)-x@R@x+a[i]*(1-(B@x)**2))
            j=np.argmin(cost)
            if cost[j]<-1.e-15:
                q,r=divmod(j,75)
                words[i,r]=(words[i,r]+dif[q])%128
                R+=a[i]*(np.outer(B[j],B[j])-np.outer(x,x))
                count+=1
        if count==0:
            break
    return best[1],hist


if __name__=='__main__':
    root=verify.load_inputs('parent/submission.npz')
    table=[]
    for path in sorted(Path('.').glob('branch?_?.npz')):
        data=dict(np.load(path))
        words=data['angle_words']
        edges=data['tree_edges']
        w=data['W']
        a=data['H2_I']-w.sum(1)
        H=ho(np.concatenate([w,a[:,None]],axis=1))
        val,hist=update(words[:76],edges,H)
        changes=np.count_nonzero(words[:76]!=val)
        words[:76]=val
        met=evaluate_dfthc_angle_words(words,w,a,root.S,root.beta_1,root.ref,brot=7,tree_edges=edges,energy_upper=root.energy_upper)
        name='adjusted_'+path.name
        np.savez_compressed(name,**data)
        row=dict(name=name,sha256=hashlib.sha256(Path(name).read_bytes()).hexdigest(),
                 steps=len(hist),changed_words=int(changes),initial_e1=hist[0]['err'],
                 metrics=met,passed=verify.passes_accuracy(met))
        print(row,flush=True)
        table.append(row)
        Path('adjusted.json').write_text(json.dumps(table,indent=2)+'\n')
