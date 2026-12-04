"""Joint finite-change Gram oracle for physically distinct orbital rows."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from affine_regroup import packed

def run(parent,ref,sources,out):
    z=np.load(parent);W=z['W'];r,b,c=W.shape;words=z['angle_words'];edge=z['tree_edges'];f=np.load(ref)['F']
    u=reconstruct_u_vectors(words/64,edge)
    A=packed(u);X=A[:,76:].reshape(len(f),r,b).transpose(1,0,2)@W;xx=np.concatenate(list(X),axis=1);E=xx@xx.T-f;orig=la.norm(E)**2
    pool=json.loads(sources.read_text())['top'];rows=np.array([t['address']for t in pool]);groups=(rows-76)//b;slots=(rows-76)%b
    masks=np.array([[(int(t['mask'],16)>>(7*k))&127 for k in range(75)]for t in pool])
    changed=words[rows]^masks;D=(packed(reconstruct_u_vectors(changed/64,edge))-A[:,rows]).T
    V=W[groups,slots];T=(X[groups]@V[:,:,None])[:,:,0];P=T+.5*la.norm(V,axis=1)[:,None]**2*D
    dc=D@D.T;pc=P@P.T;dp=D@P.T;hh=(D@E)@P.T;de=(D@E)@D.T;gself=2*dc.diagonal()*pc.diagonal()+2*dp.diagonal()**2
    f1=4*hh.diagonal()+gself
    gram=2*(dc*pc+dp*dp.T)
    # A shared factor row in group g introduces an extra symmetric dyad for two simultaneous changes.
    w=(V@V.T)*(groups[:,None]==groups[None,:])
    # <di pi^T+pi di^T, di dj^T + dj di^T> and the analogous j term.
    hmix=2*(dc.diagonal()[:,None]*dp.T+dc*dp.diagonal()[:,None])
    nterm=2*dc.diagonal()[:,None]*dc.diagonal()[None,:]+2*dc**2
    f2=orig+f1[:,None]+f1[None,:]+2*gram+4*w*de+2*w*(hmix+hmix.T)+w*w*nterm
    valid=(rows[:,None]!=rows[None,:])&np.triu(np.ones_like(f2,dtype=bool),1)
    pairs=list(zip(*np.where(valid)));pairs.sort(key=lambda ij:f2[ij])
    report=[]
    for i,j in pairs[:60]:
        nw=words.copy();nw[rows[[i,j]]]=changed[[i,j]];a=packed(reconstruct_u_vectors(nw[76:]/64,edge))
        x=np.concatenate(list(a.reshape(len(f),r,b).transpose(1,0,2)@W),axis=1);ff=1000*la.norm(x@x.T-f)
        if abs(1000*np.sqrt(f2[i,j])-ff)>1e-7:raise RuntimeError((i,j,1000*np.sqrt(f2[i,j]),ff))
        report.append(dict(e2_mha=ff,indices=[int(i),int(j)],rows=rows[[i,j]].tolist(),recipes=[pool[i]['recipes'],pool[j]['recipes']],interaction=float(2*gram[i,j]),relative_to_singles=float(ff-min(pool[i]['e2'],pool[j]['e2']))))
    res=dict(parent=1e3*np.sqrt(orig),pairs=len(pairs),pool=len(pool),improved=int(np.sum(valid&(f2<orig-1e-14))),top=report)
    out.write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items()if k!='top'},report[:1],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['parent','ref','sources','out']:p.add_argument(k,type=Path)
    a=p.parse_args();run(a.parent,a.ref,a.sources,a.out)
