"""Budgeted discrete descent using single-position and pair moves."""
import sys,time,json
from pathlib import Path
import numpy as np
from sweep import (matrix,project,refine,e2,decode,pack,symmetric,rotations,digest)
def proposals(w,words,edges,F,target,choices):
    u=decode(words,edges).reshape(9,127,76)
    D=pack(u)
    X=w.transpose(0,2,1)@D
    U=X.reshape(-1,2926)
    E=U.T@U-F
    out=np.empty((1143,75,len(choices)))
    for j in range(9):
        B=D[j]
        inv=np.linalg.inv(B@B.T)
        XW=w[j]@X[j]
        XE=XW@E
        XT=symmetric(XE-((XE@B.T)@inv)@B)
        x2=np.sum(XW*XW,axis=1)
        n=np.sum(w[j]*w[j],axis=1)
        rows=slice(127*j,127*(j+1))
        f,t=rotations(u[j],words[rows],edges)
        for h,new in enumerate(choices):
            a=(new[rows]-words[rows])[...,None]*np.pi/64.
            v=u[j][:,None]+(np.cos(a)-1)*f+np.sin(a)*t
            G=(v@u[j].T)**2
            c=G@inv
            d=c[np.arange(127),:,np.arange(127)]
            d=np.where(abs(d)>1.e-12,d,1.e-12)
            d2=np.maximum(0.,1.-np.einsum('btc,btc->bt',G,c))/d**2
            dg=np.einsum('btp,btp->bt',v@XT,v)/d
            out[rows,:,h]=4*dg+2*d2*x2[:,None]+(d2*n[:,None])**2
    return out,D,X,E

def interaction(words,edges,W,D,X,E,row,changed):
    j,b=np.divmod(row,127)
    v=pack(decode(changed,edges))
    d=np.empty_like(v)
    for i in range(9):
        mask=j==i
        T=(v[mask]@D[i].T)@np.linalg.inv(D[i]@D[i].T)
        d[mask]=(v[mask]-T@D[i])/T[np.arange(len(T)),b[mask],None]
    A=(W@X).reshape(-1,2926)[row]
    w=W.reshape(-1,44)[row]
    A+=.5*np.sum(w*w,axis=1)[:,None]*d
    U=X.reshape(-1,2926)
    wd=d@A.T
    L=4*((d@d.T)*(A@A.T)+wd*wd.T)
    diag=.5*np.diag(L)+4*np.sum((d@E)*A,axis=1)
    np.fill_diagonal(L,0)
    return diag,L

def pick(words,edges,W,F,src,dst,penalty,pair=False,limit=1100):
    choices=[src,dst,(words+1)%128,(words-1)%128]
    out,D,X,E=proposals(W,words,edges,F,src,choices)
    change_count=np.stack([(v!=src).astype(int)-(words!=src) for v in choices],axis=2)
    out+=penalty*change_count
    ranks=np.where(np.stack([v!=words for v in choices],axis=2),out,np.inf)
    val=np.min(ranks,axis=2)
    which=np.argmin(ranks,axis=2)
    action=np.stack(choices,axis=2)
    top=np.argsort(val.ravel())[:limit]
    row,k=np.divmod(top,75)
    xx=words[row].copy()
    xx[np.arange(len(row)),k]=action[row,k,which[row,k]]
    if pair:
        j=np.argsort(val,axis=1)[:,:2]
        q=np.arange(len(words))[:,None]
        yy=words.copy()
        yy[q,j]=action[q,j,which[q,j]]
        idx=np.argsort(np.sum(val[q,j],axis=1))[:400]
        xx=np.vstack((xx,yy[idx]))
        row=np.r_[row,idx]
    p=np.sum(xx!=src[row],1)-np.sum(words[row]!=src[row],1)
    d,L=interaction(words,edges,W,D,X,E,row,xx)
    new=words.copy()
    v=d+penalty*p
    path=[]
    paired=0
    for _ in range(600):
        i=np.argmin(v)
        if v[i]>=-1.e-13:break
        path.append(v[i])
        paired+=int(np.sum(words[row[i]]!=xx[i])==2)
        new[row[i]]=xx[i]
        v[row==row[i]]=np.inf
        v+=L[i]
    return new,X,(len(path),paired,float(sum(path)))

def run(n,kind,penalties):
    z=np.load('state.npz')
    edges,src,dst=z['edges'],z['src'],z['base']
    F=np.load('rank/matrix.npz')['F']
    init=np.load('start%d.npz'%n)
    w=init['W'];words=init['word']
    records=[]
    name=f'{n}_{kind}'
    print('seed',name,init['error'],flush=True)
    for k,p in enumerate(penalties):
        new,X,stats=pick(words,edges,w,F,src,dst,p*1.e-9,pair=kind=='pair')
        D,_=matrix(new,edges,w)
        Y,v=project(D,X)
        w,post=refine(new,edges,v,F,35 if k%4==3 else 18)
        words=new
        cnt=int(np.sum(words!=src))
        records.append(dict(step=k,rate=p,changes=cnt,count=stats[0],pair_count=stats[1],predicted=stats[2],error=post))
        np.savez('trial%s_%d.npz'%(name,k),word=words,W=w,error=post)
        Path(f'log{name}.json').write_text(json.dumps(records,indent=2)+'\n')
        print(k,p,*stats,cnt,post,time.time(),flush=True)
if __name__=='__main__':
    n,kind=int(sys.argv[1]),sys.argv[2]
    ps=list(map(float,sys.argv[3].split(',')))
    run(n,kind,ps)
