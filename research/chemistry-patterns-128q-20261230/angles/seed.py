"""Prepare binary-restore and all-row transient trials.
Reads the same three sources as the C44 angle transfer experiment.
"""
from transfer import *
from sweep import interaction, approx, greedy, select
import time

if __name__=='__main__':
    path,rank,prior=map(Path,sys.argv[1:4])
    orig,edges,W,F=inputs(path,rank)
    s,a,B,base,r,t,order=prepare(orig,edges,F,prior)
    np.savez('state.npz',src=t,edges=edges,base=base,W=W,r=r,order=order)
    print(np.quantile((base!=t).sum(1),[0,.05,.25,.5,.75,.95,1]),np.sum(base!=t),np.mean(abs((base-t+64)%128-64)),flush=True)
    P=matrix(base,edges,r)[1]
    print('source',e2(P,F),flush=True)
    for n in (14000,18000,16000,12000,10000,8000):
        word=t.copy()
        word.ravel()[order[:n]]=base.ravel()[order[:n]]
        R=matrix(word,edges,r)[0]
        Y,w=project(R,P)
        a1=e2(Y,F)
        w,score=refine(word,edges,w,F,100)
        print(n,a1,score,flush=True)
        np.savez('start%d.npz'%n,W=w,word=word,error=score)

