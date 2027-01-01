from pathlib import Path
import numpy as np,json
f=Path('S9R/submission.npz')
z=dict(np.load(f))
W=z['angle_words'];E=z['tree_edges']
def masks(W,E):
    live=np.zeros((len(W),76),bool)
    live[:,0]=True
    zero=np.empty_like(W,dtype=bool)
    only=zero.copy()
    levels=[]
    for j,(a,b) in enumerate(E):
        n=W[:,j]
        pre=live[:,a].copy()
        zero[:,j]=~pre
        only[:,j]=pre&(live.sum(1)==1)
        live[:,b]=pre & (n%64!=0)
        live[:,a]=pre & (n%64!=32)
    return zero,only,live
if __name__=='__main__':
 zero,only,live=masks(W,E)
 print('zero cells',zero.sum(),'single branch cases',only.sum(),'global flips',only.sum()+zero.sum(),'free bits',7*zero.sum()+only.sum())
 print('rows with any',zero.any(axis=1).sum(),'one body',zero[:76].sum(),'two',zero[76:].sum())
 print('zeroes',zero.sum(0),'global',only.sum(0))
 print('by bank',zero.sum(0).reshape(15,5).sum(1))
 print('top rows',[(i,zero[i].sum()) for i in np.argsort(-zero.sum(1))[:20]])
 np.savez('masks.npz',zero=zero,only=only,live=live)
