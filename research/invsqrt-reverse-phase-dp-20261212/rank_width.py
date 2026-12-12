"""Independent live-value rank obstruction to packing the carried product.
Original InvSqrt builder Syed Asad Ali. See NOTICE.
"""
from pathlib import Path
from closure import lin
from kmb import read
import json, numpy as np

def main():
    _,_,rows=read(Path('small.kmb').read_bytes())
    xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(776).integers(1,3133453,size=32768)])
    one=(1<<len(xs))-1
    q=[int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little') for j in range(22)]+[0]*14
    stack=[1]
    b={}
    out={}
    for i,(o,w,k,j,a) in enumerate(rows[:15779]):
        if i==15621:
            f=q[7]
        if i in (15719,15740,15768,15778):
            out[i]=[len(lin([one]+q))-1,len(lin([one]+q+[f]))-1]
        on=stack[-1] and (j is None or b.get(j,0))
        op=o&127
        if op==1:
            if j is None:stack.pop()
            else:stack.append(on)
        elif on:
            if op==80:
                q[w[0]]=0
                b[k]=0
            elif op==66:b[k]=1-b.get(k,0)
            elif op in (17,33,49):
                x=one
                for p in w[:-1]:x&=q[p]
                q[w[-1]]^=x
            elif op in (34,50):
                x,y=w[-2:]
                delta=(q[x]^q[y]) & (one if op==34 else q[w[0]])
                q[x]^=delta
                q[y]^=delta
            else:assert op in (0,16,19,32,48)
    return dict(panel=len(xs),cuts=out,prefix_coins='zero')

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
