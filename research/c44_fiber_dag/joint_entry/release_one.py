"""Remove a paid product using an affine replacement that is exact outside one group."""
import argparse
import json
from pathlib import Path
import numpy as np
from verify_native_extended import parse,initial,targets

def reduce_col(x,c,basis):
    while x:
        p=x.bit_length()-1
        if p not in basis:break
        v,k=basis[p];x^=v;c^=k
    return x,c

def run(family,bank,out):
    words=np.load(family/'submission.npz')['angle_words'];T=targets(words);n=len(words)
    reg=parse(family/f'angle_k_{bank}.kmb')
    st=[a|(b<<n) for a,b in zip(initial(reg,T[bank],n),initial(reg,T[bank+1],n))]
    full=(1<<(2*n))-1;groups=[(0,76)]+[(76+127*g,203+127*g) for g in range(9)]
    masks=[]
    for lo,hi in groups:
        x=((1<<(hi-lo))-1)<<lo;masks.append(full^(x|(x<<n)))
    found=[];tested=0
    for i,(op,qs,m,cc) in enumerate(reg['ops']):
        if op==17:st[qs[0]]^=full
        elif op==33:st[qs[1]]^=st[qs[0]]
        elif op==34:st[qs[0]],st[qs[1]]=st[qs[1]],st[qs[0]]
        elif op==80:st[qs[0]]=0
        elif op==49:
            a,b,t=qs;prod=st[a]&st[b];tested+=1
            cols=[(1<<j,v) for j,v in enumerate(st) if j!=t and v]+[(1<<128,full)]
            for g,mask in enumerate(masks):
                basis={};kern=[]
                for cert,s in cols:
                    rem,cc=reduce_col(s&mask,cert,basis)
                    if rem:basis[rem.bit_length()-1]=rem,cc
                    else:kern.append(cc)
                rem,cert=reduce_col(prod&mask,0,basis)
                if not rem:
                    found.append(dict(bank=bank,index=i,group=g-1,wires=list(qs),aff=cert,kernel=kern))
            st[t]^=prod
    out.write_text(json.dumps(dict(bank=bank,paid=tested,found=found),separators=(',',':')))
    print(bank,tested,len(found),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('family',type=Path);p.add_argument('bank',type=int);p.add_argument('out',type=Path)
    a=p.parse_args();run(a.family,a.bank,a.out)
