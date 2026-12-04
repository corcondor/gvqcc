"""Exact nested-prefix completion of mixed + affine columns in the input angle table."""
import itertools, numpy as np, zipfile, io, sys
def add(b,v,c):
    while v:
        p=v.bit_length()-1
        if p not in b: b[p]=(v,c); return
        w,t=b[p];v^=w;c^=t
def solve(b,v):
    c=0
    while v:
        p=v.bit_length()-1
        if p not in b:return None
        w,t=b[p];v^=w;c^=t
    return c
def complete(bits,word,aug=True):
    hi=[i for i in range(11) if i not in bits];cells={}
    for a in range(1219):
        x=sum(((a>>i)&1)<<j for j,i in enumerate(bits))
        y=sum(((a>>i)&1)<<j for j,i in enumerate(hi))
        cells.setdefault(y,{})[x]=a
    for d in cells.values():assert sorted(d)==list(range(len(d)))
    ref=max(cells.values(),key=len)
    r0=[word[ref[x]]^word[ref[0]] for x in range(1,len(ref))]
    nbase=1+len(hi) if aug else 0
    cols=[]
    for y,d in cells.items():
        z=(y<<1)|1 if aug else 0
        for x in range(1,len(d)):
            z|=(word[d[x]]^word[d[0]]^r0[x-1])<<(nbase+35*(x-1))
        cols.append((len(d),y,z))
    basis=[];prev=-1
    for care,y,z in sorted(cols,reverse=True):
        mask=(1<<(nbase+35*(care-1)))-1
        if care!=prev:
            b={}
            for i,w in enumerate(basis):add(b,w&mask,1<<i)
            prev=care
        q=solve(b,z)
        if q is None:
            add(b,z,1<<len(basis));basis.append(z)
        else:
            r=0
            for i,w in enumerate(basis):
                if q>>i&1:r^=w
            assert r&mask==z
    return len(basis),len(cells)
if __name__=="__main__":
    with zipfile.ZipFile(sys.argv[1]) as z:
        name=next(x for x in z.namelist() if x.endswith("submission.npz"))
        A=np.load(io.BytesIO(z.read(name)))["angle_words"]
    for k in [0,1,5,7,11]:
        D=A[:,5*k:5*k+5]^(A[:,5*k-5:5*k] if k else 0)
        word=[sum(int(w)<<(7*j) for j,w in enumerate(row)) for row in D]
        for bits in [(4,5,6),(4,5,8)]:
            r,n=complete(bits,word)
            print(k,bits,"high columns",n,"mixed rank",complete(bits,word,False)[0],"high quotient",r-9)
