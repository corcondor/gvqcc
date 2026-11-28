"""Exact 840-bit chart verification, independent GF(4096) polynomial reference."""
import json,random

def mul(a,b):
    s=0
    while b:
        if b&1:s^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return s

def polynomial(cubic):
    g=[2602,1301,1]
    if not cubic:return g
    p=[0]*4
    for j,a in enumerate(g):p[j]^=a;p[j+1]^=a
    return p

def edges(cubic):
    out=[]
    for j in range(69,1,-1):
        for lag in (1,2):
            for b in range(12):
                c=mul(1301 if lag==1 else 2602,1<<b)
                out.extend((12*(j-lag)+b,12*j+k) for k in range(12) if c>>k&1)
    if cubic:
        out.extend((12*(j-1)+k,12*j+k) for j in range(69,2,-1) for k in range(12))
    return out

def act(x,ed):
    for a,b in ed:x^=((x>>a)&1)<<b
    return x

def word(x,j):return (x>>(12*j))&4095

def check(x,y,g):
    d=len(g)-1
    for j in range(d,70):
        r=0
        for k,c in enumerate(g):r^=mul(c,word(x,j-d+k))
        assert word(y,j)==r

def encode(g,i):
    d=len(g)-1;w=[0]*d;w[i//12]=1<<(i%12)
    for j in range(d,70):
        r=0
        for k,c in enumerate(g[:-1]):r^=mul(c,w[j-d+k])
        w.append(r)
    return sum(v<<(12*j) for j,v in enumerate(w))

def main():
    rr=[]
    for cubic in (False,True):
        g=polynomial(cubic);d=len(g)-1;ed=edges(cubic)
        assert len(ed)==(9032 if cubic else 8228)
        for i in range(840):
            x=1<<i;y=act(x,ed);check(x,y,g);assert act(y,ed[::-1])==x
        images=[]
        for i in range(12*d):
            x=encode(g,i);y=act(x,ed);assert y and not(y>>(12*d));images.append(y)
        rank={}
        for x in images:
            while x:
                k=x.bit_length()-1
                if k in rank:x^=rank[k]
                else:rank[k]=x;break
        assert len(rank)==12*d
        rng=random.Random(20261129+d)
        for _ in range(1024):
            x=rng.getrandbits(840);y=act(x,ed);check(x,y,g);assert act(y,ed[::-1])==x
        rr.append(dict(degree=d,coefficients=g,CX=len(ed),basis=840,ghost_basis=12*d,random=1024,errors=0))
    print(json.dumps(rr,indent=2))

if __name__=='__main__':main()
