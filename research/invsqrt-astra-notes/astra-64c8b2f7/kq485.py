from formal581 import read,sha,indices as sl
from functools import reduce
from itertools import combinations
from pathlib import Path
import random
K=['']+read('child484.kmb');assert sha('child484.kmb').startswith('450d89f3')
pairs=[(6036,9519,2205),(5671,10140,2265),(5584,10275,2275),(5130,11033,2345),(2334,17951,4168),(6433,7702,474)]
N=3133452
def sample(n=4096):
    rng=random.Random(395)
    xx=sorted(set([x for x in range(1,513)]+[rng.randrange(1,N+1)for _ in range(n)]+[rng.randrange(4**(10-s),4**(11-s))for s in range(1,7) for _ in range(256)]))
    return xx
def replay(xx,raw,stop=18000):
    q=[sum(((x>>j)&1)<<i for i,x in enumerate(xx))for j in range(22)]+[0]*14
    b=[0]*6112;M=(1<<len(xx))-1;u=1;st=[]
    for k,s in enumerate(K[1:stop+1],1):
        w=s.split();g=w[0]
        if g in ('APPEND_TO_REGISTER','REGISTER'):continue
        h=u
        if 'if'in w:h&=b[int(w[-1][1:])];w=w[:-2]
        if g=='PUSH_CONDITION':st.append(u);u=h;continue
        if g=='POP_CONDITION':u=st.pop();continue
        if g=='Z_POW':continue
        p=[int(x[1:])for x in w[1:]]
        yield k,g,p,h,q,b
        if not h:continue
        if g=='BIT_INVERT':b[p[0]]^=1
        if g=='HMR':q[p[0]]=0;b[p[1]]=(raw>>p[1])&1
        if g=='X':q[p[0]]^=M
        if g=='CX':q[p[1]]^=q[p[0]]
        if g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
        if g=='SWAP':i,j=p;q[i],q[j]=q[j],q[i]
        if g=='CSWAP':i,j,l=p;v=q[i]&(q[j]^q[l]);q[j]^=v;q[l]^=v
def basis(xs):
    d={}
    for i,x in enumerate(xs):
        m=1<<i
        while x and x.bit_length()-1 in d:
            z,f=d[x.bit_length()-1];x^=z;m^=f
        if x:d[x.bit_length()-1]=x,m
    return d
def lookup(d,v):
    b=0
    while v and v.bit_length()-1 in d:
        y,h=d[v.bit_length()-1];v^=y;b^=h
    return None if v else b
def axes(x):
    return None if x is None else tuple(sl(x))
