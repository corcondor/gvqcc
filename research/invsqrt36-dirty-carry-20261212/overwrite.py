"""Replace one costly CCX by measuring its old target when the new value is affine."""
import hashlib,json,random,sys
from scan import vals,FILE,MOD,depth
from cost import read,sensitivity
from fractions import Fraction
C={r['index']:r for r in sensitivity(read(FILE.read_bytes())[2]) if r['save']>0}
def basis(values):
    b={}
    for key,v in values:
        c=key
        while v and (p:=v.bit_length()) in b:
            y,k=b[p];v^=y;c^=k
        if v:b[v.bit_length()]=(v,c)
    return b
def reduce(v,b):
    c=0
    while v and (p:=v.bit_length()) in b:
        y,k=b[p];v^=y;c^=k
    return v,c
def replay(xs,mode):
    N=len(xs); ONE=(1<<N)-1
    q=[int.from_bytes(bytes(sum(((xs[x]>>k)&1)<<(x-i) for x in range(i,min(i+8,N))) for i in range(0,N,8)),'little') for k in range(22)]+[0]*14
    r=random.Random(90421+mode); b={}; stack=[1]
    for i,(o,w,k,j) in enumerate(vals):
        c=1 if j is None else b.get(j,0)
        if o==1:
            if j is None:stack.pop()
            else:stack.append(stack[-1]&c)
            continue
        if not stack[-1]&c:continue
        if o==49:yield i,q[:],ONE
        if o==80:q[w[0]]=0;b[k]=(mode&1 if mode<=1 else r.getrandbits(1))
        elif o==66:b[k]=1-b.get(k,0)
        elif o in (64,65):b[k]=o-64
        elif o in (17,33,49):
            prod=ONE
            for a in w[:-1]:prod&=q[a]
            q[w[-1]]^=prod
        elif o in (34,50):
            u,v=w[-2:];d=(q[u]^q[v])&(ONE if o==34 else q[w[0]])
            q[u]^=d;q[v]^=d
        else:assert o in (0,16,19,32,48),o
def get(i,q,ONE):
    _,(a,b,t),_,_=vals[i]
    post=q[t]^(q[a]&q[b])
    B=basis([(1<<36,ONE)]+[(1<<j,v) for j,v in enumerate(q) if j!=t])
    rem,code=reduce(post,B)
    return None if rem else code
if __name__=='__main__':
    rr=random.Random(190744);xs=list(range(1,4097))+rr.sample(range(4097,MOD+1),4096)
    samples={}; tested=set()
    for mode in range(18):
        now=set()
        for i,q,ONE in replay(xs,mode):
            now.add(i)
            if i in tested and i not in samples:continue
            if i in samples:
                actual=q[vals[i][1][2]]^(q[vals[i][1][0]]&q[vals[i][1][1]])
                expr=0
                for j,v in enumerate(q+[ONE]):
                    if samples[i]>>j&1:expr^=v
                if actual!=expr:del samples[i]
            else:
                code=get(i,q,ONE)
                if code is not None:samples[i]=code
        tested|=now
    print(json.dumps(dict(tested=len(tested),survivors=[dict(i=i,vals=vals[i],code=c,depth=depth[i]) for i,c in sorted(samples.items())]),indent=2))
