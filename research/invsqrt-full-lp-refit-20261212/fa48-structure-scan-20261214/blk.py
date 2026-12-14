import sys,numpy as np; sys.path.insert(0,'/home/claude/q23'); import av
K=av.parse(open('/home/claude/fa/invsqrt36_1415_5000.kmb','rb').read()); ops=K[-1]; av.K=K
rng=np.random.default_rng(3); N=3133452
xs=np.unique(rng.integers(16384,N+1,30000)).astype(np.uint32); n=len(xs)
A,Bb=int(sys.argv[1]),int(sys.argv[2])
st,_,_,_=av.trace(ops,xs,lo=A,hi=Bb)
s0,s1=st[A],st[Bb]
def coin(f): return bool(set(f)-{0})
def bv(f): return f.get(0,0)
live0=[k for k in range(36) if s0[k]]; live1=[k for k in range(36) if s1[k]]
print('live in',live0,'coin',[k for k in live0 if coin(s0[k])]); print('live out',live1,'coin',[k for k in live1 if coin(s1[k])])
a=(1<<n)-1
def span(vs,t):
    piv={}
    for v in vs:
        while v:
            lb=(v&-v).bit_length()
            if lb in piv: v^=piv[lb]
            else: piv[lb]=v;break
    while t:
        lb=(t&-t).bit_length()
        if lb in piv: t^=piv[lb]
        else: return False
    return True
ins=[bv(s0[k]) for k in live0]+[a]
for k in live1:
    same = s0[k]==s1[k]
    print(k,'unchanged' if same else ('affine-of-inputs' if span(ins,bv(s1[k])) else 'NONLINEAR'))
# rank of inputs
piv={};r=0
for v in ins:
    while v:
        lb=(v&-v).bit_length()
        if lb in piv: v^=piv[lb]
        else: piv[lb]=v;r+=1;break
print('input affine rank',r-1, 'of',len(live0))
