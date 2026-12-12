"""Regenerate the single-cut witnesses with the C++ dual-witness finder.
Compile dual.cpp first. See README for the derivation and interpretation.
"""
from check import *
def restrict(P,idx):
    vars=[];D={}
    for j in range(36):
        if j in (24,31):continue
        col=((P[idx]>>j)&1).astype('u1')
        t=integer(col^col[0])
        while t and t.bit_length() in D:t^=D[t.bit_length()]
        if t:
            D[t.bit_length()]=t
            vars.append(col)
    return np.array(vars)
def majority_slice(idx,u):
    # Restrict to the most biased affine halfspace to lower the number
    # of columns without halving the number of valid test points.
    v=sum(x.astype('i4')<<j for j,x in enumerate(u))
    z=np.bincount(v,minlength=1<<len(u)).astype('i8')
    a=1
    while a<len(z):
        b=z.reshape(-1,a*2)
        t=b[:,:a].copy()
        b[:,:a]+=b[:,a:]
        b[:,a:]=t-b[:,a:]
        a*=2
    z[0]=0; c=abs(z).argmax()
    return idx[(np.bitwise_count(v&c)&1)==(z[c]<0)]
def emit(k,idx,u,P):
    V=[integer(x) for x in u]
    a,b=Y=[integer((P[idx]>>j)&1) for j in (24,31)]
    r=len(V)
    def store(name,v):Path(name+'.json').write_text(json.dumps(v))
    if r==(18 if k==9829 else 17):
        store(f'{k}_{r}_d6_01',create(idx,V,Y,6))
    if r==16:
        for j in (0,1):
            store(f'{k}_{r}_d5_{j}',create(idx,V+[Y[1-j]],[Y[j]],5))
        for j,enc in enumerate([a^b,a&b,(a&b)^a,(a&b)^b,(a&b)^a^b],2):
            store(f'code{k}_{j}',create(idx,V+[enc],Y[:1] if j==2 else Y,5))
if __name__=='__main__':
    st=sym.State()
    for k in [9829,10829,11217,13231]:
        st.apply(rows[st.clock:k])
        P=sum(bits(w).astype('u8')<<i for i,w in enumerate(full(st)) if w)
        labels=[35,16,34,21,18,1,27,9 if k==11217 else 7,13,17,28]
        selector=sum(((P>>q)&1)<<i for i,q in enumerate(labels))
        idx=np.where(selector==(220 if k<11217 else 92))[0]
        for r in (18,17,16):
            u=restrict(P,idx)
            assert len(u)==r
            emit(k,idx,u,P)
            if r>16:idx=majority_slice(idx,u)
