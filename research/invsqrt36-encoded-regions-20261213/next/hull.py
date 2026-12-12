"""Compute all degree<=2 identities on each required target, stripping zero columns.
The resulting basis is exact: random legal inputs propose dependencies only.
Each surviving polynomial is tested on the full domain, counterexamples promote pivots.
"""
from spans import *
from itertools import combinations

def bits(v):
    while v:
        x=v&-v;yield x.bit_length()-1;v-=x
def ids(state):
    assert all(not any(q) for q in state.q)
    W={i:q[frozenset()] for i,q in enumerate(state.q) if q}
    W[36]=sym.ALL
    labels=[(36,36)]+[(j,36) for j in W if j!=36]+list(combinations(list(W)[:-1],2))
    v=pack(state)
    sample=np.random.default_rng(10).choice(v,size=2048)
    U={j:int.from_bytes(np.packbits((sample>>j)&1,bitorder='little'),'little') for j in W}
    U[36]=(1<<len(sample))-1
    def value(key,Z):
        a,b=key
        return Z[a]&Z[b]
    def full(row):
        p=0
        for k in bits(row):p^=value(labels[k],W)
        return p
    B={};z=[];ce=[]
    for k,key in enumerate(labels):
        r=1<<k;col=value(key,U)
        while col and (p:=col.bit_length()) in B:
            col^=B[p][0];r^=B[p][1]
        if col:
            B[p]=(col,r);continue
        for flag,w in ce:
            if (flag&r).bit_count()&1:r^=w
        f=full(r)
        if not f:
            z.append([labels[k] for k in bits(r)])
            continue
        word=int(v[f.bit_length()-1])|(1<<36)
        mask=sum(1<<t for t,(a,b) in enumerate(labels) if word>>a&word>>b&1)
        assert (mask&r).bit_count()&1
        ce.append((mask,r))
    assert len(z)+len(ce)+len(B)==len(labels)
    return z,len(ce),len(W)-1

def run():
    s,edits,gains=problem();st=sym.State();out=[]
    for i,(a,b,_) in enumerate(edits):
        st.apply(s[st.clock:b])
        z,num,n=ids(st)
        print(i+1,b,n,len(z),num,sorted({k for y in z for pair in y for k in pair if k!=36}),file=__import__('sys').stderr,flush=True)
        out.append(dict(last=i+1,end=b,active=n,refinements=num,ker=z))
    print(json.dumps(dict(sha256=SHA,N=sym.N,one=36,exits=out)))
if __name__=='__main__':run()
