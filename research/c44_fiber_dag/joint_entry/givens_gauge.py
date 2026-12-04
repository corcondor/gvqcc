"""Exact GF(2) chart for the Givens-tree sign orbit of a 7-bit angle row.

At a split, h is the incoming sign and u,v the outgoing cosine/sine
signs. The word changes by (u XOR v)*(w XOR -w) XOR (h XOR u)*64.
Use one sign of each nonroot split and one common final-orbital sign.
A split with zero incoming amplitude allows every bit to vary independently.
"""
import numpy as np
def reduce_one(v,base):
    while v:
        p=v.bit_length()-1
        if p not in base:
            # Canonical quotient projection must reduce remaining lower pivots too.
            high=1<<p
            return high|reduce_one(v^high,base)
        v^=base[p]
    return 0
def reduce_basis(v,base):
    x=v
    for p,b in base:
        if x>>p&1:x^=b
    return x
def new_basis(vs):
    piv={}
    for x in vs:
        while x:
            p=x.bit_length()-1
            if p not in piv:piv[p]=x;break
            x^=piv[p]
    return sorted(piv.items(),reverse=True)
def graph(edges):
    # variable 74 is the common final sign, variables 0..73 are the
    # arbitrary incoming signs of splits 1..74. Root input sign is zero.
    next_node=[74]*76;ret=[]
    for t in reversed(range(75)):
        a,b=map(int,edges[t]);ret.append((t-1,next_node[a],next_node[b]));next_node[a]=t-1
    return ret[::-1]
def gauge(words,edges,slots,dead=True):
    signs=[0]*75;free=[];live=[False]*76;live[0]=True
    for j,(wd,edge,params)in enumerate(zip(words,edges,slots)):
        w=int(wd);a,b=edge;h,u,v=params;msb=64<<(7*j);neg=((w^(-w%128))<< (7*j))
        if h>=0:signs[h]^=msb
        signs[u]^=msb^neg;signs[v]^=neg
        if dead and not live[a]:free.extend(1<<(7*j+h)for h in range(7))
        live[b]=live[a] and w%64!=0
        live[a]=live[a] and w%64!=32
    return new_basis(signs+free)
def pack(array):
    return sum(int(w)<<(7*j) for j,w in enumerate(array))
def unpack(x):return np.array([(x>>(7*j))&127 for j in range(75)],dtype=np.int64)
def selfcheck(z,seed=9421):
    from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
    words=z['angle_words'];edges=z['tree_edges'];nodes=graph(edges);rng=np.random.default_rng(seed)
    bases=[gauge(w,edges,nodes)for w in words];new=[]
    for w,base in zip(words,bases):
        mask=0
        for p,b in base:
            if rng.integers(2):mask^=b
        assert reduce_basis(mask,base)==0
        new.append(unpack(pack(w)^mask))
    vectors=reconstruct_u_vectors(words/64,edges);alt=reconstruct_u_vectors(np.asarray(new)/64,edges)
    error=np.minimum(np.linalg.norm(vectors-alt,axis=1),np.linalg.norm(vectors+alt,axis=1))
    assert np.max(error)<2e-12
    return dict(rows=len(words),maximum_orbital_error_sign_aligned=float(np.max(error)),min_rank=min(map(len,bases)),max_rank=max(map(len,bases)),sum_rank=sum(map(len,bases)))
if __name__=='__main__':
 import sys,json
 print(json.dumps(selfcheck(np.load(sys.argv[1]))))
