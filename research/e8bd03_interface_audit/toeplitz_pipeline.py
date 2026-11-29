"""Exact quantum-coefficient Toeplitz map and its phase adjoint at 900Q.

All coefficient/RHS/target words are retained. This is a complete component,
not a complete decoder. No assumption that the Toeplitz matrix is invertible.
The phase-only specialization is admissible only if the product is used solely
by the stated classical-mask phase observer; it cannot replace value consumers.
"""
import hashlib
import io
import json
from pathlib import Path
from functools import lru_cache
import kickmix as km
from rank42 import CODES
from sparse_guard import multiply as mul, serialize

ROOT=Path(__file__).resolve().parent

def bits(v):
    while v:
        low=v&-v;yield low.bit_length()-1;v^=low

def xor(values):
    z=0
    for x in values:z^=x
    return z

def power(a,e):
    z=1
    while e:
        if e&1:z=mul(z,a)
        a=mul(a,a);e>>=1
    return z

def rank_terms():
    # Extract separated linear forms and final scatter vectors from the exact
    # published gate macro. Then independently check all 144 field coefficients.
    forms=[1<<i for i in range(36)];products=[]
    for code in CODES:
        a,b=code%64,(code//64)%64
        if code<4096:forms[b]^=forms[a]
        else:
            left,right=forms[a],forms[b]
            assert left<4096 and right<1<<24 and right&4095==0
            products.append((left,right>>12))
            forms[code//4096-1]^=1<<(35+len(products))
    assert forms[:24]==[1<<i for i in range(24)] and len(products)==42
    result=[]
    for t,(a,b) in enumerate(products):
        v=sum(((forms[24+j]>>(36+t))&1)<<j for j in range(12))
        result.append((a,b,v))
    for j in range(12):
        assert forms[24+j] & ((1<<36)-1)==1<<(24+j)
    for i in range(12):
        for j in range(12):
            assert xor(v for a,b,v in result if a>>i&1 and b>>j&1)==mul(1<<i,1<<j)
    return result

TERMS=rank_terms()

@lru_cache(None)
def interpolation(n):
    count=2*n-1;points=list(range(count));powers=[];weights=[]
    for p in points:
        powers.append([power(p,j) for j in range(count)])
        poly=[1];den=1
        for q in points:
            if q==p:continue
            new=[0]*(len(poly)+1)
            for j,c in enumerate(poly):new[j]^=mul(c,q);new[j+1]^=c
            poly=new;den=mul(den,p^q)
        assert den
        weights.append([mul(c,power(den,4094)) for c in poly[:n]])
    # Full exact bilinear tensor certificate, not just random evaluations.
    for i in range(n):
        for j in range(n):
            for k in range(n):
                assert xor(mul(powers[t][i+j],weights[t][k]) for t in points)==int(i+j==k)
    return powers,weights

def compile_map(n=17,mode='interpolated',*,raw_tape=False):
    if mode=='routed':
        assert 1<=n<=17 and not raw_tape
        from routed_phase import compile_grouped
        c,info=compile_grouped(n,routed=True)
        info.update(n=n,qubits=900,live_coefficient_words=n,rhs_words=n,
                    target_words=n,clean_workspace_qubits=0,
                    applicability='product has only the specified classical-mask phase observer')
        return c,info
    assert 1<=n<=17 and mode in ('schoolbook','interpolated','phase_only')
    a=[list(range(12*j,12*j+12)) for j in range(n)]
    b=[list(range(12*(n+j),12*(n+j)+12)) for j in range(n)]
    y=[list(range(12*(2*n+j),12*(2*n+j)+12)) for j in range(n)]
    u=list(range(840,852));v=list(range(852,864));p=list(range(864,876))
    left,right,prod=876,877,878
    coins=12*n;parity=coins+13;g=[]
    def emit(op,*args,bit=0,cond=0):g.append((op,args,bit,cond))
    def form(word,mask,target):
        for j in bits(mask):emit(33,word[j],target)
    def scatter(source,target,c):
        for j in range(12):
            for k in bits(mul(c,1<<j)):emit(33,source[j],target[k])
    def product_add(aa,bb,target):
        for l,r,scatter_mask in TERMS:
            form(aa,l,left);form(bb,r,right)
            emit(49,left,right,prod)
            for k in bits(scatter_mask):emit(33,prod,target[k])
            emit(80,prod,bit=coins+12)
            emit(160,left,right,cond=coins+12)
            emit(64,bit=coins+12)
            form(bb,r,right);form(aa,l,left)
    def phase_product(aa,bb,mask_terms):
        for l,r,scatter_mask in TERMS:
            form(aa,l,left);form(bb,r,right)
            emit(64,bit=parity)
            for target_word,c in mask_terms:
                for k in bits(mul(c,scatter_mask)):
                    emit(194,bit=parity,cond=12*target_word+k)
            emit(160,left,right,cond=parity)
            emit(64,bit=parity)
            form(bb,r,right);form(aa,l,left)
    if mode=='schoolbook':
        for i in range(n):
            for j in range(n-i):product_add(a[i],b[j],y[i+j])
    else:
        powers,weights=interpolation(n)
        for t in range(2*n-1):
            for j in range(n):scatter(a[j],u,powers[t][j]);scatter(b[j],v,powers[t][j])
            if mode=='phase_only':
                phase_product(u,v,list(enumerate(weights[t])))
            else:
                product_add(u,v,p)
                for j,c in enumerate(weights[t]):scatter(p,y[j],c)
                # Erase the product only after transporting every HMR dual
                # coefficient back through its bilinear multiplication tensor.
                for k in range(12):emit(80,p[k],bit=coins+k)
                for l,r,scatter_mask in TERMS:
                    form(u,l,left);form(v,r,right);emit(64,bit=parity)
                    for k in bits(scatter_mask):emit(194,bit=parity,cond=coins+k)
                    emit(160,left,right,cond=parity);emit(64,bit=parity)
                    form(v,r,right);form(u,l,left)
                for k in range(12):emit(64,bit=coins+k)
            for j in reversed(range(n)):
                scatter(b[j],v,powers[t][j]);scatter(a[j],u,powers[t][j])
    emit(17,899);emit(17,899);emit(66,bit=parity);emit(66,bit=parity)
    raw=serialize(g,900,parity+1)
    info=dict(n=n,mode=mode,qubits=900,live_coefficient_words=n,rhs_words=n,
        target_words=n,clean_workspace_qubits=39,static_paid=sum(op in (48,49,50) for op,*_ in g),
        instructions=len(g),raw_sha256=hashlib.sha256(raw).hexdigest(),
        applicability='value map with coefficients retained' if mode!='phase_only' else 'product has only the specified classical-mask phase observer')
    return (g if raw_tape else km.Circuit.from_file(io.BytesIO(raw),format='kmb')),info

def phase_target(n):
    gates=[(144,(12*(2*n+j)+k,),0,12*j+k) for j in range(n) for k in range(12)]
    gates += [(17,(899,),0,0),(17,(899,),0,0),
              (66,(),12*n+13,0),(66,(),12*n+13,0)]
    return km.Circuit.from_file(io.BytesIO(serialize(gates,900,12*n+14)),format='kmb')
