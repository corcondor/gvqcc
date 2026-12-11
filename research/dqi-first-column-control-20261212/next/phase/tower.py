"""Coherent 884Q version using the GF(8) norm of a GF(64) value.
Uses phase.py for the additive evaluation tree, tensor and binary writer.
"""
import sys
sys.dont_write_bytecode=True
import phase as p
from phase import (m,EX,LG,theta,delta,K,F,fi,ki,coords,compose,linear_map,
                   inverse,power,bits,xor,form,X,cx,cc,block,linprod,T6)
import time,json
from pathlib import Path
HERE=Path(__file__).resolve().parent
h=EX[585] # order 7
L=[1,h,m(h,h)]
eta=next(t for t in sorted(ki) if t^power(t,8)==1)
epsilon=m(eta,eta)^eta
H=L+[m(eta,l) for l in L]
li,hi=coords(L),coords(H)
assert set(hi)==set(ki) and epsilon in li

def tensor3():
    # xy over GF(8), three diagonal products and three off-diagonal sums.
    for i in range(3):
        yield 1<<i,li[m(L[i],xor(L))]
        for j in range(i):
            yield (1<<i)|(1<<j),li[m(L[i],L[j])]
T3=list(tensor3())
for i in range(3):
    for j in range(3):
        assert xor(out for mask,out in T3 if mask&(1<<i) and mask&(1<<j))==li[m(L[i],L[j])]

def scalar_add(matrix,s,d):
    return [cx(s+i,d+j) for i,c in enumerate(matrix) for j in bits(c)]
def rep(start,target,source):
    rows=[p.dual(1<<j,[target[x] for x in source]) for j in range(len(source))]
    return [cx(start+i,start+j) for i,j in linear_map(rows)]

def multiply(a,b,z):
    # Karatsuba on the quadratic extension over GF(64); z starts clean.
    out=linprod(a,b,z)
    out.extend(cx(z+i,z+6+i) for i in range(6))
    for mask,v in T6:
        out.extend(block(form(a+6,mask),form(b+6,mask),form(z,ki[m(delta,compose(K,v))])))
    switch=[cx(x+i+6,x+i) for x in [a,b] for i in range(6)]
    return out+switch+linprod(a,b,z+6)+switch[::-1]

def core():
    R=list(range(840,851))
    z,n,v,t,b,r=851,863,869,872,875,878
    root=[X(i) for i in range(12)]+[cc(0,1,R[0])]+[cc(R[i-1],i+1,R[i]) for i in range(1,11)]
    product=multiply(12,420,z)
    norm=linprod(z,z+6,n)
    norm+=scalar_add([ki[m(k,k)] for k in K],z,n)
    norm+=scalar_add([ki[m(delta,m(k,k))] for k in K],z+6,n)
    norm+=rep(n,hi,K)
    norm3=[op for mask,w in T3 for op in block(form(n,mask),form(n+3,mask),form(v,w))]
    norm3+=scalar_add([li[m(k,k)] for k in L],n,v)
    norm3+=scalar_add([li[m(epsilon,m(k,k))] for k in L],n+3,v)
    # t = v^6 from the three linear and three quadratic ANF coefficients.
    inv=scalar_add([li[power(l,6)] for l in L],v,t)
    for i in range(3):
        for j in range(i):
            out=li[power(L[i]^L[j],6)^power(L[i],6)^power(L[j],6)]
            inv.extend(block((v+i,),(v+j,),form(t,out)))
    gate=[cc(R[-1],t+i,b+i) for i in range(3)]
    # r = n^8 b. In GF(8) x GF(8) coordinates the conjugate is (n0+n1,n1).
    sw=[cx(n+3+i,n+i) for i in range(3)]
    times=sw+[op for u in (0,3) for mask,w in T3
              for op in block(form(n+u,mask),form(b,mask),form(r+u,w))]+sw
    parts=dict(root=root,z=product,norm=norm,subfield_norm=norm3,
               inverse_GF8=inv,gate=gate,masked_inverse=times)
    ops=[]; report={}
    for name,gates in parts.items():
        report[name]=dict(ops=2*len(gates),ccx=2*sum(t[0]==49 for t in gates))
        ops+=gates
    return ops,report

def phase(x):
    z,r=851,878
    invx2=inverse(m(x,x));offset=12*LG[x]
    for i,f in enumerate(F):
        cf=m(power(f,64),invx2)
        for j,k in enumerate(H):
            for t in bits(m(cf,k)):yield (160,z+i,r+j,offset+t)

def build():
    st=time.monotonic()
    w=p.Writer(); c,budget=core(); pre=p.prelude();rev=c[::-1]
    w.emit(pre)
    def walk(k,start,end):
        last=0;stride=1<<(k-1)
        for x in range(start,end,stride):
            w.emit(p.step(k,x^last));last=x
            if k>1:walk(k-1,x,x+stride)
            elif x:
                r=p.step(0,x)
                w.emit(r);w.emit(c);w.emit(phase(x));w.emit(rev);w.emit(r[::-1])
        w.emit(p.step(k,last))
    walk(5,0,4096)
    w.emit(pre[::-1])
    info=w.finish(HERE/'tower_phase.kmb',884)
    assert sum(v['ccx'] for v in budget.values())*4095==info['paid']
    info['roundtrip_per_point']=budget
    print('build',time.monotonic()-st,info,flush=True)
    (HERE/'tower_build.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':build()
