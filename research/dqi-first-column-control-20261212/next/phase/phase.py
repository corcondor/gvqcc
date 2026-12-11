"""Emit a coherent phase KMB for 35 D* coefficients and 35 C coefficients.
Input names S0..S69 reserve the widths used when inserted into the decoder.
This standalone stage does not accept raw syndrome data.
"""
import sys, struct, hashlib, json, math, collections, functools, time
from pathlib import Path
from array import array
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'dqi'))
import audit as a
from audit import m, EX, LG, prod, value, inverse
cache=functools.lru_cache(None)
def bits(mask):
    while mask:
        t=mask & -mask
        yield t.bit_length()-1
        mask ^= t
def xor(items):
    z=0
    for t in items:z^=t
    return z
def power(x,k):
    return EX[(LG[x]*k)%4095] if x else int(k==0)
def coords(basis):
    v=[xor(basis[i] for i in bits(j)) for j in range(1<<len(basis))]
    assert len(set(v))==len(v)
    return {x:i for i,x in enumerate(v)}
def compose(uv,t):return xor(uv[i] for i in bits(t))
# GF(4) < GF(64) < GF(4096); theta^2 = theta + delta.
w=EX[1365]; g=EX[65]
theta=next(t for t in range(2,4096) if t^power(t,64)==1)
delta=m(theta,theta)^theta
K=[1,w,g,m(g,w),m(g,g),m(m(g,g),w)]
F=K+[m(theta,k) for k in K]
ki,fi=coords(K),coords(F)
assert delta in ki and all(fi[x]==ki[x] for x in K)
# Product over GF(64) by evaluating a degree-2 polynomial over GF(4).
# Five evaluation points times three binary products per GF(4) multiplication.
def field6():
    for t in [0,1,w,w^1,None]:
        c=[0,0,1] if t is None else [1,t,m(t,t)]
        L=power(g,4)^g if t is None else prodv(g^r for r in (0,1,w,w^1) if t!=r)
        masks=[0,0]
        for i in range(6):
            z=m(c[i//2],[1,w][i%2])
            for j in range(2):
                if z in ((1,w^1) if j==0 else (w,w^1)):masks[j]^=1<<i
        u,v=masks
        for mask,beta in [(u,w^1),(v,1),(u^v,w)]:
            yield mask,ki[m(L,beta)]
def prodv(v):
    r=1
    for x in v:r=m(r,x)
    return r
T6=list(field6())
T12=[]
for mask,z in T6:
    for u,beta in [(mask,theta^1),(mask<<6,delta),(mask|(mask<<6),theta)]:
        T12.append((u,fi[m(compose(K,z),beta)]))
def check_tensor():
    for tensor,basis in [(T6,K),(T12,F)]:
        for i in range(len(basis)):
            for j in range(len(basis)):
                z=xor(v for h,v in tensor if h&(1<<i) and h&(1<<j))
                assert compose(basis,z)==m(basis[i],basis[j])
check_tensor()
def X(t):return (17,t)
def cx(a,b):return (33,a,b)
def cc(a,b,c):return (49,a,b,c)
def pivot(form):
    # Compute a linear form on the first source wire.
    a,*rest=form
    return a,[cx(t,a) for t in rest]
def form(start,mask):return tuple(start+i for i in bits(mask))
def pair(a,b):
    x,h=pivot(a)
    if x in b:
        b=tuple(sorted(set(b)^set(a[1:])))
    if b==(x,):return x,x,h
    y=next(i for i in b if i!=x)
    return x,y,h+[cx(t,y) for t in b if t!=y]
def block(a,b,v):
    x,y,h=pair(a,b)
    z,*targets=v
    h.extend(cx(z,p) for p in targets)
    return h+[cc(x,y,z) if x!=y else cx(x,z)]+h[::-1]
def masks6(exp):
    return [ki[power(x,exp)] for x in K]
def dual(mask,cols):
    return sum(((mask&col).bit_count()%2)<<i for i,col in enumerate(cols))
def linprod(l,r,d,u=1,v=1):
    # d ^= l^u * r^v where the exponentiations are binary-linear Frobenius maps.
    lu,rv=masks6(u),masks6(v)
    return [op for mask,z in T6 for op in block(form(l,dual(mask,lu)),form(r,dual(mask,rv)),form(d,z))]
def core():
    # Layout: root partials 840..846 and 883..886; z 847..858;
    # norm and powers 859..882; root-gated n^31 at 883..888.
    R=list(range(840,846))+list(range(883,887))+[846]
    z,n,t,s,u,b=847,859,865,871,877,883
    ladder=[cc(0,1,R[0])]+[cc(R[i-1],i+1,R[i]) for i in range(1,11)]
    root=[X(i) for i in range(12)]+ladder+ladder[-2:-6:-1]
    # D*'(x) is at q12, C(x) at q420.
    product=[op for mask,out in T12 for op in block(form(12,mask),form(420,mask),form(z,out))]
    norm=linprod(z,z+6,n)
    for i,k in enumerate(K):
        for j in bits(ki[m(k,k)]):norm.append(cx(z+i,n+j))
        for j in bits(ki[m(delta,m(k,k))]):norm.append(cx(z+6+i,n+j))
    power3=linprod(n,n,t,1,2)
    power15=linprod(t,t,s,1,4)
    power31=linprod(s,n,u,2,1)
    gate=[cc(R[-1],u+i,b+i) for i in range(6)]
    components=dict(root=root,field_product=product,norm=norm,n3=power3,n15=power15,n31=power31,gate=gate)
    ops=[]
    for name,gates in components.items():
        print(name,len(gates),2*sum(t[0]==49 for t in gates),flush=True)
        ops+=gates
    return ops
def linear_map(rows):
    # Differential basis conversion in place.
    mat=rows[:]; ops=[]
    for i in range(len(mat)):
        mask=1<<i
        if not (mat[i]&mask):
            j=next(j for j in range(i+1,len(mat)) if mat[j]&mask)
            mat[i]^=mat[j];ops.append((j,i))
        for j in range(len(mat)):
            if i!=j and mat[j]&mask:mat[j]^=mat[i];ops.append((i,j))
    assert mat==[1<<i for i in range(len(mat))]
    return ops[::-1]
@cache
def scalar(c):
    return [(i,j) for i,k in enumerate(F) for j in bits(fi[m(c,k)])]
def addscalar(i,j,c):
    if not c:return []
    return [cx(12*i+t,12*j+v) for t,v in scalar(c)]
def mulpoly(f,g):
    r=[0]*(len(f)+len(g)-1)
    for i,t in enumerate(f):
        for j,u in enumerate(g):r[i+j]^=m(t,u)
    return r
# Basis B_k = product of factors indexed by bits of k. All factors except
# X are squares; lambda_i is constant on x+[0,2^(i-1)) as an additive coset.
lambdas=[[0,1]]+[mulpoly(prod(range(1<<(i-1))),prod(range(1<<(i-1)))) for i in range(1,6)]
def prelude():
    rows=[dual(1<<j,[fi[1<<k] for k in range(12)]) for j in range(12)]
    tab=linear_map(rows)
    ops=[cx(12*i+p,12*i+q) for i in range(70) for p,q in tab]
    for i in range(35,0,-1):
        poly=[1]
        for j in bits(i):poly=mulpoly(poly,lambdas[j])
        assert len(poly)==i+1 and poly[i]==1
        for j,c in enumerate(poly[:-1]):
            if i==35:ops.extend(X(12*j+t) for t in bits(fi[c]))
            elif c:ops.extend(addscalar(i,j,c)+addscalar(35+i,35+j,c))
    return ops
def step(k,x):
    c=value(lambdas[k],x)
    limit=1<<k; h=limit*2
    lo=limit
    out=[]
    for i in range(lo,min(h,36)):
        if i==35:out.extend(X((i-lo)*12+t) for t in bits(fi[c]))
        else:out.extend(addscalar(i,i-lo,c)+addscalar(i+35,i-lo+35,c))
    return out
def phase(x):
    # Implement <M_j, z^64 * n^62 / x^2> iff the root flag is set.
    # b contains the gated n^31.  Its square map is folded into the mask.
    z,b=847,883
    invx2=inverse(m(x,x)); offset=12*LG[x]
    out=[]
    for i,f in enumerate(F):
        cf=m(power(f,64),invx2)
        for j,k in enumerate(K):
            val=m(cf,m(k,k))
            for t in bits(val):out.append((160,z+i,b+j,offset+t))
    return out

class Writer:
    """Packet writer for KickMix binary v2, streaming columns to packed arrays."""
    def __init__(self):
        self.cols=[None,bytearray()]+[array('I') for _ in range(8)]
        assert self.cols[2].itemsize==4 and sys.byteorder=='little'
        self.n=collections.Counter()
    def emit(self,ops):
        _,op,a,b,c,d,e,f,g,h=self.cols
        for row in ops:
            k=row[0];op.append(k)
            if k==33:
                d.append(row[1]);e.append(row[2])
            elif k==49:
                a.append(row[1]);b.append(row[2]);c.append(row[3])
            elif k==17:f.append(row[1])
            elif k==144:f.append(row[1]);h.append(row[2])
            elif k==80:f.append(row[1]);g.append(row[2])
            elif k==64:g.append(row[1])
            elif k==160:
                d.append(row[1]);e.append(row[2]);h.append(row[3])
            else:raise ValueError(row)
    def finish(self,dest,Q=889,B=49140):
        _,o,a,b,c,d,e,f,g,h=self.cols
        head=(len(o),len(a),len(d),len(f),len(g),len(h),0,0,0)
        with dest.open('wb') as w:
            w.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'))
            w.write(struct.pack('<4I9Q',2,Q,B,4165,*head))
            def packet(k,data):
                w.write(struct.pack('<QQ',k,len(data)));w.write(data)
            for typ,n in [('S',70),('E',4095)]:
                for i in range(n):
                    name=(typ+str(i)).encode()
                    bits=[(12*i+j) | (0x80000000 if typ=='S' else 0) for j in range(12)]
                    packet(0,struct.pack('<II',len(name),12)+name+struct.pack('<12I',*bits))
            for k in range(1,10):packet(k,memoryview(self.cols[k]).cast('B'))
            packet(10,b'');packet(11,bytes(8))
        with dest.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
        return dict(ops=len(o),paid=len(a),Q=Q,bits=B,counts=dict(CX=o.count(33),X=o.count(17),CCX=o.count(49),CZ_conditioned=o.count(160)),bytes=dest.stat().st_size,sha256=sha)

def build():
    st=time.monotonic()
    w=Writer(); c=core(); p=prelude();rev=c[::-1]
    w.emit(p)
    def walk(k,start,end):
        last=0
        stride=1<<max(0,k-1)
        for x in range(start,end,stride):
            w.emit(step(k,x^last));last=x
            if k>1:walk(k-1,x,x+stride)
            elif x:
                r=step(0,x)
                w.emit(r);w.emit(c);w.emit(phase(x));w.emit(rev);w.emit(r[::-1])
        w.emit(step(k,last))
    walk(5,0,4096)
    w.emit(p[::-1])
    info=w.finish(HERE/'bezout_phase.kmb')
    print('build',time.monotonic()-st,info,flush=True)
    (HERE/'phase_build.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':build()
