"""Confluent Padé transform. No classical input, measurements or data-dependent compilation."""
from pathlib import Path
from collections import Counter
import sys,struct,hashlib,json,io
from array import array
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'phase'))
from phase import T6,T12,fi,ki,delta,m,F,K,dual,bits,linear_map,block,linprod,form,power,Writer
import numpy as np
import kickmix as km
import verify_submission_dqi as vd
H=struct.Struct('<16s4I9Q')
P=struct.Struct('<QQ')
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def summary(p):
    c=km.Circuit.from_file(str(p),format='kmb')
    vd.validate_registers(c,vd.ProblemSpecDQI.benchmark_instance())
    return dict(file=p.name,Q=c.num_qubits,bits=c.num_bits,ops=len(c),paid=c.operation_statistics().num_toffoli_like,
                counts=dict(c.operation_statistics()),bytes=p.stat().st_size,sha256=sha(p),canonical=vd._circuit_sha256(c)==sha(p))
def merge(w,width,stage,file,full):
    o,a,_,_,d,_,f,g,h=w.cols[1:]
    sizes=[len(o),len(a),len(d),len(f),len(g),len(h),0,0,0]
    with open(stage,'rb') as r,open(file,'wb') as out:
        head=list(H.unpack(r.read(H.size)))
        assert head[1]==2 and head[2]<=889 and head[3]>=49140 and head[4]==4165
        head[2]=width
        if not full:head[3]=49140
        for j,num in enumerate(sizes):head[j+5]=num*2+head[j+5] if full else num
        out.write(H.pack(*head))
        def packet(k):
            t,size=P.unpack(r.read(16));assert t==k
            b=r.read(size);assert len(b)==size
            return b
        for _ in range(head[4]):
            b=packet(0);out.write(P.pack(0,len(b)));out.write(b)
        for i in range(1,10):
            v=w.cols[i]
            mid=packet(i) if full else b''
            L=len(v)*(1 if i==1 else 4)
            out.write(P.pack(i,len(mid)+L*(2 if full else 1)))
            out.write(v)
            if full:
                out.write(mid);out.write(v[::-1])
        out.write(P.pack(10,0)+P.pack(11,8)+bytes(8))
def basis():
    return linear_map([dual(1<<j,[fi[1<<k] for k in range(12)]) for j in range(12)])
def template(u=1,v=1):
    aa=[fi[power(x,u)] for x in F];bb=[fi[power(x,v)] for x in F]
    return [op for mask,z in T12 for op in block(form(0,dual(mask,aa)),form(12,dual(mask,bb)),form(24,z))]
MUL=template()
def inv_template():
    # Inputs 0..11, clean 12..47. For z=a+theta*b, norm=a²+ab+delta*b².
    n,t,s,u=12,18,24,30
    G=linprod(0,6,n)
    for i,k in enumerate(K):
        for j in bits(ki[m(k,k)]):G.append((33,i,n+j))
        for j in bits(ki[m(delta,m(k,k))]):G.append((33,i+6,n+j))
    G+=linprod(n,n,t,1,2)+linprod(t,t,s,1,4)+linprod(s,n,u,2,1)
    G+=linprod(6,u,42,1,2)+linprod(0,u,36,1,2)+[(33,42+i,36+i) for i in range(6)]
    return G
INV=inv_template()
class Build(Writer):
    def __init__(self):
        super().__init__()
        self.end=840
        self.tmp=self.alloc(49)
        self.detailed=Counter();self.numproducts=Counter()
    def alloc(self,n):
        start=self.end;self.end+=n
        return list(range(start,self.end))
    def words(self,n):return [self.alloc(12) for _ in range(n)]
    def X(self,a):
        q=self.cols;q[1].append(17);q[7].append(a)
    def two(self,x,y,op=33):
        assert x!=y
        q=self.cols;q[1].append(op);q[5].append(x);q[6].append(y)
    def three(self,x,y,z,op=49):
        assert x!=y and y!=z and x!=z
        q=self.cols;q[1].append(op);q[2].append(x);q[3].append(y);q[4].append(z)
    def apply(self,template,table):
        _,o,a,b,c,d,e,*_=self.cols
        for t in template:
            o.append(t[0])
            if t[0]==33:d.append(table[t[1]]);e.append(table[t[2]])
            else:a.append(table[t[1]]);b.append(table[t[2]]);c.append(table[t[3]])
    def mul(self,x,y,z,key):
        self.apply(MUL,x+y+z);self.numproducts[key]+=1
    def charge(self,key):
        paid=len(self.cols[2]);self.detailed[key]+=paid-sum(self.detailed.values())
    def div(self,x,y):
        # quotient x <- x/y, y nonzero. Scratch t and norm chain clear on exit.
        z=self.tmp[:36];t=self.tmp[36:48]
        self.apply(INV,y+z)
        self.mul(x,z[24:],t,'division')
        self.apply(INV[::-1],y+z)
        self.mul(t,y,x,'division')
        for i,j in zip(x,t):self.two(i,j,34)
    def mc(self,A,target):
        if len(A)==0:self.X(target);return
        if len(A)==1:self.two(A[0],target);return
        seq=[];u=A[0]
        for i,c in enumerate(A[1:-1]):
            seq.append((u,c,self.tmp[i]));u=self.tmp[i]
        for gate in seq:self.three(*gate)
        self.three(u,A[-1],target)
        for gate in reversed(seq):self.three(*gate)
    def pattern(self,A,mask,t):
        flips=[v for j,v in enumerate(A) if not (mask>>j)&1]
        for v in flips:self.X(v)
        self.mc(A,t)
        for v in flips:self.X(v)
    def less(self,A,limit,t):
        for j in bits(limit):
            self.pattern(A[j:],(limit>>j)^1,t)
    def choose(self,u,v,l,k,p):
        # inv=True if v=0 or (u!=0 and v!=0 and l<=floor(k/2))
        a,b,c=self.tmp[-3:]
        self.pattern(u,0,a);self.pattern(v,0,b);self.less(l,k//2+1,c)
        self.two(b,p);self.X(a);self.X(b);self.mc([a,b,c],p);self.X(b);self.X(a)
        self.less(l,k//2+1,c);self.pattern(v,0,b);self.pattern(u,0,a)
        for j in range(5,-1,-1):self.mc([p]+l[:j],l[j])
    def swaprows(self,p,a,b):
        for u,v in zip(a,b,strict=True):
            for i,j in zip(u,v):self.three(p,i,j,50)
    def move(self,a,t,p=None):
        # Cyclic shift by t words via permutation cycles.
        seen=set();n=len(a)
        for i in range(n):
            if i in seen:continue
            j=(i+t)%n
            while j!=i:
                seen.add(j)
                for x,y in zip(a[i],a[j]):
                    if p is None:self.two(x,y,34)
                    else:self.three(p,x,y,50)
                j=(j+t)%n
    def build(self):
        s=[list(range(12*i,12*i+12)) for i in range(70)]
        r=s[::-1];z=self.words(70)
        d=self.words(36);a=self.words(36)
        l=self.alloc(6);pivots=self.alloc(70)
        for w in r:
            for i,j in basis():self.two(w[i],w[j])
        self.X(z[0][0]);self.X(d[0][0])
        for k,p in enumerate(pivots):
            n=min(36,k+1);nn=min(36,k+2)
            self.choose(r[0],z[0],l,k,p);self.charge('pivot_and_degree')
            self.swaprows(p,r,z);self.swaprows(p,d[:n],a[:n]);self.charge('row_exchanges')
            c=r[0];self.div(c,z[0]);self.charge('division')
            for i in range(1,len(r)):self.mul(c,z[i],r[i],'residual')
            self.charge('residual')
            for i in range(n):self.mul(c,a[i],d[i],'first_column')
            self.charge('first_column')
            self.move(a[:nn],1)
            r=r[1:];z=z[:-1]
            self.swaprows(p,r,z);self.swaprows(p,d[:nn],a[:nn]);self.charge('row_exchanges')
        d=d[1:]+d[:1]  # left by 35
        for i,q in enumerate(l):
            self.move(d,-(1<<i),q);self.move(a,1<<i,q)
        self.charge('align')
        for w,r in zip(d[:35]+a[:35],s):
            for i,j in reversed(basis()):self.two(w[i],w[j])
            for i,j in zip(w,r):self.two(i,j,34)
def main():
    w=Build();w.build()
    print(w.end,w.detailed,w.numproducts,flush=True)
    stage=HERE.parent/'phase'/'bezout_phase.kmb'
    info=dict(prefix_paid_by_step=w.detailed,field_products=w.numproducts,phase=sha(stage))
    for name in ('prefix','full'):
        path=HERE/(name+'.kmb')
        merge(w,w.end,stage,path,name=='full')
        info[name]=summary(path);print(info[name],flush=True)
        (HERE/'decoder.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':main()
