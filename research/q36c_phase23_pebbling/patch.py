# SPDX-License-Identifier: Apache-2.0
# Public donor: Konrad / Syed Asad Ali et al. Original NOTICE must be retained.
import hashlib,mmap,struct,sys
from collections import Counter
from fractions import Fraction
import numpy as np

lo,hi=115938925,115939175
L=[2,5,7,44,54,69,72,81,83,97,112,115,121,156,179,189,215,232,243,276,277,280,359]
C=[103,131,210,217,328,347]
plan=[2,3,4,5,6,-5,-4,-3,-2,7,8,9,10,11,-10,-9,-8,-7,12,13,14,15,-14,-13,-12,16,17,18,-17,-16,19,20,-19,21,0,-21,-20,-18,-15,-11,-6]
rows=[]
def emit(o,a=0,b=0,t=0,bit=0,c=0):rows.append((o,a,b,t,bit,c))
def phase(terms,free,p=None,depth=0):
    n=len(terms)
    if n==1:emit(16,terms[0]);return
    if n==2:emit(32,*terms);return
    if n==3:emit(48,*terms);return
    if p is None:p=list(range(2,n-1))+[0]+list(range(-(n-2),-1))
    live={1:terms[0]};free=sorted(free)
    for j in p:
        if j>0:
            w=free.pop(0);emit(49,live[j-1],terms[j-1],w);live[j]=w
        elif j<0:
            j=-j;w=live.pop(j);i=max(a for a in live if a<j);coin=691866+depth
            emit(80,w,bit=coin);free.append(w);free.sort();emit(129,c=coin)
            phase([live[i]]+terms[i:j],free.copy(),depth=depth+1);emit(1)
        elif n-1 in live:emit(32,live[n-1],terms[-1])
        else:emit(48,live[n-2],*terms[-2:])
    assert list(live)==[1]
for w in L:emit(17,w)
phase(L,C,plan)
for w in reversed(L):emit(17,w)
assert len(rows)==192
def prod(*terms):
    if any(t is None for t in terms):return None
    a=frozenset.union(frozenset(),*terms)
    return None if any(-x in a for x in a) else a
def verify(rr):
    q={i:None if i in C else frozenset({i+1}) for i in range(900)}
    init=q.copy();scope=[];pol=set();coin={};n=1001;paid=Fraction(0);hmr=0
    def guard(c):return frozenset({coin[c]})
    def add(v,c=None):
        a=prod(v,*[g for g,_ in scope],*([guard(c)] if c is not None else []))
        if a is not None:pol.symmetric_difference_update({a})
    for o,a,b,t,bit,c in rr:
        op=o&127;g=c if o&128 else None
        if op==1:
            if g is not None:scope.append((guard(g),q.copy()))
            else:_,entry=scope.pop();assert q==entry
            continue
        if op in (48,49):paid+=Fraction(1,2**(len(scope)+(g is not None)))
        if op==17:
            assert g is None and q[a] is not None and len(q[a])==1
            q[a]=frozenset({-next(iter(q[a]))})
        elif op==49:
            assert g is None and q[t] is None;q[t]=prod(q[a],q[b])
        elif op==48:add(prod(q[a],q[b],q[t]),g)
        elif op==32:add(prod(q[a],q[b]),g)
        elif op==16:add(q[a],g)
        elif op==80:
            assert g is None and a in C;coin[bit]=n;n+=1;hmr+=1;add(q[a],bit);q[a]=None
        elif op==18:assert q[a] is None and g is None
        else:raise ValueError(op)
    assert not scope and q==init and pol=={frozenset(-w-1 for w in L)}
    return paid,hmr
def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
src,dst=sys.argv[1:3]
assert sha(src)=='3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'
with open(src,'rb') as f:
    mm=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
    version,Q,B,nreg=struct.unpack_from('<4I',mm,16)
    assert (version,Q,B)==(2,900,691866)
    counts=list(struct.unpack_from('<9Q',mm,32));pack=[];p=104
    while p<len(mm):
        t,n=struct.unpack_from('<QQ',mm,p);p+=16;pack.append((t,p,n));p+=n
    loc={t:(p,n) for t,p,n in pack if t}
    ops=np.frombuffer(mm,dtype=np.uint8,count=counts[0],offset=loc[1][0])
    def ix(k):
        s=ops[:k];typ=(s&48)>>4
        return [0,k,*[int(np.count_nonzero(typ==3))]*3,*[int(np.count_nonzero(typ==2))]*2,int(np.count_nonzero(typ==1)),int(np.count_nonzero(((s&64)!=0)&((s&127)!=6)&((s&127)!=7))),int(np.count_nonzero(s&128))]
    a,z=ix(lo),ix(hi)
    idx=a.copy()
    def read(j):
        v=struct.unpack_from('<I',mm,loc[j][0]+4*idx[j])[0];idx[j]+=1;return v
    old=[]
    for o in ops[lo:hi]:
        o=int(o);n=(o&48)>>4;u=v=w=bit=c=0
        if n==3:u,v,w=read(2),read(3),read(4)
        elif n==2:u,v=read(5),read(6)
        elif n==1:u=read(7)
        if o&64 and (o&127) not in (6,7):bit=read(8)
        if o&128:c=read(9)
        old.append((o,u,v,w,bit,c))
    assert verify(old)==(Fraction(57,2),31)
    assert verify(rows)==(Fraction(28),29)
    ins=[bytearray() for _ in range(10)]
    def put(j,x):ins[j]+=struct.pack('<I',x)
    for o,u,v,w,bit,c in rows:
        ins[1].append(o);n=(o&48)>>4
        if n==3:put(2,u);put(3,v);put(4,w)
        elif n==2:put(5,u);put(6,v)
        elif n==1:put(7,u)
        if o&64 and (o&127) not in (6,7):put(8,bit)
        if o&128:put(9,c)
    lens={j:loc[j][1]-(z[j]-a[j])*(1 if j==1 else 4)+len(ins[j]) for j in range(1,10)}
    counts[:6]=[lens[1],lens[2]//4,lens[5]//4,lens[7]//4,lens[8]//4,lens[9]//4]
    with open(dst,'wb') as out:
        out.write(mm[:16]);out.write(struct.pack('<4I',2,900,691868,nreg));out.write(struct.pack('<9Q',*counts))
        def write_range(p,n):
            for j in range(p,p+n,4*1024*1024):out.write(mm[j:min(p+n,j+4*1024*1024)])
        for t,p,n in pack:
            out.write(struct.pack('<QQ',t,lens[t] if 1<=t<=9 else n))
            if 1<=t<=9:
                s=1 if t==1 else 4;write_range(p,a[t]*s);out.write(ins[t]);write_range(p+z[t]*s,n-z[t]*s)
            else:write_range(p,n)
assert sha(dst)=='be79eb8857babf069b465274271ff4e903feb8ba45c64947751f7da1871dc396'
print('Exact full KMB hash verified; 900Q; branch expected paid 28.5 -> 28; HMR 31 -> 29')
