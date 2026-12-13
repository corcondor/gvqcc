#!/usr/bin/env python3
"""Joint product/observer/measurement-phase synthesis on the exact 1420.5 parent.
Research only; a sampled witness is not an adopted circuit.
Original circuit builder: Syed Asad Ali; see NOTICE and LICENSE.txt.
"""
from dataclasses import dataclass
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from collections import Counter, defaultdict
import argparse, hashlib, json, struct, time, sys
import numpy as np

D=Path(__file__).resolve().parent
P=D/'parent.kmb'
SHA='be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d'
N=3133452
H=struct.Struct('<4I9Q')
W={0:(),1:(7,),2:(5,6),3:(2,3,4)}
@dataclass(frozen=True)
class Op:
    raw:int
    wires:tuple=()
    measurement:int|None=None
    condition:int|None=None
class Circuit:
    def __init__(self,b):
        self.prefix=b[:16];self.header=list(H.unpack_from(b,16));self.sections={};off=16+H.size
        while off<len(b):
            k,n=struct.unpack_from('<QQ',b,off);off+=16;self.sections[k]=b[off:off+n];off+=n
        cols={i:iter(struct.unpack('<'+'I'*(len(self.sections[i])//4),self.sections[i])) for i in range(2,10)}
        self.ops=[Op(r,tuple(next(cols[i]) for i in W[(r>>4)&3]),next(cols[8]) if r&64 else None,next(cols[9]) if r&128 else None) for r in self.sections[1]]
        assert len(self.ops)==self.header[4] and all(next(c,None) is None for c in cols.values())
    def encode(self):
        cols={i:bytearray() for i in range(1,10)}
        for o in self.ops:
            cols[1].append(o.raw)
            for i,w in zip(W[(o.raw>>4)&3],o.wires): cols[i]+=struct.pack('<I',w)
            if o.raw&64:cols[8]+=struct.pack('<I',o.measurement)
            if o.raw&128:cols[9]+=struct.pack('<I',o.condition)
        h=self.header[:];h[4]=len(self.ops)
        for i,j in [(5,2),(6,5),(7,7),(8,8),(9,9)]:h[i]=len(cols[j])//4
        return self.prefix+H.pack(*h)+b''.join(struct.pack('<QQ',i,len(cols.get(i,v)))+cols.get(i,v) for i,v in self.sections.items())
def parent():
    b=P.read_bytes();assert hashlib.sha256(b).hexdigest()==SHA
    c=Circuit(b);assert c.encode()==b and c.header[1]==36
    return c
def pack(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
def trace(c,xs,seed,cuts):
    n=len(xs);one=(1<<n)-1;rng=np.random.default_rng(seed);q=[pack(xs>>j&1) for j in range(22)]+[0]*14;b=[0]*c.header[2];stack=[one];snap={}
    last=max(cuts)
    for i,o in enumerate(c.ops):
        if i in cuts:snap[i]=(q[:],len(stack))
        if i>=last:break
        k=o.raw&127;w=o.wires;g=stack[-1]
        if o.condition is not None:g&=b[o.condition&0x7fffffff]^(one if o.condition>>31 else 0)
        if k==1:
            if o.condition is None:stack.pop()
            else:stack.append(g)
        elif not g:continue
        elif k==17:q[w[0]]^=g
        elif k==33:q[w[1]]^=g&q[w[0]]
        elif k==49:q[w[2]]^=g&q[w[0]]&q[w[1]]
        elif k in (34,50):
            a,d=w[-2:];v=g&(q[a]^q[d]);v=v&q[w[0]] if k==50 else v;q[a]^=v;q[d]^=v
        elif k==80:
            coin=0 if seed==0 else int.from_bytes(rng.bytes((n+7)//8),'little')&one
            b[o.measurement]=(b[o.measurement]&~g)|(coin&g);q[w[0]]&=~g
        elif k in (64,65,66):
            if k==66:b[o.measurement]^=g
            else:b[o.measurement]=(b[o.measurement]&~g)|(g if k==65 else 0)
        elif k in (0,16,19,32,48):pass
        else:raise ValueError(k)
    return snap
def basis(vs):
    d={}
    for i,v in enumerate(vs):
        m=1<<i
        while v:
            p=v.bit_length()-1
            if p not in d:d[p]=(v,m);break
            z,c=d[p];v^=z;m^=c
    return d
def solve(d,v):
    m=0
    while v:
        p=v.bit_length()-1
        if p not in d:return None
        z,c=d[p];v^=z;m^=c
    return m
def rem(d,v):
    for p in sorted(d,reverse=True):
        if v>>p&1:v^=d[p][0]
    return v
def lincomb(v,m):
    a=0
    while m:
        j=(m&-m).bit_length()-1;a^=v[j];m^=1<<j
    return a
def affine(v,indices,one):
    out=0
    for j in indices:out^=one if j==-1 else v[j]
    return out
def kernel(cols):
    d={};out=[]
    for i,v in enumerate(cols):
        m=1<<i
        while v:
            p=v.bit_length()-1
            if p not in d:d[p]=(v,m);break
            z,a=d[p];v^=z;m^=a
        if not v:out.append(m)
    return out
def canon(d):
    rows=[]
    for p in sorted(d):
        r=d[p][0]
        for z in rows:
            if r>>(z.bit_length()-1)&1:r^=z
        rows.append(r)
    return tuple(rows)
def temporal(c,xs,stop,early=True):
    n=len(xs);one=(1<<n)-1
    cuts=sorted({13566,13575,13588,13617}|{i for i in range(13615,min(stop,len(c.ops))) if c.ops[i].raw&127 in (49,80,48,19,50) or c.ops[i-1].raw&127 in (49,80,48,19,50)})
    s=trace(c,xs,0,cuts);s2=trace(c,xs,7123,cuts);s3=trace(c,xs,4233,cuts)
    v=s[13566][0];T=s[13575][0][9];Y=v[11]
    d={};terms=[];prev=None;seen=set()
    def add(val,term):
        if not val or val in seen:return
        seen.add(val);r=val;coeff=1<<len(terms)
        while r:
            p=r.bit_length()-1
            if p not in d:d[p]=(r,coeff);terms.append(term);return
            a,b=d[p];r^=a;coeff^=b
    def collect(w,i):
        nonlocal prev
        changed=[j for j in range(36) if prev is None or w[j]!=prev[j]]
        if prev is None:add(one,(i,))
        for j in changed:
            add(w[j],(i,j))
            for k in range(36):
                if j!=k:add(w[j]&w[k],(i,min(j,k),max(j,k)))
        prev=w[:]
    count=0
    for i in cuts:
        if i<13588 or (13588<i<13615):continue
        w=s[i][0]
        if i==13588:w=w[:];w[9]=0
        elif s[i][1]!=1 or w!=s2[i][0] or w!=s3[i][0]:continue
        collect(w,i);count+=1
        if count%25==0:print('cuts',count,'rank',len(d),'i',i,flush=True)
        if early and solve(d,T) is not None:break
    print('temporal',count,'rank',len(d),'distinct',len(seen),flush=True)
    return v,T,Y,terms,d,count
def direct_row(terms,d,T,count):
    sol=solve(d,T)
    if sol is None:return None
    return dict(u=[30,19,8],v=[7,8,2],M=[11],H=[8],J=[],phase=[terms[i] for i in range(len(terms)) if sol>>i&1],cuts=count,rank=len(d))
def check(c,row,seed=0):
    cuts={13566,13575,13588}|{t[0] for t in row['phase']}
    bad=[];total=0
    for lo in range(1,N+1,262144):
        xs=np.arange(lo,min(lo+262144,N+1),dtype=np.uint32);one=(1<<len(xs))-1;s=trace(c,xs,seed,cuts);v=s[13566][0]
        R=affine(v,row['u'],one)&affine(v,row['v'],one)
        out=(affine(v,row['M'],one)&(R^affine(v,row['H'],one)))^affine(v,row['J'],one)
        z=0
        for i,*w in row['phase']:
            f=one
            for j in w:
                assert not (i==13588 and j==9)
                f&=s[i][0][j]
            z^=f
        diff=(z^R)|(out^s[13588][0][7]);total+=diff.bit_count()
        while diff and len(bad)<8192:
            j=(diff&-diff).bit_length()-1;diff^=1<<j
            bad.append([lo+j,int(v[11]>>j&1),int(s[13575][0][9]>>j&1)])
    return dict(seed=seed,inputs=N,errors=total,counterexamples=bad)

def joint(c,xs,stop,m_support):
    n=len(xs);one=(1<<n)-1;v,T,Y,terms,Q,count=temporal(c,xs,stop)
    direct=direct_row(terms,Q,T,count)
    if direct is not None:return direct
    target=Y&(v[8]^T)
    vi=[-1]+[j for j in range(36) if j!=9 and v[j]];vs=[one]+[v[j] for j in vi[1:]]
    si=[-1]+[j for j in vi[1:] if j!=7];ss=[one]+[v[j] for j in si[1:]];V=basis(ss)
    # For fixed L, solve R=L*U in the time-dependent quadratic phase span Q.
    # Quotient out survivor affine functions; H absorbs that freedom.
    ls=[-1,30,19,8,2,7,11,14,20,24,15,23];li=[vi.index(j) for j in ls];pre=[vs[j] for j in li]
    tq=[[rem(Q,u&w) for w in vs] for u in pre];tv=[[rem(V,u&w) for w in vs] for u in pre]
    qcols=[0]*len(vs);vcols=qcols[:];last=0;groups={};t0=time.time()
    for k in range(1,1<<len(ls)):
        mask=k^(k>>1);idx=(mask^last).bit_length()-1;last=mask
        qcols=[a^b for a,b in zip(qcols,tq[idx])];vcols=[a^b for a,b in zip(vcols,tv[idx])]
        kn=kernel(qcols);ps=[lincomb(vcols,m) for m in kn];d=basis(ps)
        if not d:continue
        key=canon(d)
        if key not in groups:
            um=sum(1<<li[i] for i in range(len(li)) if mask>>i&1)
            # Keep only independent quotient representatives, with physical U masks.
            rb=[];km=[]
            for r,comb in d.values():
                rb.append(r);km.append(lincomb(kn,comb))
            groups[key]=(um,km,rb)
    print('quotient groups',len(groups),'dims',dict(Counter(len(k) for k in groups)),flush=True)
    baseM=[30,19,8,2,11,14,20,24,15,23];tested=0
    # Every M is a physical affine direction, not a fixed old product.
    for size in range(1,m_support+1):
      for m in combinations(baseM,size):
        M=affine(v,m,one);ob=basis(ss+[M&w for w in ss]);g=rem(ob,target)
        if not g:continue
        for key,(um,km,ps) in groups.items():
            tested+=1;cols=[rem(ob,M&r) for r in ps];sol=solve(basis(cols),g)
            if sol is None:continue
            vm=lincomb(km,sol);R=lincomb(vs,um)&lincomb(vs,vm);phase=solve(Q,R);out=solve(ob,target^(M&R))
            assert phase is not None and out is not None
            row=dict(u=[vi[i] for i in range(len(vi)) if um>>i&1],v=[vi[i] for i in range(len(vi)) if vm>>i&1],M=list(m),H=[si[i] for i in range(len(si)) if out>>(i+len(si))&1],J=[si[i] for i in range(len(si)) if out>>i&1],phase=[terms[i] for i in range(len(terms)) if phase>>i&1],cuts=count,rank=len(Q),groups=len(groups),attempts=tested)
            print('FOUND JOINT',row,flush=True);return row
      print('M weight',size,'tried',tested,'seconds',round(time.time()-t0,1),flush=True)
    return dict(status='NO_RESTRICTED_QUOTIENT_JOINT_SOLUTION',attempts=tested,groups=len(groups),cuts=count,rank=len(Q))

# Boolean polynomial coefficients in independent HMR coins, with packed exact x rows.
def addp(a,b):
    c=a.copy()
    for m,v in b.items():
        z=c.get(m,0)^v
        if z:c[m]=z
        else:c.pop(m,None)
    return c
def mulp(a,b):
    c={}
    for m,v in a.items():
      for n,w in b.items():
        k=m|n;z=c.get(k,0)^(v&w)
        if z:c[k]=z
        else:c.pop(k,None)
    return c
def exact_symbolic(c,row):
    from inv_guard import audit
    B,guards,dep,dead,stats=audit(c)
    @lru_cache(None)
    def anf(i):
        if i<2:return frozenset([0]) if i else frozenset()
        v,l,h=B.nodes[i];a,b=anf(l),anf(h)
        return a^frozenset(t|(1<<v) for t in a^b)
    cuts={13566,13575,13588,13615}|{t[0] for t in row['phase']};maxcut=max(cuts)
    for lo in range(1,N+1,262144):
        xs=np.arange(lo,min(lo+262144,N+1),dtype=np.uint32);one={0:(1<<len(xs))-1};q=[{0:pack(xs>>j&1)} for j in range(22)]+[{} for _ in range(14)];q=[{m:v for m,v in r.items() if v} for r in q];s={}
        for i,o in enumerate(c.ops):
            if i in cuts:s[i]=q[:]
            if i>=maxcut:break
            k=o.raw&127;w=o.wires;g={m:one[0] for m in anf(guards[i])}
            if k==17:q[w[0]]=addp(q[w[0]],g)
            elif k==33:q[w[1]]=addp(q[w[1]],mulp(g,q[w[0]]))
            elif k==49:q[w[2]]=addp(q[w[2]],mulp(g,mulp(q[w[0]],q[w[1]])))
            elif k in (34,50):
                a,b=w[-2:];z=mulp(g,addp(q[a],q[b]))
                if k==50:z=mulp(z,q[w[0]])
                q[a]=addp(q[a],z);q[b]=addp(q[b],z)
            elif k==80:q[w[0]]=mulp(q[w[0]],addp(one,g))
        v=s[13566]
        def af(jj):
            a={}
            for j in jj:a=addp(a,one if j==-1 else v[j])
            return a
        R=mulp(af(row['u']),af(row['v']))
        out=addp(mulp(af(row['M']),addp(R,af(row['H']))),af(row['J']))
        z={}
        for i,*w in row['phase']:
            if i!=13588:assert dep[i]==0
            f=one
            for j in w:
                assert not (i==13588 and j==9);f=mulp(f,s[i][j])
            z=addp(z,f)
        if addp(z,R) or addp(out,s[13588][7]):return False
        # The deleted conditional block restores every data line and resets q9.
        if s[13615][9] or any(s[13615][j]!=s[13588][j] for j in range(36) if j!=9):return False
        print('symbolic verified',min(lo+262144-1,N),'/',N,flush=True)
    return True

def xop(q):return Op(17,(q,))
def cx(a,b):return Op(33,(a,b))
def lin_xor(form,t):
    return ([xop(t)] if -1 in form else [])+[cx(j,t) for j in form if j>=0]
def product_ops(U,V,t):
    u=set(U);v=set(V);assert t not in u|v
    us=sorted(u-{-1});vs=sorted(v-{-1})
    if not us:return lin_xor(V,t) if -1 in u else []
    if not vs:return lin_xor(U,t) if -1 in v else []
    if us==vs:return lin_xor(U,t) if (-1 in u)==(-1 in v) else []
    i=us[0];a=[cx(j,i) for j in us if j!=i]+([xop(i)] if -1 in u else [])
    vv=v^(u-{i}) if i in v else v
    j=next(k for k in sorted(vv-{-1}) if k!=i)
    b=[cx(k,j) for k in sorted(vv-{-1}) if k!=j]+([xop(j)] if -1 in vv else [])
    return a+b+[Op(49,(i,j,t))]+list(reversed(b))+list(reversed(a))
def emit(c,row,out):
    assert c.ops[13588]==Op(80,(9,),1384,None)
    assert all(i==13588 or 13615<=i<len(c.ops) for i,*_ in row['phase'])
    assert [i for i,o in enumerate(c.ops) if o.measurement==2134 or o.condition==2134]==[13604,13605]
    assert [i for i,o in enumerate(c.ops) if o.measurement==1384 or o.condition==1384]==[13588,13589]
    r=product_ops(row['u'],row['v'],9);y=product_ops(row['M'],[9]+row['H'],7)+lin_xor(row['J'],7)
    assert sum(o.raw==49 for o in r+y)<=2
    inserts=defaultdict(list)
    for i,*w in row['phase']:
        inserts[13589 if i==13588 else i].append(Op({0:0,1:16,2:32}[len(w)]|128,tuple(w),None,1384))
    new=[]
    for i,o in enumerate(c.ops):
        new+=inserts[i]
        if i==13566:new+=r
        if i==13585:new+=y
        if 13566<=i<13575 or 13585<=i<13588 or 13589<=i<13615:continue
        new.append(o)
    c.ops=new;data=c.encode();out.write_bytes(data)
    return dict(sha256=hashlib.sha256(data).hexdigest(),qubits=36,ops=len(new),expected_paid_upper=1420.0,scope='symbolic witness; native official receipts required')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stop',type=int,default=14500);ap.add_argument('--m-support',type=int,default=3);ap.add_argument('--regression-only',action='store_true');ap.add_argument('--iterations',type=int,default=4);a=ap.parse_args()
    c=parent();xs=np.unique(np.random.default_rng(912).integers(1,N+1,16384,dtype=np.uint32))
    v,T,Y,terms,Q,count=temporal(c,xs,13931);first=direct_row(terms,Q,T,count);assert first is not None
    neg=check(c,first,0);assert neg['errors']==11 and all(b[1:]==[0,0] for b in neg['counterexamples'])
    receipt=dict(parent_sha256=SHA,initial=first,negative_control=neg,attempts=[],status='NO_ACCEPTED_CANDIDATE')
    path=D/'receipt.json';path.write_text(json.dumps(receipt,indent=2))
    print('negative control',neg,flush=True)
    if a.regression_only:return
    xs=np.unique(np.r_[xs,np.array([b[0] for b in neg['counterexamples']],dtype=np.uint32)])
    for iteration in range(a.iterations):
        row=joint(c,xs,a.stop,a.m_support);entry=dict(iteration=iteration,rows=len(xs),result=row);receipt['attempts'].append(entry);path.write_text(json.dumps(receipt,indent=2))
        if 'phase' not in row:break
        tests=[];bad=[]
        for seed in (0,42,7123):
            res=check(c,row,seed);tests.append(res);bad.extend(b[0] for b in res['counterexamples'])
            if bad:break
        entry['tests']=tests;path.write_text(json.dumps(receipt,indent=2))
        if bad:
            z=np.unique(np.r_[xs,np.array(bad,dtype=np.uint32)])
            if len(z)==len(xs):break
            xs=z;continue
        entry['all_histories_symbolic']=exact_symbolic(c,row);path.write_text(json.dumps(receipt,indent=2))
        if entry['all_histories_symbolic']:
            receipt['candidate']=emit(c,row,D/'candidate.kmb');receipt['status']='SYMBOLIC_CANDIDATE_PENDING_OFFICIAL';path.write_text(json.dumps(receipt,indent=2))
        break
if __name__=='__main__':main()
