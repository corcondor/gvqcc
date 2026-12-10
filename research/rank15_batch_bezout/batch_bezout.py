#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Exact CPU preparation and physical phase scan. Preparation IS NOT reversible KMB.
# Prior half-Bezout idea: GVQCC research/gf/normalized_bezout.py and #673.
import sys,json,struct,statistics,collections,hashlib
from pathlib import Path
from norm_direct import m,pw,E,N,C
from periodic_phase import tr,DINV
import residue_phase as r
from residue_phase import B,D,NN,FLAG,COIN,MON,MASK,TEMP,BITS,evalsum
from norm_power import bits

def trim(a):
    a=list(a)
    while a and not a[-1]:a.pop()
    return a

def add(a,b):return trim([(a[i] if i<len(a) else 0)^(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])

def sq(a):
    z=[0]*max(0,2*len(a)-1)
    for i,x in enumerate(a):z[2*i]=m(x,x)
    return trim(z)

def ev(a,x):
    z=0
    for v in reversed(a):z=m(z,x)^v
    return z

def div_x1(a):
    if len(a)<=1:return [],a[0] if a else 0
    q=[0]*(len(a)-1);q[-1]=a[-1]
    for i in range(len(q)-2,-1,-1):q[i]=a[i+1]^q[i+1]
    return trim(q),a[0]^q[0]

class F:
    def __init__(self):self.c=collections.Counter()
    def mm(self,a,b):
        self.c['mul']+=a not in (0,1) and b not in (0,1)
        return m(a,b)
    def inv(self,a):
        assert a
        self.c['inverse_calls']+=a!=1
        return pw(a,-1)
    def prod(self,a,b):
        if not a or not b:return []
        z=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):z[i+j]^=self.mm(x,y)
        return trim(z)
    def div(self,a,b):
        assert b;a=trim(a)
        q=[0]*max(0,len(a)-len(b)+1)
        if len(a)<len(b):return q,a
        iv=self.inv(b[-1])
        while len(a)>=len(b):
            k=len(a)-len(b);z=self.mm(a[-1],iv);q[k]=z
            for j,x in enumerate(b):a[k+j]^=self.mm(z,x)
            a=trim(a)
        return trim(q),a
    def mod(self,a,b):return self.div(a,b)[1]
    def egcd(self,a,b):
        u,v=[1],[];p,q=[],[1]
        while b:
            s,t=self.div(a,b);a,b=b,t;u,v=v,add(u,self.prod(s,v));p,q=q,add(p,self.prod(s,q))
        if not a:return [],[],[]
        z=self.inv(a[-1]);return [self.mm(x,z) for x in a],[self.mm(x,z) for x in u],[self.mm(x,z) for x in p]

def prepare(P,V):
    # Remove repeated padding at 1, but keep one copy of that root.
    # No actual root list, amplitudes, masks, or support size given.
    R=trim(P);U=trim(V);k=0
    while ev(R,1)==0:
        a,rem=div_x1(R);assert rem==0
        if ev(a,1)!=0:break
        b,rem=div_x1(U);assert rem==0
        R,U=a,b;k+=1
    assert R[0] and len(U)<len(R)
    # squarefree R=A^2+X B^2, gcd(A,B)=1.
    A=trim([pw(x,2048) for x in R[::2]])
    Bp=trim([pw(x,2048) for x in R[1::2]])
    assert add(sq(A),[0]+sq(Bp))==R
    f=F();g,S,T=f.egcd(A,Bp);assert g==[1]
    assert add(f.prod(A,S),f.prod(Bp,T))==[1]
    # (X R')^-1 = S^2 + X^-1 T^2 mod R. Compute U*(X*S^2+T^2), then X^-1.
    K=f.mod(add([0]+sq(S),sq(T)),R)
    Y=f.mod(f.prod(U,K),R)
    rr=len(R)-1
    Y=Y+[0]*(rr-len(Y));iv=f.inv(R[0]);c=f.mm(Y[0],iv)
    amp=[Y[i+1]^f.mm(c,R[i+1]) for i in range(rr-1)]+[c]
    amp=trim(amp)
    counters=dict(f.c)
    # Independent modular reconstruction, not counted in preparation.
    Dp=[x if i%2 else 0 for i,x in enumerate(R)]
    ff=F();assert ff.mod(ff.prod(amp,trim(Dp)),R)==trim(U)
    restore=trim(U)
    for _ in range(k):restore=add(restore,[0]+restore)
    assert restore==trim(V)
    return amp,rr,k,counters

def make_scan():
    # P monic padded to degree35, amplitude polynomial E supplied in former V bank.
    # Every nonzero P-root phase is Tr(t_x E(x)), even padded root x=1 (E=0 if padding-only).
    # Original P,V->P,E physical preprocessor NOT included.
    init=B();scale=B();normal=B();clear=B()
    for j in range(C,BITS):init.g(64,me=j);clear.g(64,me=j)
    for i in range(1,35):
        seq=r.matrix_gates([m(E[i],1<<j) for j in range(12)])
        scale.permute(12*i,seq);scale.permute(420+12*i,seq)
    # Entire root-test and weighted phase are a 13-input product phase.
    # 11 ANDs for the 12-bit root test; retain them through a free CZ.
    ps=list(range(0,420,12));vs=list(range(420,840,12))
    evalsum(normal,ps,D,True)
    for j in range(12):normal.g(17,D+j)
    a=list(range(D,D+12));work=iter(range(NN,NN+11));tree=[]
    while len(a)>1:
        nxt=[]
        for i in range(0,len(a)-1,2):
            t=next(work);tree.append((a[i],a[i+1],t));nxt.append(t)
        if len(a)%2:nxt.append(a[-1])
        a=nxt
    for x,y,t in tree:normal.g(49,x,y,t)
    # Phase linear functional of E(x) with the *original* mask bits.
    # Direct conditional CZs on each polynomial coefficient; use a 12-bit sum to reduce ops.
    e=r.Y;evalsum(normal,vs,e)
    for j in range(12):normal.g(32,a[0],e+j,c=MASK+j)
    evalsum(normal,vs,e)
    for x,y,t in reversed(tree):normal.g(80,t,me=COIN);normal.g(32,x,y,c=COIN);normal.g(64,me=COIN)
    for j in range(12):normal.g(17,D+j)
    evalsum(normal,ps,D,True)
    parts=[init,r.make_prep(0,1),normal]
    for j in range(1,N):parts.extend((scale,r.make_prep(j,pw(E[j],35)),normal))
    parts.extend((scale,clear))
    return parts,dict(normal_paid=normal.paid,normal_ops=len(normal.code),root_nodes=len(tree),abi='supplied P and interpolated amplitude polynomial, NOT P,V or raw-S',inverse_preprocess_in_KMB=False)

def fixtures(source,dest):
    data=source.read_bytes();n=struct.unpack_from('<I',data)[0];step=889+49140+1;assert len(data)==4+n*step
    allrows=[];total_cpu_err=0;raw=bytearray(data[:4]);ranks=collections.Counter();inv=collections.Counter()
    for i in range(n):
        x=bytearray(data[4+i*step:4+(i+1)*step]);words=[sum(x[j*12+b]<<b for b in range(12)) for j in range(70)];P=words[:35]+[1];V=words[35:]
        A,rr,k,cnt=prepare(P,V);ranks[rr]+=1;inv[cnt.get('inverse_calls',0)]+=1
        phase=0;roots=0
        # Evaluation is reference verification only; preparation does not scan roots.
        for j,z in enumerate(E[:4095]):
            if ev(P,z)==0:
                roots+=1;am=ev(A,z);mval=sum(x[889+j*12+b]<<b for b in range(12));phase^=(am&mval).bit_count()&1
        assert roots==rr
        total_cpu_err+=phase!=x[-1];assert phase==x[-1]
        aa=A+[0]*(35-len(A));x[420:840]=bytes((v>>b)&1 for v in aa for b in range(12));raw.extend(x)
        allrows.append(dict(input=i,squarefree_degree=rr,removed_repeated_padding=k,root_evaluations_in_preprocess=0,**cnt))
    dest.write_bytes(raw)
    mean=lambda k:statistics.mean(r.get(k,0) for r in allrows)
    return dict(cases=n,errors=total_cpu_err,original_case_sha256=hashlib.sha256(data).hexdigest(),converted_case_sha256=hashlib.sha256(raw).hexdigest(),mean_nontrivial_field_mul=mean('mul'),mean_nontrivial_field_inverse=mean('inverse_calls'),max_nontrivial_field_inverse=max(inv),squarefree_degree_hist=dict(ranks),inverse_hist=dict(inv),rows=allrows,scope='CPU-only exact conversion with inverse map test; fixed x=1 padding, support/amplitudes not supplied; verification scan excluded from costs')

if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    rec=fixtures(Path(sys.argv[2]),out/'batch_cases.bin');(out/'batch_cpu.json').write_text(json.dumps(rec,indent=2)+'\n');print({k:v for k,v in rec.items() if k not in ('rows','squarefree_degree_hist','inverse_hist')},flush=True)
    parts,stats=make_scan();rec=r.write(out/'batch_amp_phase_889.kmb',parts,stats);rec['scope']=stats['abi'];(out/'batch_generated.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
