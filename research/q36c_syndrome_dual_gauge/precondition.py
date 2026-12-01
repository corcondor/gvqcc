# SPDX-License-Identifier: Apache-2.0
"""Serialize a syndrome-dual gauge transformation on the actual q36c KMB.
No shot data, sampled inputs or secret verifier state are used by the generator.
For arbitrary e: M'_j=M_j+sum_k mul(alpha^(kj))^T lambda_k,
phase difference = sum_k <lambda_k,S_(k-1)>.
"""
import hashlib,mmap,struct,sys,time
from array import array
from pathlib import Path
PARENT='3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'
def xor(xs):
    a=0
    for x in xs:a^=x
    return a
def inds(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b
def mv(A,x):return xor(A[i] for i in inds(x))
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return z
def inverse_rows(A):
    n=len(A);A=list(A);B=[1<<i for i in range(n)]
    for j in range(n):
        p=next(i for i in range(j,n) if (A[i]>>j)&1)
        A[j],A[p]=A[p],A[j];B[j],B[p]=B[p],B[j]
        for i in range(n):
            if i!=j and (A[i]>>j)&1:A[i]^=A[j];B[i]^=B[j]
    assert A==[1<<i for i in range(n)]
    return B
def evaluation_rows(j,alog):
    a=[0]*12
    for k in range(1,71):
        t=alog[(j*k)%4095]
        for b in range(12):a[b]|=mul(t,1<<b)<<(12*(k-1))
    return a
class Stream:
    def __init__(self):self.s={1:bytearray(),**{i:array('I') for i in range(2,10)}}
    def emit(self,op,a=0,bit=0,c=None):
        if c is not None:op|=128
        self.s[1].append(op)
        if (op>>4)&3:
            assert (op>>4)&3==1;self.s[7].append(a)
        if op&64:self.s[8].append(bit)
        if c is not None:self.s[9].append(c)
    def zero(self,b):self.emit(64,bit=b)
    def bx(self,b,c):self.emit(66,bit=b,c=c)
    def z(self,q,c):self.emit(16,a=q,c=c)
class Tape:
    def __init__(self,p):
        self.f=open(p,'rb');self.mm=mmap.mmap(self.f.fileno(),0,access=mmap.ACCESS_READ)
        h=struct.unpack_from('<16s4I9Q',self.mm,0)
        self.q,self.b,self.nr=h[2:5];self.counts=list(h[5:]);self.regs={};self.secs=[]
        assert h[1]==2 and self.q==900 and self.b==691866 and self.counts[0]==132046043
        p=104
        while p<len(self.mm):
            t,n=struct.unpack_from('<QQ',self.mm,p);p+=16;self.secs.append((t,p,n))
            if t==0:
                nl,m=struct.unpack_from('<II',self.mm,p)
                name=self.mm[p+8:p+8+nl].decode()
                self.regs[name]=[struct.unpack_from('<I',self.mm,p+8+nl+4*j)[0]&0x7fffffff for j in range(m)]
            p+=n
        assert len(self.regs)==self.nr
    def save(self,out,pre,post,nb):
        counts=self.counts[:];lens=[len(pre.s[i])+len(post.s[i]) for i in range(1,10)]
        for i,j in enumerate([1,2,5,7,8,9]):counts[i]+=lens[j-1]
        with open(out,'wb') as f:
            f.write(self.mm[:16]);f.write(struct.pack('<4I9Q',2,900,nb,self.nr,*counts))
            for t,p,n in self.secs:
                new=n+(lens[t-1]*(1 if t==1 else 4) if 1<=t<=9 else 0)
                f.write(struct.pack('<QQ',t,new))
                if 1<=t<=9:f.write(pre.s[t])
                for j in range(p,p+n,4<<20):f.write(self.mm[j:min(j+(4<<20),p+n)])
                if 1<=t<=9:f.write(post.s[t])
def main():
    src,dst,alog_path,map_path=sys.argv[1:5]
    with open(src,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==PARENT
    t=Tape(src);alog=list(map(int,Path(alog_path).read_text().split()))
    assert len(alog)==4095 and len(set(alog))==4095 and alog[0]==1
    assert all(mul(alog[j],alog[1])==alog[(j+1)%4095] for j in range(4095))
    # Public design: 70 equally spaced points, not chosen from test data.
    anchors=[(j*59)%4095 for j in range(70)];assert len(set(anchors))==70
    raw=[x for j in anchors for x in t.regs[f'E{j}']]
    assert len(raw)==840 and len(set(raw))==840
    A=[x for j in anchors for x in evaluation_rows(j,alog)]
    B=inverse_rows(A)
    assert all(mv(B,r)==1<<i for i,r in enumerate(A))
    pre,post=Stream(),Stream();nb=t.b
    G=5;groups=[]
    for g in range(0,840,G):
        p=[-1]*32
        for m in range(1,32):
            b=m&-m;i=b.bit_length()-1;v=m^b
            p[m]=nb;nb+=1
            pre.zero(p[m])
            if v:pre.bx(p[m],p[v])
            pre.bx(p[m],raw[g+i])
        groups.append(p)
    assert nb<((1<<30)//1536)
    def parity_bits(row):
        while row:
            v=row&31;idx=0
            # extract groups directly below rather than skip zero groups
            break
        for i,p in enumerate(groups):
            v=row&31
            if v:yield p[v]
            row>>=5
            if not row:break
    # Exact syndrome adjoint, before changing the public mask.
    sq=[x for j in range(70) for x in t.regs[f'S{j}']]
    for q,row in zip(sq,B):
        for c in parity_bits(row):pre.z(q,c)
    # Apply the systematic code; the same fixed classical subset tree
    # is retained for the inverse after the full original tape.
    check=0
    for j in range(4095):
        R=[mv(B,x) for x in evaluation_rows(j,alog)]
        if j in anchors:
            i=anchors.index(j);assert R==[1<<(12*i+b) for b in range(12)];check+=12
        for b,row in zip(t.regs[f'E{j}'],R):
            for c in parity_bits(row):
                pre.bx(b,c);post.bx(b,c)
        if j%512==0:print('GAUGE_ENCODE',j,len(pre.s[1]),flush=True)
    assert check==840
    for b in range(t.b,nb):post.zero(b)
    t.save(dst,pre,post,nb)
    # Original HMR keys preserved exactly by ordinal.
    loc=next((p,n) for k,p,n in t.secs if k==1)
    import numpy as np
    ops=np.frombuffer(t.mm,dtype=np.uint8,count=loc[1],offset=loc[0])
    old=np.flatnonzero((ops&127)==80).astype('<u8');old.tofile(map_path)
    with open(dst,'rb') as f:hash=hashlib.file_digest(f,'sha256').hexdigest()
    print('DUAL_GAUGE_CANDIDATE',hash,'Q',900,'bits',nb,'added_ops',len(pre.s[1])+len(post.s[1]),'anchors',len(anchors),'HMR',len(old),'all_840_anchor_basis_checks',check,flush=True)
if __name__=='__main__':main()
