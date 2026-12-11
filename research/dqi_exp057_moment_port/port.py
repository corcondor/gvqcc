#!/usr/bin/env python3
"""Independent port of exp-057 v14/v15 checksum tails (not a full DQI decoder).
Original circuit-builder attribution: Syed Asad Ali. Source algorithm reference:
Acceleratorer/quantum-circuit-compilation-clean dd623ca08335c85a757d6db22a605ae172adaa76.
Reuses the exact #326/#309/#187 GF4096 rank42 multiply-add circuit.
"""
from pathlib import Path
from functools import lru_cache,reduce
import struct,json,hashlib,random,operator
from rank42 import CODES
MOD=0x1053; Q=888; PTS=tuple(range(4,70)); W=[tuple(range(12*i,12*i+12)) for i in range(74)]
A,B,C,D=W[:4]; K,B1,A1=W[70:73]; T=W[73]
MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
ROOT=Path(__file__).parent
def mul(a,b):
    x=0
    while b:
        if b&1:x^=a
        b>>=1;a<<=1
        if a&4096:a^=MOD
    return x
def power(a,n):
    x=1
    while n:
        if n&1:x=mul(x,a)
        a=mul(a,a);n>>=1
    return x
def inv(a):
    assert a
    return power(a,4094)
def node(x):return reduce(mul,(x^i for i in range(4)),1)
def xor(xs):return reduce(operator.xor,xs,0)
def bits(x):
    while x:
        y=x&-x;yield y.bit_length()-1;x^=y
def check_rank42():
    f=[{1<<i} for i in range(36)]
    for c in CODES:
        a=c%64;b=(c//64)%64
        if c<4096:f[b]^=f[a]
        else:
            v=set()
            for x in f[a]:
                for y in f[b]:v.symmetric_difference_update({x|y})
            f[c//4096-1]^=v
    assert f[:24]==[{1<<i} for i in range(24)]
    for k in range(12):
        assert f[24+k]==({1<<(24+k)}|{(1<<i)|(1<<(12+j)) for i in range(12) for j in range(12) if mul(1<<i,1<<j)>>k&1})
    assert sum(c>=4096 for c in CODES)==42
@lru_cache(None)
def scale_ops(k):
    assert k
    rows=[sum(((mul(k,1<<j)>>i)&1)<<j for j in range(12)) for i in range(12)]
    ops=[]
    for j in range(12):
        i=next(i for i in range(j,12) if rows[i]>>j&1)
        if i!=j:
            rows[i],rows[j]=rows[j],rows[i];ops.extend([(i,j),(j,i),(i,j)])
        for i in range(12):
            if i!=j and rows[i]>>j&1:rows[i]^=rows[j];ops.append((j,i))
    assert rows==[1<<i for i in range(12)]
    return tuple(reversed(ops))
class Tape:
    def __init__(self):self.ops=[]
    def cx(self,a,b):assert a!=b;self.ops.append((33,a,b))
    def x(self,a):self.ops.append((17,a))
    def ccx(self,a,b,t):assert len({a,b,t})==3;self.ops.append((49,a,b,t))
    def linear(self,a,b,k):
        assert not set(a)&set(b)
        for i in range(12):
            for j in bits(mul(k,1<<i)):self.cx(a[i],b[j])
    def scale(self,a,k):
        for i,j in scale_ops(k):self.cx(a[i],a[j])
    def const(self,a,k):
        for i in bits(k):self.x(a[i])
    def madd(self,a,b,t):
        v=tuple(a)+tuple(b)+tuple(t);assert len(set(v))==36
        for c in CODES:
            i=c%64;j=(c//64)%64
            if c<4096:self.cx(v[i],v[j])
            else:self.ccx(v[i],v[j],v[c//4096-1])
    def moment_product(self,coef,weights):
        # Temporarily turn a dirty source word into the desired linear combination.
        p=next(i for i,w in enumerate(weights) if w)
        src=W[PTS[p]];s=len(self.ops)
        self.scale(src,weights[p])
        for i,k in enumerate(weights):
            if i!=p:self.linear(W[PTS[i]],src,k)
        affine=self.ops[s:]
        self.madd(coef,src,T)
        self.ops.extend(reversed(affine))
    def advance(self,p,q,compact):
        d=p^q;s=mul(node(q),inv(node(p)))
        self.linear(A1,A,d);self.const(A,mul(d,d));self.linear(B1,B,d)
        self.linear(D if compact else K,C,d)
        for w in ((C,D) if compact else (C,D,K)):self.scale(w,s)
    def save(self,path):
        cols={i:bytearray() for i in range(1,10)}
        for code,*w in self.ops:
            cols[1].append(code)
            for k,v in zip({17:[7],33:[5,6],49:[2,3,4]}[code],w):cols[k]+=struct.pack('<I',v)
        names=[('payload',tuple(range(840))),('tags',tuple(range(840,876))),('checksum',T)]
        head=struct.pack('<4I9Q',2,Q,0,len(names),len(self.ops),len(cols[2])//4,len(cols[5])//4,len(cols[7])//4,0,0,0,0,0)
        def section(k,b):return struct.pack('<QQ',k,len(b))+b
        out=MAGIC+head
        for n,words in names:
            n=n.encode();out+=section(0,struct.pack('<II',len(n),len(words))+n+struct.pack('<'+'I'*len(words),*(0x80000000|i for i in words)))
        out+=b''.join(section(i,cols[i]) for i in range(1,10))+section(10,b'')+section(11,bytes(8))
        path.write_bytes(out)
def generate(compact,fused):
    t=Tape()
    if not fused:
        for p in PTS:
            t.madd(A,W[p],T);t.linear(B,T,1);t.madd(C,W[p],T)
            if compact:t.madd(D,B1,T)
            else:t.linear(D,T,1)
            if p!=69:t.advance(p,p+1,compact)
        for p in reversed(range(5,70)):t.advance(p,p-1,compact)
        return t
    d=[p^4 for p in PTS];s=[mul(node(p),inv(node(4))) for p in PTS]
    assert xor(s)==0 and xor(d)==1
    for coef,weights in ((A,[1]*len(PTS)),(A1,d),(C,s),(D if compact else K,[mul(x,y) for x,y in zip(d,s)])):t.moment_product(coef,weights)
    for p,v in zip(PTS,d):t.linear(W[p],T,mul(v,v))
    if len(PTS)%2:t.linear(B,T,1)
    t.linear(B1,T,xor(d))
    if not compact:t.linear(D,T,xor(s))
    return t
def parse(path):
    raw=path.read_bytes();assert raw[:16]==MAGIC
    h=struct.unpack_from('<4I9Q',raw,16);assert h[0]==2 and h[1]==Q and h[2]==0
    cols={};i=104
    while i<len(raw):
        k,n=struct.unpack_from('<QQ',raw,i);i+=16;data=raw[i:i+n];i+=n
        if k:cols[k]=data
    assert i==len(raw) and set(cols)==set(range(1,12))
    assert cols[10]==b'' and cols[11]==bytes(8)
    p={k:0 for k in range(2,10)};out=[]
    for code in cols[1]:
        w=[]
        for k in {17:[7],33:[5,6],49:[2,3,4]}[code]:
            w.append(struct.unpack_from('<I',cols[k],p[k])[0]);p[k]+=4
        assert all(0<=q<Q for q in w)
        out.append((code,*w))
    assert all(p[k]==len(cols[k]) for k in p) and len(out)==h[4]
    assert sum(o[0]==49 for o in out)==h[5]
    return out
def oracle(row,compact):
    a,b,c,d=row[:4];k,b1,a1=row[70:73];t=row[73]
    if compact:k=d
    for p in PTS:
        x=row[p];t^=mul(a,x)^b^mul(c,x)^(mul(k,b1) if compact else d)
        if p!=69:
            z=p^(p+1);s=mul(node(p+1),inv(node(p)))
            a^=mul(z,a1)^mul(z,z);b^=mul(z,b1)
            c=mul(s,c^mul(z,k));d=mul(s,d);k=mul(s,k)
    return row[:73]+[t]
def pack(rows):
    z=[0]*Q
    for j,row in enumerate(rows):
        for i,a in enumerate(row):
            for b in bits(a):z[i*12+b]|=1<<j
    return z
def simulate(ops,q,lanes):
    q=q[:];one=(1<<lanes)-1
    for code,*w in ops:
        if code==17:q[w[0]]^=one
        elif code==33:q[w[1]]^=q[w[0]]
        elif code==49:q[w[2]]^=q[w[0]]&q[w[1]]
        else:raise ValueError(code)
    return q
def cases(compact):
    rng=random.Random(20261208 if compact else 20261207)
    rows=[[rng.randrange(4096) for _ in range(74)] for _ in range(1024)]
    rows += [[0]*74,[4095]*74]
    for i in range(74):
        for b in range(12):
            r=[rng.randrange(4096) if j<4 or j>=70 else 0 for j in range(74)]
            r[i]=1<<b;rows.append(r)
    return rows
HASHES={'reference':'7e9012e98f11071b30140d48b245dcffccd148589162502c65592b52599b9633','fused':'bf355624fe15b54e5a5b12dd4815d6e435ae19f99d71d269f8a9eef070f72e24','compact_reference':'825f9216bdce147b0f461f9bf4e280b3fede1433f491583bb1c4fd16598adbdb','compact_fused':'509cd0d3971669f73f79341e004db5dad5b4cbb3cca29f8378c5e65622d287cf'}
def verify_coefficients():
    checks=0
    for j in range(8):
        st=[int(i==j) for i in range(8)]
        a,b,c,d,k,b1,a1,one=st
        for p in PTS:
            z=p^4;s=mul(node(p),inv(node(4)))
            assert [a,b,c,d,k]==[st[0]^mul(z,st[6])^mul(mul(z,z),st[7]),st[1]^mul(z,st[5]),mul(s,st[2]^mul(z,st[4])),mul(s,st[3]),mul(s,st[4])]
            checks+=5
            if p!=69:
                z=p^(p+1);s=mul(node(p+1),inv(node(p)))
                a^=mul(z,a1)^mul(mul(z,z),one);b^=mul(z,b1);c=mul(s,c^mul(z,k));d=mul(s,d);k=mul(s,k)
    return checks
def main(native=False):
    check_rank42();assert verify_coefficients()==2640
    receipt={}
    if native:
        import kickmix as km
        import numpy as np
        qreg=km.array([km.q(i) for i in range(Q)])
        def unpack(rows):
            return ((np.array(rows,dtype=np.uint16)[:,:,None]>>np.arange(12))&1).reshape(-1,Q).T.astype(bool)
    for compact in (False,True):
        rows=cases(compact);q=pack(rows);want=pack([oracle(r,compact) for r in rows]);N=len(rows)
        for fused in (False,True):
            name=('compact_' if compact else '')+('fused' if fused else 'reference')
            t=generate(compact,fused);path=ROOT/(name+'.kmb');t.save(path)
            ops=parse(path);assert ops==t.ops
            digest=hashlib.sha256(path.read_bytes()).hexdigest();assert digest==HASHES[name],(name,digest)
            actual=simulate(ops,q,N);assert actual==want and simulate(reversed(ops),actual,N)==q
            record=dict(Q=Q,CCX=sum(o[0]==49 for o in ops),ops=len(ops),HMR=0,forward=N,reverse=N,errors=0,sha256=digest)
            if native:
                inverse=Tape();inverse.ops=list(reversed(ops));p=ROOT/(name+'_inverse.kmb');inverse.save(p)
                circ=km.Circuit.from_file(str(path));ic=km.Circuit.from_file(str(p))
                assert circ.num_qubits==Q and int(circ.operation_statistics().num_toffoli_like)==record['CCX']
                native_rows=rows[:256];A0=unpack(native_rows);B0=unpack([oracle(r,compact) for r in native_rows])
                for i in range(0,256,64):
                    s=km.Simulator(batch_size=64,seed=20261207+i,debug_print=False,counting_operations=True)
                    s.use_same_registers_as(circ);s.write_across_shots(qreg,A0[:,i:i+64]);s.do(circ)
                    assert np.array_equal(s.read_across_shots(qreg),B0[:,i:i+64])
                    assert not np.any(s.read_phase_flipped_across_shots())
                    s.do(ic);assert np.array_equal(s.read_across_shots(qreg),A0[:,i:i+64])
                    assert not np.any(s.read_phase_flipped_across_shots())
                record['native_forward']=256;record['native_reverse']=256
            receipt[name]=record
            print(name,record,flush=True)
    (ROOT/'ci_receipt.json').write_text(json.dumps({'scope':'local checksum only','coefficient_checks':2640,'results':receipt},indent=2)+'\n')
if __name__=='__main__':
    import sys
    main('--native' in sys.argv)
