#!/usr/bin/env python3
"""Root-gated tower Forney fusion. Derived from PR #352, commit 4a3c8edc53e3ec384492417e69f8644c159d1987; retain original attribution and license. Research only; no raw-S integration or submission."""
import argparse, collections, hashlib, random, struct
from pathlib import Path
F=4096; MOD=0x1053
def mul(a,b):
    r=0
    while b:
        if b&1:r^=a
        b>>=1;a<<=1
        if a&F:a^=MOD
    return r
def powf(a,n):
    r=1
    while n:
        if n&1:r=mul(r,a)
        a=mul(a,a);n>>=1
    return r
def xor(xs):
    r=0
    for x in xs:r^=x
    return r
def span(basis):
    return [xor(b for i,b in enumerate(basis) if x>>i&1) for x in range(1<<len(basis))]
def coord(basis):
    s=span(basis);assert len(set(s))==len(s)
    return {v:i for i,v in enumerate(s)}
K4=[i for i in range(F) if powf(i,4)==i];K8=[i for i in range(F) if powf(i,8)==i];K64=[i for i in range(F) if powf(i,64)==i]
w=next(a for a in K4 if a not in (0,1));alpha=next(a for a in K8 if a not in (0,1));B8=[1,alpha,mul(alpha,alpha)]
eta=next(a for a in K64 if a not in K4);B4c=[mul(b,powf(eta,i)) for i in range(3) for b in (1,w)];C4c=coord(B4c)
theta=next(a for a in K64 if powf(a,8)^a==1);B64=B8+[mul(theta,b) for b in B8];C8=coord(B8);C64=coord(B64)
tau=next(a for a in range(F) if powf(a,64)^a==1);B12=B64+[mul(tau,b) for b in B64];C12=coord(B12)
EPS=mul(theta,theta)^theta;DEL=mul(tau,tau)^tau
assert EPS in C8 and DEL in C64
def rank8():
    terms=[]
    for i in range(3):
        v=mul(B8[i],B8[i])^xor(mul(B8[i],B8[j]) for j in range(3) if j!=i)
        terms.append((1<<i,1<<i,C8[v]))
    for i in range(3):
        for j in range(i+1,3):
            terms.append(((1<<i)|(1<<j),(1<<i)|(1<<j),C8[mul(B8[i],B8[j])]))
    return terms
def rank64():
    weights={}
    for a in K4:
        num=den=1
        for b in K4:
            if a!=b:num=mul(num,eta^b);den=mul(den,a^b)
        weights[a]=mul(num,powf(den,2))
    weights[None]=powf(eta,4)^xor(mul(powf(a,4),weights[a]) for a in K4)
    terms=[]
    for a,wt in weights.items():
        rows=[0,0]
        for i,z in enumerate(B64):
            c=C4c[z];cs=[(c>>(2*j))&3 for j in range(3)]
            y=span([1,w])[cs[2]] if a is None else xor(mul(span([1,w])[v],powf(a,j)) for j,v in enumerate(cs))
            y=coord([1,w])[y]
            for k in range(2):rows[k]|=((y>>k)&1)<<i
        for l,r,v in [(rows[0],rows[0],1^w),(rows[1],rows[1],mul(w,w)^w),(rows[0]^rows[1],rows[0]^rows[1],w)]:
            terms.append((l,r,C64[mul(wt,v)]))
    return terms
T8=rank8();T64=rank64()
for basis,terms in [(B8,T8),(B64,T64)]:
    for i,a in enumerate(basis):
        for j,b in enumerate(basis):
            out=xor(v for l,r,v in terms if l>>i&1 and r>>j&1)
            assert span(basis)[out]==mul(a,b)
def bits(mask):
    while mask:
        b=mask&-mask;yield b.bit_length()-1;mask^=b
def dot(rows,mask):return xor(rows[i] for i in bits(mask))
def rows_for(src,fn,n):
    out=[0]*n
    for i,x in enumerate(src):
        for j in bits(fn(x)):out[j]^=1<<i
    return out
class Circuit:
    def __init__(self):
        self.g=[];self.q=36;self.c=12;self.free=[];self.regs=[];self.peak=36
    def alloc(self,n):
        z=[]
        for _ in range(n):
            if self.free:z.append(self.free.pop())
            else:z.append(self.q);self.q+=1
        self.peak=max(self.peak,self.q);return z
    def release(self,z):self.free.extend(z)
    def emit(self,t,a=-1,b=-1,c=-1,m=0,k=0):self.g.append((t,a,b,c,m,k))
    def cx(self,a,b,k=None):self.emit(33 if k is None else 161,a,b,k=0 if k is None else k)
    def x(self,a):self.emit(17,a)
    def ccx(self,a,b,c):assert len({a,b,c})==3;self.emit(49,a,b,c)
    def ccz(self,a,b,c):assert len({a,b,c})==3;self.emit(48,a,b,c)
    def cz(self,a,b,k):self.emit(160,a,b,k=k)
    def hmr(self,a):
        m=self.c;self.c+=1;self.emit(80,a,m=m);return m
    def lin(self,row,t):
        for j in bits(row):self.cx(j,t)
    def form(self,row,t):self.lin(row,t)
    def andprod(self,out,L,R,v):
        a,b,p=self.tmp
        self.form(L,a);self.form(R,b);self.ccx(a,b,p)
        for i in bits(v):self.cx(p,out[i])
        m=self.hmr(p);self.cz(a,b,m)
        self.form(R,b);self.form(L,a)
    def product(self,A,B,terms,out,linear=None):
        actual=[(dot(A,l),dot(B,r),v) for l,r,v in terms if v]
        if linear:
            for j,row in enumerate(linear):self.lin(row,out[j])
        for L,R,v in actual:self.andprod(out,L,R,v)
        def clean():
            if linear:
                for j,row in enumerate(linear):self.lin(row,out[j])
            ms=[self.hmr(x) for x in out]
            a,b,_=self.tmp
            for L,R,v in actual:
                self.form(L,a);self.form(R,b)
                for i in bits(v):self.cz(a,b,ms[i])
                self.form(R,b);self.form(L,a)
        return clean
    def phase_product(self,A,B,terms,shift):
        # Output-free trilinear phase; mask is classical, numerator quantum.
        a,b,p=self.tmp
        for l,r,v in terms:
            L=dot(A,l);R=dot(B,r);word=xor(B12[shift+i] for i in bits(v))
            self.form(L,a);self.form(R,b)
            controls=[(24+i,k) for i in range(12) for k in bits(mul(1<<i,word))]
            for q,k in controls:self.cx(q,p,k)
            self.ccz(a,b,p)
            for q,k in reversed(controls):self.cx(q,p,k)
            self.form(R,b);self.form(L,a)
    def write_kmb(self,path):
        s={i:bytearray() for i in range(1,10)};p=lambda x:struct.pack('<I',x)
        for t,a,b,c,m,k in self.g:
            s[1].append(t);ar=(t>>4)&3
            if ar==1:s[7]+=p(a)
            elif ar==2:s[5]+=p(a);s[6]+=p(b)
            elif ar==3:s[2]+=p(a);s[3]+=p(b);s[4]+=p(c)
            if t&64:s[8]+=p(m)
            if t&128:s[9]+=p(k)
        regs=[('P',range(0,12),True),('D',range(12,24),True),('N',range(24,36),True),('M',range(12),False)]
        def section(k,blob):return struct.pack('<QQ',k,len(blob))+blob
        b=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')+struct.pack('<IIII',2,self.q,self.c,len(regs))
        b+=struct.pack('<9Q',len(self.g),sum(t in (48,49) for t,*_ in self.g),len(s[5])//4,len(s[7])//4,len(s[8])//4,len(s[9])//4,0,0,0)
        for name,rr,qu in regs:
            name=name.encode();rr=list(rr);b+=section(0,struct.pack('<II',len(name),len(rr))+name+b''.join(p(x|(0x80000000 if qu else 0)) for x in rr))
        for k,v in s.items():b+=section(k,v)
        Path(path).write_bytes(b);return hashlib.sha256(b).hexdigest()
# Exact 16-row affine-AND closure discovered in the GF8 basis (1,936,1199).
# Coordinates: constant, a,b,c,r,p0,p1,p2,p3. No input-dependent fit.
SEQ=((4,2),(46,16),(66,22),(68,18))
OUT=(162,450,226)
def gated_inverse_frame(c,norm8,root):
    roots=c.alloc(len(SEQ))
    coords=[0]+[1<<q for q in norm8]+[1<<root]
    a,b,_=c.tmp;debt=[]
    def form(m,t):
        if m&1:c.x(t)
        c.lin(dot(coords,m),t)
    for (l,r),q in zip(SEQ,roots):
        form(l,a);form(r,b);c.ccx(a,b,q);form(r,b);form(l,a)
        debt.append((l,r,q));coords.append(1<<q)
    I=[dot(coords,m) for m in OUT]
    def clean():
        for l,r,q in reversed(debt):
            form(l,a);form(r,b);c.cz(a,b,c.hmr(q));form(r,b);form(l,a)
    return I,clean

def make(new=False):
    c=Circuit();c.tmp=c.alloc(3)
    z=c.alloc(11)
    for i in range(12):c.x(i)
    c.ccx(0,1,z[0])
    for i in range(2,12):c.ccx(z[i-2],i,z[i-1])
    root=z[-1]
    D=rows_for([1<<i for i in range(12)],lambda a:C12[a],12)
    D=[r<<12 for r in D];A,B=D[:6],D[6:]
    norm64=c.alloc(6)
    lin64=rows_for(B64,lambda a:C64[mul(a,a)],6);lin64b=rows_for(B64,lambda a:C64[mul(DEL,mul(a,a))],6)
    linear=[dot(A,l)^dot(B,r) for l,r in zip(lin64,lin64b)]
    clean64=c.product(A,B,T64,norm64,linear)
    U=[1<<q for q in norm64[:3]];V=[1<<q for q in norm64[3:]]
    norm8=c.alloc(3)
    lin8=rows_for(B8,lambda a:C8[mul(a,a)],3);lin8b=rows_for(B8,lambda a:C8[mul(EPS,mul(a,a))],3)
    clean8=c.product(U,V,T8,norm8,[dot(U,l)^dot(V,r) for l,r in zip(lin8,lin8b)])
    if new:I,clean_inverse=gated_inverse_frame(c,norm8,root)
    else:
        gated=c.alloc(3)
        for i,q in enumerate(norm8):c.ccx(root,q,gated[i])
        G=[1<<q for q in gated];inv8=c.alloc(3)
        linear=[dot(G,l) for l in rows_for(B8,lambda a:C8[powf(a,6)],3)]
        invterms=[]
        for i in range(3):
            for j in range(i+1,3):
                a,b=B8[i],B8[j];v=C8[powf(a^b,6)^powf(a,6)^powf(b,6)]
                if v:invterms.append((1<<i,1<<j,v))
        cleaninv8=c.product(G,G,invterms,inv8,linear)
        I=[1<<q for q in inv8]
        def clean_inverse():
            cleaninv8()
            for i,q in reversed(list(enumerate(gated))):c.cz(root,norm8[i],c.hmr(q))
    inv64=c.alloc(6)
    cleanlo=c.product([a^b for a,b in zip(U,V)],I,T8,inv64[:3]);cleanhi=c.product(V,I,T8,inv64[3:]);J=[1<<q for q in inv64]
    c.phase_product([a^b for a,b in zip(A,B)],J,T64,0);c.phase_product(B,J,T64,6)
    cleanhi();cleanlo();clean_inverse()
    clean8();clean64()
    for i in range(11,1,-1):c.cz(z[i-2],i,c.hmr(z[i-1]))
    c.cz(0,1,c.hmr(z[0]))
    for i in range(12):c.x(i)
    return c
def run(c,cases,seed):
    n=len(cases);allbits=(1<<n)-1;rng=random.Random(seed)
    q=[0]*c.q;m=[0]*c.c;expected=0
    for lane,(p,d,num,mask) in enumerate(cases):
        for off,x in [(0,p),(12,d),(24,num)]:
            for i in bits(x):q[off+i]|=1<<lane
        for i in bits(mask):m[i]|=1<<lane
        if p==0 and d:expected|=((mul(num,powf(d,4094))&mask).bit_count()&1)<<lane
    init=q[:];minit=m[:12];phase=0
    for t,a,b,z,mm,k in c.g:
        act=m[k] if t&128 else allbits
        if t==17:q[a]^=act
        elif t in (33,161):q[b]^=q[a]&act
        elif t==49:q[z]^=q[a]&q[b]&act
        elif t==48:phase^=q[a]&q[b]&q[z]&act
        elif t==160:phase^=q[a]&q[b]&act
        elif t==80:
            r=rng.getrandbits(n);phase^=q[a]&r;q[a]=0;m[mm]=r
        else:raise ValueError(t)
    assert q==init and m[:12]==minit,'state / scratch / mask mismatch'
    assert phase==expected,f'phase errors {(phase^expected).bit_count()}'
    return n
def main():
    p=argparse.ArgumentParser();p.add_argument('--out',default='dqi_d10d11_forney_leaf.kmb');p.add_argument('--four-and',action='store_true');a=p.parse_args();c=make(a.four_and);stats=collections.Counter(g[0] for g in c.g)
    rng=random.Random(20261207)
    root=[(0,d,rng.randrange(F),rng.randrange(F)) for d in range(F)]
    nonroot=[(p,rng.randrange(F),rng.randrange(F),rng.randrange(F)) for p in range(1,F)]
    onehot=[(0,d,rng.randrange(F),1<<k) for d in range(F) for k in range(12)]
    tests=root+nonroot+onehot;total=0
    for seed in [17,391]:
        for i in range(0,len(tests),1024):total+=run(c,tests[i:i+1024],seed+i)
    sha=c.write_kmb(a.out)
    print('basis8',B8,'basis64',B64,'basis12',B12,'eps',EPS,'delta',DEL)
    print('rank8',len(T8),'rank64',len(T64),'Q',c.q,'classical',c.c,'ops',len(c.g),'CCX',stats[49],'CCZ',stats[48],'paid',stats[49]+stats[48],'HMR',stats[80])
    print('gate counts',dict(sorted(stats.items())))
    print('state/scratch/mask/phase checks',total,'all PASS; independent HMR seeds; native SDK/KickMix NOT run')
    print('KMB SHA256',sha)
    assert (c.q,len(c.g),stats[49],stats[48],stats[80],total)==((69,6465,48,30,63,114686) if a.four_and else (71,6394,50,30,68,114686))
    assert sha==('5aaf233de299e88fa279847fee8e533f9b8dffe7a9bc93ea7899a4afa0309705' if a.four_and else '0319adf4c2da18437466c649749fbf5fd5caf3a1af16345fa2528182cf32ad37')
if __name__=='__main__':main()
