#!/usr/bin/env python3
"""Standalone native verification of cubic differential guard (canonical wires)."""
import argparse,hashlib,json,random,struct
from pathlib import Path
G=(2602,2602^1301,1301^1); Q=900; K=36; N=804; M=839; B=M+2
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&4096:a^=0x1053
    return z
def bits(v):
    while v:
        b=v&-v;yield b.bit_length()-1;v^=b
def gate_tape(diagnostic=False):
    g=[]
    def emit(t,a=0,b=0,c=0,m=0,k=0):g.append((t,a,b,c,m,k))
    def diff(reverse):
        for j in (range(3,70) if reverse else range(69,2,-1)):
            for k,v in enumerate(G):
                for u in range(12):
                    for w in bits(mul(1<<u,v)):emit(33,12*(j-3+k)+u,12*j+w)
    def shear(reverse):
        for t in (range(K*N-1,-1,-1) if reverse else range(K*N)):
            i,j=divmod(t,N);emit(161,K+j,i,k=1+i-j+N-1)
    emit(129,k=0)
    for i in range(M):emit(80,899,m=1+i)
    diff(False);shear(False)
    for i in range(K):emit(17,i)
    emit(49,0,1,840)
    for i in range(1,K-2):emit(49,839+i,i+1,840+i)
    emit(32,840+K-3,K-1)
    for i in range(K-3,-1,-1):
        emit(80,840+i,m=M+1);emit(160,839+i if i else 0,i+1,k=M+1);emit(64,m=M+1)
    for i in range(K):emit(17,i)
    shear(True);diff(True)
    if not diagnostic:
        for i in range(M):emit(64,m=1+i)
    emit(1)
    assert sum(t==49 for t,*_ in g)==34
    return g
def write(g,p):
    ss={i:bytearray() for i in range(1,10)};u=lambda x:struct.pack('<I',x)
    for t,a,b,c,m,k in g:
        ss[1].append(t);ar=t>>4&3
        if ar==1:ss[7]+=u(a)
        elif ar==2:ss[5]+=u(a);ss[6]+=u(b)
        elif ar==3:ss[2]+=u(a);ss[3]+=u(b);ss[4]+=u(c)
        if t&64:ss[8]+=u(m)
        if t&128:ss[9]+=u(k)
    def pkt(f,k,v):f.write(struct.pack('<QQ',k,len(v)));f.write(v)
    with open(p,'wb') as f:
        f.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'));f.write(struct.pack('<4I9Q',2,Q,B,2,len(g),sum(t==49 for t,*_ in g),len(ss[5])//4,len(ss[7])//4,len(ss[8])//4,len(ss[9])//4,0,0,0))
        for name,vs,qu in [('S',range(840),True),('Flag',[0],False)]:
            n=name.encode();vs=list(vs);pkt(f,0,struct.pack('<II',len(n),len(vs))+n+b''.join(u(x|(0x80000000 if qu else 0)) for x in vs))
        for k,v in ss.items():pkt(f,k,v)
        pkt(f,10,b'');pkt(f,11,bytes(8))
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def sequence(seed):
    w=list(seed)
    while len(w)<70:
        w.append(mul(w[-3],G[0])^mul(w[-2],G[1])^mul(w[-1],G[2]))
    return sum(v<<(12*i) for i,v in enumerate(w))
def projected(s,seed):
    w=[(s>>(12*j))&4095 for j in range(70)]
    tail=[w[j]^mul(w[j-3],G[0])^mul(w[j-2],G[1])^mul(w[j-1],G[2]) for j in range(3,70)]
    b=sum(x<<(12*j) for j,x in enumerate(tail));a=s&((1<<K)-1)
    return a^sum((sum((seed>>(i-j+N-1))&1 for j in bits(b))&1)<<i for i in range(K))
def fixtures():
    rng=random.Random(20261129);xs=[0]*16
    xs += [sequence([1<<(j%12) if j//12==i else 0 for i in range(3)]) for j in range(36)]
    xs += [sequence([rng.randrange(4096) for _ in range(3)]) for _ in range(28)]
    xs += [rng.getrandbits(840) for _ in range(48)]
    xs += [sequence([rng.randrange(4096) for _ in range(3)])^(1<<rng.randrange(36,840)) for _ in range(48)]
    return [(x,i%3!=1) for i,x in enumerate(xs)]
def reference(g,rows,seed):
    n=len(rows);allbits=(1<<n)-1;qs=[0]*Q;cl=[0]*B;rng=random.Random(seed)
    for i,(x,f) in enumerate(rows):
        for j in bits(x):qs[j]|=1<<i
        cl[0]|=int(f)<<i
    init=qs[:];flag=cl[0];ph=0;stack=[allbits]
    for t,a,b,c,m,k in g:
        if t==129:stack.append(stack[-1]&cl[k]);continue
        if t==1:stack.pop();continue
        act=stack[-1]&(cl[k] if t&128 else allbits);op=t&127
        if op==17:qs[a]^=act
        elif op==33:qs[b]^=qs[a]&act
        elif op==49:qs[c]^=qs[a]&qs[b]&act
        elif op==32:ph^=qs[a]&qs[b]&act
        elif op==64:cl[m]&=~act
        elif op==80:
            r=rng.getrandbits(n);ph^=qs[a]&r&act;qs[a]&=~act;cl[m]=(cl[m]&~act)|(r&act)
        else:raise ValueError(op)
    assert qs==init and cl[0]==flag and cl[M+1]==0 and len(stack)==1
    for i,(x,f) in enumerate(rows):
        t=sum(((cl[j+1]>>i)&1)<<j for j in range(M));expected=int(f and projected(x,t)==0)
        assert (ph>>i)&1==expected
    return ph
def native(rows,out):
    import numpy as np, kickmix as km
    from importlib.metadata import version
    assert version('kickmix')=='1.0.0'
    circs=[]
    for diag in (False,True):
        p=out/f'ghost36_{int(diag)}.kmb';h=write(gate_tape(diag),p);c=km.Circuit.from_file(str(p));assert c.num_qubits==Q and int(c.operation_statistics().num_toffoli_like)==34
        circs.append((c,h))
    for seed in (19,97):
        X=np.array([[bool(x>>i&1) for i in range(Q)] for x,f in rows],dtype=bool).T.copy();F=np.array([[f for x,f in rows]],dtype=bool);result=[]
        for diag,(c,h) in zip((False,True),circs):
            sim=km.Simulator(batch_size=len(rows),seed=seed,debug_print=False,counting_operations=True);sim.use_same_registers_as(c);q=km.array([km.q(i) for i in range(Q)]);f=km.array([km.b(0)]);scratch=km.array([km.b(i) for i in range(1,B)])
            sim.write_across_shots(q,X);sim.write_across_shots(f,F);sim.do(c)
            assert np.array_equal(sim.read_across_shots(q),X) and np.array_equal(sim.read_across_shots(f),F)
            S=sim.read_across_shots(scratch);P=sim.read_phase_flipped_across_shots().copy();assert not S[-1].any()
            if not diag:assert not S.any()
            else:
                expect=[bool(f and projected(x,sum(int(S[j,i])<<j for j in range(M)))==0) for i,(x,f) in enumerate(rows)]
                assert np.array_equal(P,expect)
            result.append(P)
        assert np.array_equal(*result)
    return {'native_shots':len(rows)*4,'errors':0,'static_paid':34,'hashes':[h for c,h in circs]}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--native',action='store_true');p.add_argument('--out',default='.');a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True);rows=fixtures();g=gate_tape(True)
    for seed in (19,97):reference(g,rows,seed)
    result={'reference_shots':len(rows)*2,'errors':0,'static_paid':34,'ops':len(gate_tape()),'G':G}
    if a.native:result.update(native(rows,out))
    print(json.dumps(result,indent=2));(out/'ghost36_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
