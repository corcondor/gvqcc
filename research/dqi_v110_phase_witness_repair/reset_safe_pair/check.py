"""Self-contained synthetic serialized KMB differential tests. Optional native SDK."""
import argparse, os, pathlib, random, struct, subprocess, tempfile
MASK=(1<<128)-1
Q,B=10,12
def gate(t,a=0,b=0,z=0,m=0,k=0): return (t,a,b,z,m,k)
def columns(g):
    t,a,b,z,m,k=g;n=(t>>4)&3;c={1:t}
    if n==1:c[7]=a
    if n==2:c.update({5:a,6:b})
    if n==3:c.update({2:a,3:b,4:z})
    if t&64 and (t&127) not in (6,7):c[8]=m
    if t&128:c[9]=k
    return c
def pack(t,b):return struct.pack('<QQ',t,len(b))+b
def write(path,gs):
    cols=[bytearray() for _ in range(12)]
    for g in gs:
        for i,x in columns(g).items():cols[i]+=struct.pack('<B' if i==1 else '<I',x)
    def reg(name,indices):
        n=name.encode();return pack(0,struct.pack('<II',len(n),len(indices))+n+struct.pack('<'+'I'*len(indices),*indices))
    data=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')+struct.pack('<IIII',2,Q,B,2)
    data+=struct.pack('<9Q',len(cols[1]),*[len(cols[i])//4 for i in (2,5,7,8,9)],0,0,0)
    data+=reg('Q',[(1<<31)|i for i in (0,1,2,3,Q-1)])+reg('C',[0,1,2,B-1])
    data+=b''.join(pack(i,cols[i]) for i in range(1,11))+pack(11,struct.pack('<Q',0))
    path.write_bytes(data)
def read(path):
    data=path.read_bytes();h=struct.unpack_from('<4I9Q',data,16);p=104;s={};regs=[]
    while p<len(data):
        t,n=struct.unpack_from('<QQ',data,p);p+=16;b=data[p:p+n];assert len(b)==n;p+=n
        if t:assert t not in s;s[t]=b
        else:regs.append(b)
    assert h[:4]==(2,Q,B,2) and len(regs)==2 and s[11]==bytes(8)
    assert h[4:10]==(len(s[1]),*[len(s[i])//4 for i in (2,5,7,8,9)])
    v={i:iter(x[0] for x in struct.iter_unpack('<I',s[i])) for i in range(2,10)}
    gs=[]
    for t in s[1]:
        a=b=z=m=k=0;n=(t>>4)&3
        if n==1:a=next(v[7])
        elif n==2:a,b=next(v[5]),next(v[6])
        elif n==3:a,b,z=next(v[2]),next(v[3]),next(v[4])
        if t&64 and (t&127) not in (6,7):m=next(v[8])
        if t&128:k=next(v[9])
        gs.append(gate(t,a,b,z,m,k))
    assert all(next(x,None) is None for x in v.values());return gs
def run(gs,seed):
    q=[sum(((i>>j)&1)<<i for i in range(128)) if j<4 else 0 for j in range(Q)]
    b=[sum(((i>>(j+4))&1)<<i for i in range(128)) if j<3 else 0 for j in range(B)]
    rng=random.Random(seed);stack=[MASK];ph=0;paid=[0]*128;hmr=0
    for t,a,d,z,m,c in gs:
        op=t&127;k=stack[-1]
        if t&128:k&=b[c&0x7fffffff]^(MASK if c>>31 else 0)
        if t==129:stack.append(k);continue
        if t==1:stack.pop();continue
        if (op&48)==48:
            for i in range(128):paid[i]+=(k>>i)&1
        if op==0:ph^=k
        elif op==16:ph^=k&q[a]
        elif op==32:ph^=k&q[a]&q[d]
        elif op==48:ph^=k&q[a]&q[d]&q[z]
        elif op==17:q[a]^=k
        elif op==18:
            ph^=k&rng.getrandbits(128)&q[a];q[a]&=~k
        elif op==33:q[d]^=k&q[a]
        elif op==34:x=k&(q[a]^q[d]);q[a]^=x;q[d]^=x
        elif op==49:q[z]^=k&q[a]&q[d]
        elif op==50:x=k&q[a]&(q[d]^q[z]);q[d]^=x;q[z]^=x
        elif op==64:b[m]&=~k
        elif op==65:b[m]|=k
        elif op==66:b[m]^=k
        elif op==80:
            r=rng.getrandbits(128);hmr+=1;ph^=k&r&q[a];q[a]&=~k;b[m]=(b[m]&~k)|(r&k)
        else:raise ValueError(t)
    assert stack==[MASK];return (q,b,ph,hmr),paid
def fixture(seed, native_abi=False):
    gs=[gate(33,0,4),gate(49,0,4,5),gate(17,4),gate(49,0,4,6),gate(48,0,4,1),gate(17,4),gate(48,0,4,1),gate(80,5,m=3),gate(144,0,k=3),gate(80,4,m=4),gate(144,0,k=4),gate(65,m=5),gate(64,m=5),gate(129,k=0),gate(194,m=0,k=0),gate(129,k=1|(1<<31)),gate(65,m=6),gate(64,m=6),gate(1),gate(1)]
    r=random.Random(seed);depth=0
    for i in range(250):
        if r.random()<.09 and depth<3:gs.append(gate(129,k=r.randrange(B)|(r.randrange(2)<<31)));depth+=1;continue
        if depth and r.random()<.15:gs.append(gate(1));depth-=1;continue
        t=r.choice([0,16,17,18,32,33,34,48,49,50,64,65,66,80]);a,d,z=r.sample(range(Q),3);m=r.randrange(B);c=r.randrange(B)|(r.randrange(2)<<31)
        gs.append(gate(t|(128 if r.random()<.55 else 0),a,d,z,m,c))
    gs.extend([gate(1)]*depth)
    # KickMix 1.0 rejects tagged classical condition indexes; keep that
    # extended-format case in the independent interpreter only.
    if native_abi:gs=[(t,a,b,z,m,k & 0x7fffffff) for t,a,b,z,m,k in gs]
    return gs
def native(before,after,seed):
    import numpy as np, kickmix as km
    circuits=[km.Circuit.from_file(str(p)) for p in (before,after)]
    q=km.array([km.q(i) for i in range(Q)]);b=km.array([km.b(i) for i in range(B)])
    q0=np.array([[(i>>j)&1 if j<4 else 0 for i in range(128)] for j in range(Q)],dtype=bool)
    b0=np.array([[(i>>(j+4))&1 if j<3 else 0 for i in range(128)] for j in range(B)],dtype=bool)
    out=[]
    for circ in circuits:
        sim=km.Simulator(batch_size=128,seed=seed,debug_print=False,counting_operations=True);sim.use_same_registers_as(circ)
        sim.write_across_shots(q,q0);sim.write_across_shots(b,b0);sim.do(circ)
        out.append([sim.read_across_shots(q),sim.read_across_shots(b),sim.read_phase_flipped_across_shots()])
    assert all(np.array_equal(a,b) for a,b in zip(*out))
def witness_fixture():
    # Reuse commuting product and distributed product; preserve phase
    # and invalidate witness after HMR. Five paid gates before; two with single lookup, one with parity.
    return [gate(49,0,1,4),gate(49,1,0,5),gate(48,0,1,2),
            gate(33,0,6),gate(33,1,6),gate(33,0,5),
            gate(49,6,0,7),gate(80,4,m=3),gate(80,5,m=4),gate(49,0,1,8)]

def parity_fixture():
    # w4=a*(b^c), w5=a*c. Neither wire alone is a*b.
    # Stop reusing the parity at HMR; exercise conditional value and phase.
    return [gate(33,1,6),gate(33,2,6),gate(49,0,6,4),gate(49,0,2,5),
            gate(177,0,1,8,k=0),gate(176,0,1,3,k=1),
            gate(80,5,m=3),gate(49,0,1,7)]
def reset_fixture():
    # A reset on a clean qubit still consumes a coin; so does R_IF disabled
    # by a classical flag. Both must survive before HMR on a live operand.
    return [gate(18,8),gate(64,m=4),gate(146,6,k=4),
            gate(80,1,m=3),gate(144,0,k=3)]
def main():
    p=argparse.ArgumentParser();p.add_argument('compiler',type=pathlib.Path);p.add_argument('--native',action='store_true');args=p.parse_args()
    checks=native_checks=0;ops=paid=0
    with tempfile.TemporaryDirectory() as td:
        a=pathlib.Path(td)/'a.kmb';b=pathlib.Path(td)/'b.kmb'
        for i in range(-3,24):
            original={-1:witness_fixture,-2:parity_fixture,-3:reset_fixture}[i]() if i<0 else fixture(i,args.native);write(a,original);original=read(a)
            with b.open('wb') as f:subprocess.run([str(args.compiler.resolve()),str(a),'--emit'],stdout=f,stderr=subprocess.DEVNULL,check=True)
            new=read(b);assert len(new)<=len(original)+sum((g[0]&48)==48 for g in original)-sum((g[0]&48)==48 for g in new)
            if i==-2 and "GVQCC_SINGLE_ONLY" not in os.environ:
                assert sum((g[0]&48)==48 for g in original)==5
                assert sum((g[0]&48)==48 for g in new)==3, new
                assert sum(g[0]==161 for g in new)==2
                assert sum(g[0]==160 for g in new)==2
            if i==-1:
                assert sum((g[0]&48)==48 for g in original)==5
                assert sum((g[0]&48)==48 for g in new)==(2 if "GVQCC_SINGLE_ONLY" in os.environ else 1), new
            assert [g for g in original if (g[0]&127) in (18,80)]==[g for g in new if (g[0]&127) in (18,80)]
            for seed in [17,391,997,20261129]:
                x,c=run(original,seed);y,d=run(new,seed);assert x==y and all(a>=b for a,b in zip(c,d)),(i,seed)
                checks+=128;paid+=sum(c)-sum(d)
            ops+=len(original)-len(new)
            if args.native:
                for seed in [17,391,997,20261129]:
                    native(a,b,seed);native_checks+=128
    print('serialized KMB checks',checks,'PASS; total static ops saved',ops,'total executed paid saved',paid,'native SDK lane comparisons',native_checks)
if __name__=='__main__':main()
