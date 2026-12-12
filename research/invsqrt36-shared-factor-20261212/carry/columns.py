"""Independent witness for the later-row quadratic quotient.
Original InvSqrt builder Syed Asad Ali. See enclosing NOTICE.
"""
import sys, hashlib
from pathlib import Path
import numpy as np
import kickmix

N=3133452
src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest() in {
    '8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407',
    'b361632ae8a3edeb5aea8e8df3decfd1b71f207862bdaaadcac386e2fff4ed6e'
}
tape=str(kickmix.Circuit.from_file(str(src))).splitlines()
chain=[24,29,25,31]+list(range(15))+[26,23]
rows={12895:0, **{13444+(i-1)*587:i for i in range(1,13)}}
def data(n):
    rng=np.random.default_rng(71)
    if n==N: xs=np.arange(1,N+1,dtype=np.uint32)
    else:
        xs=rng.integers(1,N+1,size=n,dtype=np.uint32)
        xs[:n//2]=np.arange(1,n//2+1)
        xs[n//2:]=rng.integers(n//2+1,N+1,size=n//2,dtype=np.uint32)
    def column(x):return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
    f=(1<<n)-1
    q=[column((xs>>k)&1)for k in range(22)]+[0]*14+[f]
    # All HMR outcomes are chosen zero, a legitimate branch.
    stack=[True];b=[False]*3000
    finish=0
    for i,row in enumerate(tape,1):
        if i==finish:
            assert q==w
            if z==12:break
        if i in rows:
            z=rows[i]
            assert all(q[j]==0 for j in [22,27,34])
            A=list(range(15,22))
            D=chain[z:z+9]
            c=chain[z-1] if z else 5
            u=q[c];G=[];w=q.copy()
            for k in range(7):
                a=q[A[k]];d=q[D[k]]^a^u;w[D[k]]=d;u^=(a^u)&(d^a);G.append(u)
            w[D[7]]^=f^u
            terminal=((f^u)&(f^w[D[7]]))^u
            w[D[8]]^=terminal
            if z:w[c]^=f
            finish=i+(492 if not z else 527)
            yield z,q.copy(),w,A,D,c,G,terminal
        if i<=23:continue
        gate,*args=row.split()
        cond=int(args[-1][1:]) if 'if' in args else None
        active=stack[-1] and (cond is None or b[cond])
        if gate=='PUSH_CONDITION':stack.append(active);continue
        if gate=='POP_CONDITION':stack.pop();continue
        if not active:continue
        if cond is not None:args=args[:-2]
        wires=[int(a[1:]) for a in args if a.startswith('q')]
        if gate=='BIT_INVERT':
            j=int(args[0][1:]);b[j]=not b[j]
        elif gate=='HMR':
            q[wires[0]]=0;b[int(args[1][1:])]=False
        elif gate in ('SWAP','CSWAP'):
            a,d=wires[-2:];e=q[a]^q[d]
            if len(wires)==3:e&=q[wires[0]]
            q[a]^=e;q[d]^=e
        elif gate in ('X','CX','CCX'):
            e=f
            for t in wires[:-1]:e&=q[t]
            q[wires[-1]]^=e
        else:assert gate in ('Z','CZ','CCZ','Z_POW','NEG')
def add(B,v):
    while v:
        k=v.bit_length()
        if k not in B:B[k]=v;return
        v^=B[k]
def quad(V):
    for j,x in enumerate(V):
        for y in V[:j+1]:yield x&y
def ranks():
    B={}
    for z,q,w,A,D,c,G,terminal in reversed(list(data(8192))):
        for x in quad(w):add(B,x)
        controls=[w[j] for j in range(37) if j not in (22,27,34)]
        V=[g&v for g in G for v in controls]+[x&y for j,x in enumerate(G)for y in G[:j]]
        E=B.copy()
        for x in V:add(E,x)
        print(z,len(B),len(V),len(E)-len(B),sep=' ')
        assert len(V)==259 and len(E)-len(B)==238
        # Every intermediate line of an unmodified following row lies in
        # the linear span of its entrance lines, its carries and its last toggle.
        for x in quad(q+G+[terminal]):add(B,x)
from itertools import combinations
def cubes(care):
    S=set(int(x) for x in care)
    for i,j in combinations(range(1,7),2):
        if j-i<3:continue
        um=(1<<i)|(1<<(i-1))|(1<<j)|(1<<(j-1))
        am=(1<<(i-1))|(1<<(j-1))
        uv=[x for x in range(128) if not (x&~um)]
        av=[x for x in range(128) if not (x&~am)]
        def valid():
            for c in [0,1]:
                for a in range(128):
                    if a&am:continue
                    if all(((a^b)|((a^b^127^u)<<7)|(c<<14)) in S for b in av for u in uv):
                        yield c,a
        assert next(valid(),None)==(0,0)

def coverage():
    for z,q,w,A,D,c,G,terminal in data(N):
        arr=np.zeros(N,np.uint16)
        V=[q[j]for j in A]+[w[j]for j in D[:7]]+[q[c]]
        for j,x in enumerate(V):
            v=np.unpackbits(np.frombuffer(x.to_bytes((N+7)//8,'little'),np.uint8),bitorder='little')[:N]
            arr|=v.astype(np.uint16)<<j
        k=int(np.bincount(arr).astype(bool).sum())
        assert k==(32768 if z<12 else 31588)
        cubes(np.unique(arr))
        print('support',z,k,'six cubes OK')
if __name__=='__main__':
    ranks()
    if '--all' in sys.argv:coverage()
