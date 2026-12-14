# 親 dfdc5f82 の B1（L4417–4499）を標本 3 万件で当てはめる。
# 使い方: python3 fit_b1_b2.py KMB  （kickmix が必要。KMB 本体はこのリポジトリに含めない）
import sys, random, numpy as np, kickmix as km
rows=str(km.Circuit.from_file(sys.argv[1])).splitlines(); H=23
def pack(v): return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder="little"),"little")
def snaps(xs,lines,seed=1):
    NS=len(xs); ONES=(1<<NS)-1; R=random.Random(seed)
    q=[pack((xs>>j)&1) for j in range(22)]+[0]*14; bits={}; stack=[]; out={}
    L=set(lines)
    for n in range(H,max(lines)+1):
        if n in L: out[n]=list(q)
        op,*a=rows[n].split(); c=ONES
        for s in stack: c&=s
        if 'if' in a: c&=bits.get(a[-1],0)
        if op=='PUSH_CONDITION': stack.append(bits.get(a[-1],0)); continue
        if op=='POP_CONDITION': stack.pop(); continue
        if op=='BIT_INVERT': bits[a[0]]=bits.get(a[0],0)^c; continue
        if op in('Z','CZ','CCZ','NEG','Z_POW','APPEND_TO_REGISTER','REGISTER'): continue
        idx=[int(t[1:]) for t in a if t.startswith('q')]
        if op=='CX': q[idx[1]]^=q[idx[0]]&c
        elif op=='CCX': q[idx[2]]^=q[idx[0]]&q[idx[1]]&c
        elif op=='X': q[idx[0]]^=c
        elif op=='SWAP':
            x,y=idx; m=(q[x]^q[y])&c; q[x]^=m; q[y]^=m
        elif op=='CSWAP':
            k,x,y=idx; m=(q[x]^q[y])&q[k]&c; q[x]^=m; q[y]^=m
        elif op=='HMR':
            w=idx[0]; r=R.getrandbits(NS); bits[a[1]]=(bits.get(a[1],0)&~c)|(r&c); q[w]&=~c
    return out
rng=np.random.default_rng(3)
xs=np.unique(rng.integers(1,3133453,30000)).astype(np.uint32); N=len(xs)
S=snaps(xs,[4417,4500])
arr=lambda v: np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:N].astype(np.int64)
a={w:arr(S[4417][w]) for w in range(36)}; e={w:arr(S[4500][w]) for w in range(36)}
R=[3,4,19,2,11,23]; inv=[0,1,0,1,0,0]
rin=sum(a[w]<<i for i,w in enumerate(R)); rout=sum((e[w]^inv[i])<<i for i,w in enumerate(R))
f=29+a[33]+4*a[24]+(1+2*a[8])*(a[12]+2*a[20])+5*a[8]
print('samples',N,'R_out(bit1,3 inverted) == R_in + f + q0 mod 64:',float(np.mean(rout==(rin+f+a[0])%64)))
