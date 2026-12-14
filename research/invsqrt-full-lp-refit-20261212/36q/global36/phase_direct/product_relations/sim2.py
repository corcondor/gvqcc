# データ線と古典ビットを標本ごとに追う簡易シミュレータ（HMR の結果は乱数）
import kickmix as km, numpy as np, random
H=23
def load(path): return str(km.Circuit.from_file(path)).splitlines()
def pack(v): return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder="little"),"little")
def sample(N,seed=5):
    rng=np.random.default_rng(seed)
    return np.unique(np.r_[np.arange(1,400),rng.integers(1,3133453,N),np.arange(3133452-100,3133453)]).astype(np.uint32)
def run(rows,xs,record=None,seed=1,stop=None):
    NS=len(xs); ONES=(1<<NS)-1; R=random.Random(seed)
    q=[pack((xs>>j)&1) for j in range(22)]+[0]*14
    bits={}; stack=[]
    for n in range(H,len(rows)):
        if stop and n>=stop: break
        if record: record(n,q,bits)
        op,*a=rows[n].split()
        c=ONES
        for s in stack: c&=s
        if 'if' in a:
            b=a[-1]; c&=bits.get(b,0)
        if op=='PUSH_CONDITION': stack.append(bits.get(a[-1],0)); continue
        if op=='POP_CONDITION': stack.pop(); continue
        if op=='BIT_INVERT': bits[a[0]]=bits.get(a[0],0)^c; continue
        if op in('Z','CZ','CCZ','NEG','Z_POW','APPEND_TO_REGISTER','REGISTER'): continue
        idx=[int(t[1:]) for t in a if t.startswith('q')]
        if op=='CX': q[idx[1]]^=q[idx[0]]&c
        elif op=='CCX': q[idx[2]]^=q[idx[0]]&q[idx[1]]&c
        elif op=='X': q[idx[0]]^=c
        elif op=='SWAP':
            a_,b_=idx; m=(q[a_]^q[b_])&c; q[a_]^=m; q[b_]^=m
        elif op=='CSWAP':
            cc,a_,b_=idx; m=(q[a_]^q[b_])&q[cc]&c; q[a_]^=m; q[b_]^=m
        elif op=='HMR':
            w=idx[0]; r=R.getrandbits(NS)
            bits[a[1]]=(bits.get(a[1],0)&~c)|(r&c); q[w]&=~c
        else: raise Exception(rows[n])
    return q,bits
