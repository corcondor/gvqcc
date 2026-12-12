import kickmix as km, numpy as np, json, sys
import os; KMB=os.environ.get("KMB","early36.kmb")
rows=str(km.Circuit.from_file(KMB)).splitlines(); H=23
w=json.load(open(os.environ.get('WJSON','e36_w.json')))['w']
def ops():
    O=[]
    for line in rows:
        op,*a=line.split()
        cond=a[-1] if "if" in a else None
        idx=tuple(int(t[1:]) for t in a if t.startswith("q"))
        bit=a[1] if op=="HMR" else (a[0] if op=="BIT_INVERT" else None)
        O.append((op,idx,cond,bit))
    return O
OPS=ops()
def sample(N,seed=5):
    rng=np.random.default_rng(seed)
    xs=np.unique(np.r_[np.arange(1,400),rng.integers(1,3133453,N),np.arange(3133452-100,3133453)]).astype(np.uint32)
    return xs
def pack(v): return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder="little"),"little")
def trace(xs, record):
    """record(n, q, info) called before each executed op. Control flow assumes all bits=... we follow data only; conditions ignored for data-changing ops? """
    NS=len(xs); ONES=(1<<NS)-1
    q=[pack((xs>>j)&1) for j in range(22)]+[0]*14
    for n,(op,idx,cond,bit) in enumerate(OPS):
        if n<H: continue
        record(n,q)
        if op in("PUSH_CONDITION","POP_CONDITION","BIT_INVERT","Z","CZ","CCZ","NEG","Z_POW"): continue
        if cond is not None: raise Exception("conditional data op %d %s"%(n,rows[n]))
        if op=="CX": q[idx[1]]^=q[idx[0]]
        elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]
        elif op=="X": q[idx[0]]^=ONES
        elif op=="SWAP": a,b=idx; q[a],q[b]=q[b],q[a]
        elif op=="CSWAP":
            c,a,b=idx; m=(q[a]^q[b])&q[c]; q[a]^=m; q[b]^=m
        elif op=="HMR": q[idx[0]]=0
        else: raise Exception(op)
    return q
