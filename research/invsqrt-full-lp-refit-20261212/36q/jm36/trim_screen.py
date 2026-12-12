import kickmix as km, numpy as np, json, sys, pickle
from multiprocessing import Pool
import os; KMB=os.environ.get("KMB","joined_merged36.kmb")
rows=str(km.Circuit.from_file(KMB)).splitlines()
H=23
w=json.load(open(os.environ.get("WJSON","jm_w.json")))["w"]
rng=np.random.default_rng(7)
xs=np.unique(np.r_[np.arange(1,600),rng.integers(1,3133453,2400),np.arange(3133452-200,3133453)]).astype(np.uint32)
NS=len(xs); ONES=(1<<NS)-1
def pack(v): return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder="little"),"little")
Q0=[pack((xs>>j)&1) for j in range(22)]+[0]*14
OPS=[]
for line in rows:
    op,*a=line.split()
    cond=a[-1] if "if" in a else None
    idx=tuple(int(t[1:]) for t in a if t.startswith("q"))
    bit=a[1] if op=="HMR" else (a[0] if op=="BIT_INVERT" else None)
    OPS.append((op,idx,cond,bit))
def run(skip=frozenset()):
    q=list(Q0); stack=[True]; bits=set(); er=[]; zp=[]; sign=0
    for n,(op,idx,cond,bit) in enumerate(OPS):
        if n<H: continue
        en=stack[-1] and (cond is None or cond in bits)
        if op=="PUSH_CONDITION": stack.append(en); continue
        if op=="POP_CONDITION": stack.pop(); continue
        if not en or n in skip: continue
        if op=="CX": q[idx[1]]^=q[idx[0]]
        elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]
        elif op=="X": q[idx[0]]^=ONES
        elif op=="SWAP": a,b=idx; q[a],q[b]=q[b],q[a]
        elif op=="CSWAP":
            c,a,b=idx; m=(q[a]^q[b])&q[c]; q[a]^=m; q[b]^=m
        elif op=="HMR": er.append(q[idx[0]]); q[idx[0]]=0; bits.discard(bit)
        elif op=="BIT_INVERT": bits^={bit}
        elif op=="Z": sign^=q[idx[0]]
        elif op=="CZ": sign^=q[idx[0]]&q[idx[1]]
        elif op=="CCZ": sign^=q[idx[0]]&q[idx[1]]&q[idx[2]]
        elif op=="NEG": sign^=ONES
        elif op=="Z_POW": zp.append(q[idx[0]])
    return q,er,zp,sign
BASE=run()
paid=[n for n in range(H,len(rows)) if OPS[n][0] in("CCX","CCZ","CSWAP") and w[n-H]>0]
def test(skip):
    q,er,zp,sign=run(frozenset(skip))
    if q!=BASE[0] or er!=BASE[1] or sign!=BASE[3]: return None
    return sum(a!=b for a,b in zip(zp,BASE[2]))
def cand(g):
    out=[]
    r=test((g,))
    if r is not None: out.append(((g,),r))
    txt=rows[g]; k=0
    for h in range(g+1,len(rows)):
        if rows[h]==txt:
            r=test((g,h))
            if r is not None: out.append(((g,h),r))
            k+=1
            if k>=3: break
    return out
if __name__=="__main__":
    print("NS",NS,"paid gates",len(paid),flush=True)
    with Pool(4) as p:
        res=[]
        for i,o in enumerate(p.imap_unordered(cand,paid,chunksize=8)):
            res+=o
            if o: print(o,flush=True)
    pickle.dump(res,open("screen.pkl","wb")); print("done",len(res))
