import kickmix as km, numpy as np, itertools, sys, pickle
rows=str(km.Circuit.from_file(sys.argv[1] if len(sys.argv)>1 else "joined_merged36.kmb")).splitlines()
H=23
rng=np.random.default_rng(5)
xs=np.unique(np.r_[np.arange(1,513),rng.integers(1,3133453,3500)]).astype(np.uint32); NS=len(xs)
ones=(1<<NS)-1
def pack(v): return int.from_bytes(np.packbits(v.astype(np.uint8),bitorder="little"),"little")
q=[pack((xs>>j)&1) for j in range(22)]+[0]*14
# find paid repair: HMR qW bK followed (soon) by block conditioned on bK containing paid gate
hmr={}  # bit -> (line, f)
targets=[]  # (line, bit, f)
stack=[True]; bits=set()
snap_every=10; snaps=[]
paidblock={}
for i,l in enumerate(rows):
    if l.startswith("PUSH_CONDITION"):
        b=l.split()[-1]; depth=0; j=i; paid=False
        while True:
            if rows[j].startswith("PUSH"): depth+=1
            if rows[j].startswith("POP"): depth-=1
            if rows[j].split()[0] in ("CCX","CCZ","CSWAP"): paid=True
            if depth==0: break
            j+=1
        if paid: paidblock.setdefault(b,[]).append(i)
    elif l.split()[0] in ("CCX","CCZ","CSWAP") and l.split()[-2:-1]==["if"]:
        paidblock.setdefault(l.split()[-1],[]).append(i)
for n,line in enumerate(rows):
    op,*args=line.split()
    if n>=H and (n-H)%snap_every==0: snaps.append((n,list(q)))
    en=stack[-1] and ("if" not in args or args[-1] in bits)
    if op=="PUSH_CONDITION": stack.append(en); continue
    if op=="POP_CONDITION": stack.pop(); continue
    if not en or op in("REGISTER","APPEND_TO_REGISTER"): continue
    if op=="BIT_INVERT": bits^={args[0]}; continue
    idx=[int(a[1:]) for a in args if a.startswith("q")]
    if op=="X": q[idx[0]]^=ones
    elif op=="CX": q[idx[1]]^=q[idx[0]]
    elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]
    elif op=="SWAP": a,b=idx; q[a],q[b]=q[b],q[a]
    elif op=="CSWAP":
        c,a,b=idx; m=(q[a]^q[b])&q[c]; q[a]^=m; q[b]^=m
    elif op=="HMR":
        b=args[1]
        if b in paidblock: targets.append((n,b,q[idx[0]]))
        q[idx[0]]=0; bits.discard(b)
    elif op in("Z","CZ","CCZ","Z_POW","NEG"): pass
    else: raise ValueError(line)
assert stack==[True] and all(v==0 for v in q[22:]);print("NS",NS,"targets",len(targets),"snaps",len(snaps),flush=True)
pickle.dump(dict(targets=targets,snaps=snaps,NS=NS,xs=xs),open("later.pkl","wb"))
