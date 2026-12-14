import sys, os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','early36'))
import sim, numpy as np, random, json
OPS=sim.OPS; H=23
xs=np.arange(1,3133453,dtype=np.uint32); NS=len(xs); NB=(NS+7)//8; ONES=(1<<NS)-1
def unpack(v): return np.unpackbits(np.frombuffer(v.to_bytes(NB,'little'),dtype=np.uint8),bitorder='little')[:NS]
CK=set(int(a) for a in sys.argv[1].split(','))
rnd=random.Random(11)
q=[sim.pack((xs>>j)&1) for j in range(22)]+[0]*14
bits={}; stack=[ONES]; out={}
def analyze(n):
    arr=[unpack(q[i]).astype(np.uint64) for i in range(36)]
    nc=[i for i in range(36) if arr[i].any() and not arr[i].all()]
    key=np.zeros(NS,dtype=np.uint64)
    for i in nc: key|=arr[i]<<np.uint64(i)
    o=np.argsort(key,kind='stable'); ks=key[o]
    nd=int(1+np.count_nonzero(ks[1:]!=ks[:-1]))
    det=[]
    for i in nc:
        k2=key & ~(np.uint64(1)<<np.uint64(i))
        o2=np.argsort(k2,kind='stable'); a=k2[o2]; b=arr[i][o2]
        if not np.any((a[1:]==a[:-1])&(b[1:]!=b[:-1])): det.append(i)
    out[n]=dict(nonconst=len(nc),log2states=float(np.log2(nd)),determined=det)
    print(n,len(nc),round(np.log2(nd),3),det,flush=True)
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    if n in CK: analyze(n)
    m=stack[-1]
    if cond is not None: m&=bits.get(cond,0)
    if op=="PUSH_CONDITION": stack.append(m); continue
    if op=="POP_CONDITION": stack.pop(); continue
    if op=="BIT_INVERT": bits[bit]=bits.get(bit,0)^m; continue
    if op in("Z","CZ","CCZ","NEG","Z_POW"): continue
    if not m: continue
    if op=="HMR":
        k=idx[0]; r=rnd.getrandbits(NS)
        bits[bit]=(bits.get(bit,0)&~m)|(r&m); q[k]&=~m
    elif op=="CX": q[idx[1]]^=q[idx[0]]&m
    elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]&m
    elif op=="X": q[idx[0]]^=m
    elif op=="SWAP": a,b=idx; d=(q[a]^q[b])&m; q[a]^=d; q[b]^=d
    elif op=="CSWAP": c,a,b=idx; d=(q[a]^q[b])&q[c]&m; q[a]^=d; q[b]^=d
    if n>max(CK): break
json.dump(out,open('info_%s.json'%sys.argv[2],'w'))
