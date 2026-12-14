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
    T=[13,17,28]
    trip=(arr[13]|(arr[17]<<np.uint64(1))|(arr[28]<<np.uint64(2)))
    nc=[i for i in range(36) if i not in T and arr[i].any() and not arr[i].all()]
    key=np.zeros(NS,dtype=np.uint64)
    for i in nc: key|=arr[i]<<np.uint64(i)
    o=np.argsort(key,kind='stable'); ks=key[o]; tr=trip[o]
    starts=np.r_[0,np.nonzero(ks[1:]!=ks[:-1])[0]+1]; ends=np.r_[starts[1:],NS]
    pm=np.zeros(len(starts),dtype=np.int64)
    np.bitwise_or.at(pm,np.repeat(np.arange(len(starts)),ends-starts),(1<<tr.astype(np.int64)))
    cnt=np.array([bin(int(v)).count('1') for v in np.unique(pm)])
    from collections import Counter
    hist=Counter(bin(int(v)).count('1') for v in pm)
    res={'hist':dict(hist)}
    # parity v constant within each group?
    par={}
    for v in range(1,8):
        bitsv=np.zeros(len(starts),dtype=bool); ok=True
        for p in range(8):
            if bin(p&v).count('1')%2: 
                pass
        # group has patterns mask pm; parity constant iff all patterns in mask share v.p parity
        m1=sum(1<<p for p in range(8) if bin(p&v).count('1')%2)
        m0=255^m1
        okv=not np.any(((pm&m1)!=0)&((pm&m0)!=0))
        par[v]=bool(okv)
    res['parity_const']=par
    out[n]=res
    print(n,res,flush=True)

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
json.dump({str(k):v for k,v in out.items()},open('trip_%s.json'%sys.argv[2],'w'),default=str)
