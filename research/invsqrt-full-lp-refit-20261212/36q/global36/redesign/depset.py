# 貸し出し候補の線が、窓の始点/終点で他の何本の線から決まるか（貪欲に最小化）
import sys, os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','early36'))
import sim, numpy as np, random
OPS=sim.OPS; H=23
xs=np.random.RandomState(3).choice(np.arange(1,3133453),300000,replace=False).astype(np.uint32)
NS=len(xs)
q=[((xs>>j)&1).astype(bool) for j in range(22)]+[np.zeros(NS,bool) for _ in range(14)]
CK={8716:7,10727:7,9477:24,13254:24,9852:31,14024:31,9977:22,14036:22}
def det(arr,w,S):
    key=np.zeros(NS,np.uint64)
    for i in S: key|=arr[i].astype(np.uint64)<<np.uint64(i)
    o=np.argsort(key,kind='stable'); a=key[o]; b=arr[w][o]
    return not np.any((a[1:]==a[:-1])&(b[1:]!=b[:-1]))
def analyze(n,w):
    arr=q; nc=[i for i in range(36) if i!=w and arr[i].any() and not arr[i].all()]
    if not det(arr,w,nc): print(n,'q%d'%w,'not determined',flush=True); return
    S=list(nc)
    changed=True
    while changed:
        changed=False
        for i in list(S):
            T=[j for j in S if j!=i]
            if det(arr,w,T): S=T; changed=True
    print(n,'q%d'%w,'min dep set',len(S),S,flush=True)
stack=[np.ones(NS,bool)]; bits={}
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    if n in CK: analyze(n,CK[n])
    if n>max(CK): break
    m=stack[-1]
    if cond is not None: m=m&bits.get(cond,np.zeros(NS,bool))
    if op=="PUSH_CONDITION": stack.append(m); continue
    if op=="POP_CONDITION": stack.pop(); continue
    if op=="BIT_INVERT": bits[bit]=bits.get(bit,np.zeros(NS,bool))^m; continue
    if op in("Z","CZ","CCZ","NEG","Z_POW"): continue
    if not m.any(): continue
    if op=="HMR":
        bits[bit]=np.zeros(NS,bool); q[idx[0]]=q[idx[0]]&~m
    elif op=="CX": q[idx[1]]=q[idx[1]]^(q[idx[0]]&m)
    elif op=="CCX": q[idx[2]]=q[idx[2]]^(q[idx[0]]&q[idx[1]]&m)
    elif op=="X": q[idx[0]]=q[idx[0]]^m
    elif op=="SWAP":
        a,b=idx; d=(q[a]^q[b])&m; q[a]=q[a]^d; q[b]=q[b]^d
    elif op=="CSWAP":
        c,a,b=idx; d=(q[a]^q[b])&q[c]&m; q[a]=q[a]^d; q[b]=q[b]^d
