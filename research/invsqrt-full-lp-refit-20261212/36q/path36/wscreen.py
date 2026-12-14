"""Global window screen. Coin-0 replay (all HMR outcomes 0, classical bits exact).
For each window [t0,t1) with local wires T (all wires touched by executed gates):
X = T at t0 (+1), O = T at t1. Products needed k satisfy
  k >= rank[X,O]-rank X,  k >= 1+(rank[D2(X),O]-rank D2(X)),  k >= 2+(rank[D3,O]-rank D3)
Compare with executed paid gates in the window."""
import sys, re, json
import numpy as np, kickmix
from itertools import combinations
path=sys.argv[1]; NS=int(sys.argv[2]); GRID=int(sys.argv[3]); LENS=list(map(int,sys.argv[4].split(','))); out=sys.argv[5]
rows=str(kickmix.Circuit.from_file(path)).splitlines()[23:]
xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(7).integers(1,3133453,size=NS)]).astype(np.uint32)
N=len(xs); ALL=(1<<N)-1
q=[int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little') for j in range(22)]+[0]*14
bits={}; stack=[True]
snap={}; info=[]   # per row: (executed, wires touched, paid)
for i,row in enumerate(rows):
    if i%GRID==0: snap[i]=q[:]
    gate,_,b=row.partition(' if ')
    op,*args=gate.split()
    en=stack[-1] and (bits.get(b,0)==1 if b else True)
    if op=='PUSH_CONDITION': stack.append(en); info.append((False,(),0)); continue
    if op=='POP_CONDITION': stack.pop(); info.append((False,(),0)); continue
    w=[int(x[1:]) for x in args if x.startswith('q')]
    if not en: info.append((False,(),0)); continue
    paid=0
    if op=='HMR': q[w[0]]=0; bits[args[-1]]=0
    elif op=='BIT_INVERT': bits[args[-1]]=bits.get(args[-1],0)^1
    elif op=='X': q[w[0]]^=ALL
    elif op=='CX': q[w[1]]^=q[w[0]]
    elif op=='CCX': q[w[2]]^=q[w[0]]&q[w[1]]; paid=1
    elif op=='SWAP': q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
    elif op=='CSWAP':
        d=q[w[0]]&(q[w[1]]^q[w[2]]); q[w[1]]^=d; q[w[2]]^=d; paid=1
    elif op=='CCZ': paid=1
    elif op in ('Z','CZ','NEG','Z_POW'): pass
    else: raise ValueError(row)
    info.append((True,tuple(w) if op not in ('Z','CZ','NEG','Z_POW','CCZ') else tuple(w),paid))
snap[len(rows)]=q[:]
def rank_add(B,v):
    while v:
        b=v.bit_length()
        if b in B: v^=B[b]
        else: B[b]=v; return 1
    return 0
def words(vals):
    a=np.zeros(N,dtype=np.uint64)
    for k,v in enumerate(vals):
        bb=np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype='u1'),bitorder='little')[:N]
        a|=bb.astype(np.uint64)<<np.uint64(k)
    return a
res=[]
keys=sorted(snap)
for t0 in keys:
    for L in LENS:
        t1=t0+L
        if t1 not in snap: continue
        ex=[info[i] for i in range(t0,t1) if info[i][0]]
        T=sorted({x for e in ex for x in e[1]})
        k=sum(e[2] for e in ex)
        if k==0 or len(T)>40: continue
        X0=[snap[t0][j] for j in T]; O1=[snap[t1][j] for j in T]
        wx=words(X0); 
        uniq,idx=np.unique(wx,return_index=True)
        def tt(v):
            bb=np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype='u1'),bitorder='little')[:N][idx]
            return int.from_bytes(np.packbits(bb,bitorder='little'),'little')
        # consistency: O must be function of X on words
        wo=words(O1)
        ok=len(np.unique(np.stack([wx,wo]),axis=1)[0])==len(uniq)
        X=[tt(v) for v in X0]; O=[tt(v) for v in O1]; M=len(uniq); one=(1<<M)-1
        X=[x for x in X if x not in (0,one)]
        B1={}; [rank_add(B1,v) for v in [one]+X]
        r1=len(B1); C=dict(B1); [rank_add(C,v) for v in O]; lb0=len(C)-r1
        B2=dict(B1); [rank_add(B2,a&b) for a,b in combinations(X,2)]
        r2=len(B2); C=dict(B2); [rank_add(C,v) for v in O]; d2=len(C)-r2
        lb=max(lb0,1+d2 if d2 else 0)
        d3=None
        if len(X)<=20 and r2<M:
            B3=dict(B2); [rank_add(B3,a&b&c) for a,b,c in combinations(X,3)]
            r3=len(B3); C=dict(B3); [rank_add(C,v) for v in O]; d3=len(C)-r3
            if d3: lb=max(lb,2+d3)
        res.append(dict(t0=t0,t1=t1,k=k,lb=lb,lb0=lb0,d2=d2,d3=d3,nT=len(T),words=M,fn=bool(ok)))
        if k-lb>=1: print(res[-1],flush=True)
json.dump(res,open(out,'w'))
