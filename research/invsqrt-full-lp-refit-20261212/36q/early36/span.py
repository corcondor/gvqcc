import os
import sys; sys.path.insert(0,'/home/claude/e36q')
import sim, numpy as np, json
OPS=sim.OPS; H=23; rows=sim.rows
N=int(sys.argv[1]); W=int(sys.argv[2]); lo=int(sys.argv[3]); hi=int(sys.argv[4])
xs=sim.sample(N); NS=len(xs); ONES=(1<<NS)-1
w=json.load(open(os.environ.get('WJSON','e36_w.json')))['w']
# stop points: data-changing conditional regions
STOP=set([9192,9200,9210,9218]+[n for n,(op,idx,c,b) in enumerate(OPS) if c is not None and op in("CX","CCX","X","SWAP","CSWAP","HMR") and False])
bad_blocks=[(9192,9198),(9200,9204),(9210,9216),(9218,9222)]
# bits whose condition guards paid gates
guard={}  # bit -> expected paid guarded
stack=[]
for n,(op,idx,c,b) in enumerate(OPS):
    if n<H: continue
    if op=="PUSH_CONDITION": stack.append(c); continue
    if op=="POP_CONDITION": stack.pop(); continue
    if w[n-H]>0 and w[n-H]<0.98:
        for bb in stack+([c] if c else []): guard[bb]=guard.get(bb,0)+w[n-H]
# full trace storing states in [lo, hi+W]
states={}
q=[sim.pack((xs>>j)&1) for j in range(22)]+[0]*14
def apply(op,idx,qq):
    if op=="CX": qq[idx[1]]^=qq[idx[0]]
    elif op=="CCX": qq[idx[2]]^=qq[idx[0]]&qq[idx[1]]
    elif op=="X": qq[idx[0]]^=ONES
    elif op=="SWAP": a,b=idx; qq[a],qq[b]=qq[b],qq[a]
    elif op=="CSWAP":
        c,a,b=idx; m=(qq[a]^qq[b])&qq[c]; qq[a]^=m; qq[b]^=m
    elif op=="HMR": qq[idx[0]]=0
bits=set(); stk=[True]; hmrs=[]
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    if lo<=n<=hi+W: states[n]=tuple(q)
    en=stk[-1] and (cond is None or cond in bits)
    if op=="PUSH_CONDITION": stk.append(en); continue
    if op=="POP_CONDITION": stk.pop(); continue
    if op=="BIT_INVERT": bits^={bit}; continue
    if op in("Z","CZ","CCZ","NEG","Z_POW"): continue
    if op=="HMR":
        bits.discard(bit)
        if lo<=n<=hi and bit in guard: hmrs.append((n,bit,idx[0],q[idx[0]]))
    if en: apply(op,idx,q)
    if n>hi+W: break
def insert(basis,v):
    while v:
        p=v&-v
        if p in basis: v^=basis[p]
        else: basis[p]=v; return True
    return False
def reduce(basis,v):
    while v:
        p=v&-v
        if p in basis: v^=basis[p]
        else: return v
    return 0
for (t0,bit,k,e) in hmrs:
    basis={}; cols=0; found=None
    insert(basis,ONES)
    seen=set()
    t=t0+1; prev=None
    while t<=t0+W and t in states:
        if any(a<=t<=b for a,b in bad_blocks): break
        s=states[t]
        if prev is None: changed=range(36)
        else: changed=[i for i in range(36) if s[i]!=prev[i]]
        for i in changed:
            for j in range(36):
                v=s[i]&s[j]
                if v and v not in seen:
                    seen.add(v); cols+=1; insert(basis,v)
        prev=s
        if len(basis)>NS//2: break
        if reduce(basis,e)==0: found=t; break
        t+=1
    print(t0,bit,"q%d"%k,"guard %.2f"%guard[bit],"rank",len(basis),"cols",cols,"reach",t-t0,"FOUND at %s"%found if found else "-",flush=True)
