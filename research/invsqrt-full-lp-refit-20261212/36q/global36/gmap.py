import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
import sim, numpy as np, random, json
from cubic import insert, reduce
OPS=sim.OPS; H=23; w=sim.w
xs=sim.sample(int(sys.argv[1])); NS=len(xs); ONES=(1<<NS)-1
rnd=random.Random(7)
q=[sim.pack((xs>>j)&1) for j in range(22)]+[0]*14
bits={}; stack=[ONES]; out=[]
STEP=int(sys.argv[2]) if len(sys.argv)>2 else 10
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    if (n-H)%STEP==0:
        const=[i for i in range(36) if q[i]==0 or q[i]==ONES]
        basis={}; insert(basis,ONES); dep=[]
        for i in range(36):
            if i in const: continue
            if not insert(basis,q[i]): dep.append(i)
        out.append((n,len(const),len(dep),len(stack)-1))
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
json.dump(out,open('gmap.json','w'))
