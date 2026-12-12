import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
import sim, random, json
OPS=sim.OPS; H=23
xs=sim.sample(500); NS=len(xs); ONES=(1<<NS)-1
def run(force, upto, seed=3):
    rnd=random.Random(seed)
    q=[sim.pack((xs>>j)&1) for j in range(22)]+[0]*14
    bits={}; stack=[ONES]; snaps={}
    for n,(op,idx,cond,bit) in enumerate(OPS):
        if n<H: continue
        if n in upto: snaps[n]=tuple(q)
        m=stack[-1]
        if cond is not None: m&=bits.get(cond,0)
        if op=="PUSH_CONDITION": stack.append(m); continue
        if op=="POP_CONDITION": stack.pop(); continue
        if op=="BIT_INVERT": bits[bit]=bits.get(bit,0)^m; continue
        if op in("Z","CZ","CCZ","NEG","Z_POW"): continue
        if not m: continue
        if op=="HMR":
            k=idx[0]; r=rnd.getrandbits(NS)
            if bit in force: r=ONES if force[bit] else 0
            bits[bit]=(bits.get(bit,0)&~m)|(r&m); q[k]&=~m
        elif op=="CX": q[idx[1]]^=q[idx[0]]&m
        elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]&m
        elif op=="X": q[idx[0]]^=m
        elif op=="SWAP": a,b=idx; d=(q[a]^q[b])&m; q[a]^=d; q[b]^=d
        elif op=="CSWAP": c,a,b=idx; d=(q[a]^q[b])&q[c]&m; q[a]^=d; q[b]^=d
    return snaps
T=[11700,11900,12100,12500,13000,13500,13800,14000,15000,20341]
for b in sys.argv[1:]:
    s0=run({b:0},set(T)); s1=run({b:1},set(T))
    print(b,[ (t, sum(1 for i in range(36) if s0[t][i]!=s1[t][i])) for t in T])
