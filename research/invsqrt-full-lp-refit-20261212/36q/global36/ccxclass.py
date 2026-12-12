import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
import sim, random, json, collections
OPS=sim.OPS; H=23; w=sim.w
xs=sim.sample(3000); NS=len(xs); ONES=(1<<NS)-1
rnd=random.Random(7)
q=[sim.pack((xs>>j)&1) for j in range(22)]+[0]*14
bits={}; stack=[ONES]; res=[]
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    m=stack[-1]
    if cond is not None: m&=bits.get(cond,0)
    if op=="PUSH_CONDITION": stack.append(m); continue
    if op=="POP_CONDITION": stack.pop(); continue
    if op=="BIT_INVERT": bits[bit]=bits.get(bit,0)^m; continue
    if op in("CCZ",) and w[n-H]>0: res.append((n,'CCZ',w[n-H],None,None,len(stack)-1))
    if op in("Z","CZ","CCZ","NEG","Z_POW"): continue
    if op=="CCX" and w[n-H]>0:
        a,b,t=idx; pre=q[t]&m; post=(q[t]^(q[a]&q[b]))&m
        res.append((n,'CCX',w[n-H],pre==0,post==0,len(stack)-1))
    if op=="CSWAP" and w[n-H]>0: res.append((n,'CSWAP',w[n-H],None,None,len(stack)-1))
    if not m: continue
    if op=="HMR":
        k=idx[0]; r=rnd.getrandbits(NS)
        bits[bit]=(bits.get(bit,0)&~m)|(r&m); q[k]&=~m
    elif op=="CX": q[idx[1]]^=q[idx[0]]&m
    elif op=="CCX": q[idx[2]]^=q[idx[0]]&q[idx[1]]&m
    elif op=="X": q[idx[0]]^=m
    elif op=="SWAP": a,b=idx; d=(q[a]^q[b])&m; q[a]^=d; q[b]^=d
    elif op=="CSWAP": c,a,b=idx; d=(q[a]^q[b])&q[c]&m; q[a]^=d; q[b]^=d
json.dump(res,open('ccx.json','w'))
c=collections.defaultdict(float); k=collections.Counter()
for n,typ,wt,pre0,post0,d in res:
    key=(typ,pre0,post0,d>0); c[key]+=wt; k[key]+=1
for key in sorted(c,key=lambda x:-c[x]): print(key,k[key],round(c[key],2))
