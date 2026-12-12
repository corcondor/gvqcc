import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
import sim, collections, json
OPS=sim.OPS; H=23; w=sim.w
stack=[]; attr=collections.defaultdict(float); kinds=collections.defaultdict(collections.Counter)
inv=set(); hmr={}; first={}
for n,(op,idx,cond,bit) in enumerate(OPS):
    if n<H: continue
    if op=="HMR": hmr.setdefault(bit,n)
    if op=="BIT_INVERT": inv.add(bit)
    if op=="PUSH_CONDITION": stack.append((cond.split()[-1] if ' ' in cond else cond, n)); continue
    if op=="POP_CONDITION": stack.pop(); continue
    c = cond if cond else (stack[-1][0] if stack else None)
    if c and w[n-H]>0:
        attr[c]+=w[n-H]; first.setdefault(c,n)
    if c: kinds[c][op]+=1
tot=sum(attr.values()); print('total paid under conditions',round(tot,2), 'bits',len(attr))
L=sorted(attr,key=lambda b:first[b])
out=[]
for b in L:
    k=kinds[b]; data=sum(k[o] for o in ('CX','CCX','X','SWAP','CSWAP'))
    out.append((b,hmr.get(b),first[b],round(attr[b],3),b in inv,data,dict(k)))
json.dump(out,open('condbits.json','w'))
for r in out: print(r[:6])
