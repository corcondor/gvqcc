from quick import *
from opt import factor_grouped as alt
from factor import factor
import json
D=json.load(open(sys.argv[1]));rows=D['rows'];BANK=D['bank']
idx=D.get("ord_full",list(range(len(D["gates"]))))[len(D["first_gates"])]
first=D["first_gates"]
U=D['U81_199'][:]+[D['p1_199'],D['p2_199'],D['p3_199']]
cols=[D[k][g]for g in first for k in ('hu_199','hv_199')]+D.get('partial_controls',[D.get('partial',D['hu_199'][idx])])
B=bs(U);T=U+[v for v in cols if add(B,v)[0]]
print('target',len(T),len(U),idx,flush=True)
pf=Path(sys.argv[2]+".pairs")
out=json.loads(pf.read_text()) if pf.is_file() else []
for a,b in out:
 assert not red(bs(U),a)[0] and not red(bs(U),b)[0] and red(bs(U),a&b)[0] and not red(bs(T),a&b)[0]
 U.append(a&b)
import itertools
# joint two products, charge only one excess coordinate in the quotient
def hit(rng,U,T):
  n=len(U);Z=[v for v in U if v not in (D['p2_199'],D['p3_199'])]
  seed={k:(v,0)for k,(v,j)in bs(T).items()}; UB=bs(U)
  while True:
    a=apply(Z,rng.getrandbits(len(Z)))^D['p2_199']
    c=apply(Z,rng.getrandbits(len(Z)))^D['p3_199']
    B=dict(seed)
    for i,y in enumerate([a&u for u in U]+[c&u for u in U]):
        r,m=add(B,y,1<<i)
        if r:continue
        b=apply(U,m&((1<<n)-1));d=apply(U,m>>n)
        v=a&b;w=c&d
        if not red(seed,v)[0] or not red(UB,v^w)[0]:continue
        if rank(Z+[v,w,D['p2_199'],D['p3_199']])!=n+2:continue
        return [(a,b),(c,d)]
base=U[:];target=T[:];start=len(out)
k=int(sys.argv[3])
rng=random.Random(2567+k)
for rep in range(30):
   U=base[:];T=target[:]
   pair=hit(rng,U,T); U.extend([a&b for a,b in pair]); T.append(U[-2])
   more=[]
   print('bridge',rep,len(U),flush=True)
   while len(U)<len(T):
      t=time.time()
      ab=None
      if len(U)<76:ab=factor_grouped(U,T,U,rng.randrange(1<<30),rows)
      if not ab and len(U)>=72 and len(U)<85:ab=alt(U,T,U,rng.randrange(1<<30),rows)
      if not ab and len(U)<74:break
      if not ab:ab=factor(U,T,U,rng.randrange(1<<30),nr=len(rows),rows=rows)
      a,b=ab;more.append(ab);U.append(a&b)
      print('win',rep,len(U),round(time.time()-t,4),flush=True)
      open(sys.argv[2]+f'.{k}.{rep}.tmp','w').write(json.dumps(dict(D,stage3=out+pair+more,aux_start=start)))
   if len(U)==len(T):
      open(sys.argv[2]+f'.{k}.done','w').write(json.dumps(dict(D,stage3=out+pair+more,aux_start=start)));break
