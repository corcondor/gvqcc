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
while len(U)<len(T):
 t0=time.time()
 ab=None
 if len(U)<76:ab=factor_grouped(U,T,U,924000+BANK*1000+len(U),rows)
 if not ab and len(U)<85 and len(U)>70:ab=alt(U,T,U,924000+BANK*1000+len(U),rows)
 if not ab and len(U)<73:raise ValueError('need a further independent direction')
 if not ab:ab=factor(U,T,U,825000+BANK*1000+len(U),nr=len(rows),rows=rows)
 a,b=ab
 print(len(U),round(time.time()-t0,4),flush=True)
 U.append(a&b)
 out.append((a,b))
 open(sys.argv[2]+".pairs","w").write(json.dumps(out))
D['stage3']=out
open(sys.argv[2],'w').write(json.dumps(D))
