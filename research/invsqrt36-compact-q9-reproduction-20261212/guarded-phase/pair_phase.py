import sym,kickmix,numpy as np,json,inspect,textwrap
from inv_guard import audit
from native_kmb import NativeKMB
from functools import reduce
S=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()[23:]
B,g,depth,*_=audit(NativeKMB.read('early36.kmb'))
src=textwrap.dedent(inspect.getsource(sym.State.apply)).replace("    check(self.stack == [ONE], 'unclosed condition')","    return")
exec(src,sym.__dict__);step=sym.apply
t=sym.State();P=[];st=[]
for p,s in enumerate(S):
 if s.startswith('CCZ '):
  gate,_,b=s.partition(' if ')
  v=reduce(sym.mul,[t.q[int(w[1:])] for w in gate.split()[1:]])
  en=sym.mul(t.stack[-1],t.bits[b]) if b else t.stack[-1]
  P.append((p,v,en,t.stack[-1],tuple(st),b,t.bits.copy()))
 if s.startswith('PUSH_CONDITION'):st.append(s.split()[-1])
 elif s=='POP_CONDITION':st.pop()
 step(t,[s])
del t
overlap=[];exact=[];comparisons=0
for i,(p,a,ga,ha,sa,ba,baall) in enumerate(P):
 for q,b,gb,hb,sb,bb,bball in P[i+1:]:
  if q-p>275:break
  comparisons+=1
  pr=B.prob(B.AND(g[p],g[q]))
  if not pr:continue
  tie=sym.add(a,b)
  d=sym.mul(ga,tie)
  o=sym.mul(sym.mul(ga,gb),tie)
  if not o:overlap.append(dict(origin=p,later=q,overlap=pr))
  if not d:
   item=dict(origin=p,later=q,paid_bound=2*pr,same_scope=(ha==hb and sa==sb),inline_flag_still_live=bool(ba) and baall[ba]==bball.get(ba))
   exact.append(item)
print('tested',comparisons,'agree_overlap',overlap,'same_product_earlier_guard',exact,flush=True)
json.dump(dict(inputs=sym.N,comparisons=comparisons,agree_overlap=overlap,exact=exact),open('pair_phase.json','w'),indent=2)
