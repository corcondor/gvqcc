import sym,kickmix,numpy as np,inspect,textwrap,json
S=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()[23:]
src=textwrap.dedent(inspect.getsource(sym.State.apply)).replace("    check(self.stack == [ONE], 'unclosed condition')","    return")
exec(src,sym.__dict__);step=sym.apply
t=sym.State()
out=[]
for i,l in enumerate(S[:20240]):
 if i in [20198,20239]:
  en=sym.mul(t.stack[-1],t.bits[l.split()[-1]])
  d=sym.mul(sym.mul(en,sym.mul(t.q[8],t.q[12])),sym.add(sym.ONE,t.q[20]))
  u=0
  for a in d.values():u|=a
  xs=np.flatnonzero(np.unpackbits(np.frombuffer(u.to_bytes((sym.N+7)//8,'little'),np.uint8),bitorder='little')[:sym.N])+1
  row=dict(op=i,bad_distinct_inputs=len(xs),first=[int(x) for x in xs[:8]],last=[int(x) for x in xs[-4:]])
  print(row);out.append(row)
 step(t,[l])
json.dump(out,open('false_candidates_full.json','w'),indent=2)
