"""Research ablation only. 37th line is costly and unavailable at 36Q."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"base"))
import sym,kickmix
from expected import count
parent=Path(__file__).resolve().parent.parent/'csa5_merged36.kmb'
if not parent.exists():parent=parent.parent/"base"/parent.name
raw=str(kickmix.Circuit.from_file(str(parent))).splitlines();s=raw[23:]
P=s[:]
for j,i in reversed(list(enumerate([9235]+list(range(9369,11050,140))))):
 m=2201+12*j
 a=s.index(f'HMR q15 b{m}');b=s.index(f'HMR q30 b{m+2}')
 e=next(k for k in range(b,len(s))if s[k].startswith('CX q16 q'))
 u=next(y.split()[2]for y in s[i:a]if y.startswith('CCX q16 '));r=s[i].split()[2];x=s[i+1].split()[1]
 v=s.index(f'PUSH_CONDITION if b{m+2}',b)
 k=next(k for k in range(v,e)if s[k].startswith('CZ q21 q'))
 q=['SWAP q15 q36']+s[a+1:b+1]+[s[v]]+[r.replace('q15','q36')for r in s[k:k+7]]+['POP_CONDITION',f'HMR q36 b{m}',f'PUSH_CONDITION if b{m}',f'CZ q16 {u}',f'CZ {x} {u}',f'CCZ q35 {r} {u}']
 q += [f'Z {x}',f'CZ q35 {r}']
 if j:q.extend([f'Z {u}','NEG'])
 q.append('POP_CONDITION')
 assert s[e-1]=='POP_CONDITION'
 P[a:e]=q
t=sym.State();t.q.append({});t.apply(s[:9235]);z=t.fork()
t.apply(s[9235:11156],True);z.apply(P[9235:len(P)-(len(s)-11156)],True)
print('diff',sum(a!=b for a,b in zip(t.q,z.q)),len(sym.add(t.sign,z.sign)),flush=True)
assert (t.q,t.sign,t.rot,t.stack)==(z.q,z.sign,z.rot,z.stack)
assert not {k for k in t.bits.keys()|z.bits.keys()if t.bits.get(k)!=z.bits.get(k)}.intersection(' '.join(s[11156:]).split())
assert len(z.hmr)==len(set(z.hmr))
print('PASS all',sym.N,'inputs, all HMR outcomes, phases, data and live classical bits')
fn='extra37.kmb'
kickmix.Circuit('\n'.join(raw[:23]+P)+'\n').to_file(fn,format='kmb')
print(count(fn))
