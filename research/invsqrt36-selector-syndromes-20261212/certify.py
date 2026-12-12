"""Direct binary replay. Full domain and independent measurement variables."""
import sym,kickmix
from expected import count
from pathlib import Path
def tape(fn):return str(kickmix.Circuit.from_file(fn)).splitlines()
def check(paths):
 assert sym.N==3133452
 parent=tape('flex36.kmb');begin=19386+23;end=19938+23
 t=sym.State();t.apply(parent[23:begin]);a=t.fork();a.apply(parent[begin:end],True)
 for name in paths:
  new=tape(name)
  assert new[:begin]==parent[:begin] and new[-(len(parent)-end):]==parent[end:]
  p=new[begin:len(new)-len(parent)+end]
  z=t.fork();z.apply(p,True)
  delta=sym.add(a.sign,z.sign)
  print(name,'sign differences',len(delta),'data differences',[j for j in range(36)if a.q[j]!=z.q[j]],flush=True)
  for k,v in list(delta.items())[:4]:print(k,v.bit_count(),(v&-v).bit_length(),flush=True)
  assert a.q==z.q and not delta and a.rot==z.rot and a.stack==z.stack and len(z.hmr)==len(set(z.hmr))
  bad={k for k in a.bits.keys()|z.bits.keys()if a.bits.get(k)!=z.bits.get(k)}
  assert not bad.intersection(' '.join(parent[end:]).split())
  stats=count(name)
  assert stats['qubits']==36 and stats['mean_rot']==33 and stats['mean_T']==5.5
  print('PASS all',sym.N,'all HMR outcomes, wires, live bits, stack, signs, angles',stats['mean_paid'],flush=True)
if __name__=='__main__':
 import sys
 check(sys.argv[1:]or sorted(str(p)for p in Path('.').glob('*.kmb')if p.name!='flex36.kmb'))
