"""Original circuit by Syed Asad Ali. Build and certify the three-row substitution."""
from solved import *
import hashlib
import kickmix
from expected import count
sys.path.insert(0,'fixdata')
import check_layout as proof
ops=json.loads(Path('paths.json').read_text())[293]
gates,mapping=complete(ops)
gates+=lt.finish(mapping)
assert Path('winning.ops').read_text().splitlines()==gates
raw=str(kickmix.Circuit.from_file('joined_merged36.kmb')).splitlines()
t,s,u,v=proof.load()
a=s.fork();a.apply(gates,True)
assert a.q==u.q and a.sign==u.sign and a.rot==u.rot and a.stack==u.stack
assert len(a.hmr)==len(set(a.hmr))
bad={k for k in a.bits.keys()|u.bits.keys() if a.bits.get(k)!=u.bits.get(k)}
assert not bad.intersection(' '.join(t[lt.HI:]).split())
print('PASS all inputs and all measurement histories, data, auxiliary, stack, sign, angles and live classical bits')
print('differing dead bits',sorted(bad))
new=raw[:23]+t[:lt.LO]+gates+t[lt.HI:]
fn='flex36.kmb'
kickmix.Circuit('\n'.join(new)+'\n').to_file(fn,format='kmb')
assert str(kickmix.Circuit.from_file(fn)).splitlines()==new
stats=count(fn)
assert stats['mean_rot']==33 and stats['mean_paid']==1426.3125 and stats['qubits']==36 and stats['mean_T']==5.5
print(stats)
