"""Exact all-input/all-HMR proof for the q9 comparison circuit."""
from pathlib import Path
import hashlib,json,kickmix,sym
def ops(path):
    return str(kickmix.Circuit.from_file(path)).splitlines()[23:]
old=ops('combined36.kmb')
new=ops('q9_virtual36.kmb')
lo,hi,hi2=15727,15735,15734
assert old[:lo]==new[:lo] and old[hi:]==new[hi2:]
s=sym.State()
s.apply(old[:lo])
assert not sym.add(s.q[9],sym.mul(s.q[8],s.q[23]))
a,b=s.fork(),s.fork()
a.apply(old[lo:hi],True)
b.apply(new[lo:hi2],True)
assert (a.q,a.bits,a.rot,a.sign,a.hmr,a.stack)==(b.q,b.bits,b.rot,b.sign,b.hmr,b.stack)
print(json.dumps(dict(inputs=sym.N,all_histories=True,window=[lo,hi],quantum_mismatches=0,classical_mismatches=0,phase_mismatches=0,sha256=hashlib.sha256(Path('q9_virtual36.kmb').read_bytes()).hexdigest()),indent=2))
