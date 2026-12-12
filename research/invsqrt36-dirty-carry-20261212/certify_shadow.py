"""Exact equivalence at a dirty-carry handoff: output q14 differs only by P."""
from pathlib import Path
import hashlib,json,kickmix,sym
r=str(kickmix.Circuit.from_file('combined36.kmb')).splitlines()[23:]
assert r[15629:15631]==['HMR q7 b1771','CZ q6 q5 if b1771']
assert not any('b1771' in row.split() for row in r[15631:])
s=sym.State();s.apply(r[:15629])
P=s.q[7]
assert not s.q[14]
assert P==sym.mul(s.q[6],s.q[5])
a,b=s.fork(),s.fork()
a.apply(r[15629:15764],True)
b.apply(['SWAP q7 q14']+r[15631:15764],True)
assert [i for i,(x,y) in enumerate(zip(a.q,b.q)) if x!=y]==[14]
assert sym.add(a.q[14],b.q[14])==P
assert a.sign==b.sign and a.rot==b.rot
assert {k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k,{})!=b.bits.get(k,{})}=={'b1771'}
assert a.stack==b.stack==[sym.ONE]
print(json.dumps(dict(parent_sha256=hashlib.sha256(Path('combined36.kmb').read_bytes()).hexdigest(),legal_inputs=sym.N,all_prefix_and_local_measurement_histories=True,window=[15629,15764],only_data_difference='q14 XOR P',phase_difference_terms=0,removed_hmr='b1771',removed_hmr_no_read_later=True,next_op=r[15764]),indent=2))
