"""Costed negative control: reschedule one q9-dependent measurement block."""
import hashlib,json
from pathlib import Path
import kickmix
from cost import cost
from kmb import read
file=Path('combined36.kmb')
assert hashlib.sha256(file.read_bytes()).hexdigest()=='8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df'
c=kickmix.Circuit.from_file(str(file)); text=str(c).splitlines(); h,r=text[:23],text[23:]
lo,hi=15727,15735
assert r[lo:hi]==['CX q9 q20','CX q20 q7','CX q20 q12','HMR q7 b1774','CZ q4 q12 if b1774','CZ q12 q20 if b1774','CX q20 q12','CX q9 q20']
a=['HMR q7 b1774','CZ q4 q12 if b1774','CZ q4 q20 if b1774','CZ q12 q20 if b1774',
   'CX q12 q4','CCZ q8 q23 q4 if b1774','CX q12 q4']
d=kickmix.Circuit('\n'.join(h+r[:lo]+a+r[hi:])+'\n')
out=Path('q9_virtual36.kmb');d.to_file(str(out),format='kmb')
print(json.dumps(dict(window=[lo,hi],official_candidate=False,b1403_unchanged=True,sha256=hashlib.sha256(out.read_bytes()).hexdigest(),parent=cost(read(file.read_bytes())[2]),child=cost(read(out.read_bytes())[2])),indent=2))
