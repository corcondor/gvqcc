"""Check for guards directly on every paid instruction and enclosing condition."""
from pathlib import Path
import sys, json, collections
import kickmix
from exact import digest
d=Path(sys.argv[1])
rows=[]
for j in range(15):
 path=d/f'angle_k_{j}.kmb'
 c=kickmix.Circuit.from_file(str(path))
 counts=collections.Counter()
 stack=0
 for line in str(c).splitlines():
  op,*args=line.split()
  if op=='PUSH_CONDITION':stack+=1
  elif op=='POP_CONDITION':stack-=1
  assert stack>=0
  if op in ('CCZ','CCX','CSWAP'):
   assert not stack and 'if' not in args,(j,line)
   counts[op]+=1
 assert stack==0
 rows.append(dict(bank=j,counts=counts))
s=sum(sum(b['counts'].values())for b in rows)
assert s==3126
print(json.dumps(dict(submission_sha256=digest(d),paid=s,guarded=0,banks=rows),indent=2))
