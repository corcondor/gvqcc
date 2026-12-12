"""A deliberately cost-neutral, equivalent fusion for the real guard pair."""
import json,re
from pathlib import Path
import kickmix as km
c=km.Circuit.from_file('small.kmb')
lines=str(c).splitlines()
i=8252
assert lines[i:i+6]==[
 'CCZ q13 q15 q1 if b522','BIT_INVERT b522','PUSH_CONDITION if b522',
 'CCZ q13 q15 q1 if b519','POP_CONDITION','BIT_INVERT b522']
assert not any(re.search(r'\bb2146\b',s) for s in lines)
patch=['BIT_INVERT b2146 if b522','BIT_INVERT b2146 if b519',
       'PUSH_CONDITION if b522','BIT_INVERT b2146 if b519','POP_CONDITION',
       'CCZ q13 q15 q1 if b2146']
checks=[]
for p in (0,1):
 for m in (0,1):
  for z in (0,1):
   old=(p&z)^((1^p)&m&z);new=(p^m^(p&m))&z
   assert old==new
   checks.append((p,m,z,old,new,p+((1^p)&m),p^m^(p&m)))
assert sum(row[5] for row in checks)==sum(row[6] for row in checks)==6
Path('fused_guard_proof.json').write_text(json.dumps({'truth_table':checks,'old_expected_paid':.75,'new_expected_paid':.75},indent=2))
lines[i:i+6]=patch
km.Circuit('\n'.join(lines)+'\n').to_file('fused_guard.kmb',format='kmb')
