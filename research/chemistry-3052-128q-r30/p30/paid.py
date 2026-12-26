"""Cross-check that every paid operation is outside measurement conditions."""
from pathlib import Path
import json
import kickmix as km
p=Path(__file__).resolve().parent
report=json.loads((p/'candidate_exact.json').read_text())
n=0
for row in report['banks']:
    k=row['bank']
    c=km.Circuit.from_file(str(p/'candidate'/f'angle_k_{k}.kmb'))
    scope=0
    paid=0
    for line in str(c).splitlines():
        name,*args=line.split()
        if name=='PUSH_CONDITION':
            scope+=1
        elif name=='POP_CONDITION':
            scope-=1
            assert scope>=0
        elif name in ('CCX','CCZ','CSWAP'):
            assert scope==0 and 'if' not in args, (k,line)
            paid+=1
    assert scope==0 and str(paid)==row['paid']
    n+=paid
    print(k,paid)
assert n==3052
print('Total',n,'all unconditional')
