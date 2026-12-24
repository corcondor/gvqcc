"""Check the stronger claim that every measurement history costs exactly 3063."""
import json
from pathlib import Path
import sys
import kickmix as km

def count(path):
    ops=str(km.Circuit.from_file(str(path))).splitlines()
    count=0
    for line in ops:
        t=line.split()
        if t[0] in ('PUSH_CONDITION','POP_CONDITION'):
            raise ValueError('Nested condition in '+path.name)
        if t[0] in ('CCX','CCZ','CSWAP'):
            if 'if' in t:
                raise ValueError('Guarded paid gate in '+path.name)
            count+=1
    return count

def main(out):
    vector=[count(out/f'angle_k_{i}.kmb') for i in range(15)]
    if sum(vector)!=3063:raise ValueError(vector)
    print(json.dumps(dict(per_bank=vector,unconditional=sum(vector),guarded=0),indent=2))
if __name__=='__main__':
    main(Path(sys.argv[1]))
