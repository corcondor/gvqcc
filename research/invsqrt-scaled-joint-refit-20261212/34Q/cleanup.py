from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
import json,kickmix as km
from polish import drop
p=ArgumentParser();p.add_argument('src',type=Path);p.add_argument('dest',type=Path);a=p.parse_args()
c=km.Circuit.from_file(str(a.src));L=str(c).splitlines()
Z=drop(L)
d=km.Circuit('\n'.join(Z)+'\n')
d.to_file(a.dest,format='kmb')
print(json.dumps(dict(old=sha256(a.src.read_bytes()).hexdigest(),new=sha256(a.dest.read_bytes()).hexdigest(),
    old_ops=len(c),new_ops=len(d),old_paid=sum(l.startswith(('CCX ','CSWAP ','CCZ ')) for l in L),new_paid=sum(l.startswith(('CCX ','CSWAP ','CCZ ')) for l in Z))))
