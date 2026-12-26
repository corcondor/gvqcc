#!/usr/bin/env python3
"""Use the 8-lane exact projection for small T89 bootstrap systems."""
import sys,subprocess
from pathlib import Path
folder=Path(__file__).resolve().parent
data=sys.stdin.buffer.read()
head,tail=data.split(b'\n',1)
d,m,tries,seed=head.split();d=int(d);m=int(m)
if 30<=d<=40 and m<=64 and m>=45 and (folder/'boot').exists():
    for k in range(5 if d>31 else 2):
        key=int(seed,16)+k*65537
        msg=f'{d} {m} {int(tries)} {key:x}\n'.encode()+tail
        out=subprocess.check_output([folder/'boot'],input=msg)
        if out:
            sys.stdout.buffer.write(out);break
else:
    sys.stdout.buffer.write(subprocess.check_output([folder/'target_step_base'],input=data))
