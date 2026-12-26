"""Confirm that a change of coordinates changes only the implementation."""
import json
import hashlib
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
from dual.rebuild import NativeKMB
from dual.inner import root

here=Path(__file__).resolve().parent
def inspect(path):
    raw=path.read_bytes()
    kmb=NativeKMB.parse(raw)
    counts=Counter(op.raw for op in kmb.ops)
    return dict(sha256=hashlib.sha256(raw).hexdigest(), **kmb.stats(),
                x=counts[17], cx=counts[33], cz_if=counts[160],
                z_if=counts[144], sign_if=counts[128])
def compare(k):
    certificate=here/'certificates'/f'bank{k}.json'
    name=f'angle_k_{k}.kmb'
    result={'bank':k,'pr697':inspect(root/name)}
    with TemporaryDirectory() as working:
        for variant,flags in [('dense',['--dense']),('sparse',[])]:
            output=Path(working)/name
            subprocess.run([sys.executable,'-B',here/'dual'/'emit.py',str(k),certificate,output,*flags],
                           check=True,stdout=subprocess.DEVNULL)
            result[variant]=inspect(output)
            if result[variant]['toffoli']!=222 or result[variant]['qubits']!=128:
                raise ValueError('invalid resources')
    result['removed_ops']=result['dense']['ops']-result['sparse']['ops']
    return result

if __name__=='__main__':
    banks=[int(x)for x in sys.argv[1:]] or [1,5,7,11]
    print(json.dumps([compare(k)for k in banks],indent=2))
