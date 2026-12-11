"""Reconstruct the exact 33-angle parent from this package's 32-angle circuit."""
from hashlib import sha256
from pathlib import Path
import json
import sys
import kickmix as km
from upstream.emit import ORIGINAL

def recover(output):
    candidate = Path('invsqrt.kmb')
    assert sha256(candidate.read_bytes()).hexdigest() == '38532eefea5d8f8b74a7418c7b0d2b09bbe605efc49db848721152c8de67521b'
    rows = str(km.Circuit.from_file(str(candidate))).splitlines()
    begin = 11664 - 2
    assert rows[begin] == 'HMR q20 b529'
    del rows[begin:begin+len(rows)-(34998-3)]
    for i in (10983,11528,11710):
        rows.insert(i, 'HMR q20 b529')
    for i,row in json.loads(Path('original_angles.json').read_text()).items():
        rows[int(i)] = row
    circuit = km.Circuit('\n'.join(rows)+'\n')
    circuit.to_file(str(output), format='kmb')
    assert sha256(output.read_bytes()).hexdigest()==ORIGINAL
    print('33-angle parent SHA-256 verified', ORIGINAL)

if __name__=='__main__':
    recover(Path(sys.argv[1]))
